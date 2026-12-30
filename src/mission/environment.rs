// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Explicit spacecraft environment adapters for attitude-dependent loads.
//!
//! ## Scientific scope
//!
//! Drag, solar radiation pressure, gravity, magnetic field and propulsion
//! are evaluated from caller-selected providers. The adapters reuse
//! Siderust body constants, density models, gravity fields and ephemerides,
//! then hand typed incident fluxes and fields to Principia. Attitude may be
//! a prescribed law or a propagated sample. No atmosphere, illumination,
//! gravity, magnetic field, solar pressure or Earth-rotation default is
//! installed.
//!
//! Instantaneous Cartesian states in ICRS axes support these loads.
//! DSST mean elements, DSST osculating reconstructions and SGP4/TLE states
//! are rejected: those products do not carry an independent osculating
//! geometry for facet loads or disturbance torques.
//!
//! ## Frames, time and units
//!
//! Samples use geocentric ICRS axes and TT. GCRS components may be copied
//! onto ICRS under the IAU directional alignment. Density is queried in
//! kg/m³ at a caller-selected altitude. Radiation uses pascals. Magnetic
//! field is tesla. Gravity acceleration is km/s². Wrenches are newtons and
//! newton-metres in body axes about the centre of mass.
//!
//! ## Earth-fixed limits
//!
//! [`AltitudeModel::Wgs84Identity`] treats ICRS coordinates as Earth-fixed.
//! That identity can err by about 20 km near the poles. Tesseral gravity
//! and the tilted dipole use the Earth Rotation Angle only. Polar motion,
//! precession and nutation are omitted. Callers that need the full ITRS
//! chain must supply their own provider.
//!
//! ## Allocation
//!
//! Providers, facets and engines are borrowed. Evaluation allocates only
//! when a provider itself allocates.
//!
//! ## References
//!
//! - Montenbruck, O. and Gill, E. (2000). *Satellite Orbits*.
//! - Vallado, D. A. (2013). *Fundamentals of Astrodynamics and
//!   Applications*, 4th ed., §8.6.
//! - Alken, P. et al. (2021). International Geomagnetic Reference Field:
//!   the thirteenth generation. *Earth, Planets and Space*, 73, 49.
//! - IERS Conventions (2010), Chapter 5.

#![forbid(unsafe_code)]

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};

use core::marker::PhantomData;

use affn::{
    cartesian::{Direction, Displacement, Position},
    frames::ReferenceFrame,
};
use principia::{
    attitude::{Orientation, Provider},
    disturbance::{self, Dipole, Field},
    environment::{Environment, Incident},
    gravity::spherical_harmonic_acceleration_raw_km,
    loads,
    rigid::Inertia,
    state::{Acceleration, Velocity},
    surface::{Surface, Torque, Visibility, Wrench},
    thrusters::{self, Mount, Resultant},
    DynamicsState, PrincipiaError,
};
use qtty::Quantity;

use crate::astro::dynamics::density::{geodetic_altitude, DensityProvider};
use crate::astro::dynamics::errors::DynamicsError;
use crate::astro::dynamics::forces::srp::EclipseModel;
use crate::astro::dynamics::forces::third_body::sun_geocentric;
use crate::astro::dynamics::gravity::GravityFieldProvider;
use crate::astro::dynamics::OrbitState;
use crate::astro::earth_rotation::{jd_ut1_from_tt, jd_ut1_from_tt_eop};
use crate::astro::eop::{EopError, EopProvider};
use crate::astro::era::earth_rotation_angle;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::{GCRS, ICRS};
use crate::ephemeris::{DynEphemeris, EphemerisError};
use crate::qtty::{
    unit::{Kilometer, Tesla},
    DragCoefficient, InverseSeconds, KilogramsPerCubicMeter, Kilometers, Pascals, Ratios,
    SrpCoefficient,
};
use crate::time::{JulianDate, Time, JD, TT, UTC};

const WGS84_A_KM: f64 = 6_378.137;
const WGS84_F: f64 = 1.0 / 298.257_223_563;
/// IAGA geomagnetic reference radius, km.
const DIPOLE_RADIUS_KM: f64 = 6_371.2;
/// IGRF-13 Gauss coefficients at 2020.0, nanotesla.
const IGRF13_2020_G10_NT: f64 = -29_404.8;
const IGRF13_2020_G11_NT: f64 = -1_450.9;
const IGRF13_2020_H11_NT: f64 = 4_652.5;

/// Geocentric ICRS Cartesian sample on TT.
pub type IcrsState = DynamicsState<TT, Geocentric, ICRS>;

/// Recoverable environment-adapter failures.
#[derive(Debug, thiserror::Error)]
pub enum EnvironmentError {
    /// A required provider, coefficient or policy was not supplied.
    #[error("missing environment {0}")]
    Missing(&'static str),
    /// The epoch, altitude or sample lies outside declared coverage.
    #[error("environment input outside coverage: {0}")]
    Coverage(&'static str),
    /// The trajectory product cannot support attitude-dependent loads.
    #[error("unsupported attitude environment source: {0}")]
    Unsupported(&'static str),
    /// The selected models, frames or truncations are incompatible.
    #[error("environment mismatch: {0}")]
    Mismatch(&'static str),
    /// Atmosphere or density lookup failed.
    #[error(transparent)]
    Dynamics(#[from] DynamicsError),
    /// A Principia load, attitude or gravity evaluation failed.
    #[error(transparent)]
    Principia(#[from] PrincipiaError),
    /// Ephemeris lookup failed.
    #[error(transparent)]
    Ephemeris(#[from] EphemerisError),
    /// Earth-orientation lookup failed.
    #[error(transparent)]
    Eop(#[from] EopError),
}

/// Trajectory product that supplied the Cartesian sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrajectoryKind {
    /// Instantaneous geocentric Cartesian state.
    InstantaneousCartesian,
    /// DSST mean equinoctial state.
    DsstMean,
    /// DSST short-period osculating reconstruction.
    DsstOsculating,
    /// SGP4 or TLE mean-element state.
    Sgp4,
}

/// Explicit altitude used to query an atmospheric density model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AltitudeModel {
    /// Geocentric radius minus the supplied spherical radius.
    Spherical {
        /// Spherical Earth radius.
        radius: Kilometers,
    },
    /// WGS-84 geodetic altitude after treating ICRS axes as Earth-fixed.
    Wgs84Identity,
}

/// Explicit atmosphere rotation used to form the relative wind.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AtmosphereRotation {
    /// Co-rotating atmosphere with the supplied inertial +Z rate.
    Corotating {
        /// Earth rotation rate about inertial +Z.
        omega: InverseSeconds,
    },
    /// Inertial atmosphere; relative velocity equals spacecraft velocity.
    Inertial,
}

/// Explicit Earth-fixed rotation for tesseral gravity and the dipole field.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GravityFrame {
    /// Evaluate the field on inertial coordinates. Valid for zonal terms.
    InertialZonal,
    /// Rotate by the Earth Rotation Angle. Polar motion is omitted.
    EarthRotationAngle,
}

/// Explicit UT1 source used by [`GravityFrame::EarthRotationAngle`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EarthRotation {
    /// TT to UT1 through the bundled ΔT model. No EOP correction.
    DeltaT,
    /// TT to UT1 with a caller-supplied EOP provider.
    EarthOrientation,
}

/// Borrowed providers and explicit model policies.
///
/// Empty provider slots stay empty. Callers attach each source they need.
pub struct EnvironmentInputs<'a> {
    /// Atmospheric density provider.
    pub atmosphere: Option<&'a dyn DensityProvider>,
    /// Ephemeris used for the geocentric Sun.
    pub ephemeris: Option<&'a dyn DynEphemeris>,
    /// Gravity-field provider.
    pub gravity: Option<&'a dyn GravityFieldProvider>,
    /// Magnetic-field provider.
    pub magnetic: Option<&'a dyn MagneticFieldProvider>,
    /// Earth-orientation provider used only with [`EarthRotation::EarthOrientation`].
    pub eop: Option<&'a dyn EopProvider>,
    /// Altitude model for density queries.
    pub altitude: AltitudeModel,
    /// Atmosphere rotation for relative wind.
    pub atmosphere_rotation: AtmosphereRotation,
    /// Earth-fixed rotation for gravity and the dipole.
    pub gravity_frame: GravityFrame,
    /// UT1 source for the Earth Rotation Angle.
    pub earth_rotation: EarthRotation,
    /// Solar radiation pressure at one astronomical unit.
    pub solar_pressure_1au: Pascals,
    /// Astronomical unit used to scale solar pressure.
    pub astronomical_unit: Kilometers,
}

impl<'a> EnvironmentInputs<'a> {
    /// Start from explicit policies. Provider slots begin empty.
    #[must_use]
    pub const fn new(
        altitude: AltitudeModel,
        atmosphere_rotation: AtmosphereRotation,
        gravity_frame: GravityFrame,
        earth_rotation: EarthRotation,
        solar_pressure_1au: Pascals,
        astronomical_unit: Kilometers,
    ) -> Self {
        Self {
            atmosphere: None,
            ephemeris: None,
            gravity: None,
            magnetic: None,
            eop: None,
            altitude,
            atmosphere_rotation,
            gravity_frame,
            earth_rotation,
            solar_pressure_1au,
            astronomical_unit,
        }
    }

    /// Borrow a density provider.
    #[must_use]
    pub fn with_atmosphere(mut self, atmosphere: &'a dyn DensityProvider) -> Self {
        self.atmosphere = Some(atmosphere);
        self
    }

    /// Borrow an ephemeris.
    #[must_use]
    pub fn with_ephemeris(mut self, ephemeris: &'a dyn DynEphemeris) -> Self {
        self.ephemeris = Some(ephemeris);
        self
    }

    /// Borrow a gravity field.
    #[must_use]
    pub fn with_gravity(mut self, gravity: &'a dyn GravityFieldProvider) -> Self {
        self.gravity = Some(gravity);
        self
    }

    /// Borrow a magnetic field.
    #[must_use]
    pub fn with_magnetic(mut self, magnetic: &'a dyn MagneticFieldProvider) -> Self {
        self.magnetic = Some(magnetic);
        self
    }

    /// Borrow an Earth-orientation provider.
    #[must_use]
    pub fn with_eop(mut self, eop: &'a dyn EopProvider) -> Self {
        self.eop = Some(eop);
        self
    }
}

/// Instantaneous magnetic field in tesla on ICRS axes.
pub trait MagneticFieldProvider {
    /// Human-readable model identity.
    fn name(&self) -> &'static str;

    /// Field at the spacecraft epoch and geocentric ICRS position.
    ///
    /// # Errors
    ///
    /// Returns [`EnvironmentError`] when the sample is outside coverage or
    /// the provider cannot evaluate the requested epoch.
    fn field(
        &self,
        epoch: Time<TT>,
        position: Position<Geocentric, ICRS, Kilometer>,
    ) -> Result<Field<ICRS>, EnvironmentError>;
}

/// Centred tilted dipole using frozen IGRF-13 coefficients at 2020.0.
///
/// Secular variation is omitted. The model is a coarse LEO approximation
/// and is not a substitute for a full IGRF evaluation. Earth rotation uses
/// the policy stored on the dipole.
#[derive(Clone, Copy)]
pub struct EarthTiltedDipole<'a> {
    rotation: EarthRotation,
    eop: Option<&'a dyn EopProvider>,
}

impl<'a> EarthTiltedDipole<'a> {
    /// Dipole evaluated with the bundled ΔT model and no EOP correction.
    #[must_use]
    pub const fn delta_t() -> Self {
        Self {
            rotation: EarthRotation::DeltaT,
            eop: None,
        }
    }

    /// Dipole evaluated with a caller-supplied EOP provider.
    #[must_use]
    pub const fn with_eop(eop: &'a dyn EopProvider) -> Self {
        Self {
            rotation: EarthRotation::EarthOrientation,
            eop: Some(eop),
        }
    }
}

impl MagneticFieldProvider for EarthTiltedDipole<'_> {
    fn name(&self) -> &'static str {
        "EarthTiltedDipole-IGRF13-2020"
    }

    fn field(
        &self,
        epoch: Time<TT>,
        position: Position<Geocentric, ICRS, Kilometer>,
    ) -> Result<Field<ICRS>, EnvironmentError> {
        dipole_field(epoch, position, self.rotation, self.eop)
    }
}

/// Copy a GCRS Cartesian sample onto ICRS axes.
///
/// The copy follows the IAU directional alignment of GCRS and ICRS. It does
/// not apply a frame bias.
#[must_use]
pub fn icrs_from_gcrs(state: &OrbitState) -> IcrsState {
    DynamicsState::new(
        state.epoch,
        Position::<Geocentric, ICRS, Kilometer>::new(
            state.position.x().value(),
            state.position.y().value(),
            state.position.z().value(),
        ),
        Velocity::<ICRS>::new(
            state.velocity.x().value(),
            state.velocity.y().value(),
            state.velocity.z().value(),
        ),
    )
}

/// Reject trajectory products that cannot support attitude-dependent loads.
///
/// # Errors
///
/// Returns [`EnvironmentError::Unsupported`] for DSST mean, DSST osculating
/// and SGP4 sources.
pub fn require_instantaneous_cartesian(kind: TrajectoryKind) -> Result<(), EnvironmentError> {
    match kind {
        TrajectoryKind::InstantaneousCartesian => Ok(()),
        TrajectoryKind::DsstMean => Err(EnvironmentError::Unsupported(
            "DSST mean elements average attitude-dependent loads over a revolution",
        )),
        TrajectoryKind::DsstOsculating => Err(EnvironmentError::Unsupported(
            "DSST osculating reconstruction is a short-period map of averaged dynamics",
        )),
        TrajectoryKind::Sgp4 => Err(EnvironmentError::Unsupported(
            "SGP4 supplies TEME mean-element states without attitude-dependent geometry",
        )),
    }
}

fn finite_epoch(epoch: Time<TT>) -> Result<JulianDate, EnvironmentError> {
    let (hi, lo) = epoch.raw_seconds_pair();
    if !hi.is_finite() || !lo.is_finite() {
        return Err(EnvironmentError::Coverage("nonfinite TT epoch"));
    }
    Ok(epoch.to::<JD>())
}

fn require_finite_state(state: &IcrsState) -> Result<(), EnvironmentError> {
    if !state.is_finite() {
        return Err(EnvironmentError::Coverage("nonfinite Cartesian state"));
    }
    finite_epoch(state.epoch)?;
    Ok(())
}

fn gcrs_position(
    position: Position<Geocentric, ICRS, Kilometer>,
) -> Position<Geocentric, GCRS, Kilometer> {
    Position::new(
        position.x().value(),
        position.y().value(),
        position.z().value(),
    )
}

fn icrs_displacement(vector: Displacement<GCRS, Kilometer>) -> Displacement<ICRS, Kilometer> {
    Displacement::new(vector.x().value(), vector.y().value(), vector.z().value())
}

fn altitude_km(
    position: Position<Geocentric, ICRS, Kilometer>,
    model: AltitudeModel,
) -> Result<Kilometers, EnvironmentError> {
    let height = match model {
        AltitudeModel::Spherical { radius } => {
            if !radius.value().is_finite() || radius.value() <= 0.0 {
                return Err(EnvironmentError::Mismatch("spherical radius"));
            }
            let radius_km = (position.x().value().powi(2)
                + position.y().value().powi(2)
                + position.z().value().powi(2))
            .sqrt();
            Kilometers::new(radius_km - radius.value())
        }
        AltitudeModel::Wgs84Identity => geodetic_altitude(
            &gcrs_position(position),
            Kilometers::new(WGS84_A_KM),
            Ratios::new(WGS84_F),
        ),
    };
    if !height.value().is_finite() {
        return Err(EnvironmentError::Coverage("nonfinite altitude"));
    }
    if height.value() < 0.0 {
        return Err(DynamicsError::AltitudeBelowSurface {
            altitude_km: height.value(),
        }
        .into());
    }
    Ok(height)
}

fn relative_wind(
    state: &IcrsState,
    rotation: AtmosphereRotation,
) -> Result<Velocity<ICRS>, EnvironmentError> {
    let (vx, vy, vz) = (
        state.velocity.x().value(),
        state.velocity.y().value(),
        state.velocity.z().value(),
    );
    match rotation {
        AtmosphereRotation::Inertial => Ok(Velocity::new(vx, vy, vz)),
        AtmosphereRotation::Corotating { omega } => {
            if !omega.value().is_finite() {
                return Err(EnvironmentError::Mismatch("nonfinite Earth rotation rate"));
            }
            let oz = omega.value();
            let rx = state.position.x().value();
            let ry = state.position.y().value();
            Ok(Velocity::new(vx + oz * ry, vy - oz * rx, vz))
        }
    }
}

fn era_sin_cos(
    epoch: Time<TT>,
    rotation: EarthRotation,
    eop: Option<&dyn EopProvider>,
) -> Result<(f64, f64), EnvironmentError> {
    let jd = finite_epoch(epoch)?;
    let ut1 = match rotation {
        EarthRotation::DeltaT => jd_ut1_from_tt(jd),
        EarthRotation::EarthOrientation => {
            let provider = eop.ok_or(EnvironmentError::Missing("Earth orientation"))?;
            let values = provider.try_eop_at(jd.to::<UTC>())?;
            jd_ut1_from_tt_eop(jd, &values)
        }
    };
    let era = earth_rotation_angle(ut1);
    Ok(era.value().sin_cos())
}

fn to_earth_fixed(x: f64, y: f64, z: f64, sin_t: f64, cos_t: f64) -> [f64; 3] {
    [cos_t * x + sin_t * y, -sin_t * x + cos_t * y, z]
}

fn to_inertial(x: f64, y: f64, z: f64, sin_t: f64, cos_t: f64) -> [f64; 3] {
    [cos_t * x - sin_t * y, sin_t * x + cos_t * y, z]
}

fn principia_from_environment(error: EnvironmentError) -> PrincipiaError {
    match error {
        EnvironmentError::Principia(inner) => inner,
        EnvironmentError::Missing(what) => PrincipiaError::ContextDataUnavailable { what },
        EnvironmentError::Coverage(_) => PrincipiaError::InvalidParameter {
            reason: "environment sample outside coverage",
        },
        EnvironmentError::Unsupported(_) => PrincipiaError::InvalidParameter {
            reason: "unsupported attitude environment source",
        },
        EnvironmentError::Mismatch(_) => PrincipiaError::InvalidParameter {
            reason: "environment model mismatch",
        },
        EnvironmentError::Dynamics(_) => {
            PrincipiaError::ContextDataUnavailable { what: "atmosphere" }
        }
        EnvironmentError::Ephemeris(_) => {
            PrincipiaError::ContextDataUnavailable { what: "ephemeris" }
        }
        EnvironmentError::Eop(_) => PrincipiaError::ContextDataUnavailable { what: "eop" },
    }
}

/// Sample atmospheric density at the selected altitude.
///
/// # Errors
///
/// Returns an error when the atmosphere is missing, the altitude is below
/// the surface, or the provider rejects the query.
pub fn atmosphere_density(
    state: &IcrsState,
    inputs: &EnvironmentInputs<'_>,
) -> Result<KilogramsPerCubicMeter, EnvironmentError> {
    require_finite_state(state)?;
    let atmosphere = inputs
        .atmosphere
        .ok_or(EnvironmentError::Missing("atmosphere"))?;
    let height = altitude_km(state.position, inputs.altitude)?;
    atmosphere.density(height).map_err(EnvironmentError::from)
}

/// Build the drag incident flux from explicit atmosphere inputs.
///
/// `None` means a vanishing relative wind. The material coefficient `cd`
/// belongs to the force law and must be supplied by the caller.
///
/// # Errors
///
/// Returns an error when the atmosphere, altitude or wind cannot be formed.
pub fn drag_incident(
    state: &IcrsState,
    inputs: &EnvironmentInputs<'_>,
    cd: DragCoefficient,
) -> Result<Option<Incident<ICRS>>, EnvironmentError> {
    let density = atmosphere_density(state, inputs)?;
    let wind = relative_wind(state, inputs.atmosphere_rotation)?;
    Incident::drag(wind, density, cd).map_err(EnvironmentError::from)
}

fn sun_vector(
    state: &IcrsState,
    ephemeris: &dyn DynEphemeris,
) -> Result<Displacement<ICRS, Kilometer>, EnvironmentError> {
    let sun = sun_geocentric(ephemeris, finite_epoch(state.epoch)?)
        .map_err(EnvironmentError::Dynamics)?;
    Ok(icrs_displacement(sun))
}

/// Build the solar-radiation incident flux from explicit illumination inputs.
///
/// The eclipse model supplies the unocculted fraction. Facet visibility is
/// applied later by [`radiation_wrench`].
///
/// # Errors
///
/// Returns an error when the ephemeris is missing, the Sun–spacecraft
/// separation is degenerate, or the selected pressure scale is invalid.
pub fn radiation_incident<E: EclipseModel>(
    state: &IcrsState,
    inputs: &EnvironmentInputs<'_>,
    cr: SrpCoefficient,
) -> Result<Incident<ICRS>, EnvironmentError> {
    require_finite_state(state)?;
    let ephemeris = inputs
        .ephemeris
        .ok_or(EnvironmentError::Missing("ephemeris"))?;
    if !inputs.solar_pressure_1au.value().is_finite()
        || inputs.solar_pressure_1au.value() < 0.0
        || !inputs.astronomical_unit.value().is_finite()
        || inputs.astronomical_unit.value() <= 0.0
    {
        return Err(EnvironmentError::Mismatch("solar pressure scale"));
    }
    let sun = sun_vector(state, ephemeris)?;
    let to_sun = Displacement::<ICRS, Kilometer>::new(
        sun.x().value() - state.position.x().value(),
        sun.y().value() - state.position.y().value(),
        sun.z().value() - state.position.z().value(),
    );
    let range = to_sun.magnitude().value();
    if !range.is_finite() || range <= 0.0 {
        return Err(EnvironmentError::Coverage("degenerate Sun range"));
    }
    let source = Direction::<ICRS>::from_array([
        to_sun.x().value() / range,
        to_sun.y().value() / range,
        to_sun.z().value() / range,
    ])
    .map_err(|_| EnvironmentError::Coverage("invalid Sun direction"))?;
    let sat = Displacement::<GCRS, Kilometer>::new(
        state.position.x().value(),
        state.position.y().value(),
        state.position.z().value(),
    );
    let sun_gcrs =
        Displacement::<GCRS, Kilometer>::new(sun.x().value(), sun.y().value(), sun.z().value());
    let exposure = E::eclipse_factor(sat, sun_gcrs).value();
    let scale = inputs.astronomical_unit.value() / range;
    let flux = inputs.solar_pressure_1au * (scale * scale);
    Incident::radiation(source, flux, cr, exposure).map_err(EnvironmentError::from)
}

/// Drag environment that implements Principia's [`Environment`] contract.
pub struct DragEnvironment<'a> {
    inputs: &'a EnvironmentInputs<'a>,
    cd: DragCoefficient,
}

impl<'a> DragEnvironment<'a> {
    /// Bind borrowed atmosphere inputs and the drag coefficient.
    #[must_use]
    pub const fn new(inputs: &'a EnvironmentInputs<'a>, cd: DragCoefficient) -> Self {
        Self { inputs, cd }
    }
}

impl Environment<TT, Geocentric, ICRS> for DragEnvironment<'_> {
    fn incident(&self, state: &IcrsState) -> Result<Option<Incident<ICRS>>, PrincipiaError> {
        drag_incident(state, self.inputs, self.cd).map_err(principia_from_environment)
    }
}

/// Radiation environment that implements Principia's [`Environment`] contract.
pub struct RadiationEnvironment<'a, E: EclipseModel> {
    inputs: &'a EnvironmentInputs<'a>,
    cr: SrpCoefficient,
    eclipse: PhantomData<E>,
}

impl<'a, E: EclipseModel> RadiationEnvironment<'a, E> {
    /// Bind borrowed illumination inputs and the radiation coefficient.
    #[must_use]
    pub const fn new(inputs: &'a EnvironmentInputs<'a>, cr: SrpCoefficient) -> Self {
        Self {
            inputs,
            cr,
            eclipse: PhantomData,
        }
    }
}

impl<E: EclipseModel> Environment<TT, Geocentric, ICRS> for RadiationEnvironment<'_, E> {
    fn incident(&self, state: &IcrsState) -> Result<Option<Incident<ICRS>>, PrincipiaError> {
        radiation_incident::<E>(state, self.inputs, self.cr)
            .map(Some)
            .map_err(principia_from_environment)
    }
}

/// Evaluate an attitude-dependent drag wrench on borrowed facets.
///
/// # Errors
///
/// Returns an error when the trajectory kind is unsupported, the attitude
/// is unavailable, or the environment sample fails.
pub fn drag_wrench<B: ReferenceFrame>(
    kind: TrajectoryKind,
    state: &IcrsState,
    attitude: &impl Provider<B, ICRS, TT>,
    inputs: &EnvironmentInputs<'_>,
    cd: DragCoefficient,
    facets: &[(Surface<B>, Visibility)],
) -> Result<Wrench<B>, EnvironmentError> {
    require_instantaneous_cartesian(kind)?;
    require_finite_state(state)?;
    loads::evaluate(
        state.epoch,
        &Orientation(attitude),
        |_| drag_incident(state, inputs, cd).map_err(principia_from_environment),
        facets,
    )
    .map_err(Into::into)
}

/// Evaluate an attitude-dependent radiation wrench on borrowed facets.
///
/// # Errors
///
/// Returns an error when the trajectory kind is unsupported, the attitude
/// is unavailable, or the illumination sample fails.
pub fn radiation_wrench<B: ReferenceFrame, E: EclipseModel>(
    kind: TrajectoryKind,
    state: &IcrsState,
    attitude: &impl Provider<B, ICRS, TT>,
    inputs: &EnvironmentInputs<'_>,
    cr: SrpCoefficient,
    facets: &[(Surface<B>, Visibility)],
) -> Result<Wrench<B>, EnvironmentError> {
    require_instantaneous_cartesian(kind)?;
    require_finite_state(state)?;
    loads::evaluate(
        state.epoch,
        &Orientation(attitude),
        |_| {
            radiation_incident::<E>(state, inputs, cr)
                .map(Some)
                .map_err(principia_from_environment)
        },
        facets,
    )
    .map_err(Into::into)
}

/// Evaluate the gravity-gradient torque from the selected field μ.
///
/// # Errors
///
/// Returns an error when gravity is missing, the trajectory kind is
/// unsupported, or Principia rejects the inertia or range.
pub fn gravity_gradient_torque<B: ReferenceFrame>(
    kind: TrajectoryKind,
    state: &IcrsState,
    attitude: &impl Provider<B, ICRS, TT>,
    inputs: &EnvironmentInputs<'_>,
    inertia: &Inertia<B>,
) -> Result<Torque<B>, EnvironmentError> {
    require_instantaneous_cartesian(kind)?;
    require_finite_state(state)?;
    let gravity = inputs
        .gravity
        .ok_or(EnvironmentError::Missing("gravity field"))?;
    disturbance::gravity_gradient(inertia, state, &Orientation(attitude), gravity.mu())
        .map_err(Into::into)
}

/// Evaluate the gravitational acceleration of the selected field.
///
/// Degree and order are caller-selected. Tesseral terms require
/// [`GravityFrame::EarthRotationAngle`].
///
/// # Errors
///
/// Returns an error when gravity is missing, the truncation is invalid, or
/// the Earth-fixed rotation cannot be formed.
pub fn gravity_acceleration(
    state: &IcrsState,
    inputs: &EnvironmentInputs<'_>,
    degree: u32,
    order: u32,
) -> Result<Acceleration<ICRS>, EnvironmentError> {
    require_finite_state(state)?;
    let gravity = inputs
        .gravity
        .ok_or(EnvironmentError::Missing("gravity field"))?;
    if order > degree {
        return Err(EnvironmentError::Mismatch("gravity order exceeds degree"));
    }
    if order > 0 && inputs.gravity_frame == GravityFrame::InertialZonal {
        return Err(EnvironmentError::Mismatch(
            "tesseral gravity requires an Earth-fixed rotation",
        ));
    }
    let constants = gravity.constants();
    let min_radius = gravity.reference_radius().value();
    if order == 0 || inputs.gravity_frame == GravityFrame::InertialZonal {
        let [ax, ay, az] = spherical_harmonic_acceleration_raw_km(
            [
                state.position.x().value(),
                state.position.y().value(),
                state.position.z().value(),
            ],
            degree,
            order,
            &constants,
            gravity,
            min_radius,
        )?;
        return Ok(Acceleration::new(ax, ay, az));
    }
    let (sin_t, cos_t) = era_sin_cos(state.epoch, inputs.earth_rotation, inputs.eop)?;
    let body_fixed = to_earth_fixed(
        state.position.x().value(),
        state.position.y().value(),
        state.position.z().value(),
        sin_t,
        cos_t,
    );
    let kernel = spherical_harmonic_acceleration_raw_km(
        body_fixed, degree, order, &constants, gravity, min_radius,
    )?;
    let [ax, ay, az] = to_inertial(kernel[0], kernel[1], kernel[2], sin_t, cos_t);
    Ok(Acceleration::new(ax, ay, az))
}

/// Evaluate the magnetic disturbance torque `m × B`.
///
/// # Errors
///
/// Returns an error when the magnetic provider is missing, the trajectory
/// kind is unsupported, or the field sample fails.
pub fn magnetic_torque<B: ReferenceFrame>(
    kind: TrajectoryKind,
    state: &IcrsState,
    attitude: &impl Provider<B, ICRS, TT>,
    inputs: &EnvironmentInputs<'_>,
    dipole: Dipole<B>,
) -> Result<Torque<B>, EnvironmentError> {
    require_instantaneous_cartesian(kind)?;
    require_finite_state(state)?;
    let magnetic = inputs
        .magnetic
        .ok_or(EnvironmentError::Missing("magnetic field"))?;
    let field = magnetic.field(state.epoch, state.position)?;
    disturbance::magnetic(state.epoch, &Orientation(attitude), |_| Ok(field), dipole)
        .map_err(Into::into)
}

/// Evaluate body-fixed propulsion from explicit mounts and attitude.
///
/// # Errors
///
/// Returns an error when the trajectory kind is unsupported or Principia
/// rejects the attitude or engine command.
pub fn propulsion<B: ReferenceFrame>(
    kind: TrajectoryKind,
    epoch: Time<TT>,
    attitude: &impl Provider<B, ICRS, TT>,
    engines: &[Mount<B, TT>],
) -> Result<Resultant<B, ICRS>, EnvironmentError> {
    require_instantaneous_cartesian(kind)?;
    finite_epoch(epoch)?;
    thrusters::evaluate(epoch, &Orientation(attitude), engines).map_err(Into::into)
}

/// Evaluate the centred tilted dipole on ICRS axes.
///
/// # Errors
///
/// Returns an error when the position is inside the reference sphere or the
/// Earth-rotation sample cannot be formed.
pub fn dipole_field(
    epoch: Time<TT>,
    position: Position<Geocentric, ICRS, Kilometer>,
    rotation: EarthRotation,
    eop: Option<&dyn EopProvider>,
) -> Result<Field<ICRS>, EnvironmentError> {
    finite_epoch(epoch)?;
    let (sin_t, cos_t) = era_sin_cos(epoch, rotation, eop)?;
    let [x, y, z] = to_earth_fixed(
        position.x().value(),
        position.y().value(),
        position.z().value(),
        sin_t,
        cos_t,
    );
    let radius = (x * x + y * y + z * z).sqrt();
    if !radius.is_finite() || radius <= DIPOLE_RADIUS_KM {
        return Err(EnvironmentError::Coverage(
            "dipole field requires a position outside the reference sphere",
        ));
    }
    let theta = (z / radius).clamp(-1.0, 1.0).acos();
    let phi = y.atan2(x);
    let (sin_theta, cos_theta) = theta.sin_cos();
    let (sin_phi, cos_phi) = phi.sin_cos();
    let equatorial = IGRF13_2020_G11_NT * cos_phi + IGRF13_2020_H11_NT * sin_phi;
    let scale = (DIPOLE_RADIUS_KM / radius).powi(3);
    let br = 2.0 * scale * (IGRF13_2020_G10_NT * cos_theta + equatorial * sin_theta);
    let btheta = scale * (IGRF13_2020_G10_NT * sin_theta - equatorial * cos_theta);
    let bphi = scale * (IGRF13_2020_G11_NT * sin_phi - IGRF13_2020_H11_NT * cos_phi);
    let bx = (br * sin_theta + btheta * cos_theta) * cos_phi - bphi * sin_phi;
    let by = (br * sin_theta + btheta * cos_theta) * sin_phi + bphi * cos_phi;
    let bz = br * cos_theta - btheta * sin_theta;
    let [ix, iy, iz] = to_inertial(bx, by, bz, sin_t, cos_t);
    let nt_to_t = 1.0e-9;
    Ok(Field::new(
        Quantity::<Tesla>::new(ix * nt_to_t),
        Quantity::<Tesla>::new(iy * nt_to_t),
        Quantity::<Tesla>::new(iz * nt_to_t),
    ))
}
