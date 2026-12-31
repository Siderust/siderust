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
//! Loads are pointwise evaluations of the supplied Cartesian geometry.
//! The trajectory supplies a geocentric ICRS position at the requested TT
//! epoch. Loads requiring velocity also use [`StateTrajectory`]. The trajectory model determines the fidelity of that
//! state. Propagator-specific feedback contracts govern which loads may be
//! applied during integration.
//!
//! ## Frames, time and units
//!
//! Samples use geocentric ICRS axes and TT. Relabel a GCRS state with
//! [`gcrs_to_icrs_axes`](crate::trajectory::gcrs_to_icrs_axes), or wrap a
//! GCRS trajectory in [`InFrame`](crate::trajectory::InFrame). Density is
//! queried in kg/m³ at a caller-selected altitude. Radiation uses pascals.
//! Magnetic field is tesla. Gravity acceleration is km/s². Wrenches are
//! newtons and newton-metres in body axes about the centre of mass.
//!
//! ## Earth-fixed limits
//!
//! [`AltitudeModel`] states the limits of each altitude choice. Tesseral
//! gravity and the tilted dipole use the Earth Rotation Angle only. Polar
//! motion, precession and nutation are omitted. Callers that need the full
//! ITRS chain must supply their own provider.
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

use crate::mission::attitude::AttitudeHandle;
#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};

use alloc::boxed::Box;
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
    state::Acceleration,
    surface::{Surface, Torque, Visibility, Wrench},
    thrusters::{self, Mount, Resultant},
    PrincipiaError,
};
use qtty::Quantity;

use crate::astro::dynamics::density::{
    AltitudeModel, AtmospherePolicyError, AtmosphereRotation, DensityProvider,
};
use crate::astro::dynamics::errors::{DynamicsError, ProviderKind};
use crate::astro::dynamics::forces::srp::EclipseModel;
use crate::astro::dynamics::forces::third_body::sun_geocentric;
use crate::astro::dynamics::gravity::GravityFieldProvider;
use crate::astro::dynamics::{DynamicsContext, OrbitState};
use crate::astro::earth_rotation::{jd_ut1_from_tt, jd_ut1_from_tt_eop};
use crate::astro::eop::{strict_eop_at_tt, EopError, EopProvider};
use crate::astro::era::earth_rotation_angle;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::{GCRS, ICRS};
use crate::ephemeris::DynEphemeris;
use crate::qtty::{
    unit::{Kilometer, Tesla},
    DragCoefficient, KilogramsPerCubicMeter, Kilometers, Pascals, SrpCoefficient,
};
use crate::time::{JulianDate, Time, JD, TT};
use crate::trajectory::{GeocentricTrajectory, StateTrajectory, TrajectoryError};

/// IAGA geomagnetic reference radius, km.
const DIPOLE_RADIUS_KM: f64 = 6_371.2;
/// IGRF-13 Gauss coefficients at 2020.0, nanotesla.
const IGRF13_2020_G10_NT: f64 = -29_404.8;
const IGRF13_2020_G11_NT: f64 = -1_450.9;
const IGRF13_2020_H11_NT: f64 = 4_652.5;

/// Recoverable environment-adapter failures.
///
/// A provider that was never attached is reported as
/// [`DynamicsError::MissingProvider`] inside [`Self::Dynamics`], as everywhere
/// else in the crate.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum EnvironmentError {
    /// The trajectory could not be evaluated at the requested epoch.
    #[error("trajectory state unavailable: {0}")]
    Trajectory(#[source] TrajectoryError),
    /// The epoch, position or velocity is not finite.
    #[error("spacecraft state or epoch is not finite")]
    NonFiniteState,
    /// The altitude or wind policy could not be evaluated.
    #[error(transparent)]
    AtmospherePolicy(#[from] AtmospherePolicyError),
    /// The solar pressure or its reference distance is unusable.
    #[error("solar pressure {pressure} at {distance} is unusable")]
    SolarPressure {
        /// Rejected pressure.
        pressure: Pascals,
        /// Rejected reference distance.
        distance: Kilometers,
    },
    /// The spacecraft and the Sun coincide or their separation is not finite.
    #[error("Sun direction is degenerate")]
    DegenerateSun,
    /// The requested gravity order exceeds its degree.
    #[error("gravity order {order} exceeds degree {degree}")]
    GravityTruncation {
        /// Requested degree.
        degree: u32,
        /// Requested order.
        order: u32,
    },
    /// Tesseral terms were requested with [`GravityFrame::InertialZonal`].
    #[error("tesseral gravity of order {order} requires an Earth-fixed rotation")]
    TesseralWithoutRotation {
        /// Requested order.
        order: u32,
    },
    /// The magnetic field was requested inside its reference sphere.
    #[error("magnetic field requested at {radius}, inside its reference sphere")]
    InsideMagneticReference {
        /// Geocentric radius of the request.
        radius: Kilometers,
    },
    /// A caller-supplied magnetic-field provider failed.
    #[error("magnetic field provider failed: {0}")]
    MagneticField(#[source] Box<dyn core::error::Error + Send + Sync>),
    /// A provider is missing, or an ephemeris or density lookup failed.
    #[error(transparent)]
    Dynamics(#[from] DynamicsError),
    /// A Principia load, attitude or gravity evaluation failed.
    #[error(transparent)]
    Principia(#[from] PrincipiaError),
    /// Earth-orientation lookup failed.
    #[error(transparent)]
    Eop(#[from] EopError),
}

/// Explicit Earth-fixed rotation for tesseral gravity and the dipole field.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum GravityFrame {
    /// Evaluate the field on inertial coordinates. Valid for zonal terms.
    InertialZonal,
    /// Rotate by the Earth Rotation Angle. Polar motion is omitted.
    EarthRotationAngle,
}

/// Explicit UT1 source used by [`GravityFrame::EarthRotationAngle`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum EarthRotation {
    /// TT to UT1 through the bundled ΔT model. No EOP correction.
    DeltaT,
    /// TT to UT1 with a caller-supplied EOP provider.
    EarthOrientation,
}

/// Borrowed providers and explicit model policies.
///
/// Empty provider slots stay empty and are reported when a load needs them.
/// Attach providers one by one, or all those of a [`DynamicsContext`] with
/// [`Self::with_context`] so that forces and torques share one configuration.
#[derive(Clone, Copy)]
pub struct EnvironmentInputs<'a> {
    atmosphere: Option<&'a dyn DensityProvider>,
    ephemeris: Option<&'a dyn DynEphemeris>,
    gravity: Option<&'a dyn GravityFieldProvider>,
    magnetic: Option<&'a dyn MagneticFieldProvider>,
    eop: Option<&'a dyn EopProvider>,
    altitude: AltitudeModel,
    atmosphere_rotation: AtmosphereRotation,
    gravity_frame: GravityFrame,
    earth_rotation: EarthRotation,
    solar_pressure_1au: Pascals,
    astronomical_unit: Kilometers,
}

impl<'a> EnvironmentInputs<'a> {
    /// Start from explicit policies. Provider slots begin empty.
    ///
    /// - `altitude`: altitude used for density queries.
    /// - `atmosphere_rotation`: rotation used for the relative wind.
    /// - `gravity_frame`: Earth-fixed rotation of the gravity field.
    /// - `earth_rotation`: UT1 source of the Earth Rotation Angle.
    /// - `solar_pressure_1au`: solar radiation pressure at `astronomical_unit`.
    /// - `astronomical_unit`: distance at which that pressure applies.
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

    /// Borrow every provider configured in `context`.
    ///
    /// Slots that `context` leaves empty keep their current value.
    #[must_use]
    pub fn with_context(mut self, context: &'a DynamicsContext) -> Self {
        if let Some(atmosphere) = context.atmosphere() {
            self.atmosphere = Some(atmosphere.as_ref());
        }
        if let Some(ephemeris) = context.ephemeris() {
            self.ephemeris = Some(ephemeris.as_ref());
        }
        if let Some(gravity) = context.gravity() {
            self.gravity = Some(gravity.as_ref());
        }
        if let Some(eop) = context.eop() {
            self.eop = Some(eop.as_ref());
        }
        self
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

    /// Borrow an Earth-orientation provider. It is used only with
    /// [`EarthRotation::EarthOrientation`].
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
    /// Returns [`EnvironmentError`] when the provider cannot evaluate the
    /// request. Wrap provider-specific failures in
    /// [`EnvironmentError::MagneticField`].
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

fn require<T>(slot: Option<T>, kind: ProviderKind) -> Result<T, EnvironmentError> {
    slot.ok_or_else(|| DynamicsError::MissingProvider(kind).into())
}

fn evaluate_state<T: StateTrajectory<Frame = ICRS> + ?Sized>(
    trajectory: &T,
    epoch: Time<TT>,
) -> Result<OrbitState<Geocentric, ICRS>, EnvironmentError> {
    let state = trajectory
        .state_at(epoch)
        .map_err(|error| EnvironmentError::Trajectory(TrajectoryError::new(error)))?;
    require_finite_state(&state)?;
    Ok(state)
}

fn evaluate_position<T: GeocentricTrajectory<Frame = ICRS> + ?Sized>(
    trajectory: &T,
    epoch: Time<TT>,
) -> Result<Position<Geocentric, ICRS, Kilometer>, EnvironmentError> {
    let position = trajectory
        .position_at(epoch)
        .map_err(|error| EnvironmentError::Trajectory(TrajectoryError::new(error)))?;
    finite_epoch(epoch)?;
    if !position
        .as_array()
        .iter()
        .all(|coordinate| coordinate.is_finite())
    {
        return Err(EnvironmentError::NonFiniteState);
    }
    Ok(position)
}

fn finite_epoch(epoch: Time<TT>) -> Result<JulianDate, EnvironmentError> {
    if !crate::trajectory::is_finite(epoch) {
        return Err(EnvironmentError::NonFiniteState);
    }
    Ok(epoch.to::<JD>())
}

fn require_finite_state(state: &OrbitState<Geocentric, ICRS>) -> Result<(), EnvironmentError> {
    if !state.is_finite() {
        return Err(EnvironmentError::NonFiniteState);
    }
    finite_epoch(state.epoch)?;
    Ok(())
}

fn icrs_displacement(vector: Displacement<GCRS, Kilometer>) -> Displacement<ICRS, Kilometer> {
    Displacement::new(vector.x().value(), vector.y().value(), vector.z().value())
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
            let provider = require(eop, ProviderKind::EarthOrientation)?;
            let values = strict_eop_at_tt(provider, jd)?;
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
    let invalid = |reason| PrincipiaError::InvalidParameter { reason };
    match error {
        EnvironmentError::Principia(inner) => inner,
        EnvironmentError::Dynamics(inner) => inner.into_principia(),
        EnvironmentError::Eop(_) => PrincipiaError::ContextDataUnavailable { what: "eop" },
        EnvironmentError::MagneticField(_) => PrincipiaError::ContextDataUnavailable {
            what: "magnetic field",
        },
        EnvironmentError::Trajectory(_) => PrincipiaError::ContextDataUnavailable {
            what: "environment trajectory",
        },
        EnvironmentError::NonFiniteState => PrincipiaError::NonFiniteValue {
            context: "environment state",
        },
        EnvironmentError::DegenerateSun => PrincipiaError::DegenerateGeometry {
            reason: "Sun direction is degenerate",
        },
        EnvironmentError::AtmospherePolicy(_) => {
            invalid("altitude or atmosphere rotation policy is unusable")
        }
        EnvironmentError::SolarPressure { .. } => invalid("solar pressure scale is unusable"),
        EnvironmentError::GravityTruncation { .. } => invalid("gravity order exceeds degree"),
        EnvironmentError::TesseralWithoutRotation { .. } => {
            invalid("tesseral gravity requires an Earth-fixed rotation")
        }
        EnvironmentError::InsideMagneticReference { .. } => {
            invalid("magnetic field requested inside its reference sphere")
        }
    }
}

/// Sample atmospheric density at the selected altitude.
///
/// # Errors
///
/// Returns an error when the atmosphere is missing, the altitude is below
/// the surface, or the provider rejects the query.
pub fn atmosphere_density(
    state: &OrbitState<Geocentric, ICRS>,
    inputs: &EnvironmentInputs<'_>,
) -> Result<KilogramsPerCubicMeter, EnvironmentError> {
    require_finite_state(state)?;
    let atmosphere = require(inputs.atmosphere, ProviderKind::Atmosphere)?;
    let height = inputs.altitude.altitude(&state.position)?;
    if height.value() < 0.0 {
        return Err(DynamicsError::AltitudeBelowSurface { altitude: height }.into());
    }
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
    state: &OrbitState<Geocentric, ICRS>,
    inputs: &EnvironmentInputs<'_>,
    cd: DragCoefficient,
) -> Result<Option<Incident<ICRS>>, EnvironmentError> {
    let density = atmosphere_density(state, inputs)?;
    let wind = inputs.atmosphere_rotation.relative_velocity(state)?;
    Incident::drag(wind, density, cd).map_err(EnvironmentError::from)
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
    state: &OrbitState<Geocentric, ICRS>,
    inputs: &EnvironmentInputs<'_>,
    cr: SrpCoefficient,
) -> Result<Incident<ICRS>, EnvironmentError> {
    require_finite_state(state)?;
    radiation_incident_at::<E>(state.position, state.epoch, inputs, cr)
}

fn radiation_incident_at<E: EclipseModel>(
    position: Position<Geocentric, ICRS, Kilometer>,
    epoch: Time<TT>,
    inputs: &EnvironmentInputs<'_>,
    cr: SrpCoefficient,
) -> Result<Incident<ICRS>, EnvironmentError> {
    let ephemeris = require(inputs.ephemeris, ProviderKind::Ephemeris)?;
    if !inputs.solar_pressure_1au.value().is_finite()
        || inputs.solar_pressure_1au.value() < 0.0
        || !inputs.astronomical_unit.value().is_finite()
        || inputs.astronomical_unit.value() <= 0.0
    {
        return Err(EnvironmentError::SolarPressure {
            pressure: inputs.solar_pressure_1au,
            distance: inputs.astronomical_unit,
        });
    }
    let sun = icrs_displacement(sun_geocentric(ephemeris, finite_epoch(epoch)?)?);
    let to_sun = Displacement::<ICRS, Kilometer>::new(
        sun.x().value() - position.x().value(),
        sun.y().value() - position.y().value(),
        sun.z().value() - position.z().value(),
    );
    let range = to_sun.magnitude().value();
    if !range.is_finite() || range <= 0.0 {
        return Err(EnvironmentError::DegenerateSun);
    }
    let source = Direction::<ICRS>::from_array([
        to_sun.x().value() / range,
        to_sun.y().value() / range,
        to_sun.z().value() / range,
    ])
    .map_err(|_| EnvironmentError::DegenerateSun)?;
    let sat = Displacement::<GCRS, Kilometer>::new(
        position.x().value(),
        position.y().value(),
        position.z().value(),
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
    fn incident(
        &self,
        state: &OrbitState<Geocentric, ICRS>,
    ) -> Result<Option<Incident<ICRS>>, PrincipiaError> {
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
    fn incident(
        &self,
        state: &OrbitState<Geocentric, ICRS>,
    ) -> Result<Option<Incident<ICRS>>, PrincipiaError> {
        radiation_incident::<E>(state, self.inputs, self.cr)
            .map(Some)
            .map_err(principia_from_environment)
    }
}

/// Evaluate an attitude-dependent drag wrench on borrowed facets.
///
/// ```compile_fail,E0271
/// use siderust::affn::frames::ICRS;
/// use siderust::astro::sgp4::TlePropagator;
/// use siderust::mission::environment::{drag_wrench, EnvironmentInputs};
/// use siderust::principia::{attitude::Provider, RTN};
/// use siderust::qtty::DragCoefficient;
/// use siderust::time::{Time, TT};
///
/// // The native SGP4 state is in TEME while this load requires ICRS.
/// fn load(tle: &TlePropagator, attitude: &impl Provider<RTN, ICRS, TT>, inputs: &EnvironmentInputs) {
///     drag_wrench(tle, attitude, Time::new(0.0), inputs, DragCoefficient::new(2.2), &[]);
/// }
/// ```
///
/// # Errors
///
/// Returns an error when the trajectory cannot be evaluated, the attitude
/// is unavailable, or the environment sample fails.
pub fn drag_wrench<B: ReferenceFrame>(
    trajectory: &(impl StateTrajectory<Frame = ICRS> + ?Sized),
    attitude: &(impl Provider<B, ICRS, TT> + ?Sized),
    epoch: Time<TT>,
    inputs: &EnvironmentInputs<'_>,
    cd: DragCoefficient,
    facets: &[(Surface<B>, Visibility)],
) -> Result<Wrench<B>, EnvironmentError> {
    let state = evaluate_state(trajectory, epoch)?;
    let incident = drag_incident(&state, inputs, cd)?;
    loads::evaluate(
        epoch,
        &Orientation(&AttitudeHandle::new(attitude)),
        |_| Ok(incident),
        facets,
    )
    .map_err(Into::into)
}

/// Evaluate an attitude-dependent radiation wrench on borrowed facets.
///
/// # Errors
///
/// Returns an error when the trajectory cannot be evaluated, the attitude
/// is unavailable, or the illumination sample fails.
pub fn radiation_wrench<B: ReferenceFrame, E: EclipseModel>(
    trajectory: &(impl GeocentricTrajectory<Frame = ICRS> + ?Sized),
    attitude: &(impl Provider<B, ICRS, TT> + ?Sized),
    epoch: Time<TT>,
    inputs: &EnvironmentInputs<'_>,
    cr: SrpCoefficient,
    facets: &[(Surface<B>, Visibility)],
) -> Result<Wrench<B>, EnvironmentError> {
    let position = evaluate_position(trajectory, epoch)?;
    let incident = radiation_incident_at::<E>(position, epoch, inputs, cr)?;
    loads::evaluate(
        epoch,
        &Orientation(&AttitudeHandle::new(attitude)),
        |_| Ok(Some(incident)),
        facets,
    )
    .map_err(Into::into)
}

/// Evaluate the gravity-gradient torque from the selected field μ.
///
/// # Errors
///
/// Returns an error when gravity is missing, the trajectory cannot be
/// evaluated, or Principia rejects the inertia or range.
pub fn gravity_gradient_torque<B: ReferenceFrame>(
    trajectory: &(impl StateTrajectory<Frame = ICRS> + ?Sized),
    attitude: &(impl Provider<B, ICRS, TT> + ?Sized),
    epoch: Time<TT>,
    inputs: &EnvironmentInputs<'_>,
    inertia: &Inertia<B>,
) -> Result<Torque<B>, EnvironmentError> {
    let state = evaluate_state(trajectory, epoch)?;
    let gravity = require(inputs.gravity, ProviderKind::Gravity)?;
    disturbance::gravity_gradient(
        inertia,
        &state,
        &Orientation(&AttitudeHandle::new(attitude)),
        gravity.mu(),
    )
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
    state: &OrbitState<Geocentric, ICRS>,
    inputs: &EnvironmentInputs<'_>,
    degree: u32,
    order: u32,
) -> Result<Acceleration<ICRS>, EnvironmentError> {
    require_finite_state(state)?;
    let gravity = require(inputs.gravity, ProviderKind::Gravity)?;
    if order > degree {
        return Err(EnvironmentError::GravityTruncation { degree, order });
    }
    if order > 0 && inputs.gravity_frame == GravityFrame::InertialZonal {
        return Err(EnvironmentError::TesseralWithoutRotation { order });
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
/// cannot be evaluated, or the field sample fails.
pub fn magnetic_torque<B: ReferenceFrame>(
    trajectory: &(impl GeocentricTrajectory<Frame = ICRS> + ?Sized),
    attitude: &(impl Provider<B, ICRS, TT> + ?Sized),
    epoch: Time<TT>,
    inputs: &EnvironmentInputs<'_>,
    dipole: Dipole<B>,
) -> Result<Torque<B>, EnvironmentError> {
    let position = evaluate_position(trajectory, epoch)?;
    let magnetic = require(inputs.magnetic, ProviderKind::MagneticField)?;
    let field = magnetic.field(epoch, position)?;
    disturbance::magnetic(
        epoch,
        &Orientation(&AttitudeHandle::new(attitude)),
        |_| Ok(field),
        dipole,
    )
    .map_err(Into::into)
}

/// Evaluate body-fixed propulsion from explicit mounts and attitude.
///
/// # Errors
///
/// Returns an error when the epoch is not finite or Principia
/// rejects the attitude or engine command.
pub fn propulsion<B: ReferenceFrame>(
    attitude: &(impl Provider<B, ICRS, TT> + ?Sized),
    epoch: Time<TT>,
    engines: &[Mount<B, TT>],
) -> Result<Resultant<B, ICRS>, EnvironmentError> {
    finite_epoch(epoch)?;
    thrusters::evaluate(epoch, &Orientation(&AttitudeHandle::new(attitude)), engines)
        .map_err(Into::into)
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
        return Err(EnvironmentError::InsideMagneticReference {
            radius: Kilometers::new(radius),
        });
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
