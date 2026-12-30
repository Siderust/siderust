// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Explicit Siderust adapters from astronomy providers to Apside DSST inputs,
//! and a typed mean/osculating trajectory built from those models.
//!
//! The adapters do not install default gravity, Earth orientation, ephemeris,
//! atmosphere, illumination or spacecraft properties. Callers select each
//! source, truncation and approximation. Apside owns the averaged force
//! models; this module translates typed Siderust context into those model
//! inputs and exposes propagation through [`trajectory`].
//!
//! # Frames, centers and time
//!
//! DSST samples use geocentric ICRS axes and TT. GCRS and ICRS directions
//! are treated as identical, following the IAU alignment of those frames.
//! Ephemeris samples keep the TT epoch supplied by the caller. Earth
//! rotation uses UT1 derived from that TT epoch and an explicit EOP
//! provider.
//!
//! # Earth orientation limits
//!
//! Apside tesseral gravity assumes uniform rotation about inertial +Z and
//! ignores polar motion. [`tesseral_spin`] therefore uses the Earth
//! Rotation Angle only. Polar motion, precession and nutation are not
//! applied. Callers that need the full ITRS chain must not treat this
//! adapter as a substitute.
//!
//! # Atmosphere and illumination limits
//!
//! [`AltitudeModel::Spherical`] uses geocentric radius minus a caller
//! supplied sphere. [`AltitudeModel::Wgs84Identity`] reuses the existing
//! drag placeholder that treats ICRS coordinates as Earth-fixed. That
//! choice is explicit because the identity rotation can err by about
//! 20 km near the poles. Illumination freezes the selected eclipse factor
//! at one caller-supplied spacecraft position; Apside then holds that
//! factor for the revolution.
//!
//! # References
//!
//! - Danielson, D. A. et al. (1995). *Semianalytic Satellite Theory*.
//! - IERS Conventions (2010), Chapter 5.
//! - Vallado, D. A. (2013). *Fundamentals of Astrodynamics and
//!   Applications*, 4th ed., §8.6.

#[cfg(not(feature = "std"))]
use crate::qtty::Real;
use alloc::sync::Arc;
use alloc::vec::Vec;
use core::marker::PhantomData;

use affn::cartesian::{Direction, Displacement, Position};
use apside::{
    drag::Air,
    radiation::{Optics, Sun},
    tesseral::{Spin, Term},
    third_body::Source,
    variation::AngularRate,
};
use principia::{GravityFieldProvider, PrincipiaError};

use crate::astro::dynamics::density::{geodetic_altitude, DensityProvider};
use crate::astro::dynamics::forces::srp::EclipseModel;
use crate::astro::dynamics::forces::third_body::{moon_geocentric, sun_geocentric};
use crate::astro::dynamics::state::SpacecraftProperties;
use crate::astro::dynamics::DynamicsContext;
use crate::astro::earth_rotation::jd_ut1_from_tt_eop;
use crate::astro::eop::EopProvider;
use crate::astro::era::earth_rotation_angle;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::{GCRS, ICRS};
use crate::ephemeris::DynEphemeris;
use crate::qtty::{
    unit::Kilometer, DragCoefficient, GravitationalParameter, Kilograms, Kilometers, Pascals,
    Ratios, SquareMeters,
};
use crate::time::{JulianDate, Time, JD, TT, UTC};

pub mod trajectory;
pub use trajectory::{icrs_from_gcrs, DsstTrajectory, DsstTrajectoryError, DsstTrajectoryPolicy};

const WGS84_A_KM: f64 = 6_378.137;
const WGS84_F: f64 = 1.0 / 298.257_223_563;

/// Recoverable DSST context failures.
#[derive(Debug, thiserror::Error)]
pub enum ContextError {
    /// A required provider or spacecraft property was not supplied.
    #[error("missing DSST {0}")]
    Missing(&'static str),
    /// The requested truncation, frame or model identity is incompatible.
    #[error("DSST context mismatch: {0}")]
    Mismatch(&'static str),
    /// The epoch, altitude or ephemeris sample is outside declared coverage.
    #[error("DSST input outside coverage: {0}")]
    Coverage(&'static str),
    /// Gravity-field lookup failed.
    #[error(transparent)]
    Gravity(#[from] PrincipiaError),
    /// Atmosphere lookup failed.
    #[error(transparent)]
    Dynamics(#[from] crate::astro::dynamics::errors::DynamicsError),
    /// Ephemeris lookup failed.
    #[error(transparent)]
    Ephemeris(#[from] crate::ephemeris::EphemerisError),
    /// Earth-orientation lookup failed.
    #[error(transparent)]
    Eop(#[from] crate::astro::eop::EopError),
    /// An Apside DSST constructor rejected the translated inputs.
    #[error(transparent)]
    Model(#[from] apside::perturbation::Error),
}

/// Versioned identity of a gravity field used by the adapters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GravityIdentity {
    /// Caller-supplied dataset or model revision.
    pub revision: &'static str,
    /// Central gravitational parameter.
    pub mu: GravitationalParameter,
    /// Reference radius of the Stokes coefficients.
    pub radius: Kilometers,
    /// Highest degree present in the source field.
    pub max_degree: usize,
    /// Highest order present in the source field.
    pub max_order: usize,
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
        omega: AngularRate,
    },
    /// Inertial atmosphere; relative velocity equals spacecraft velocity.
    Inertial,
}

/// Explicit illumination used to freeze the DSST exposure fraction.
#[derive(Debug, Clone, Copy)]
pub enum Illumination<E: EclipseModel> {
    /// Hold full sunlight for the revolution.
    FullSun,
    /// Evaluate the selected eclipse model at one spacecraft position.
    Eclipse {
        /// Eclipse model marker.
        model: PhantomData<E>,
        /// Geocentric spacecraft position at the freeze epoch.
        position: Position<Geocentric, ICRS, Kilometer>,
    },
}

impl<E: EclipseModel> Illumination<E> {
    /// Select an eclipse model and freeze position.
    pub fn eclipse(position: Position<Geocentric, ICRS, Kilometer>) -> Self {
        Self::Eclipse {
            model: PhantomData,
            position,
        }
    }
}

/// Borrow the gravity provider or report that none was configured.
pub fn require_gravity(
    context: &DynamicsContext,
) -> Result<&Arc<dyn GravityFieldProvider + Send + Sync>, ContextError> {
    context
        .gravity
        .as_ref()
        .ok_or(ContextError::Missing("gravity field"))
}

/// Borrow the ephemeris provider or report that none was configured.
pub fn require_ephemeris(
    context: &DynamicsContext,
) -> Result<&Arc<dyn DynEphemeris + Send + Sync>, ContextError> {
    context
        .ephemeris
        .as_ref()
        .ok_or(ContextError::Missing("ephemeris"))
}

/// Borrow the atmosphere provider or report that none was configured.
pub fn require_atmosphere(
    context: &DynamicsContext,
) -> Result<&Arc<dyn DensityProvider + Send + Sync>, ContextError> {
    context
        .atmosphere
        .as_ref()
        .ok_or(ContextError::Missing("atmosphere"))
}

/// Identify a gravity field and reject an empty revision string.
pub fn gravity_identity(
    field: &impl GravityFieldProvider,
    revision: &'static str,
) -> Result<GravityIdentity, ContextError> {
    if revision.trim().is_empty() {
        return Err(ContextError::Mismatch("empty gravity revision"));
    }
    Ok(GravityIdentity {
        revision,
        mu: field.mu(),
        radius: field.reference_radius(),
        max_degree: field.max_degree(),
        max_order: field.max_order(),
    })
}

/// Convert normalized zonal Stokes coefficients to unnormalized J₂…Jₙ.
///
/// The requested degree must lie between 2 and the field maximum, and must
/// not exceed 64. Tesseral terms are ignored here.
pub fn zonal_coefficients(
    field: &impl GravityFieldProvider,
    degree: usize,
) -> Result<Vec<f64>, ContextError> {
    if !(2..=64).contains(&degree) || degree > field.max_degree() {
        return Err(ContextError::Mismatch("zonal degree outside field"));
    }
    let mut coefficients = Vec::with_capacity(degree - 1);
    for n in 2..=degree {
        let c_n0 = field.c_normalized(n, 0)?;
        if !c_n0.is_finite() {
            return Err(ContextError::Mismatch("nonfinite zonal coefficient"));
        }
        coefficients.push(-c_n0 * ((2 * n + 1) as f64).sqrt());
    }
    Ok(coefficients)
}

/// Extract nonzero tesseral and sectorial Stokes pairs up to the requested
/// degree and order. Zero pairs are omitted. The request must lie inside
/// the source field.
pub fn tesseral_terms(
    field: &impl GravityFieldProvider,
    max_degree: u32,
    max_order: u32,
) -> Result<Vec<Term>, ContextError> {
    if max_degree < 2
        || max_order == 0
        || max_order > max_degree
        || max_degree as usize > field.max_degree()
        || max_order as usize > field.max_order()
    {
        return Err(ContextError::Mismatch("tesseral truncation outside field"));
    }
    let mut terms = Vec::new();
    for degree in 2..=max_degree {
        for order in 1..=degree.min(max_order) {
            let c = field.c_normalized(degree as usize, order as usize)?;
            let s = field.s_normalized(degree as usize, order as usize)?;
            if !c.is_finite() || !s.is_finite() {
                return Err(ContextError::Mismatch("nonfinite tesseral coefficient"));
            }
            if c == 0.0 && s == 0.0 {
                continue;
            }
            terms.push(Term {
                mu: field.mu(),
                radius: field.reference_radius(),
                degree,
                order,
                coefficients: [c, s],
            });
        }
    }
    Ok(terms)
}

/// Build an Apside tesseral spin from an explicit EOP provider.
///
/// The phase is the Earth Rotation Angle at the UT1 equivalent of `epoch`.
/// A zero-correction provider such as [`crate::astro::eop::NullEop`] is
/// accepted only when the caller passes it explicitly.
pub fn tesseral_spin<E: EopProvider>(
    epoch: Time<TT>,
    eop: &E,
    speed: AngularRate,
    band: AngularRate,
) -> Result<Spin<TT>, ContextError> {
    let jd = julian_date(epoch)?;
    if !speed.is_finite() || speed.value() == 0.0 || !band.is_finite() || band.value() <= 0.0 {
        return Err(ContextError::Mismatch("invalid tesseral spin rate or band"));
    }
    let values = eop.try_eop_at(jd.to::<UTC>())?;
    let era = earth_rotation_angle(jd_ut1_from_tt_eop(jd, &values));
    Ok(Spin {
        epoch,
        phase: era,
        speed,
        band,
    })
}

/// Sample the geocentric Sun as an Apside third-body source.
pub fn sun_source(
    ephemeris: &dyn DynEphemeris,
    epoch: Time<TT>,
) -> Result<Source<TT, Geocentric, ICRS>, ContextError> {
    let displacement = sun_geocentric(ephemeris, julian_date(epoch)?)
        .map_err(|_| ContextError::Coverage("solar ephemeris"))?;
    source_from_gcrs(epoch, displacement)
}

/// Sample the geocentric Moon as an Apside third-body source.
pub fn moon_source(
    ephemeris: &dyn DynEphemeris,
    epoch: Time<TT>,
) -> Result<Source<TT, Geocentric, ICRS>, ContextError> {
    let displacement = moon_geocentric(ephemeris, julian_date(epoch)?)
        .map_err(|_| ContextError::Coverage("lunar ephemeris"))?;
    source_from_gcrs(epoch, displacement)
}

/// Sample atmospheric density and relative wind for Apside drag.
pub fn air_sample<P: DensityProvider + ?Sized>(
    atmosphere: &P,
    state: &principia::DynamicsState<TT, Geocentric, ICRS>,
    altitude: AltitudeModel,
    rotation: AtmosphereRotation,
) -> Result<Air<ICRS>, ContextError> {
    if !state.is_finite() {
        return Err(ContextError::Mismatch("nonfinite drag state"));
    }
    let height = altitude_km(state, altitude)?;
    if height.value() < 0.0 {
        return Err(ContextError::Coverage("spacecraft below atmosphere datum"));
    }
    let density = atmosphere.density(height)?;
    if !density.is_finite() || density.value() < 0.0 {
        return Err(ContextError::Mismatch("invalid atmospheric density"));
    }
    Ok(Air {
        density,
        relative: relative_velocity(state, rotation)?,
    })
}

/// Sample solar direction, distance and frozen exposure for Apside radiation.
pub fn solar_sample<E: EclipseModel>(
    ephemeris: &dyn DynEphemeris,
    epoch: Time<TT>,
    illumination: Illumination<E>,
) -> Result<Sun<TT, ICRS>, ContextError> {
    let sun = sun_geocentric(ephemeris, julian_date(epoch)?)
        .map_err(|_| ContextError::Coverage("solar ephemeris"))?;
    let distance = Kilometers::new(sun.magnitude().value());
    if !distance.is_finite() || distance.value() <= 0.0 {
        return Err(ContextError::Coverage("degenerate solar distance"));
    }
    let direction = Direction::<ICRS>::new(sun.x().value(), sun.y().value(), sun.z().value())
        .map_err(|_| ContextError::Coverage("degenerate solar direction"))?;
    let exposure = match illumination {
        Illumination::FullSun => 1.0,
        Illumination::Eclipse { position, .. } => {
            let sat = Displacement::<GCRS, Kilometer>::new(
                position.x().value(),
                position.y().value(),
                position.z().value(),
            );
            E::eclipse_factor(sat, sun).value()
        }
    };
    if !(0.0..=1.0).contains(&exposure) {
        return Err(ContextError::Mismatch("eclipse factor outside [0, 1]"));
    }
    Ok(Sun {
        epoch,
        direction,
        distance,
        exposure,
    })
}

/// Translate spacecraft drag properties. Area and mass stay in SI units.
pub fn drag_properties(
    properties: &SpacecraftProperties,
) -> Result<(DragCoefficient, SquareMeters, Kilograms), ContextError> {
    if !properties.mass.is_finite()
        || properties.mass.value() <= 0.0
        || !properties.drag_area.is_finite()
        || properties.drag_area.value() < 0.0
        || !properties.cd.value().is_finite()
        || properties.cd.value() < 0.0
    {
        return Err(ContextError::Mismatch("invalid drag properties"));
    }
    Ok((properties.cd, properties.drag_area, properties.mass))
}

/// Translate spacecraft optical properties. Pressure and reference distance
/// remain caller-selected.
pub fn radiation_optics(
    properties: &SpacecraftProperties,
    pressure: Pascals,
    reference: Kilometers,
) -> Result<Optics, ContextError> {
    if !properties.mass.is_finite()
        || properties.mass.value() <= 0.0
        || !properties.srp_area.is_finite()
        || properties.srp_area.value() < 0.0
        || !properties.cr.value().is_finite()
        || properties.cr.value() < 0.0
        || !pressure.is_finite()
        || pressure.value() < 0.0
        || !reference.is_finite()
        || reference.value() <= 0.0
    {
        return Err(ContextError::Mismatch("invalid radiation properties"));
    }
    Ok(Optics {
        pressure,
        reference,
        cr: properties.cr,
        area: properties.srp_area,
        mass: properties.mass,
    })
}

fn julian_date(epoch: Time<TT>) -> Result<JulianDate, ContextError> {
    let (hi, lo) = epoch.raw_seconds_pair();
    if !hi.is_finite() || !lo.is_finite() {
        return Err(ContextError::Coverage("nonfinite TT epoch"));
    }
    Ok(epoch.to::<JD>())
}

fn source_from_gcrs(
    epoch: Time<TT>,
    displacement: Displacement<GCRS, Kilometer>,
) -> Result<Source<TT, Geocentric, ICRS>, ContextError> {
    if !displacement.x().value().is_finite()
        || !displacement.y().value().is_finite()
        || !displacement.z().value().is_finite()
    {
        return Err(ContextError::Coverage("nonfinite third-body position"));
    }
    Ok(Source {
        epoch,
        position: Position::new(
            displacement.x().value(),
            displacement.y().value(),
            displacement.z().value(),
        ),
    })
}

fn altitude_km(
    state: &principia::DynamicsState<TT, Geocentric, ICRS>,
    altitude: AltitudeModel,
) -> Result<Kilometers, ContextError> {
    match altitude {
        AltitudeModel::Spherical { radius } => {
            if !radius.is_finite() || radius.value() <= 0.0 {
                return Err(ContextError::Mismatch("invalid spherical Earth radius"));
            }
            Ok(Kilometers::new(
                state.position.distance().value() - radius.value(),
            ))
        }
        AltitudeModel::Wgs84Identity => {
            let gcrs = Position::<Geocentric, GCRS, Kilometer>::new(
                state.position.x().value(),
                state.position.y().value(),
                state.position.z().value(),
            );
            Ok(geodetic_altitude(
                &gcrs,
                Kilometers::new(WGS84_A_KM),
                Ratios::new(WGS84_F),
            ))
        }
    }
}

fn relative_velocity(
    state: &principia::DynamicsState<TT, Geocentric, ICRS>,
    rotation: AtmosphereRotation,
) -> Result<principia::state::Velocity<ICRS>, ContextError> {
    match rotation {
        AtmosphereRotation::Inertial => Ok(state.velocity),
        AtmosphereRotation::Corotating { omega } => {
            if !omega.is_finite() {
                return Err(ContextError::Mismatch("invalid atmosphere rotation rate"));
            }
            let oz = omega.value();
            Ok(principia::state::Velocity::new(
                state.velocity.x().value() + oz * state.position.y().value(),
                state.velocity.y().value() - oz * state.position.x().value(),
                state.velocity.z().value(),
            ))
        }
    }
}
