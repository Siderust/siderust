// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Explicit Siderust adapters from astronomy providers to Apside DSST inputs,
//! and a typed mean/osculating trajectory built from those models.
//!
//! The adapters do not install default gravity, Earth orientation, ephemeris,
//! atmosphere, illumination or spacecraft properties. Callers select each
//! source, truncation and approximation. Apside owns the averaged force
//! models; this module translates typed Siderust context into those model
//! inputs and exposes propagation through [`DsstTrajectory`]. Obtain providers
//! from a shared [`DynamicsContext`](crate::astro::dynamics::DynamicsContext)
//! with its `require_*` methods.
//!
//! # Frames, centers and time
//!
//! DSST samples use geocentric ICRS axes and TT. GCRS samples are relabelled
//! with [`gcrs_to_icrs_axes`](crate::trajectory::gcrs_to_icrs_axes), which
//! documents what that alignment does and does not apply.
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
//! Density and relative wind use the shared
//! [`AltitudeModel`] and [`AtmosphereRotation`] policies of
//! [`crate::astro::dynamics::density`], which state their own limits.
//! Illumination freezes the selected eclipse factor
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

use crate::astro::dynamics::density::{
    AltitudeModel, AtmospherePolicyError, AtmosphereRotation, DensityProvider,
};
use crate::astro::dynamics::errors::DynamicsError;
use crate::astro::dynamics::forces::srp::EclipseModel;
use crate::astro::dynamics::forces::third_body::{moon_geocentric, sun_geocentric};
use crate::astro::dynamics::state::SpacecraftProperties;
use crate::astro::earth_rotation::jd_ut1_from_tt_eop;
use crate::astro::eop::EopProvider;
use crate::astro::era::earth_rotation_angle;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::{GCRS, ICRS};
use crate::ephemeris::DynEphemeris;
use crate::qtty::{
    unit::Kilometer, GravitationalParameter, KilogramsPerCubicMeter, Kilometers, Pascals,
};
use crate::time::{JulianDate, Time, JD, TT};

mod trajectory;
pub use trajectory::{DsstTrajectory, DsstTrajectoryError, DsstTrajectoryPolicy};

/// Recoverable failures while translating Siderust context into DSST inputs.
///
/// A provider that was never configured is reported by
/// [`DynamicsContext`](crate::astro::dynamics::DynamicsContext) as
/// [`DynamicsError::MissingProvider`], which converts into
/// [`Self::Dynamics`] with `?`.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum ContextError {
    /// The gravity revision label is empty.
    #[error("gravity field revision is empty")]
    EmptyGravityRevision,
    /// The zonal truncation is outside the field or the supported range 2..=64.
    #[error("zonal degree {requested} is outside 2..={available}")]
    ZonalDegree {
        /// Requested degree.
        requested: usize,
        /// Highest usable degree.
        available: usize,
    },
    /// The tesseral truncation is empty, inconsistent or outside the field.
    #[error("tesseral truncation {degree}x{order} is outside the {max_degree}x{max_order} field")]
    TesseralTruncation {
        /// Requested degree.
        degree: u32,
        /// Requested order.
        order: u32,
        /// Highest degree of the field.
        max_degree: usize,
        /// Highest order of the field.
        max_order: usize,
    },
    /// The gravity field returned a coefficient that is not finite.
    #[error("gravity coefficient ({degree}, {order}) is not finite")]
    NonFiniteCoefficient {
        /// Degree of the coefficient.
        degree: usize,
        /// Order of the coefficient.
        order: usize,
    },
    /// The spin rate is zero or not finite, or the resonance band is not
    /// finite and positive.
    #[error("tesseral spin rate {speed} or resonance band {band} is unusable")]
    InvalidSpin {
        /// Rejected spin rate.
        speed: AngularRate,
        /// Rejected resonance band.
        band: AngularRate,
    },
    /// The TT epoch is not finite.
    #[error("TT epoch is not finite")]
    NonFiniteEpoch,
    /// The ephemeris returned a position that is not finite or has no direction.
    #[error("{body} position is not finite or degenerate")]
    DegenerateEphemeris {
        /// Sampled body.
        body: &'static str,
    },
    /// The density provider returned a negative or non-finite value.
    #[error("atmospheric density {0} is not finite and non-negative")]
    InvalidDensity(KilogramsPerCubicMeter),
    /// The eclipse model returned a factor outside `[0, 1]`.
    #[error("eclipse factor {0} is outside [0, 1]")]
    EclipseFactor(f64),
    /// The solar pressure or its reference distance is unusable.
    #[error("solar pressure {pressure} at {distance} is unusable")]
    SolarPressure {
        /// Rejected pressure.
        pressure: Pascals,
        /// Rejected reference distance.
        distance: Kilometers,
    },
    /// The altitude or wind policy could not be evaluated.
    #[error(transparent)]
    AtmospherePolicy(#[from] AtmospherePolicyError),
    /// Gravity-field lookup failed.
    #[error(transparent)]
    Gravity(#[from] PrincipiaError),
    /// A provider is missing or failed, or the spacecraft is below the datum.
    #[error(transparent)]
    Dynamics(#[from] DynamicsError),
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

/// Identify a gravity field and reject an empty revision string.
pub fn gravity_identity(
    field: &impl GravityFieldProvider,
    revision: &'static str,
) -> Result<GravityIdentity, ContextError> {
    if revision.trim().is_empty() {
        return Err(ContextError::EmptyGravityRevision);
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
    let available = field.max_degree().min(64);
    if !(2..=available).contains(&degree) {
        return Err(ContextError::ZonalDegree {
            requested: degree,
            available,
        });
    }
    let mut coefficients = Vec::with_capacity(degree - 1);
    for n in 2..=degree {
        let c_n0 = field.c_normalized(n, 0)?;
        if !c_n0.is_finite() {
            return Err(ContextError::NonFiniteCoefficient {
                degree: n,
                order: 0,
            });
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
        return Err(ContextError::TesseralTruncation {
            degree: max_degree,
            order: max_order,
            max_degree: field.max_degree(),
            max_order: field.max_order(),
        });
    }
    let mut terms = Vec::new();
    for degree in 2..=max_degree {
        for order in 1..=degree.min(max_order) {
            let c = field.c_normalized(degree as usize, order as usize)?;
            let s = field.s_normalized(degree as usize, order as usize)?;
            if !c.is_finite() || !s.is_finite() {
                return Err(ContextError::NonFiniteCoefficient {
                    degree: degree as usize,
                    order: order as usize,
                });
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
        return Err(ContextError::InvalidSpin { speed, band });
    }
    let values = crate::astro::eop::strict_eop_at_tt(eop, jd)?;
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
    let displacement = sun_geocentric(ephemeris, julian_date(epoch)?)?;
    source_from_gcrs("Sun", epoch, displacement)
}

/// Sample the geocentric Moon as an Apside third-body source.
pub fn moon_source(
    ephemeris: &dyn DynEphemeris,
    epoch: Time<TT>,
) -> Result<Source<TT, Geocentric, ICRS>, ContextError> {
    let displacement = moon_geocentric(ephemeris, julian_date(epoch)?)?;
    source_from_gcrs("Moon", epoch, displacement)
}

/// Sample atmospheric density and relative wind for Apside drag.
pub fn air_sample<P: DensityProvider + ?Sized>(
    atmosphere: &P,
    state: &principia::DynamicsState<TT, Geocentric, ICRS>,
    altitude: AltitudeModel,
    rotation: AtmosphereRotation,
) -> Result<Air<ICRS>, ContextError> {
    let relative = rotation.relative_velocity(state)?;
    let height = altitude.altitude(&state.position)?;
    if height.value() < 0.0 {
        return Err(DynamicsError::AltitudeBelowSurface { altitude: height }.into());
    }
    let density = atmosphere.density(height)?;
    if !density.is_finite() || density.value() < 0.0 {
        return Err(ContextError::InvalidDensity(density));
    }
    Ok(Air { density, relative })
}

/// Sample solar direction, distance and frozen exposure for Apside radiation.
pub fn solar_sample<E: EclipseModel>(
    ephemeris: &dyn DynEphemeris,
    epoch: Time<TT>,
    illumination: Illumination<E>,
) -> Result<Sun<TT, ICRS>, ContextError> {
    let sun = sun_geocentric(ephemeris, julian_date(epoch)?)?;
    let distance = Kilometers::new(sun.magnitude().value());
    if !distance.is_finite() || distance.value() <= 0.0 {
        return Err(ContextError::DegenerateEphemeris { body: "Sun" });
    }
    let direction = Direction::<ICRS>::new(sun.x().value(), sun.y().value(), sun.z().value())
        .map_err(|_| ContextError::DegenerateEphemeris { body: "Sun" })?;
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
        return Err(ContextError::EclipseFactor(exposure));
    }
    Ok(Sun {
        epoch,
        direction,
        distance,
        exposure,
    })
}

/// Translate spacecraft optical properties. Pressure and reference distance
/// remain caller-selected.
pub fn radiation_optics(
    properties: &SpacecraftProperties,
    pressure: Pascals,
    reference: Kilometers,
) -> Result<Optics, ContextError> {
    if !pressure.is_finite()
        || pressure.value() < 0.0
        || !reference.is_finite()
        || reference.value() <= 0.0
    {
        return Err(ContextError::SolarPressure {
            pressure,
            distance: reference,
        });
    }
    Ok(Optics {
        pressure,
        reference,
        cr: properties.srp_coefficient(),
        area: properties.srp_area(),
        mass: properties.mass(),
    })
}

fn julian_date(epoch: Time<TT>) -> Result<JulianDate, ContextError> {
    if !crate::trajectory::is_finite(epoch) {
        return Err(ContextError::NonFiniteEpoch);
    }
    Ok(epoch.to::<JD>())
}

fn source_from_gcrs(
    body: &'static str,
    epoch: Time<TT>,
    displacement: Displacement<GCRS, Kilometer>,
) -> Result<Source<TT, Geocentric, ICRS>, ContextError> {
    if !displacement.x().value().is_finite()
        || !displacement.y().value().is_finite()
        || !displacement.z().value().is_finite()
    {
        return Err(ContextError::DegenerateEphemeris { body });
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
