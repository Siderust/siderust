// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Core observation trait, type aliases, and residual types.

use crate::astro::dynamics::OrbitState;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::GCRS;
#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar};
use crate::time::{Time, TT};

use super::error::PodObservationsError;
use super::provider_bundle::ProviderBundle;

// ─── Type aliases ────────────────────────────────────────────────────────────

/// Geocentric inertial Cartesian orbit state, position + velocity in GCRS.
///
/// Equivalent to `OrbitState<Geocentric, GCRS>` from `siderust`.
///
/// # Examples
///
/// ```
/// use siderust::pod::observation::obs_trait::CartesianState;
/// use siderust::astro::dynamics::{Position, Velocity};
/// use siderust::coordinates::frames::GCRS;
/// use siderust::time::{Time, TT};
///
/// let state: CartesianState = CartesianState::new(
///     Time::<TT>::from_raw_j2000_seconds(qtty::Second::new(0.0)).unwrap().to_j2000s(),
///     Position::<GCRS>::new(7_000.0, 0.0, 0.0),
///     Velocity::<GCRS>::new(0.0, 7.5, 0.0),
/// );
/// assert!((state.position.x().value() - 7_000.0).abs() < 1e-10);
/// ```
pub type CartesianState = OrbitState<Geocentric, GCRS>;

// ─── Sensor taxonomy ─────────────────────────────────────────────────────────

/// Observable type tag.
///
/// # Examples
///
/// ```
/// use siderust::pod::observation::obs_trait::ObsType;
/// assert_ne!(ObsType::GnssPseudorange, ObsType::SlrNormalPoint);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ObsType {
    /// GNSS pseudorange (code-based one-way range, metres).
    GnssPseudorange,
    /// GNSS carrier-phase range (phase-based, metres + integer ambiguity).
    GnssCarrierPhase,
    /// SLR two-way normal-point range (metres).
    SlrNormalPoint,
    /// Inter-satellite range (metres), e.g. LISA arm lengths.
    InterSatRange,
    /// Doppler or range-rate measurement.
    Doppler,
    /// Identifier defined by an external observation model.
    Custom(&'static str),
}

// ─── Residual types ──────────────────────────────────────────────────────────

/// Carrier-phase residual carrying both the metric residual and the fractional
/// cycle count.
///
/// # Examples
///
/// ```
/// use siderust::pod::observation::obs_trait::PhaseResidual;
///
/// let r = PhaseResidual { residual_m: siderust::qtty::Meters::new(0.5), cycles: 0.5 / 0.1903 };
/// assert!(r.residual_m.value().abs() < 1.0);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhaseResidual {
    /// Residual (observed − modelled) in metres.
    pub residual_m: qtty::Meter,
    /// Residual expressed in carrier cycles (residual_m / wavelength_m).
    pub cycles: f64,
}

/// Typed observation model that connects a tracked spacecraft state to one
/// observable.
///
/// Implementors embed all measurement-specific data (observed value, noise
/// model, atmospheric parameters, satellite ephemeris, …) and expose a single
/// entry point that computes the O−C residual given the current estimated
/// state and a provider bundle for dynamic look-ups (clock biases,
/// station positions, …).
///
/// # Examples
///
/// ```
/// use siderust::pod::observation::obs_trait::{CartesianState, Observation, ObsType};
/// use siderust::pod::observation::provider_bundle::NullProviderBundle;
/// use siderust::pod::observation::PodObservationsError;
/// use siderust::astro::dynamics::{Position, Velocity};
/// use siderust::coordinates::frames::GCRS;
/// use siderust::time::{Time, TT};
///
/// struct ConstantObs;
/// impl Observation for ConstantObs {
///     type Unit = siderust::qtty::unit::Meter;
///     fn residual(
///         &self,
///         _state: &CartesianState,
///         _providers: &dyn siderust::pod::observation::provider_bundle::ProviderBundle,
///     ) -> Result<siderust::qtty::Meters, PodObservationsError> {
///         Ok(siderust::qtty::Meters::new(0.0))
///     }
///     fn obs_type(&self) -> ObsType { ObsType::GnssPseudorange }
///     fn epoch(&self) -> Time<TT> { Time::<TT>::from_raw_j2000_seconds(qtty::Second::new(0.0)).unwrap() }
///     fn sigma(&self) -> siderust::qtty::Meters { siderust::qtty::Meters::new(1.0) }
/// }
/// let state: CartesianState = CartesianState::new(
///     Time::<TT>::from_raw_j2000_seconds(qtty::Second::new(0.0)).unwrap().to_j2000s(),
///     Position::<GCRS>::new(7_000.0, 0.0, 0.0),
///     Velocity::<GCRS>::new(0.0, 7.5, 0.0),
/// );
/// let r = ConstantObs.residual(&state, &NullProviderBundle).unwrap();
/// assert_eq!(r.value(), 0.0);
/// ```
pub trait Observation: Send + Sync {
    /// Common unit of the observed value, prediction, residual and uncertainty.
    ///
    /// ```compile_fail,E0308
    /// use siderust::pod::observation::Observation;
    /// use siderust::qtty::{unit::{Meter, Per, Second}, Meters};
    /// fn uncertainty<O: Observation<Unit = Per<Meter, Second>>>(o: &O) -> Meters {
    ///     o.sigma()
    /// }
    /// ```
    type Unit: qtty::Unit;

    /// Compute the O−C residual at the given estimated state.
    ///
    /// The `providers` argument is consulted for dynamic auxiliary data such as
    /// satellite clock biases, station positions, and receiver clock biases.
    fn residual(
        &self,
        state: &CartesianState,
        providers: &dyn ProviderBundle,
    ) -> Result<qtty::Quantity<Self::Unit>, PodObservationsError>;

    /// Observable type (sensor taxonomy).
    fn obs_type(&self) -> ObsType;

    /// Epoch at which the observation was collected (TT).
    fn epoch(&self) -> Time<TT>;

    /// Positive standard deviation in the same unit as the residual.
    fn sigma(&self) -> qtty::Quantity<Self::Unit>;
}

/// Object-safe view for heterogeneous batches. Units are erased only after
/// dividing by the uncertainty. For correlated observations, whiten the vector
/// and its Jacobian together before using independent scalar rows.
pub trait AnyObservation: Send + Sync {
    /// Dimensionless observed-minus-computed residual in standard deviations.
    fn normalized_residual(
        &self,
        state: &CartesianState,
        providers: &dyn ProviderBundle,
    ) -> Result<crate::qtty::Ratios, PodObservationsError>;

    /// Observable type.
    fn obs_type(&self) -> ObsType;
    /// Observation epoch in TT.
    fn epoch(&self) -> Time<TT>;
}

impl<T: Observation + ?Sized> AnyObservation for T {
    fn normalized_residual(
        &self,
        state: &CartesianState,
        providers: &dyn ProviderBundle,
    ) -> Result<crate::qtty::Ratios, PodObservationsError> {
        validate_epoch(self.epoch(), state)?;
        let sigma = self.sigma().value();
        if !sigma.is_finite() || sigma <= 0.0 {
            return Err(PodObservationsError::InvalidUncertainty);
        }
        let normalized = self.residual(state, providers)?.value() / sigma;
        if !normalized.is_finite() {
            return Err(PodObservationsError::NonFiniteResidual);
        }
        Ok(crate::qtty::Ratios::new(normalized))
    }

    fn obs_type(&self) -> ObsType {
        Observation::obs_type(self)
    }
    fn epoch(&self) -> Time<TT> {
        Observation::epoch(self)
    }
}

pub(super) fn validate_epoch(
    epoch: Time<TT>,
    state: &CartesianState,
) -> Result<(), PodObservationsError> {
    if super::batch::epochs_match(epoch, state.epoch) {
        Ok(())
    } else {
        Err(PodObservationsError::EpochMismatch)
    }
}
