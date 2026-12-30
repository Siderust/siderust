// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! DSST mean propagation and osculating trajectory evaluation.
//!
//! ## Scientific scope
//!
//! A [`DsstTrajectory`] stores a model-bound mean state. Propagation advances
//! that mean state. Event and visibility consumers receive the reconstructed
//! osculating Cartesian state at the requested TT epoch. Mean and osculating
//! values remain distinct types: a mean equinoctial state cannot be passed
//! where an instantaneous Cartesian sample is required.
//!
//! Initialization starts from an osculating geocentric Cartesian state in
//! ICRS. The adapter converts that state to equinoctial elements with mean
//! longitude, then inverts the selected first-order short-period map. Empty
//! model lists recover two-body motion. Callers supply every force model,
//! integration limit, conversion tolerance and motion bound. This module
//! installs no gravity, atmosphere or spacecraft default.
//!
//! GCRS samples are accepted by copying components onto ICRS, following the
//! IAU alignment already used by the DSST environment adapters. The native
//! trajectory frame remains ICRS. Visibility searches rotate that frame to
//! ECEF with the caller-supplied Earth-orientation context.
//!
//! Apside DSST currently accepts prograde ellipses with `e ≤ 0.8` and
//! `i ≤ 90°`. Retrograde Cartesian states fail at initialization. Short-period
//! reconstruction is evaluated at the requested epoch; the trajectory does
//! not interpolate between propagated endpoints.
//!
//! ## References
//!
//! - Danielson, D. A. et al. (1995). *Semianalytic Satellite Theory*.
//! - Vallado, D. A. (2013). *Fundamentals of Astrodynamics and Applications*,
//!   4th ed., §8.6.

use apside::{
    anomaly::{AnomalyError, AnomalyOptions},
    conversion::{self, Averaged, Instant, Models, Tolerance},
    dsst::{self, Integration},
    equinoctial::{ElementError, Equinoctial},
    state::CartesianState,
};
use principia::DynamicsState;

use crate::coordinates::cartesian::{Position, Velocity};
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::{GCRS, ICRS};
use crate::event::altitude::OrbitMotionBounds;
use crate::qtty::GravitationalParameter;
use crate::time::{JulianDate, Time, TT};

/// Numerical policy for mean propagation and osculating conversion.
#[derive(Clone, Copy)]
pub struct DsstTrajectoryPolicy {
    /// Adaptive integration limits for the mean equations.
    pub integration: Integration,
    /// Absolute conversion residuals used when initializing from osculating
    /// elements and when checking later reconstructions.
    pub conversion: Tolerance,
    /// Maximum Picard updates for the osculating-to-mean inverse.
    pub conversion_updates: u32,
    /// Kepler solver used to recover true longitude before the Cartesian map.
    pub anomaly: AnomalyOptions,
}

/// Recoverable DSST trajectory failures.
#[derive(Debug, thiserror::Error)]
pub enum DsstTrajectoryError {
    /// The supplied Cartesian sample is not finite.
    #[error("DSST trajectory state is not finite")]
    NonFinite,
    /// Cartesian or equinoctial conversion failed.
    #[error(transparent)]
    Elements(#[from] ElementError),
    /// Mean/osculating inversion failed.
    #[error(transparent)]
    Conversion(#[from] conversion::Failure),
    /// Mean propagation failed.
    #[error(transparent)]
    Propagation(#[from] dsst::Failure),
    /// A selected model rejected the reconstructed orbit.
    #[error(transparent)]
    Model(#[from] apside::perturbation::Error),
    /// Mean-to-true longitude conversion failed.
    #[error(transparent)]
    Anomaly(#[from] AnomalyError),
}

/// Copy a GCRS Cartesian sample onto ICRS axes.
///
/// The two frames share the IAU directional alignment used by the DSST
/// adapters. The returned state keeps the original TT epoch.
pub fn icrs_from_gcrs(
    state: &DynamicsState<TT, Geocentric, GCRS>,
) -> DynamicsState<TT, Geocentric, ICRS> {
    DynamicsState::new(
        state.epoch,
        Position::<Geocentric, ICRS, crate::qtty::Kilometer>::new(
            state.position.x().value(),
            state.position.y().value(),
            state.position.z().value(),
        ),
        Velocity::<ICRS, crate::qtty::KmPerSecond>::new(
            state.velocity.x().value(),
            state.velocity.y().value(),
            state.velocity.z().value(),
        ),
    )
}

/// Mean DSST trajectory that can emit osculating Cartesian samples.
pub struct DsstTrajectory<'m> {
    models: Models<'m, TT, Geocentric, ICRS>,
    initial: Averaged<'m, TT, Geocentric, ICRS>,
    policy: DsstTrajectoryPolicy,
    bounds: OrbitMotionBounds,
}

impl<'m> DsstTrajectory<'m> {
    /// Initialize a mean trajectory from an osculating ICRS state.
    ///
    /// `mu` must match the gravitational parameter of every selected model.
    /// `bounds` must remain valid over every later evaluation window.
    ///
    /// # Errors
    /// Returns [`DsstTrajectoryError`] when the Cartesian state is not a
    /// supported ellipse, the inverse conversion fails, or a model rejects
    /// the recovered mean orbit.
    pub fn from_osculating(
        models: Models<'m, TT, Geocentric, ICRS>,
        state: &DynamicsState<TT, Geocentric, ICRS>,
        mu: GravitationalParameter,
        policy: DsstTrajectoryPolicy,
        bounds: OrbitMotionBounds,
    ) -> Result<Self, DsstTrajectoryError> {
        if !state.is_finite() {
            return Err(DsstTrajectoryError::NonFinite);
        }
        let cartesian = CartesianState::new(state.position, state.velocity);
        let elements =
            Equinoctial::<Geocentric, ICRS>::from_cartesian(&cartesian, mu)?.to_mean_longitude();
        let instant = Instant {
            coordinates: elements,
            epoch: state.epoch,
        };
        let initial = conversion::invert(
            models,
            &instant,
            policy.conversion,
            policy.conversion_updates,
        )?;
        Ok(Self {
            models,
            initial,
            policy,
            bounds,
        })
    }

    /// Initialize from an osculating GCRS state after the ICRS alignment copy.
    ///
    /// # Errors
    /// Same failures as [`Self::from_osculating`].
    pub fn from_osculating_gcrs(
        models: Models<'m, TT, Geocentric, ICRS>,
        state: &DynamicsState<TT, Geocentric, GCRS>,
        mu: GravitationalParameter,
        policy: DsstTrajectoryPolicy,
        bounds: OrbitMotionBounds,
    ) -> Result<Self, DsstTrajectoryError> {
        Self::from_osculating(models, &icrs_from_gcrs(state), mu, policy, bounds)
    }

    /// Epoch of the stored mean initial state.
    pub fn initial_epoch(&self) -> Time<TT> {
        self.initial.context().epoch
    }

    /// Propagate the mean state to `epoch`.
    ///
    /// # Errors
    /// Returns [`DsstTrajectoryError`] when integration fails or the stored
    /// models no longer match the mean-state configuration.
    pub fn mean_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<Averaged<'m, TT, Geocentric, ICRS>, DsstTrajectoryError> {
        Ok(dsst::propagate(
            self.models,
            &self.initial,
            epoch,
            self.policy.integration,
        )?)
    }

    /// Reconstruct the osculating Cartesian state at `epoch`.
    ///
    /// # Errors
    /// Returns [`DsstTrajectoryError`] when mean propagation, short-period
    /// reconstruction or Cartesian conversion fails.
    pub fn osculating_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<DynamicsState<TT, Geocentric, ICRS>, DsstTrajectoryError> {
        let mean = self.mean_at(epoch)?;
        let osculating = conversion::reconstruct(self.models, &mean, epoch)?;
        let cartesian = osculating
            .coordinates
            .to_true_longitude(self.policy.anomaly)?
            .to_cartesian()?;
        Ok(DynamicsState::new(
            epoch,
            cartesian.position,
            cartesian.velocity,
        ))
    }

    /// Caller-supplied motion bounds used by event searches.
    pub fn motion_bounds(&self) -> OrbitMotionBounds {
        self.bounds
    }
}

impl crate::event::altitude::GeocentricTrajectory for DsstTrajectory<'_> {
    type Frame = ICRS;
    type Error = DsstTrajectoryError;

    fn position_at(
        &self,
        epoch_tt: JulianDate,
    ) -> Result<Position<Geocentric, ICRS, crate::qtty::Kilometer>, Self::Error> {
        Ok(self.osculating_at(epoch_tt.into())?.position)
    }

    fn motion_bounds(&self) -> OrbitMotionBounds {
        self.bounds
    }
}
