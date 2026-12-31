// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! High-level propagation helpers built on `principia`.

pub mod propagator;

use crate::astro::dynamics::OrbitState;
use crate::time::{Time, TT};
use crate::trajectory::NonRotatingFrame;
use affn::ReferenceCenter;

/// Advance a supplied Cartesian state to an absolute TT epoch.
/// The model retains its integration policy and error type. Prepared
/// ephemerides and mean-element theories expose their samples through
/// [Trajectory](crate::trajectory::Trajectory) instead of accepting arbitrary Cartesian restarts.
pub trait PropagateTo<C: ReferenceCenter, F: NonRotatingFrame> {
    /// Model-specific failure.
    type Error;
    /// Evaluate the final state at the target epoch.
    fn propagate_to(
        &self,
        initial: &OrbitState<C, F>,
        epoch: Time<TT>,
    ) -> Result<OrbitState<C, F>, Self::Error>;
}

impl<F: NonRotatingFrame> PropagateTo<crate::coordinates::centers::Geocentric, F>
    for apside::problem::KeplerProblem<crate::coordinates::centers::Geocentric, F>
{
    type Error = apside::problem::PropagationError;
    fn propagate_to(
        &self,
        initial: &OrbitState<crate::coordinates::centers::Geocentric, F>,
        epoch: Time<TT>,
    ) -> Result<OrbitState<crate::coordinates::centers::Geocentric, F>, Self::Error> {
        kepler_step(self, initial, epoch)
    }
}

pub(crate) fn kepler_step<F: affn::ReferenceFrame>(
    model: &apside::problem::KeplerProblem<crate::coordinates::centers::Geocentric, F>,
    initial: &OrbitState<crate::coordinates::centers::Geocentric, F>,
    epoch: Time<TT>,
) -> Result<OrbitState<crate::coordinates::centers::Geocentric, F>, apside::problem::PropagationError>
{
    let cartesian = apside::state::CartesianState::new(initial.position, initial.velocity);
    let next = model.propagate(&cartesian, epoch - initial.epoch)?;
    Ok(OrbitState::new(epoch, next.position, next.velocity))
}
mod trajectory;

pub use principia::propagation::{
    EventDetector, EventOccurrence, PropagationError, PropagationResult, RadialThresholdEvent,
};
pub use propagator::{
    Dop853Propagator, Dopri5Propagator, FixedRk4Adapter, Propagator, PropagatorConfig,
    Rk4Propagator,
};
pub use trajectory::{NumericalTrajectory, NumericalTrajectoryError};
