// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Numerically integrated trajectory that can be evaluated at any epoch.

use alloc::vec::Vec;
use core::fmt;

use principia::{AccelerationModel, AdaptiveStepper};

use super::Propagator;
use crate::astro::dynamics::context::DynamicsContext;
use crate::astro::dynamics::errors::DynamicsError;
use crate::astro::dynamics::state::OrbitState;
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::{ReferenceFrame, GCRS};
use crate::qtty::{unit::Kilometer, Second};
use crate::time::{Time, TT};
use crate::trajectory::{
    FiniteTrajectory, GeocentricTrajectory, InstantaneousTrajectory, StateTrajectory, Validity,
    ValidityError,
};

/// Numerical trajectory failure.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum NumericalTrajectoryError {
    /// The initial epoch or the requested duration does not form an interval.
    #[error("numerical trajectory span: {0}")]
    Span(#[from] ValidityError),
    /// The node spacing is not finite and strictly positive.
    #[error("numerical trajectory node spacing {spacing} must be finite and > 0")]
    NodeSpacing {
        /// Rejected spacing.
        spacing: Second,
    },
    /// The epoch was not covered by the integration. It is never extrapolated.
    #[error("epoch {epoch} is outside the integrated span [{}, {}]", validity.start(), validity.end())]
    OutsideCoverage {
        /// Requested epoch.
        epoch: Time<TT>,
        /// Integrated span.
        validity: Validity<TT>,
    },
    /// The force model or the integrator failed.
    #[error("numerical integration failed: {0}")]
    Integration(#[from] DynamicsError),
}

/// Trajectory produced by [`Propagator::trajectory`].
///
/// States are stored at regularly spaced nodes. An intermediate epoch is
/// obtained by **integrating** from the closest earlier node with the same
/// integrator, force model and tolerances. It is not interpolated, so its
/// accuracy is that of the propagation and does not depend on the node
/// spacing, which only trades memory against evaluation cost.
///
/// The trajectory borrows its propagator. It provides no motion bounds,
/// because arbitrary force models do not have them: pass explicit
/// [`OrbitMotionBounds`](crate::trajectory::OrbitMotionBounds), for example
/// from [`OrbitMotionBounds::from_states`](crate::trajectory::OrbitMotionBounds::from_states)
/// on [`nodes`](Self::nodes), to search for events.
pub struct NumericalTrajectory<'p, I, F = GCRS, FM = principia::TwoBody>
where
    I: AdaptiveStepper<DynamicsContext, TT, Geocentric, F>,
    F: ReferenceFrame,
    FM: AccelerationModel<DynamicsContext, TT, Geocentric, F>,
{
    propagator: &'p Propagator<I, Geocentric, F, FM>,
    nodes: Vec<OrbitState<Geocentric, F>>,
    validity: Validity<TT>,
}

impl<I, F, FM> fmt::Debug for NumericalTrajectory<'_, I, F, FM>
where
    I: AdaptiveStepper<DynamicsContext, TT, Geocentric, F>,
    F: ReferenceFrame,
    FM: AccelerationModel<DynamicsContext, TT, Geocentric, F>,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("NumericalTrajectory")
            .field("validity", &self.validity)
            .field("nodes", &self.nodes.len())
            .finish_non_exhaustive()
    }
}

impl<I, F, FM> Propagator<I, Geocentric, F, FM>
where
    I: AdaptiveStepper<DynamicsContext, TT, Geocentric, F>,
    F: ReferenceFrame,
    FM: AccelerationModel<DynamicsContext, TT, Geocentric, F>,
{
    /// Integrate `state` over `duration` and keep the result as a trajectory
    /// that can be evaluated at any covered epoch.
    ///
    /// `node_spacing` sets how far apart restart states are stored. One
    /// twentieth of a revolution is a reasonable starting point.
    ///
    /// ```
    /// use siderust::astro::dynamics::{
    ///     forces::TwoBody, propagation::{Dop853Propagator, PropagatorConfig},
    ///     state::{Position, Velocity}, DynamicsContext, OrbitState, GM_EARTH,
    /// };
    /// use siderust::qtty::{Minutes, Second};
    /// use siderust::time::{JulianDate, Time};
    /// use siderust::trajectory::StateTrajectory;
    ///
    /// let config = PropagatorConfig::default();
    /// let propagator: Dop853Propagator = Dop853Propagator::new(
    ///     principia::Dop853::new(config.tolerances),
    ///     TwoBody::new(GM_EARTH),
    ///     config,
    ///     DynamicsContext::empty(),
    /// );
    /// let epoch = Time::from(JulianDate::new(2_460_000.5));
    /// let state = OrbitState::new(
    ///     epoch,
    ///     Position::new(7_000.0, 0.0, 0.0),
    ///     Velocity::new(0.0, 7.5, 0.0),
    /// );
    /// let orbit = propagator.trajectory(state, Second::new(5_400.0), Second::new(300.0))?;
    /// let mid = orbit.state_at(epoch + Second::new(1_234.5))?;
    /// assert!(mid.position_norm() < 7_100.0);
    /// assert!(orbit.state_at(epoch + Second::new(5_401.0)).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`NumericalTrajectoryError`] when the span or spacing is invalid, or
    /// the integration fails.
    pub fn trajectory(
        &self,
        state: OrbitState<Geocentric, F>,
        duration: Second,
        node_spacing: Second,
    ) -> Result<NumericalTrajectory<'_, I, F, FM>, NumericalTrajectoryError> {
        if !(node_spacing.value().is_finite() && node_spacing.value() > 0.0) {
            return Err(NumericalTrajectoryError::NodeSpacing {
                spacing: node_spacing,
            });
        }
        let validity = Validity::new(state.epoch, state.epoch + duration)?;
        let mut nodes = Vec::new();
        let mut node = state;
        nodes.push(node);
        // Node epochs are computed from the start, not accumulated.
        let mut index = 1.0;
        while node.epoch < validity.end() {
            let target = (state.epoch + node_spacing * index).min(validity.end());
            node = self.propagate(node, target - node.epoch)?;
            node.epoch = target;
            nodes.push(node);
            index += 1.0;
        }
        Ok(NumericalTrajectory {
            propagator: self,
            nodes,
            validity,
        })
    }
}

impl<I, F, FM> NumericalTrajectory<'_, I, F, FM>
where
    I: AdaptiveStepper<DynamicsContext, TT, Geocentric, F>,
    F: ReferenceFrame,
    FM: AccelerationModel<DynamicsContext, TT, Geocentric, F>,
{
    /// Integrated states in time order. The first is the initial state and
    /// the last is at the end of the span.
    #[must_use]
    pub fn nodes(&self) -> &[OrbitState<Geocentric, F>] {
        &self.nodes
    }
}

impl<I, F, FM> GeocentricTrajectory for NumericalTrajectory<'_, I, F, FM>
where
    I: AdaptiveStepper<DynamicsContext, TT, Geocentric, F>,
    F: ReferenceFrame,
    FM: AccelerationModel<DynamicsContext, TT, Geocentric, F>,
{
    type Frame = F;
    type Error = NumericalTrajectoryError;

    fn position_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, F, Kilometer>, Self::Error> {
        Ok(self.state_at(epoch)?.position)
    }
}

impl<I, F, FM> StateTrajectory for NumericalTrajectory<'_, I, F, FM>
where
    I: AdaptiveStepper<DynamicsContext, TT, Geocentric, F>,
    F: ReferenceFrame,
    FM: AccelerationModel<DynamicsContext, TT, Geocentric, F>,
{
    fn state_at(&self, epoch: Time<TT>) -> Result<OrbitState<Geocentric, F>, Self::Error> {
        if !self.validity.contains(epoch) {
            return Err(NumericalTrajectoryError::OutsideCoverage {
                epoch,
                validity: self.validity,
            });
        }
        let next = self.nodes.partition_point(|node| node.epoch <= epoch);
        let node = self.nodes[next.saturating_sub(1)];
        if node.epoch == epoch {
            return Ok(node);
        }
        let mut state = self.propagator.propagate(node, epoch - node.epoch)?;
        state.epoch = epoch;
        Ok(state)
    }
}

impl<I, F, FM> FiniteTrajectory for NumericalTrajectory<'_, I, F, FM>
where
    I: AdaptiveStepper<DynamicsContext, TT, Geocentric, F>,
    F: ReferenceFrame,
    FM: AccelerationModel<DynamicsContext, TT, Geocentric, F>,
{
    fn validity(&self) -> Validity<TT> {
        self.validity
    }
}

impl<I, F, FM> InstantaneousTrajectory for NumericalTrajectory<'_, I, F, FM>
where
    I: AdaptiveStepper<DynamicsContext, TT, Geocentric, F>,
    F: ReferenceFrame,
    FM: AccelerationModel<DynamicsContext, TT, Geocentric, F>,
{
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astro::dynamics::forces::{TwoBody, GM_EARTH};
    use crate::astro::dynamics::propagation::{Dop853Propagator, PropagatorConfig};
    use crate::astro::dynamics::{Position, Velocity};
    use crate::trajectory::KeplerTrajectory;

    fn propagator() -> Dop853Propagator {
        let config = PropagatorConfig::default();
        Dop853Propagator::new(
            principia::Dop853::new(config.tolerances),
            TwoBody::new(GM_EARTH),
            config,
            DynamicsContext::empty(),
        )
    }

    fn state() -> OrbitState {
        OrbitState::new(
            Time::<TT>::new(8.0e8),
            Position::new(7_000.0, 0.0, 0.0),
            Velocity::new(0.0, 7.8, 0.6),
        )
    }

    #[test]
    fn intermediate_epochs_match_the_closed_form_and_not_the_node_spacing() {
        let propagator = propagator();
        let kepler = KeplerTrajectory::new(state(), GM_EARTH).unwrap();
        for spacing in [250.0, 1_900.0, 1.0e5] {
            let orbit = propagator
                .trajectory(state(), Second::new(6_000.0), Second::new(spacing))
                .unwrap();
            for dt in [0.0, 1.0, 249.9, 250.0, 3_333.3, 6_000.0] {
                let epoch = state().epoch + Second::new(dt);
                let numerical = orbit.state_at(epoch).unwrap();
                let exact = kepler.state_at(epoch).unwrap();
                assert_eq!(numerical.epoch, epoch);
                let error = (numerical.position - exact.position).magnitude().value();
                assert!(error < 1.0e-4, "spacing {spacing}, dt {dt}: {error} km");
            }
        }
    }

    #[test]
    fn invalid_requests_are_classified() {
        let propagator = propagator();
        assert!(matches!(
            propagator.trajectory(state(), Second::new(-1.0), Second::new(1.0)),
            Err(NumericalTrajectoryError::Span(ValidityError::Reversed))
        ));
        assert!(matches!(
            propagator.trajectory(state(), Second::new(1.0), Second::new(0.0)),
            Err(NumericalTrajectoryError::NodeSpacing { .. })
        ));
        let orbit = propagator
            .trajectory(state(), Second::new(60.0), Second::new(60.0))
            .unwrap();
        assert!(matches!(
            orbit.position_at(state().epoch - Second::new(1.0)),
            Err(NumericalTrajectoryError::OutsideCoverage { .. })
        ));
    }
}
