// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Analytical two-body trajectory.

use apside::{
    elements::{ConversionError, KeplerianElements},
    problem::{KeplerProblem, PropagationError},
    state::CartesianState,
};
use principia::DynamicsState;

use super::{
    BoundedTrajectory, NonRotatingFrame, OrbitMotionBounds, OrbitMotionBoundsError, StateTrajectory,
};
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::Geocentric;
use crate::qtty::unit::Kilometer;
use crate::qtty::{GravitationalParameter, Kilometers, KmPerSecond, Quantity};
use crate::time::{Time, TT};

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar};

/// Relative widening that absorbs the rounding of the closed-form solution.
const ROUNDING_MARGIN: f64 = 1.0 + 1.0e-9;

/// Two-body trajectory failure.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum KeplerTrajectoryError {
    /// The initial state is not finite.
    #[error("two-body initial state is not finite")]
    NonFiniteState,
    /// The initial state is not a bound orbit.
    #[error("two-body trajectory requires an ellipse, found eccentricity {eccentricity}")]
    Unbound {
        /// Eccentricity of the initial state.
        eccentricity: f64,
    },
    /// The initial state cannot be converted to orbital elements.
    #[error(transparent)]
    Elements(#[from] ConversionError),
    /// The two-body solution failed at the requested epoch.
    #[error(transparent)]
    Propagation(#[from] PropagationError),
    /// The orbit has no usable motion envelope.
    #[error(transparent)]
    Bounds(#[from] OrbitMotionBoundsError),
}

/// Two-body (Kepler) orbit through one Cartesian state.
///
/// The solution is closed form, so any epoch before or after the initial one
/// can be evaluated. It contains **no perturbation**: Earth oblateness alone
/// moves a LEO object by kilometres within one revolution. Use it for
/// geometry studies, initial guesses and tests, not as an ephemeris.
///
/// The equations of motion have no rotating-frame terms, so `F` must be a
/// [`NonRotatingFrame`]. Earth-fixed and of-date axes are excluded.
///
/// Only ellipses are accepted, which makes the motion bounds exact: the apsis
/// radii and the periapsis speed, widened by 1e-9 for rounding.
///
/// ```
/// use siderust::astro::dynamics::{state::{Position, Velocity}, OrbitState, GM_EARTH};
/// use siderust::qtty::Seconds;
/// use siderust::time::{JulianDate, Time};
/// use siderust::trajectory::{KeplerTrajectory, StateTrajectory};
///
/// let epoch = Time::from(JulianDate::new(2_460_000.5));
/// let state: OrbitState = OrbitState::new(
///     epoch,
///     Position::new(7_000.0, 0.0, 0.0),
///     Velocity::new(0.0, 7.6, 0.5),
/// );
/// let orbit = KeplerTrajectory::new(state, GM_EARTH).unwrap();
/// let later = orbit.state_at(epoch + Seconds::new(3_600.0)).unwrap();
/// assert!(later.position_norm() > 6_000.0);
/// ```
#[derive(Debug, Clone, Copy)]
pub struct KeplerTrajectory<F: NonRotatingFrame> {
    initial: DynamicsState<TT, Geocentric, F>,
    problem: KeplerProblem<Geocentric, F>,
    bounds: OrbitMotionBounds,
}

impl<F: NonRotatingFrame> KeplerTrajectory<F> {
    /// Build the ellipse through `initial` for the gravitational parameter `mu`.
    ///
    /// # Errors
    ///
    /// [`KeplerTrajectoryError`] when the state is not finite, is degenerate
    /// or does not describe an ellipse.
    pub fn new(
        initial: DynamicsState<TT, Geocentric, F>,
        mu: GravitationalParameter,
    ) -> Result<Self, KeplerTrajectoryError> {
        if !initial.is_finite() || !super::is_finite(initial.epoch) {
            return Err(KeplerTrajectoryError::NonFiniteState);
        }
        let elements =
            KeplerianElements::<Geocentric, F>::from_cartesian(&cartesian(&initial), mu)?;
        let e = elements.eccentricity.value();
        let a = elements.semi_major_axis.value();
        if !(0.0..1.0).contains(&e) || !(a.is_finite() && a > 0.0) {
            return Err(KeplerTrajectoryError::Unbound { eccentricity: e });
        }
        let periapsis_speed = (mu.value() * (1.0 + e) / (a * (1.0 - e))).sqrt();
        let bounds = OrbitMotionBounds::new(
            Kilometers::new(a * (1.0 - e) / ROUNDING_MARGIN),
            Kilometers::new(a * (1.0 + e) * ROUNDING_MARGIN),
            Quantity::<KmPerSecond>::new(periapsis_speed * ROUNDING_MARGIN),
        )?;
        Ok(Self {
            initial,
            problem: KeplerProblem::new(mu),
            bounds,
        })
    }

    /// State that defines the orbit.
    #[must_use]
    pub const fn initial_state(&self) -> &DynamicsState<TT, Geocentric, F> {
        &self.initial
    }

    /// Gravitational parameter of the central body.
    #[must_use]
    pub fn mu(&self) -> GravitationalParameter {
        self.problem.mu()
    }
}

fn cartesian<F: NonRotatingFrame>(
    state: &DynamicsState<TT, Geocentric, F>,
) -> CartesianState<Geocentric, F> {
    CartesianState::new(state.position, state.velocity)
}

impl<F: NonRotatingFrame> crate::trajectory::Trajectory<Position<Geocentric, F, Kilometer>>
    for KeplerTrajectory<F>
{
    type Error = KeplerTrajectoryError;

    fn evaluate(&self, epoch: Time<TT>) -> Result<Position<Geocentric, F, Kilometer>, Self::Error> {
        Ok(self.state_at(epoch)?.position)
    }
}

impl<F: NonRotatingFrame> crate::trajectory::Trajectory<DynamicsState<TT, Geocentric, F>>
    for KeplerTrajectory<F>
{
    type Error = KeplerTrajectoryError;
    fn evaluate(&self, epoch: Time<TT>) -> Result<DynamicsState<TT, Geocentric, F>, Self::Error> {
        use crate::astro::dynamics::propagation::PropagateTo;
        Ok(self.problem.propagate_to(&self.initial, epoch)?)
    }
}

impl<F: NonRotatingFrame> BoundedTrajectory<F> for KeplerTrajectory<F> {
    fn motion_bounds(&self) -> OrbitMotionBounds {
        self.bounds
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astro::dynamics::GM_EARTH;
    use crate::coordinates::cartesian::Velocity;
    use crate::coordinates::frames::ICRS;
    use crate::qtty::Seconds;

    fn state(speed: f64) -> DynamicsState<TT, Geocentric, ICRS> {
        DynamicsState::new(
            Time::<TT>::new(0.0),
            Position::new(7_000.0, 0.0, 0.0),
            Velocity::new(0.0, speed, 0.0),
        )
    }

    #[test]
    fn bounds_enclose_a_full_revolution() {
        let orbit = KeplerTrajectory::new(state(10.3), GM_EARTH).unwrap();
        let bounds = orbit.motion_bounds();
        let mu = GM_EARTH.value();
        let initial = orbit.initial_state();
        let a = (2.0 / initial.position_norm() - initial.velocity_norm().powi(2) / mu).recip();
        let period = core::f64::consts::TAU * (a.powi(3) / mu).sqrt();
        assert!(bounds.max_radius().value() > 10.0 * bounds.min_radius().value());
        for k in 0..=64 {
            let s = orbit
                .state_at(Time::<TT>::new(period * f64::from(k) / 64.0))
                .unwrap();
            assert!(s.position_norm() >= bounds.min_radius().value());
            assert!(s.position_norm() <= bounds.max_radius().value());
            assert!(s.velocity_norm() <= bounds.max_speed().value());
        }
        let apoapsis = orbit.state_at(Time::<TT>::new(period * 0.5)).unwrap();
        let same_phase = orbit.state_at(Time::<TT>::new(period * 1.5)).unwrap();
        let estimate =
            crate::trajectory::MotionBoundsEstimate::from_states([&apoapsis, &same_phase], 1.05)
                .unwrap();
        assert!(estimate.min_radius().value() > bounds.min_radius().value());
        assert!(estimate.max_speed().value() < bounds.max_speed().value());
        let closed = orbit
            .state_at(Time::<TT>::new(0.0) + Seconds::new(period))
            .unwrap();
        assert!((closed.position.x().value() - 7_000.0).abs() < 1e-5);
    }

    #[test]
    fn unbound_and_non_finite_states_are_classified() {
        assert!(matches!(
            KeplerTrajectory::new(state(12.0), GM_EARTH),
            Err(KeplerTrajectoryError::Unbound { eccentricity }) if eccentricity > 1.0
        ));
        assert!(matches!(
            KeplerTrajectory::new(state(f64::NAN), GM_EARTH),
            Err(KeplerTrajectoryError::NonFiniteState)
        ));
    }
}
