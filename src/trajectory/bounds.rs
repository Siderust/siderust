// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Conservative kinematic envelope used by event searches.

use core::fmt;

use affn::ReferenceFrame;
use principia::DynamicsState;

use crate::coordinates::centers::Geocentric;
use crate::qtty::{Kilometers, KmPerSecond, Quantity};
use crate::time::TT;

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar};

/// Error raised when an [`OrbitMotionBounds`] cannot be built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum OrbitMotionBoundsError {
    /// A bound, state norm, gravitational parameter or margin is not finite
    /// and strictly positive.
    NotPositiveFinite,
    /// The minimum geocentric radius exceeds the maximum.
    InvertedRadii,
    /// The safety margin is below 1 and would shrink the envelope.
    MarginBelowUnity,
}

impl fmt::Display for OrbitMotionBoundsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotPositiveFinite => "orbit motion bounds must be finite and > 0",
            Self::InvertedRadii => "minimum geocentric radius exceeds the maximum",
            Self::MarginBelowUnity => "orbit motion bounds margin must be at least 1",
        })
    }
}

impl core::error::Error for OrbitMotionBoundsError {}

/// Conservative kinematic envelope of a geocentric trajectory.
///
/// The event search uses it to bound how fast the line of sight from a
/// ground station can move.  **The bounds must hold over the whole search
/// window**; if a sampled trajectory contradicts them the search fails with
/// [`OrbitalAltitudeError::MotionBoundsViolated`](crate::event::altitude::OrbitalAltitudeError::MotionBoundsViolated)
/// rather than returning a
/// possibly incomplete answer.  Over-estimating `max_speed` or
/// under-estimating `min_radius` is always safe and only costs additional
/// trajectory evaluations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OrbitMotionBounds {
    min_radius: Kilometers,
    max_radius: Kilometers,
    max_speed: Quantity<KmPerSecond>,
}

impl OrbitMotionBounds {
    /// Declare a geocentric radius range and a maximum speed in the
    /// trajectory's native frame. This checks only the numeric invariants.
    /// The caller is responsible for establishing the envelope over the
    /// domain where it is used.
    ///
    /// # Errors
    ///
    /// [`OrbitMotionBoundsError`] when a value is non-finite, non-positive, or
    /// the radii are inverted.
    pub fn new(
        min_radius: Kilometers,
        max_radius: Kilometers,
        max_speed: Quantity<KmPerSecond>,
    ) -> Result<Self, OrbitMotionBoundsError> {
        for v in [min_radius.value(), max_radius.value(), max_speed.value()] {
            if !v.is_finite() || v <= 0.0 {
                return Err(OrbitMotionBoundsError::NotPositiveFinite);
            }
        }
        if min_radius.value() > max_radius.value() {
            return Err(OrbitMotionBoundsError::InvertedRadii);
        }
        Ok(Self {
            min_radius,
            max_radius,
            max_speed,
        })
    }

    /// Lower bound of the geocentric distance.
    pub fn min_radius(&self) -> Kilometers {
        self.min_radius
    }

    /// Upper bound of the geocentric distance.
    pub fn max_radius(&self) -> Kilometers {
        self.max_radius
    }

    /// Upper bound of the speed in the trajectory frame.
    pub fn max_speed(&self) -> Quantity<KmPerSecond> {
        self.max_speed
    }
}

/// Estimated geocentric radius and speed envelope, usable in explicitly
/// heuristic searches. Samples and empirical margins provide no guarantee
/// between evaluations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MotionBoundsEstimate(OrbitMotionBounds);

impl MotionBoundsEstimate {
    /// Build an estimate with finite positive radii and speed.
    ///
    /// # Errors
    ///
    /// Returns [`OrbitMotionBoundsError`] for invalid values.
    pub fn new(
        min_radius: Kilometers,
        max_radius: Kilometers,
        max_speed: Quantity<KmPerSecond>,
    ) -> Result<Self, OrbitMotionBoundsError> {
        OrbitMotionBounds::new(min_radius, max_radius, max_speed).map(Self)
    }

    /// Estimate an envelope from sampled states, widened by `margin`.
    ///
    /// Radii are divided and multiplied by `margin` and the speed is
    /// multiplied by it. The result gives no guarantee between samples.
    ///
    /// # Errors
    ///
    /// [`OrbitMotionBoundsError`] when the sample or margin is invalid.
    pub fn from_states<'a, F: ReferenceFrame + 'a>(
        states: impl IntoIterator<Item = &'a DynamicsState<TT, Geocentric, F>>,
        margin: f64,
    ) -> Result<Self, OrbitMotionBoundsError> {
        if !margin.is_finite() {
            return Err(OrbitMotionBoundsError::NotPositiveFinite);
        }
        if margin < 1.0 {
            return Err(OrbitMotionBoundsError::MarginBelowUnity);
        }
        let (mut min_radius, mut max_radius, mut max_speed) = (f64::INFINITY, 0.0_f64, 0.0_f64);
        for state in states {
            if !state.is_finite() {
                return Err(OrbitMotionBoundsError::NotPositiveFinite);
            }
            let radius = state.position_norm();
            min_radius = min_radius.min(radius);
            max_radius = max_radius.max(radius);
            max_speed = max_speed.max(state.velocity_norm());
        }
        Self::new(
            Kilometers::new(min_radius / margin),
            Kilometers::new(max_radius * margin),
            Quantity::<KmPerSecond>::new(max_speed * margin),
        )
    }

    /// Estimated minimum geocentric radius.
    pub fn min_radius(&self) -> Kilometers {
        self.0.min_radius()
    }

    /// Estimated maximum geocentric radius.
    pub fn max_radius(&self) -> Kilometers {
        self.0.max_radius()
    }

    /// Estimated maximum speed in the trajectory frame.
    pub fn max_speed(&self) -> Quantity<KmPerSecond> {
        self.0.max_speed()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordinates::{
        cartesian::{Position, Velocity},
        frames::ICRS,
    };
    use crate::time::Time;

    #[test]
    fn invalid_bounds_are_rejected() {
        let e = OrbitMotionBounds::new(
            Kilometers::new(0.0),
            Kilometers::new(7000.0),
            Quantity::<KmPerSecond>::new(7.5),
        );
        assert_eq!(e.unwrap_err(), OrbitMotionBoundsError::NotPositiveFinite);
        let e = OrbitMotionBounds::new(
            Kilometers::new(8000.0),
            Kilometers::new(7000.0),
            Quantity::<KmPerSecond>::new(7.5),
        );
        assert_eq!(e.unwrap_err(), OrbitMotionBoundsError::InvertedRadii);
    }

    #[test]
    fn sampled_states_are_enclosed_with_the_requested_margin() {
        let state = |x: f64, v: f64| {
            DynamicsState::<TT, Geocentric, ICRS>::new(
                Time::<TT>::new(0.0),
                Position::new(x, 0.0, 0.0),
                Velocity::new(0.0, v, 0.0),
            )
        };
        let states = [state(7_000.0, 7.6), state(8_000.0, 6.9)];
        let bounds = MotionBoundsEstimate::from_states(&states, 1.1).unwrap();
        assert!((bounds.min_radius().value() - 7_000.0 / 1.1).abs() < 1e-9);
        assert!((bounds.max_radius().value() - 8_800.0).abs() < 1e-9);
        assert!((bounds.max_speed().value() - 7.6 * 1.1).abs() < 1e-12);

        assert_eq!(
            MotionBoundsEstimate::from_states(&states, 0.9),
            Err(OrbitMotionBoundsError::MarginBelowUnity)
        );
        assert_eq!(
            MotionBoundsEstimate::from_states(&states[..0], 1.1),
            Err(OrbitMotionBoundsError::NotPositiveFinite)
        );
    }
}
