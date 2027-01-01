// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Trajectory contracts of the SGP4/SDP4 TLE propagator.
//!
//! Every consumer of [`crate::trajectory`] accepts [`TlePropagator`] through
//! these implementations, so no consumer depends on SGP4.
//!
//! The Cartesian reconstruction follows the SGP4/TLE model. The propagator
//! has no sharp coverage limit and accuracy degrades away from the TLE epoch.
//!
//! ## Time scales
//!
//! The contracts supply a TT epoch.  It is converted to UTC with the built-in
//! leap-second table and passed to [`TlePropagator::propagate_at`], which rejects
//! instants that have no nominal Julian date (leap-second labels).
//!
//! ## Motion bounds
//!
//! Bounds are derived from the TLE mean elements with Kepler's third law
//! (`μ = 398 600.8 km³/s²`, the WGS-72 value used by SGP4):
//!
//! ```text
//! a = (μ / n²)^(1/3)      r_min = 0.99 a (1 − e)      r_max = 1.01 a (1 + e)
//! v_max = 1.02 · sqrt(μ (1 + e) / (a (1 − e)))
//! ```
//!
//! The empirical margins approximate short-period and moderate decay
//! effects. This estimate carries no interval-wide guarantee.

use principia::DynamicsState;

use super::{Sgp4Error, TemeState, TlePropagator};
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::TEME;
use crate::qtty::unit::{Kilometer, Second};
use crate::qtty::{Days, Kilometers, KmPerSecond, Quantity, Seconds};
use crate::time::{Time, JD, TT, UTC};
use crate::trajectory::{GeocentricTrajectory, MotionBoundsEstimate, OrbitMotionBoundsError};

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};

/// WGS-72 gravitational parameter, km³/s² (the constant used by SGP4).
const MU_KM3_S2: f64 = 398_600.8;

fn teme_state(propagator: &TlePropagator, epoch: Time<TT>) -> Result<TemeState, Sgp4Error> {
    propagator.propagate_at(epoch.to::<JD>().to::<UTC>())
}

impl crate::trajectory::Trajectory<Position<Geocentric, TEME, Kilometer>> for TlePropagator {
    type Error = Sgp4Error;

    fn evaluate(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, TEME, Kilometer>, Sgp4Error> {
        Ok(*teme_state(self, epoch)?.position())
    }
}

impl crate::trajectory::Trajectory<DynamicsState<TT, Geocentric, TEME>> for TlePropagator {
    type Error = Sgp4Error;
    /// Evaluate the kinematic state using a centered 0.5 s TT stencil of the
    /// SGP4 position. The derivative is second-order in the stencil width
    /// on smooth arcs. It requires coverage of the entire stencil. Use
    /// [`Self::propagate_at`] to obtain the conventional SGP4 velocity output.
    fn evaluate(&self, epoch: Time<TT>) -> Result<DynamicsState<TT, Geocentric, TEME>, Sgp4Error> {
        let h = Seconds::new(0.25);
        let before = self.position_at(epoch - h)?;
        let position = self.position_at(epoch)?;
        let after = self.position_at(epoch + h)?;
        Ok(DynamicsState::new(
            epoch,
            position,
            (after - before).div_quantity(h * 2.0),
        ))
    }
}

impl TlePropagator {
    /// Estimate geocentric radius and speed from the TLE mean elements.
    ///
    /// # Errors
    ///
    /// Returns [`OrbitMotionBoundsError`] if the estimate cannot be represented
    /// as finite positive values.
    pub fn motion_bounds_estimate(&self) -> Result<MotionBoundsEstimate, OrbitMotionBoundsError> {
        let e = self.eccentricity().value().clamp(0.0, 0.999_9);
        let period = Days::new(1.0 / self.mean_motion().value());
        let n = core::f64::consts::TAU / period.to::<Second>().value();
        let a = (MU_KM3_S2 / (n * n)).cbrt();
        let r_min = 0.99 * a * (1.0 - e);
        let r_max = 1.01 * a * (1.0 + e);
        let v_max = 1.02 * (MU_KM3_S2 * (1.0 + e) / (a * (1.0 - e))).sqrt();
        MotionBoundsEstimate::new(
            Kilometers::new(r_min),
            Kilometers::new(r_max),
            Quantity::<KmPerSecond>::new(v_max),
        )
    }
}
