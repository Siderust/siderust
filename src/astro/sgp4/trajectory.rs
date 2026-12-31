// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Trajectory contracts of the SGP4/SDP4 TLE propagator.
//!
//! Every consumer of [`crate::trajectory`] accepts [`TlePropagator`] through
//! these implementations, so no consumer depends on SGP4.
//!
//! The propagator is **not** an
//! [`InstantaneousTrajectory`](crate::trajectory::InstantaneousTrajectory): it
//! evaluates a theory fitted to two-line elements. It has no sharp validity
//! limit either, so it does not implement
//! [`FiniteTrajectory`](crate::trajectory::FiniteTrajectory).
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
//! The 1-2 % margins cover the difference between Kozai and Brouwer mean
//! motion, short-period J2 oscillations and moderate drag decay.  They are a
//! conservative engineering envelope, not a rigorous bound for arbitrarily
//! decaying elements; the search verifies them against the sampled geometry
//! and reports a violation as an error.

use principia::DynamicsState;

use super::{Sgp4Error, TemeState, TlePropagator};
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::TEME;
use crate::qtty::unit::{Kilometer, Second};
use crate::qtty::{Days, Kilometers, KmPerSecond, Quantity};
use crate::time::{Time, JD, TT, UTC};
use crate::trajectory::{
    BoundedTrajectory, GeocentricTrajectory, OrbitMotionBounds, StateTrajectory,
};

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};

/// WGS-72 gravitational parameter, km³/s² (the constant used by SGP4).
const MU_KM3_S2: f64 = 398_600.8;

fn teme_state(propagator: &TlePropagator, epoch: Time<TT>) -> Result<TemeState, Sgp4Error> {
    propagator.propagate_at(epoch.to::<JD>().to::<UTC>())
}

impl GeocentricTrajectory for TlePropagator {
    type Frame = TEME;
    type Error = Sgp4Error;

    fn position_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, TEME, Kilometer>, Sgp4Error> {
        Ok(*teme_state(self, epoch)?.position())
    }
}

impl StateTrajectory for TlePropagator {
    fn state_at(&self, epoch: Time<TT>) -> Result<DynamicsState<TT, Geocentric, TEME>, Sgp4Error> {
        let state = teme_state(self, epoch)?;
        Ok(DynamicsState::new(
            epoch,
            *state.position(),
            *state.velocity(),
        ))
    }
}

impl BoundedTrajectory for TlePropagator {
    fn motion_bounds(&self) -> OrbitMotionBounds {
        let e = self.eccentricity().value().clamp(0.0, 0.999_9);
        let period = Days::new(1.0 / self.mean_motion().value());
        let n = core::f64::consts::TAU / period.to::<Second>().value();
        let a = (MU_KM3_S2 / (n * n)).cbrt();
        let r_min = 0.99 * a * (1.0 - e);
        let r_max = 1.01 * a * (1.0 + e);
        let v_max = 1.02 * (MU_KM3_S2 * (1.0 + e) / (a * (1.0 - e))).sqrt();
        OrbitMotionBounds::new(
            period,
            Kilometers::new(r_min),
            Kilometers::new(r_max),
            Quantity::<KmPerSecond>::new(v_max),
        )
        .expect("TLE mean elements validated at propagator construction")
    }
}
