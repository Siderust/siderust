// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! [`GeocentricTrajectory`] adapter for the SGP4/SDP4 TLE propagator.
//!
//! This is the *only* place where the altitude-event layer meets SGP4: the
//! search engines and [`OrbitalAltitudeTarget`](super::OrbitalAltitudeTarget)
//! are written against the trajectory trait.
//!
//! ## Time scales
//!
//! The trait supplies a TT epoch.  It is converted to UTC with the built-in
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

use super::orbital::{GeocentricTrajectory, OrbitMotionBounds};
use crate::astro::sgp4::{Sgp4Error, TlePropagator};
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::TEME;
use crate::qtty::unit::Second;
use crate::qtty::*;
use crate::time::JulianDate;

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};

/// WGS-72 gravitational parameter, km³/s² (the constant used by SGP4).
const MU_KM3_S2: f64 = 398_600.8;

impl GeocentricTrajectory for TlePropagator {
    type Frame = TEME;
    type Error = Sgp4Error;

    fn position_at(
        &self,
        epoch_tt: JulianDate,
    ) -> Result<Position<Geocentric, TEME, Kilometer>, Sgp4Error> {
        let utc = epoch_tt.to::<tempoch::UTC>();
        let state = self.propagate_at(utc)?;
        Ok(*state.position())
    }

    fn motion_bounds(&self) -> OrbitMotionBounds {
        let rev_per_day = self.mean_motion_revolutions_per_day();
        let e = self.eccentricity().clamp(0.0, 0.999_9);
        let period = Days::new(1.0 / rev_per_day);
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
