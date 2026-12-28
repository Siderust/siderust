// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Orbital targets: ground-station visibility from typed trajectories
//!
//! ## Scientific scope
//!
//! Predicts when an Earth-orbiting object is above a *geometric* elevation
//! threshold as seen from a ground station.  For a constant threshold the
//! rising and setting crossings are the geometric acquisition (AOS) and loss
//! (LOS) of signal; upper culminations give the maximum elevation of each
//! pass.
//!
//! The elevation is the angle of the station-to-target line of sight above the
//! plane perpendicular to the geodetic (ellipsoidal) normal at the station,
//! computed from the target position **in the Earth-fixed frame** with the
//! station at its WGS-84 position:
//!
//! ```text
//! r_ecef = R(F → ECEF; TT, EOP) · r_F          F = trajectory frame (TEME for SGP4)
//! ρ      = r_ecef − r_site
//! h      = asin( ρ · n̂_geodetic / |ρ| )
//! ```
//!
//! No refraction, aberration, light-time or antenna effects are applied (see
//! `CorrectionPolicy` and the shared observation pipeline for those).
//!
//! ## Time scales and Earth orientation
//!
//! Search windows are `ModifiedJulianDate` values on the **TT** axis, as for
//! every altitude event.  Each [`GeocentricTrajectory`] receives the TT epoch
//! and owns the conversion it needs (SGP4 converts to UTC and rejects
//! leap-second labels).  The frame rotation to ECEF uses the context's
//! nutation model and an explicit Earth-orientation provider.  With the
//! default [`IersEop`] the epoch must be covered by the active IERS table; a
//! missing table is reported as an error, never silently replaced.  Select
//! [`NullEop`](crate::astro::eop::NullEop) with
//! [`OrbitalAltitudeTarget::with_eop`] to use UT1 ≡ UTC and zero polar motion
//! deliberately (an along-track error of up to ~0.9 s of Earth rotation, i.e.
//! a few hundred metres at LEO, is then inherent in the model).
//!
//! ## Technical scope
//!
//! * [`GeocentricTrajectory`] — typed, fallible geocentric position provider
//!   plus conservative [`OrbitMotionBounds`].  Implemented for
//!   [`TlePropagator`](crate::astro::sgp4::TlePropagator); anything else (a
//!   numerical integrator, an SP3 interpolator, …) can be plugged in without
//!   touching the search code.
//! * [`OrbitalAltitudeTarget`] — adapts a trajectory to
//!   [`TryAltitudeProvider`] so that `try_above_threshold`,
//!   `try_below_threshold`, `try_altitude_ranges`, `try_crossings` and
//!   `try_culminations` work exactly like their astronomical counterparts.
//!
//! ## Search strategy
//!
//! The 12-hour Chebyshev segments and 10-20 minute scans used for diurnal
//! bodies cannot be used for satellites.  Discovery is *target aware*: the
//! motion bounds of the trajectory limit how fast the line of sight can move
//! (`|dh/dt| ≤ V/ρ`), which certifies large parts of the window as free of
//! crossings and forces refinement only near passes, including short and
//! near-grazing ones and two crossings inside one coarse interval.  Roots are
//! refined with the shared Brent routine to `SearchOpts::time_tolerance`.
//! Intervals are assembled with the shared period algebra, so results are
//! sorted, non-overlapping and clipped to the window.  Details and guarantees
//! are documented in `event::search::orbital`.
//!
//! ## References
//!
//! - Vallado, D. A., Crawford, P., Hujsak, R., & Kelso, T. S. (2006).
//!   *Revisiting Spacetrack Report #3*. AIAA 2006-6753.
//! - Vallado, D. A. (2013). *Fundamentals of Astrodynamics and Applications*,
//!   4th ed., §4.4 (topocentric horizon coordinates).
//! - IERS Conventions (2010), §5.

use super::events::{crossing_events_from_labelled, culminations_for_altitude};
use super::search::SearchOpts;
use super::try_provider::{ErrorSlot, TryAltitudeProvider};
use super::types::{CrossingEvent, CulminationEvent};
use crate::astro::dynamics::OMEGA_EARTH_RAD_S;
use crate::astro::eop::{EopError, EopProvider, IersEop};
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::{Geocentric, Geodetic};
use crate::coordinates::frames::ECEF;
use crate::coordinates::surface::EnuBasis;
use crate::coordinates::transform::context::{AstroContext, DefaultEphemeris};
use crate::coordinates::transform::providers::{frame_rotation_with, FrameRotationProvider};
use crate::event::search::orbital::{
    find_orbital_crossings, MotionBounds, OrbitalCrossings, OrbitalSample, OrbitalSearchConfig,
    OrbitalSearchError,
};
use crate::event::search::periods as threshold_periods;
use crate::qtty::unit::{Meter, Second as SecondUnit};
use crate::qtty::velocity::Velocity;
use crate::qtty::*;
use crate::time::{Interval, JulianDate, ModifiedJulianDate};
use affn::ReferenceFrame;
use alloc::vec::Vec;
use core::fmt;

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};

/// Lower limit of the slant-range bound used by the search. Protects the rate
/// bound `V/ρ` from degenerate (sub-surface) trajectory bounds.
const MIN_RANGE_FLOOR: Meters = Meters::new(10_000.0);
/// Culmination scan resolution: samples per orbital period.
const CULMINATION_SAMPLES_PER_PERIOD: u32 = 120;
/// Culmination scan step lower limit.
const MIN_CULMINATION_STEP: Seconds = Seconds::new(5.0);

// ---------------------------------------------------------------------------
// Motion bounds
// ---------------------------------------------------------------------------

/// Error raised by [`OrbitMotionBounds::new`] for non-physical inputs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OrbitMotionBoundsError {
    /// A bound is not finite and strictly positive.
    NotPositiveFinite,
    /// `min_radius > max_radius`.
    InvertedRadii,
}

impl fmt::Display for OrbitMotionBoundsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotPositiveFinite => f.write_str("orbit motion bounds must be finite and > 0"),
            Self::InvertedRadii => f.write_str("minimum geocentric radius exceeds the maximum"),
        }
    }
}

impl core::error::Error for OrbitMotionBoundsError {}

/// Conservative kinematic envelope of a geocentric trajectory.
///
/// The event search uses it to bound how fast the line of sight from a
/// ground station can move.  **The bounds must hold over the whole search
/// window**; if a sampled trajectory contradicts them the search fails with
/// [`OrbitalAltitudeError::MotionBoundsViolated`] rather than returning a
/// possibly incomplete answer.  Over-estimating `max_speed` or
/// under-estimating `min_radius` is always safe and only costs additional
/// trajectory evaluations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OrbitMotionBounds {
    period: Days,
    min_radius: Kilometers,
    max_radius: Kilometers,
    max_speed: Quantity<KmPerSecond>,
}

impl OrbitMotionBounds {
    /// Build bounds from the orbital period, the geocentric radius range and
    /// the maximum inertial speed.
    ///
    /// # Errors
    ///
    /// [`OrbitMotionBoundsError`] when a value is non-finite, non-positive, or
    /// the radii are inverted.
    pub fn new(
        period: Days,
        min_radius: Kilometers,
        max_radius: Kilometers,
        max_speed: Quantity<KmPerSecond>,
    ) -> Result<Self, OrbitMotionBoundsError> {
        for v in [
            period.value(),
            min_radius.value(),
            max_radius.value(),
            max_speed.value(),
        ] {
            if !v.is_finite() || v <= 0.0 {
                return Err(OrbitMotionBoundsError::NotPositiveFinite);
            }
        }
        if min_radius.value() > max_radius.value() {
            return Err(OrbitMotionBoundsError::InvertedRadii);
        }
        Ok(Self {
            period,
            min_radius,
            max_radius,
            max_speed,
        })
    }

    /// Orbital (or characteristic revisit) period.
    pub fn period(&self) -> Days {
        self.period
    }

    /// Lower bound of the geocentric distance.
    pub fn min_radius(&self) -> Kilometers {
        self.min_radius
    }

    /// Upper bound of the geocentric distance.
    pub fn max_radius(&self) -> Kilometers {
        self.max_radius
    }

    /// Upper bound of the inertial speed.
    pub fn max_speed(&self) -> Quantity<KmPerSecond> {
        self.max_speed
    }
}

// ---------------------------------------------------------------------------
// Trajectory trait
// ---------------------------------------------------------------------------

/// A time-dependent geocentric position, independent of how it is produced.
///
/// Implementors return the position in their *native* frame (`Frame`), e.g.
/// TEME for SGP4, and the adapter rotates it to ECEF with the Earth
/// orientation of the evaluation context.  Evaluation is fallible so that
/// propagation failures reach the caller.
pub trait GeocentricTrajectory {
    /// Reference frame of the returned positions.
    type Frame: ReferenceFrame;
    /// Error reported by [`position_at`](Self::position_at).
    type Error;

    /// Geocentric position at a **TT** epoch.
    ///
    /// # Errors
    ///
    /// Implementation-defined: propagation failure, epoch outside the
    /// validity of the model, time-scale conversion failure, …
    fn position_at(
        &self,
        epoch_tt: JulianDate,
    ) -> Result<Position<Geocentric, Self::Frame, Kilometer>, Self::Error>;

    /// Conservative kinematic envelope used to drive the event search.
    fn motion_bounds(&self) -> OrbitMotionBounds;
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

/// Failure while predicting events for an orbital target.
#[derive(Debug)]
#[non_exhaustive]
pub enum OrbitalAltitudeError<E> {
    /// The trajectory could not be evaluated (propagation / time conversion).
    Trajectory(E),
    /// Earth-orientation data required for the ECEF transformation is
    /// unavailable for the requested epoch.
    EarthOrientation(EopError),
    /// The query epoch or window is not a finite instant.
    InvalidEpoch,
    /// The declared [`OrbitMotionBounds`] are contradicted by the trajectory.
    MotionBoundsViolated {
        /// Mid-point of the offending interval (TT).
        mjd: ModifiedJulianDate,
        /// Observed elevation change over the interval.
        observed: Radians,
        /// Maximum change permitted by the bounds.
        allowed: Radians,
    },
}

impl<E: fmt::Display> fmt::Display for OrbitalAltitudeError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Trajectory(e) => write!(f, "trajectory evaluation failed: {e}"),
            Self::EarthOrientation(e) => write!(f, "Earth orientation unavailable: {e}"),
            Self::InvalidEpoch => f.write_str("query epoch or window is not finite"),
            Self::MotionBoundsViolated {
                mjd,
                observed,
                allowed,
            } => write!(
                f,
                "trajectory violates declared motion bounds near {mjd}: \
                 elevation changed by {observed}, at most {allowed} allowed"
            ),
        }
    }
}

impl<E: core::error::Error + 'static> core::error::Error for OrbitalAltitudeError<E> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Trajectory(e) => Some(e),
            Self::EarthOrientation(e) => Some(e),
            _ => None,
        }
    }
}

// ---------------------------------------------------------------------------
// Target
// ---------------------------------------------------------------------------

/// Station geometry in the Earth-fixed frame.
#[derive(Debug, Clone, Copy)]
struct SiteGeometry {
    position: Position<Geocentric, ECEF, Meter>,
    enu: EnuBasis,
}

impl SiteGeometry {
    fn new(site: &Geodetic<ECEF>) -> Self {
        Self {
            position: site.to_cartesian::<Meter>().expect("valid coordinates"),
            enu: EnuBasis::geodetic(site.longitude(), site.latitude()),
        }
    }

    fn radius(&self) -> Meters {
        self.position.distance()
    }
}

/// Adapts a [`GeocentricTrajectory`] to the fallible altitude-event API.
///
/// See the [satellite visibility guide](https://github.com/Siderust/siderust/blob/main/doc/guides/satellite-visibility.md) for conventions.
///
/// # Example
///
/// ```
/// use siderust::astro::eop::NullEop;
/// use siderust::astro::sgp4::TlePropagator;
/// use siderust::coordinates::centers::Geodetic;
/// use siderust::coordinates::frames::ECEF;
/// use siderust::event::altitude::{OrbitalAltitudeTarget, SearchOpts, TryAltitudeEventsExt};
/// use siderust::formats::tle::parse_3le;
/// use siderust::qtty::*;
/// use siderust::time::{Interval, ModifiedJulianDate, MJD, TT};
///
/// let tle = parse_3le(
///     "ISS (ZARYA)",
///     "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
///     "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
/// ).unwrap();
/// let iss = OrbitalAltitudeTarget::<_, NullEop>::with_eop(TlePropagator::from_tle(&tle).unwrap());
///
/// let station = Geodetic::<ECEF>::new(Degrees::new(-3.7), Degrees::new(40.4), Meters::new(650.0)).unwrap();
/// let start: ModifiedJulianDate = tle.epoch.to::<TT>().to::<MJD>();
/// let window = Interval::new(start, start + Hours::new(6.0).to::<Day>());
///
/// let passes = iss
///     .try_above_threshold(&station, window, Degrees::new(10.0), SearchOpts::default())
///     .unwrap();
/// for pass in &passes {
///     assert!(pass.end() > pass.start());
/// }
/// ```
#[derive(Debug, Clone)]
pub struct OrbitalAltitudeTarget<T: GeocentricTrajectory, Eop: EopProvider = IersEop> {
    trajectory: T,
    ctx: AstroContext<DefaultEphemeris, Eop>,
    bounds: OrbitMotionBounds,
}

impl<T: GeocentricTrajectory> OrbitalAltitudeTarget<T, IersEop> {
    /// Create a target with the default (strict) IERS Earth orientation.
    ///
    /// Predictions fail with [`OrbitalAltitudeError::EarthOrientation`] when
    /// the active IERS table does not cover a requested epoch.
    pub fn new(trajectory: T) -> Self {
        Self::with_eop(trajectory)
    }
}

impl<T: GeocentricTrajectory, Eop: EopProvider + Default> OrbitalAltitudeTarget<T, Eop> {
    /// Create a target with an explicit Earth-orientation provider type, e.g.
    /// [`NullEop`](crate::astro::eop::NullEop) for UT1 ≡ UTC.
    pub fn with_eop(trajectory: T) -> Self {
        let bounds = trajectory.motion_bounds();
        Self {
            trajectory,
            ctx: AstroContext::default(),
            bounds,
        }
    }
}

impl<T: GeocentricTrajectory, Eop: EopProvider> OrbitalAltitudeTarget<T, Eop> {
    /// Override the trajectory-declared motion bounds.
    #[must_use]
    pub fn with_motion_bounds(mut self, bounds: OrbitMotionBounds) -> Self {
        self.bounds = bounds;
        self
    }

    /// Wrapped trajectory.
    pub fn trajectory(&self) -> &T {
        &self.trajectory
    }

    /// Motion bounds in effect.
    pub fn motion_bounds(&self) -> OrbitMotionBounds {
        self.bounds
    }
}

impl<T, Eop> OrbitalAltitudeTarget<T, Eop>
where
    T: GeocentricTrajectory,
    Eop: EopProvider,
    (): FrameRotationProvider<T::Frame, ECEF>,
{
    fn sample(
        &self,
        site: &SiteGeometry,
        mjd: ModifiedJulianDate,
    ) -> Result<OrbitalSample, OrbitalAltitudeError<T::Error>> {
        let raw = mjd.raw().value();
        if !raw.is_finite() {
            return Err(OrbitalAltitudeError::InvalidEpoch);
        }
        let jd: JulianDate = mjd.to::<crate::JD>();
        self.ctx
            .try_eop_at_tt(jd)
            .map_err(OrbitalAltitudeError::EarthOrientation)?;
        let pos = self
            .trajectory
            .position_at(jd)
            .map_err(OrbitalAltitudeError::Trajectory)?
            .to_unit::<Meter>();
        let rot = frame_rotation_with::<T::Frame, ECEF, _>(jd, &self.ctx);
        // Rotation preserves the frame tag; reinterpret as ECEF after applying it.
        let [x, y, z] = rot * [pos.x().value(), pos.y().value(), pos.z().value()];
        let sat = Position::<Geocentric, ECEF, Meter>::new(
            Meters::new(x),
            Meters::new(y),
            Meters::new(z),
        );
        let rho = sat - site.position;
        let range = rho.magnitude();
        if !range.value().is_finite() || range.value() <= 0.0 {
            return Err(OrbitalAltitudeError::InvalidEpoch);
        }
        let [_north, _east, up] =
            site.enu
                .to_horizontal([rho.x().value(), rho.y().value(), rho.z().value()]);
        let sin_el = up / range.value();
        Ok(OrbitalSample {
            elevation: Radians::new(sin_el.clamp(-1.0, 1.0).asin()),
            range,
        })
    }

    fn search_bounds(&self, site: &SiteGeometry) -> MotionBounds {
        let b = &self.bounds;
        let max_radius = b.max_radius().to::<Meter>();
        let min_radius = b.min_radius().to::<Meter>();
        let max_inertial: Velocity<Meter, SecondUnit> =
            b.max_speed().to::<Per<Meter, SecondUnit>>();
        let earth =
            Velocity::<Meter, SecondUnit>::new(OMEGA_EARTH_RAD_S.value() * max_radius.value());
        let min_range =
            Meters::new((min_radius.value() - site.radius().value()).max(MIN_RANGE_FLOOR.value()));
        MotionBounds {
            // v_ecef = R v_inertial − ω × r  ⇒  |v_ecef| ≤ v_max + ω r_max
            max_relative_speed: max_inertial + earth,
            min_range,
            period: b.period(),
        }
    }

    fn scan(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Radians,
        opts: SearchOpts,
    ) -> Result<OrbitalCrossings, OrbitalAltitudeError<T::Error>> {
        validate_window(window)?;
        let site = SiteGeometry::new(observer);
        let eval = |t: ModifiedJulianDate| self.sample(&site, t);
        find_orbital_crossings(
            window,
            threshold,
            &eval,
            self.search_bounds(&site),
            OrbitalSearchConfig::new(opts.time_tolerance),
        )
        .map_err(|e| match e {
            OrbitalSearchError::Evaluation(e) => e,
            OrbitalSearchError::BoundsViolated {
                mjd,
                observed,
                allowed,
            } => OrbitalAltitudeError::MotionBoundsViolated {
                mjd,
                observed,
                allowed,
            },
        })
    }

    /// Number of trajectory evaluations needed for a threshold search.
    ///
    /// Intended for diagnostics and benchmarks.
    ///
    /// # Errors
    ///
    /// Same as [`TryAltitudeProvider::try_altitude_at`] and the event methods.
    #[doc(hidden)]
    pub fn count_evaluations(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Result<usize, OrbitalAltitudeError<T::Error>> {
        Ok(self
            .scan(observer, window, threshold.to::<Radian>(), opts)?
            .stats
            .evaluations)
    }
}

fn validate_window<E>(window: Interval<ModifiedJulianDate>) -> Result<(), OrbitalAltitudeError<E>> {
    if window.start().raw().value().is_finite() && window.end().raw().value().is_finite() {
        Ok(())
    } else {
        Err(OrbitalAltitudeError::InvalidEpoch)
    }
}

impl<T, Eop> TryAltitudeProvider for OrbitalAltitudeTarget<T, Eop>
where
    T: GeocentricTrajectory,
    Eop: EopProvider,
    (): FrameRotationProvider<T::Frame, ECEF>,
{
    type Error = OrbitalAltitudeError<T::Error>;

    fn try_altitude_at(
        &self,
        observer: &Geodetic<ECEF>,
        mjd: ModifiedJulianDate,
    ) -> Result<Radians, Self::Error> {
        let site = SiteGeometry::new(observer);
        Ok(self.sample(&site, mjd)?.elevation)
    }

    fn scan_step_hint(&self) -> Option<Days> {
        Some(self.bounds.period / 16.0)
    }

    fn try_event_above_threshold(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<Interval<ModifiedJulianDate>>, Self::Error> {
        let found = self.scan(observer, window, threshold.to::<Radian>(), opts)?;
        Ok(threshold_periods::assemble_above_threshold_periods(
            &found.crossings,
            window,
            found.start_above,
        ))
    }

    fn try_event_altitude_ranges(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        h_min: Degrees,
        h_max: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<Interval<ModifiedJulianDate>>, Self::Error> {
        let lo = self.scan(observer, window, h_min.to::<Radian>(), opts)?;
        let hi = self.scan(observer, window, h_max.to::<Radian>(), opts)?;
        Ok(threshold_periods::assemble_in_range_periods(
            &lo.crossings,
            lo.start_above,
            &hi.crossings,
            hi.start_above,
            window,
        ))
    }

    fn try_event_crossings(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<CrossingEvent>, Self::Error> {
        let found = self.scan(observer, window, threshold.to::<Radian>(), opts)?;
        Ok(crossing_events_from_labelled(&found.crossings))
    }

    fn try_event_culminations(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        opts: SearchOpts,
    ) -> Result<Vec<CulminationEvent>, Self::Error> {
        validate_window(window)?;
        let site = SiteGeometry::new(observer);
        let slot = ErrorSlot::new();
        let f = |t: ModifiedJulianDate| slot.value(self.sample(&site, t).map(|s| s.elevation));
        let period_step = self.bounds.period() / f64::from(CULMINATION_SAMPLES_PER_PERIOD);
        let min_step = MIN_CULMINATION_STEP.to::<Day>();
        let step = if period_step > min_step {
            period_step
        } else {
            min_step
        };
        let events = culminations_for_altitude(window, step, opts.time_tolerance, &f);
        slot.finish(events)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astro::eop::NullEop;
    use crate::coordinates::frames::ECEF as EcefFrame;
    use crate::qtty::unit::Second;
    use crate::time::ModifiedJulianDate as Mjd;

    /// Circular equatorial orbit expressed directly in ECEF (so the rotation
    /// is the identity): the satellite is geostationary-like when `omega` is
    /// the Earth rotation rate and sweeps the sky otherwise.
    struct CircularEcef {
        radius_km: f64,
        /// Angular rate in the Earth-fixed frame, rad/day.
        rate: f64,
        phase0: f64,
        fail_after: Option<f64>,
    }

    impl GeocentricTrajectory for CircularEcef {
        type Frame = EcefFrame;
        type Error = &'static str;

        fn position_at(
            &self,
            epoch_tt: JulianDate,
        ) -> Result<Position<Geocentric, EcefFrame, Kilometer>, Self::Error> {
            let t = epoch_tt.raw().value() - 2_400_000.5;
            if self.fail_after.is_some_and(|limit| t > limit) {
                return Err("epoch outside model validity");
            }
            let a = self.phase0 + self.rate * t;
            Ok(Position::new(
                Kilometers::new(self.radius_km * a.cos()),
                Kilometers::new(self.radius_km * a.sin()),
                Kilometers::new(0.0),
            ))
        }

        fn motion_bounds(&self) -> OrbitMotionBounds {
            let speed = self.radius_km * self.rate.abs() / Days::new(1.0).to::<Second>().value();
            OrbitMotionBounds::new(
                Days::new(core::f64::consts::TAU / self.rate.abs()),
                Kilometers::new(self.radius_km),
                Kilometers::new(self.radius_km),
                Quantity::<KmPerSecond>::new(speed * 1.05),
            )
            .unwrap()
        }
    }

    fn equator_site() -> Geodetic<ECEF> {
        Geodetic::<ECEF>::new(Degrees::new(0.0), Degrees::new(0.0), Meters::new(0.0))
            .expect("valid geodetic coordinates")
    }

    fn window(a: f64, b: f64) -> Interval<ModifiedJulianDate> {
        Interval::new(Mjd::new(a), Mjd::new(b))
    }

    #[test]
    fn overhead_pass_has_expected_geometry() {
        // 7000 km circular orbit, 16 rev/day relative to the ground, passing
        // over lon 0° at MJD 60000.0.
        let rate = 16.0 * core::f64::consts::TAU;
        let traj = CircularEcef {
            radius_km: 7000.0,
            rate,
            phase0: -rate * 60_000.0,
            fail_after: None,
        };
        let target = OrbitalAltitudeTarget::<_, NullEop>::with_eop(traj);
        let opts = SearchOpts::default();
        let h = target
            .try_altitude_at(&equator_site(), Mjd::new(60_000.0))
            .unwrap();
        assert!((h.value() - core::f64::consts::FRAC_PI_2).abs() < 1e-9);

        let w = window(59_999.9, 60_000.1);
        let passes = target
            .try_event_above_threshold(&equator_site(), w, Degrees::new(10.0), opts)
            .unwrap();
        // 0.2 day / (1/16 day) ≈ 3.2 passes
        assert!((3..=4).contains(&passes.len()), "{passes:?}");
        for p in &passes {
            assert!(p.end() > p.start());
        }
        // Analytic half-duration of a >10° pass for r = 7000 km, R = 6378.137 km.
        let r_e = 6378.137_f64;
        let el = 10.0_f64.to_radians();
        let lambda = (r_e * el.cos() / 7000.0).acos() - el; // Earth central angle
        let half_days = lambda / rate;
        let central = passes
            .iter()
            .find(|p| p.start().raw().value() < 60_000.0 && p.end().raw().value() > 60_000.0)
            .unwrap();
        let measured = (central.end().raw().value() - central.start().raw().value()) / 2.0;
        assert!(
            (measured - half_days).abs() < 1e-7,
            "{measured} vs {half_days}"
        );

        // Culmination at zenith.
        let cul = target
            .try_event_culminations(&equator_site(), w, opts)
            .unwrap();
        let top = cul
            .iter()
            .find(|c| (c.mjd.raw().value() - 60_000.0).abs() < 1e-3)
            .unwrap();
        assert!(top.altitude.value() > 89.9);
    }

    #[test]
    fn trajectory_failure_is_reported() {
        let rate = 16.0 * core::f64::consts::TAU;
        let traj = CircularEcef {
            radius_km: 7000.0,
            rate,
            phase0: 0.0,
            fail_after: Some(60_000.05),
        };
        let target = OrbitalAltitudeTarget::<_, NullEop>::with_eop(traj);
        let err = target
            .try_event_above_threshold(
                &equator_site(),
                window(59_999.9, 60_000.1),
                Degrees::new(10.0),
                SearchOpts::default(),
            )
            .unwrap_err();
        assert!(matches!(err, OrbitalAltitudeError::Trajectory(_)));
        assert!(target
            .try_event_culminations(
                &equator_site(),
                window(59_999.9, 60_000.1),
                SearchOpts::default()
            )
            .is_err());
    }

    #[test]
    fn geostationary_like_target_is_continuously_visible_or_never() {
        // Fixed point in ECEF above the site: continuous visibility.
        let traj = CircularEcef {
            radius_km: 42_164.0,
            rate: 1e-9,
            phase0: 0.0,
            fail_after: None,
        };
        let target = OrbitalAltitudeTarget::<_, NullEop>::with_eop(traj).with_motion_bounds(
            OrbitMotionBounds::new(
                Days::new(1.0),
                Kilometers::new(42_000.0),
                Kilometers::new(42_300.0),
                Quantity::<KmPerSecond>::new(3.2),
            )
            .unwrap(),
        );
        let w = window(60_000.0, 60_002.0);
        let up = target
            .try_event_above_threshold(&equator_site(), w, Degrees::new(5.0), SearchOpts::default())
            .unwrap();
        assert_eq!(up.len(), 1);
        assert_eq!(up[0].start(), w.start());
        assert_eq!(up[0].end(), w.end());
        let below = target
            .try_event_below_threshold(&equator_site(), w, Degrees::new(5.0), SearchOpts::default())
            .unwrap();
        assert!(below.is_empty());
        let far = Geodetic::<ECEF>::new(Degrees::new(180.0), Degrees::new(0.0), Meters::new(0.0))
            .unwrap();
        assert!(target
            .try_event_above_threshold(&far, w, Degrees::new(0.0), SearchOpts::default())
            .unwrap()
            .is_empty());
    }

    #[test]
    fn invalid_bounds_are_rejected() {
        let e = OrbitMotionBounds::new(
            Days::new(0.0),
            Kilometers::new(7000.0),
            Kilometers::new(7000.0),
            Quantity::<KmPerSecond>::new(7.5),
        );
        assert_eq!(e.unwrap_err(), OrbitMotionBoundsError::NotPositiveFinite);
        let e = OrbitMotionBounds::new(
            Days::new(0.06),
            Kilometers::new(8000.0),
            Kilometers::new(7000.0),
            Quantity::<KmPerSecond>::new(7.5),
        );
        assert_eq!(e.unwrap_err(), OrbitMotionBoundsError::InvertedRadii);
    }
}
