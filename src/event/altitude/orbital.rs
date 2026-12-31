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
//! every altitude event.  Each trajectory receives the TT epoch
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
//! Use [`OrbitalAltitudeTarget::with_eop`] for an analytical trajectory
//! with a conservative envelope, [`OrbitalAltitudeTarget::with_assumed_bounds`]
//! for a caller-justified envelope, or an explicitly heuristic constructor.
//! Motion envelopes support adaptive interval pruning where relative motion
//! satisfies them. The modeled terrestrial rotation rate and finite search
//! resolution limit completeness. Culmination detection is sampled in every
//! mode. Sampled searches can miss crossings between two evaluations.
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
use crate::astro::eop::{strict_eop_at_tt, EopError, EopProvider, FixedEop, IersEop};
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
use crate::trajectory::{
    BoundedTrajectory, GeocentricTrajectory, MotionBoundsEstimate, OrbitMotionBounds,
};
use alloc::vec::Vec;
use core::fmt;

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};

/// Default seeding and culmination cadence for adaptive orbital searches.
const ADAPTIVE_STEPS: (Seconds, Seconds) = (Seconds::new(300.0), Seconds::new(30.0));

/// The scan step is smaller than the search engine's minimum cadence or is non-finite.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
#[error("heuristic search step must be finite and at least 0.0864 seconds")]
pub struct InvalidOrbitalSearchStep;

#[derive(Debug, Clone, Copy)]
enum OrbitalSearch {
    Bounded(OrbitMotionBounds),
    Estimated(MotionBoundsEstimate),
    Sampled(Days),
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

/// Sampled look-window failure, with evaluation offsets from the TT query start.
pub type LookWindowError<E> = sinum::events::SearchError<Seconds, OrbitalAltitudeError<E>>;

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
    /// A position jump in or at the edge of the window requires one-sided searches.
    PositionDiscontinuity,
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
            Self::PositionDiscontinuity => {
                f.write_str("split the search at the trajectory position discontinuity")
            }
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

/// Geometric topocentric direction and distance of an orbiting target.
///
/// Refraction, light time and aberration are not applied.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct LookAngles {
    /// Azimuth from geodetic north, positive towards east, in `[0, 2π)`.
    pub azimuth: Radians,
    /// Elevation above the geodetic horizon.
    pub elevation: Radians,
    /// Slant range.
    pub range: Meters,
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
/// let orbit = TlePropagator::from_tle(&tle).unwrap();
/// let estimate = orbit.motion_bounds_estimate().unwrap();
/// let iss = OrbitalAltitudeTarget::with_estimated_bounds(orbit, estimate, NullEop);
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
pub struct OrbitalAltitudeTarget<
    T,
    Eop: EopProvider = IersEop,
    F = crate::coordinates::frames::TEME,
> {
    frame: core::marker::PhantomData<F>,
    trajectory: T,
    ctx: AstroContext<DefaultEphemeris, Eop>,
    search: OrbitalSearch,
}

impl<F: affn::ReferenceFrame, T: BoundedTrajectory<F>> OrbitalAltitudeTarget<T, IersEop, F> {
    /// Create a target with the default (strict) IERS Earth orientation.
    ///
    /// Predictions fail with [`OrbitalAltitudeError::EarthOrientation`] when
    /// the active IERS table does not cover a requested epoch.
    pub fn new(trajectory: T) -> Self {
        Self::with_eop(trajectory, IersEop)
    }
}

impl<F: affn::ReferenceFrame, T: BoundedTrajectory<F>, Eop: EopProvider>
    OrbitalAltitudeTarget<T, Eop, F>
{
    /// Create a target with an explicit Earth-orientation provider, e.g.
    /// [`NullEop`](crate::astro::eop::NullEop) for UT1 ≡ UTC.
    pub fn with_eop(trajectory: T, eop: Eop) -> Self {
        let bounds = trajectory.motion_bounds();
        Self::with_assumed_bounds(trajectory, bounds, eop)
    }
}

impl<F: affn::ReferenceFrame, T: GeocentricTrajectory<F>, Eop: EopProvider>
    OrbitalAltitudeTarget<T, Eop, F>
{
    /// Use a caller-justified motion envelope. The caller must establish
    /// that it holds over each search window. Sampled consistency checks
    /// can detect some violations.
    pub fn with_assumed_bounds(trajectory: T, bounds: OrbitMotionBounds, eop: Eop) -> Self {
        Self::with_search(trajectory, eop, OrbitalSearch::Bounded(bounds))
    }

    /// Use an empirical envelope for adaptive heuristic searching.
    ///
    /// Intervals may be skipped on the basis of the estimate. A successful
    /// search can therefore miss crossings. If evaluated samples contradict
    /// the estimate, the search reports a motion-envelope violation.
    pub fn with_estimated_bounds(trajectory: T, estimate: MotionBoundsEstimate, eop: Eop) -> Self {
        Self::with_search(trajectory, eop, OrbitalSearch::Estimated(estimate))
    }

    /// Uniform heuristic search for trajectories without justified bounds.
    ///
    /// Sign changes between sampled epochs are refined to the requested time
    /// tolerance. Crossings or culminations inside one sample interval may
    /// be missed, so choose the step using the geometry and duration of
    /// interest.
    ///
    /// # Errors
    ///
    /// The step must be finite and at least 0.0864 seconds.
    pub fn heuristic(
        trajectory: T,
        eop: Eop,
        step: Seconds,
    ) -> Result<Self, InvalidOrbitalSearchStep> {
        let days = step.to::<Day>();
        if !days.value().is_finite() || days.value() < 1e-6 {
            return Err(InvalidOrbitalSearchStep);
        }
        Ok(Self::with_search(
            trajectory,
            eop,
            OrbitalSearch::Sampled(days),
        ))
    }

    fn with_search(trajectory: T, eop: Eop, search: OrbitalSearch) -> Self {
        Self {
            frame: core::marker::PhantomData,
            trajectory,
            ctx: AstroContext::from_eop(eop),
            search,
        }
    }

    /// Wrapped trajectory.
    pub fn trajectory(&self) -> &T {
        &self.trajectory
    }

    /// Conservative motion envelope in effect, if the selected mode has one.
    pub fn motion_bounds(&self) -> Option<OrbitMotionBounds> {
        match self.search {
            OrbitalSearch::Bounded(bounds) => Some(bounds),
            OrbitalSearch::Estimated(_) | OrbitalSearch::Sampled(_) => None,
        }
    }

    fn ensure_continuous(
        &self,
        window: Interval<ModifiedJulianDate>,
    ) -> Result<(), OrbitalAltitudeError<T::Error>> {
        validate_window(window)?;
        let start = crate::time::Time::<crate::time::TT>::from(window.start().to::<crate::JD>());
        let end = crate::time::Time::<crate::time::TT>::from(window.end().to::<crate::JD>());
        if start < end
            && self
                .trajectory
                .position_discontinuities()
                .into_iter()
                .any(|epoch| start <= epoch && epoch <= end)
        {
            return Err(OrbitalAltitudeError::PositionDiscontinuity);
        }
        Ok(())
    }
}

impl<T, Eop, F: affn::ReferenceFrame> OrbitalAltitudeTarget<T, Eop, F>
where
    T: GeocentricTrajectory<F>,
    Eop: EopProvider,
    (): FrameRotationProvider<F, ECEF>,
{
    /// Geometric azimuth, elevation and range from `observer`.
    ///
    /// # Errors
    ///
    /// Same as [`TryAltitudeProvider::try_altitude_at`].
    pub fn try_look_angles_at(
        &self,
        observer: &Geodetic<ECEF>,
        mjd: ModifiedJulianDate,
    ) -> Result<LookAngles, OrbitalAltitudeError<T::Error>> {
        self.sample(&SiteGeometry::new(observer), mjd)
    }

    /// Sample a condition on the complete look geometry using Sinum.
    ///
    /// The condition is evaluated once per sample. Combine elevation, range
    /// and wrapped azimuth tests here. Only transitions bracketed by the
    /// sampling grid can be refined. Short windows and tangencies can be
    /// missed. Results are half-open TT intervals. The search rejects position
    /// discontinuities and reports evaluation failures with their TT offset.
    pub fn try_look_windows(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        options: sinum::events::SearchOptions<Seconds>,
        mut condition: impl FnMut(&LookAngles) -> bool,
    ) -> Result<Vec<Interval<ModifiedJulianDate>>, LookWindowError<T::Error>> {
        use sinum::events::{find_windows, ActiveSign, SearchError};
        self.ensure_continuous(window)
            .map_err(|source| SearchError::Evaluation {
                at: Seconds::new(0.0),
                source,
            })?;
        let site = SiteGeometry::new(observer);
        let start = crate::time::Time::<crate::time::TT>::from(window.start());
        let end = crate::time::Time::<crate::time::TT>::from(window.end());
        let duration = (end - start).to::<SecondUnit>();
        let epoch = |offset: Seconds| {
            if offset == duration {
                window.end()
            } else if offset.value() == 0.0 {
                window.start()
            } else {
                (start + offset).to::<crate::MJD>()
            }
        };
        let found = find_windows(
            Seconds::new(0.0)..=duration,
            ActiveSign::NonNegative,
            options,
            |offset| {
                let angles = self.sample(&site, epoch(offset))?;
                Ok(if condition(&angles) { 1.0 } else { -1.0 })
            },
        )?;
        Ok(found
            .into_iter()
            .filter_map(|span| {
                let left = epoch(span.start);
                let right = epoch(span.end);
                (left < right).then(|| Interval::new(left, right))
            })
            .collect())
    }

    fn sample(
        &self,
        site: &SiteGeometry,
        mjd: ModifiedJulianDate,
    ) -> Result<LookAngles, OrbitalAltitudeError<T::Error>> {
        let raw = mjd.raw().value();
        if !raw.is_finite() {
            return Err(OrbitalAltitudeError::InvalidEpoch);
        }
        let jd: JulianDate = mjd.to::<crate::JD>();
        let orientation =
            strict_eop_at_tt(self.ctx.eop(), jd).map_err(OrbitalAltitudeError::EarthOrientation)?;
        let ctx = AstroContext::<DefaultEphemeris, _>::from_eop(FixedEop(orientation));
        let pos = self
            .trajectory
            .position_at(jd.into())
            .map_err(OrbitalAltitudeError::Trajectory)?
            .to_unit::<Meter>();
        let rot = frame_rotation_with::<F, ECEF, _>(jd, &ctx);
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
        let [north, east, up] =
            site.enu
                .to_horizontal([rho.x().value(), rho.y().value(), rho.z().value()]);
        let sin_el = up / range.value();
        Ok(LookAngles {
            azimuth: Radians::new(east.atan2(north)).normalize(),
            elevation: Radians::new(sin_el.clamp(-1.0, 1.0).asin()),
            range,
        })
    }

    fn search_bounds(&self, site: &SiteGeometry) -> Option<MotionBounds> {
        let (min_radius, max_radius, max_speed) = match self.search {
            OrbitalSearch::Bounded(b) => (b.min_radius(), b.max_radius(), b.max_speed()),
            OrbitalSearch::Estimated(e) => (e.min_radius(), e.max_radius(), e.max_speed()),
            OrbitalSearch::Sampled(_) => return None,
        };
        let max_radius = max_radius.to::<Meter>();
        let min_radius = min_radius.to::<Meter>();
        let max_speed: Velocity<Meter, SecondUnit> = max_speed.to::<Per<Meter, SecondUnit>>();
        let earth =
            Velocity::<Meter, SecondUnit>::new(OMEGA_EARTH_RAD_S.value() * max_radius.value());
        let min_range = Meters::new((min_radius.value() - site.radius().value()).max(0.0));
        Some(MotionBounds {
            max_relative_speed: max_speed + earth,
            min_range,
        })
    }

    fn scan(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Radians,
        opts: SearchOpts,
    ) -> Result<OrbitalCrossings, OrbitalAltitudeError<T::Error>> {
        self.ensure_continuous(window)?;
        let site = SiteGeometry::new(observer);
        let step = match self.search {
            OrbitalSearch::Sampled(step) => step,
            _ => ADAPTIVE_STEPS.0.to::<Day>(),
        };
        let eval = |t: ModifiedJulianDate| {
            self.sample(&site, t).map(|look| OrbitalSample {
                elevation: look.elevation,
                range: look.range,
            })
        };
        find_orbital_crossings(
            window,
            threshold,
            &eval,
            self.search_bounds(&site),
            OrbitalSearchConfig::new(step, opts.time_tolerance),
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

impl<T, Eop, F: affn::ReferenceFrame> TryAltitudeProvider for OrbitalAltitudeTarget<T, Eop, F>
where
    T: GeocentricTrajectory<F>,
    Eop: EopProvider,
    (): FrameRotationProvider<F, ECEF>,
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
        Some(match self.search {
            OrbitalSearch::Sampled(step) => step,
            _ => ADAPTIVE_STEPS.0.to::<Day>(),
        })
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
        self.ensure_continuous(window)?;
        let site = SiteGeometry::new(observer);
        let slot = ErrorSlot::new();
        let f = |t: ModifiedJulianDate| slot.value(self.sample(&site, t).map(|s| s.elevation));
        let step = match self.search {
            OrbitalSearch::Sampled(step) => step,
            _ => ADAPTIVE_STEPS.1.to::<Day>(),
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
    use crate::time::{ModifiedJulianDate as Mjd, Time, TT};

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

    #[derive(Debug, PartialEq, thiserror::Error)]
    #[error("epoch outside model validity")]
    struct OutsideModel;

    impl crate::trajectory::Trajectory<Position<Geocentric, EcefFrame, Kilometer>> for CircularEcef {
        type Error = OutsideModel;

        fn evaluate(
            &self,
            epoch: Time<TT>,
        ) -> Result<Position<Geocentric, EcefFrame, Kilometer>, Self::Error> {
            let t = epoch.to::<crate::MJD>().raw().value();
            if self.fail_after.is_some_and(|limit| t > limit) {
                return Err(OutsideModel);
            }
            let a = self.phase0 + self.rate * t;
            Ok(Position::new(
                Kilometers::new(self.radius_km * a.cos()),
                Kilometers::new(self.radius_km * a.sin()),
                Kilometers::new(0.0),
            ))
        }
    }

    impl BoundedTrajectory<EcefFrame> for CircularEcef {
        fn motion_bounds(&self) -> OrbitMotionBounds {
            let speed = self.radius_km * self.rate.abs() / Days::new(1.0).to::<Second>().value();
            OrbitMotionBounds::new(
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
        let target = OrbitalAltitudeTarget::with_eop(traj, NullEop);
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
        let target = OrbitalAltitudeTarget::with_eop(traj, NullEop);
        let err = target
            .try_event_above_threshold(
                &equator_site(),
                window(59_999.9, 60_000.1),
                Degrees::new(10.0),
                SearchOpts::default(),
            )
            .unwrap_err();
        assert!(matches!(
            err,
            OrbitalAltitudeError::Trajectory(OutsideModel)
        ));
        assert!(target
            .try_event_culminations(
                &equator_site(),
                window(59_999.9, 60_000.1),
                SearchOpts::default()
            )
            .is_err());
    }

    #[test]
    fn visibility_rejects_a_declared_jump_at_the_search_boundary() {
        struct PositionJump(Time<TT>);

        impl crate::trajectory::Trajectory<Position<Geocentric, ECEF, Kilometer>> for PositionJump {
            type Error = core::convert::Infallible;

            fn evaluate(
                &self,
                epoch: Time<TT>,
            ) -> Result<Position<Geocentric, ECEF, Kilometer>, Self::Error> {
                let x = if epoch < self.0 { -7_000.0 } else { 7_000.0 };
                Ok(Position::new(x, 0.0, 0.0))
            }

            fn sample_boundaries(&self) -> Vec<Time<TT>> {
                alloc::vec![self.0]
            }

            fn evaluate_on(
                &self,
                epoch: Time<TT>,
                side: crate::trajectory::EventSide,
            ) -> Result<Position<Geocentric, ECEF, Kilometer>, Self::Error> {
                if epoch == self.0 && side == crate::trajectory::EventSide::Left {
                    Ok(Position::new(-7_000.0, 0.0, 0.0))
                } else {
                    self.position_at(epoch)
                }
            }
        }

        let span = window(60_000.0, 60_001.0);
        let boundary = Time::from(span.end().to::<crate::JD>());
        let target =
            OrbitalAltitudeTarget::heuristic(PositionJump(boundary), NullEop, Seconds::new(30.0))
                .unwrap();
        let observer = equator_site();
        assert!(
            target
                .try_look_angles_at(&observer, span.end())
                .unwrap()
                .elevation
                > Radians::new(0.0)
        );
        assert!(matches!(
            target.try_event_crossings(&observer, span, Degrees::new(0.0), SearchOpts::default()),
            Err(OrbitalAltitudeError::PositionDiscontinuity)
        ));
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
        let target = OrbitalAltitudeTarget::with_assumed_bounds(
            traj,
            OrbitMotionBounds::new(
                Kilometers::new(42_000.0),
                Kilometers::new(42_300.0),
                Quantity::<KmPerSecond>::new(3.2),
            )
            .unwrap(),
            NullEop,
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
}
