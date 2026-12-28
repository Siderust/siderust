// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Event Finding Functions
//!
//! ## Scientific scope
//!
//! Computes time‑domain altitude events for a topocentric observer:
//! threshold crossings (rises/sets at any specified altitude), upper and
//! lower culminations (local extrema of *h(t)*), and time intervals where
//! the altitude stays inside a user‑defined band. The altitude function
//! itself is delegated to [`AltitudeProvider`], so accuracy and
//! validity inherit from the underlying ephemeris/star model. Atmospheric
//! refraction is not modelled here; observers wanting the standard
//! geometric horizon should pass `−0.833°`.
//!
//! ## Technical scope
//!
//! All `Interval<ModifiedJulianDate>` inputs/outputs are interpreted on the
//! TT axis. Convert UTC timestamps with
//! `tempoch::Time::<tempoch::UTC>::from_chrono(...).to::<tempoch::TT>().into()`
//! into `ModifiedJulianDate` first. Public functions: [`crossings`], [`culminations`],
//! [`altitude_ranges`], [`above_threshold`], [`below_threshold`]. A Chebyshev fit
//! locates the turning points of the altitude, and the precise altitude there
//! brackets each crossing; precision is governed by [`SearchOpts`].
//!
//! ## References
//! None.

use super::provider::AltitudeProvider;
use super::search::{InternalSearchConfig, SearchOpts, DEFAULT_SCAN_STEP, EXTREMA_SCAN_STEP};
use super::types::{CrossingDirection, CrossingEvent, CulminationEvent, CulminationKind};
use crate::astro::apparent::CorrectionPolicy;
use crate::coordinates::centers::Geodetic;
use crate::coordinates::frames::ECEF;
use crate::event::search::{extrema, intervals, periods as threshold_periods};
use crate::qtty::*;
use crate::time::{Interval, ModifiedJulianDate};
use alloc::vec::Vec;

// ---------------------------------------------------------------------------
// Internal: build altitude function from trait
// ---------------------------------------------------------------------------

/// Build an altitude function from any `AltitudeProvider`.
fn make_altitude_fn<'a, T: AltitudeProvider + ?Sized>(
    target: &'a T,
    site: &'a Geodetic<ECEF>,
    policy: CorrectionPolicy,
) -> impl Fn(ModifiedJulianDate) -> Radians + 'a {
    let site = *site;
    move |t: ModifiedJulianDate| target.altitude_at_with_policy(&site, t, policy)
}

fn scan_step_for_opts<T: AltitudeProvider + ?Sized>(
    target: &T,
    opts: &InternalSearchConfig,
) -> Days {
    super::search::resolve_scan_step(target.scan_step_hint(), opts, DEFAULT_SCAN_STEP)
}

pub(super) fn labelled_crossings_for_altitude<F>(
    window: Interval<ModifiedJulianDate>,
    step: Days,
    altitude: &F,
    threshold: Radians,
    opts: InternalSearchConfig,
) -> (Vec<intervals::LabeledCrossing>, bool)
where
    F: Fn(ModifiedJulianDate) -> Radians,
{
    let signal = |t: ModifiedJulianDate| -> f64 { altitude(t).sin() };
    let (labeled, start_above, _) = crate::event::search::crossings::find_labelled_crossings(
        window,
        step,
        &signal,
        threshold.sin(),
        opts,
    );
    (labeled, start_above)
}

pub(super) fn crossing_events_from_labelled(
    labeled: &[intervals::LabeledCrossing],
) -> Vec<CrossingEvent> {
    labeled
        .iter()
        .map(|lc| CrossingEvent {
            mjd: lc.t,
            direction: if lc.direction > 0 {
                CrossingDirection::Rising
            } else {
                CrossingDirection::Setting
            },
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Crossings
// ---------------------------------------------------------------------------

/// Find all threshold crossings of `target` altitude in the given `window`.
///
/// Returns a chronologically sorted list of [`CrossingEvent`]s.
///
/// # Arguments
/// * `target`, any body implementing [`AltitudeProvider`]
/// * `observer`, site on Earth
/// * `window`, search interval (MJD on TT axis)
/// * `threshold`, altitude threshold
/// * `opts`, search options (tolerances, scan step)
///
/// # Example
/// ```rust
/// use siderust::event::altitude::{crossings, SearchOpts};
/// use siderust::bodies::Sun;
/// use siderust::coordinates::centers::Geodetic;
/// use siderust::coordinates::frames::ECEF;
/// use siderust::time::{ModifiedJulianDate, MJD, Interval};
/// use siderust::qtty::*;
///
/// let site = Geodetic::<ECEF>::new(Degrees::new(0.0), Degrees::new(51.48), Meters::new(0.0)).unwrap();
/// let window = Interval::new(
///     siderust::ModifiedJulianDate::new(60000.0),
///     siderust::ModifiedJulianDate::new(60001.0),
/// );
/// let events = crossings(&Sun, &site, window, Degrees::new(0.0), SearchOpts::default());
/// for e in events {
///     println!("{:?} at MJD {}", e.direction, e.mjd);
/// }
/// ```
///
/// # Returns
///
/// A chronologically sorted `Vec<CrossingEvent>` containing every
/// rising/setting transit found inside `window`.
pub fn crossings<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Vec<CrossingEvent> {
    target.event_crossings(observer, window, threshold, opts)
}

pub(super) fn generic_crossings<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Vec<CrossingEvent> {
    generic_crossings_with_policy(
        target,
        observer,
        window,
        threshold,
        InternalSearchConfig::from_public_opts(opts),
        CorrectionPolicy::APPARENT,
    )
}

fn generic_crossings_with_policy<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: InternalSearchConfig,
    policy: CorrectionPolicy,
) -> Vec<CrossingEvent> {
    let f = make_altitude_fn(target, observer, policy);
    let thr_rad = threshold.to::<Radian>();
    let step = scan_step_for_opts(target, &opts);
    let (labeled, _) = labelled_crossings_for_altitude(window, step, &f, thr_rad, opts);
    crossing_events_from_labelled(&labeled)
}

// ---------------------------------------------------------------------------
// Culminations
// ---------------------------------------------------------------------------

/// Find all altitude culminations (local maxima and minima) of `target` in `window`.
///
/// Returns a chronologically sorted list of [`CulminationEvent`]s.
///
/// # Arguments
///
/// * `target`, any body implementing [`AltitudeProvider`]
/// * `observer`, geodetic observer site
/// * `window`, MJD/TT search interval
/// * `opts`, search precision (scan step + refinement tolerance)
///
/// # Returns
///
/// `Vec<CulminationEvent>` sorted by time, mixing upper (`Max`) and lower
/// (`Min`) culminations.
pub fn culminations<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    opts: SearchOpts,
) -> Vec<CulminationEvent> {
    target.event_culminations(observer, window, opts)
}

pub(super) fn generic_culminations<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    opts: SearchOpts,
) -> Vec<CulminationEvent> {
    generic_culminations_with_policy(target, observer, window, opts, CorrectionPolicy::APPARENT)
}

fn generic_culminations_with_policy<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    opts: SearchOpts,
    policy: CorrectionPolicy,
) -> Vec<CulminationEvent> {
    let f = make_altitude_fn(target, observer, policy);
    let step = target.scan_step_hint().unwrap_or(EXTREMA_SCAN_STEP);
    culminations_for_altitude(window, step, opts.time_tolerance, &f)
}

/// Closure-based culmination search shared by the infallible and fallible APIs.
pub(super) fn culminations_for_altitude<F>(
    window: Interval<ModifiedJulianDate>,
    step: Days,
    tol: Days,
    f: &F,
) -> Vec<CulminationEvent>
where
    F: Fn(ModifiedJulianDate) -> Radians,
{
    let raw: Vec<extrema::Extremum<Radian>> = extrema::find_extrema_tol(window, step, f, tol);

    raw.iter()
        .map(|ext| {
            let alt_deg = ext.value.to::<Degree>();
            CulminationEvent {
                mjd: ext.t,
                altitude: alt_deg,
                kind: match ext.kind {
                    extrema::ExtremumKind::Maximum => CulminationKind::Max,
                    extrema::ExtremumKind::Minimum => CulminationKind::Min,
                },
            }
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Altitude Ranges
// ---------------------------------------------------------------------------

/// Find all time intervals where the altitude of `target` is within
/// `[h_min, h_max]`.
///
/// Returns a sorted list of `Interval<ModifiedJulianDate>`.
///
/// # Algorithm
///
/// Uses labelled threshold crossings of `h_min` and `h_max`, then interval
/// algebra: `above(h_min) ∩ complement(above(h_max))`.
///
/// # Example
/// ```ignore
/// // Find astronomical night (Sun between -90° and -18°)
/// let nights = altitude_ranges(
///     &Sun, &site, window,
///     Degrees::new(-90.0), Degrees::new(-18.0),
///     SearchOpts::default(),
/// );
/// ```
///
/// # Arguments
///
/// * `target`, any body implementing [`AltitudeProvider`]
/// * `observer`, geodetic observer site
/// * `window`, MJD/TT search interval
/// * `h_min`, lower altitude bound (inclusive)
/// * `h_max`, upper altitude bound (inclusive)
/// * `opts`, search precision options
///
/// # Returns
///
/// Sorted, non‑overlapping `Vec<Interval<ModifiedJulianDate>>` covering the
/// time intervals where `h_min ≤ altitude(t) ≤ h_max`.
pub fn altitude_ranges<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    h_min: Degrees,
    h_max: Degrees,
    opts: SearchOpts,
) -> Vec<Interval<ModifiedJulianDate>> {
    target.event_altitude_ranges(observer, window, h_min, h_max, opts)
}

pub(super) fn generic_altitude_ranges<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    h_min: Degrees,
    h_max: Degrees,
    opts: SearchOpts,
) -> Vec<Interval<ModifiedJulianDate>> {
    generic_altitude_ranges_with_policy(
        target,
        observer,
        window,
        h_min,
        h_max,
        InternalSearchConfig::from_public_opts(opts),
        CorrectionPolicy::APPARENT,
    )
}

fn generic_altitude_ranges_with_policy<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    h_min: Degrees,
    h_max: Degrees,
    opts: InternalSearchConfig,
    policy: CorrectionPolicy,
) -> Vec<Interval<ModifiedJulianDate>> {
    let f = make_altitude_fn(target, observer, policy);
    let min_rad = h_min.to::<Radian>();
    let max_rad = h_max.to::<Radian>();
    let step = scan_step_for_opts(target, &opts);

    let (above_min, start_above_min) =
        labelled_crossings_for_altitude(window, step, &f, min_rad, opts);
    let (above_max, start_above_max) =
        labelled_crossings_for_altitude(window, step, &f, max_rad, opts);
    threshold_periods::assemble_in_range_periods(
        &above_min,
        start_above_min,
        &above_max,
        start_above_max,
        window,
    )
}

// ---------------------------------------------------------------------------
// Above/Below Threshold
// ---------------------------------------------------------------------------

/// Convenience: find periods where altitude is **above** a threshold.
///
/// Equivalent to `altitude_ranges(target, observer, window, threshold, 90°, opts)`.
///
/// # Arguments
///
/// * `target`, body implementing [`AltitudeProvider`]
/// * `observer`, geodetic site
/// * `window`, MJD/TT search interval
/// * `threshold`, altitude lower bound
/// * `opts`, search precision options
///
/// # Returns
///
/// Sorted, non‑overlapping `Vec<Interval<ModifiedJulianDate>>` covering the
/// times when `altitude(t) ≥ threshold`.
pub fn above_threshold<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Vec<Interval<ModifiedJulianDate>> {
    target.event_above_threshold(observer, window, threshold, opts)
}

pub(super) fn generic_above_threshold<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Vec<Interval<ModifiedJulianDate>> {
    generic_above_threshold_with_policy(
        target,
        observer,
        window,
        threshold,
        InternalSearchConfig::from_public_opts(opts),
        CorrectionPolicy::APPARENT,
    )
}

fn generic_above_threshold_with_policy<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: InternalSearchConfig,
    policy: CorrectionPolicy,
) -> Vec<Interval<ModifiedJulianDate>> {
    let f = make_altitude_fn(target, observer, policy);
    let thr_rad = threshold.to::<Radian>();
    let step = scan_step_for_opts(target, &opts);
    let (labeled, start_above) = labelled_crossings_for_altitude(window, step, &f, thr_rad, opts);
    threshold_periods::assemble_above_threshold_periods(&labeled, window, start_above)
}

/// Convenience: find periods where altitude is **below** a threshold.
///
/// Equivalent to complement of [`above_threshold`].
///
/// # Arguments
///
/// * `target`, body implementing [`AltitudeProvider`]
/// * `observer`, geodetic site
/// * `window`, MJD/TT search interval
/// * `threshold`, altitude upper bound
/// * `opts`, search precision options
///
/// # Returns
///
/// Sorted, non‑overlapping `Vec<Interval<ModifiedJulianDate>>` covering the
/// times inside `window` when `altitude(t) < threshold`.
pub fn below_threshold<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Vec<Interval<ModifiedJulianDate>> {
    target.event_below_threshold(observer, window, threshold, opts)
}

pub(super) fn generic_below_threshold<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Vec<Interval<ModifiedJulianDate>> {
    generic_below_threshold_with_policy(
        target,
        observer,
        window,
        threshold,
        InternalSearchConfig::from_public_opts(opts),
        CorrectionPolicy::APPARENT,
    )
}

fn generic_below_threshold_with_policy<T: AltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: InternalSearchConfig,
    policy: CorrectionPolicy,
) -> Vec<Interval<ModifiedJulianDate>> {
    let above =
        generic_above_threshold_with_policy(target, observer, window, threshold, opts, policy);
    threshold_periods::complement_threshold_periods(window, &above)
}

/// Ergonomic method-style altitude event API for every [`AltitudeProvider`].
pub trait AltitudeEventsExt: AltitudeProvider {
    /// Find periods where this target altitude is above `threshold`.
    fn above_threshold(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Vec<Interval<ModifiedJulianDate>> {
        above_threshold(self, observer, window, threshold, opts)
    }

    /// Find periods where this target altitude is below `threshold`.
    fn below_threshold(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Vec<Interval<ModifiedJulianDate>> {
        below_threshold(self, observer, window, threshold, opts)
    }

    /// Find periods where this target altitude lies within `[h_min, h_max]`.
    fn altitude_ranges(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        h_min: Degrees,
        h_max: Degrees,
        opts: SearchOpts,
    ) -> Vec<Interval<ModifiedJulianDate>> {
        altitude_ranges(self, observer, window, h_min, h_max, opts)
    }

    /// Find altitude threshold crossings for this target.
    fn crossings(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Vec<CrossingEvent> {
        crossings(self, observer, window, threshold, opts)
    }

    /// Find altitude culminations for this target.
    fn culminations(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        opts: SearchOpts,
    ) -> Vec<CulminationEvent> {
        culminations(self, observer, window, opts)
    }
}

impl<T: AltitudeProvider + ?Sized> AltitudeEventsExt for T {}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bodies::solar_system::{Moon, Sun};
    use crate::time::complement_within;
    use chrono::{TimeZone, Utc};

    fn greenwich() -> Geodetic<ECEF> {
        Geodetic::<ECEF>::new(
            Degrees::new(0.0),
            Degrees::new(51.4769),
            Quantity::<Meter>::new(0.0),
        )
        .expect("valid geodetic coordinates")
    }

    fn roque_like() -> Geodetic<ECEF> {
        Geodetic::<ECEF>::new(
            Degrees::new(-17.892),
            Degrees::new(28.762),
            Quantity::<Meter>::new(2396.0),
        )
        .expect("valid geodetic coordinates")
    }

    fn cta_s() -> Geodetic<ECEF> {
        Geodetic::<ECEF>::new(
            Degrees::new(-70.406944),
            Degrees::new(-24.627222),
            Quantity::<Meter>::new(2100.0),
        )
        .expect("valid geodetic coordinates")
    }

    fn polar_summer() -> Geodetic<ECEF> {
        Geodetic::<ECEF>::new(
            Degrees::new(0.0),
            Degrees::new(89.0),
            Quantity::<Meter>::new(0.0),
        )
        .expect("valid geodetic coordinates")
    }

    fn utc_datetime_as_tt_mjd(
        year: i32,
        month: u32,
        day: u32,
        hour: u32,
        minute: u32,
        second: u32,
    ) -> ModifiedJulianDate {
        ModifiedJulianDate::from(
            Utc.with_ymd_and_hms(year, month, day, hour, minute, second)
                .single()
                .unwrap(),
        )
    }

    fn assert_periods_close(
        actual: &[Interval<ModifiedJulianDate>],
        expected: &[Interval<ModifiedJulianDate>],
    ) {
        assert_eq!(
            actual.len(),
            expected.len(),
            "actual={actual:?} expected={expected:?}"
        );
        for (actual, expected) in actual.iter().zip(expected.iter()) {
            assert!(
                (actual.start().raw() - expected.start().raw()).abs() < Days::new(1e-6),
                "start mismatch: actual={actual:?} expected={expected:?}"
            );
            assert!(
                (actual.end().raw() - expected.end().raw()).abs() < Days::new(1e-6),
                "end mismatch: actual={actual:?} expected={expected:?}"
            );
        }
    }

    fn assert_solar_threshold_identities(
        site: Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
    ) {
        let above = above_threshold(&Sun, &site, window, threshold, SearchOpts::default());
        let below = below_threshold(&Sun, &site, window, threshold, SearchOpts::default());
        let complement = complement_within(window, &above);
        assert_periods_close(&below, &complement);

        let below_as_range = altitude_ranges(
            &Sun,
            &site,
            window,
            Degrees::new(-90.0),
            threshold,
            SearchOpts::default(),
        );
        assert_periods_close(&below_as_range, &below);

        let above_as_range = altitude_ranges(
            &Sun,
            &site,
            window,
            threshold,
            Degrees::new(90.0),
            SearchOpts::default(),
        );
        assert_periods_close(&above_as_range, &above);
    }

    #[test]
    fn crossings_finds_sun_rise_set() {
        let site = greenwich();
        let mjd_start = crate::time::ModifiedJulianDate::new(60000.0);
        let mjd_end = crate::time::ModifiedJulianDate::new(60001.0);
        let window = Interval::new(mjd_start, mjd_end);

        let events = crossings(
            &Sun,
            &site,
            window,
            Degrees::new(0.0),
            SearchOpts::default(),
        );

        // In a normal 24h window at ~51°N, expect 1 rise + 1 set
        assert!(!events.is_empty(), "should find crossings");
        let rises = events
            .iter()
            .filter(|e| e.direction == CrossingDirection::Rising)
            .count();
        let sets = events
            .iter()
            .filter(|e| e.direction == CrossingDirection::Setting)
            .count();
        assert!(
            rises >= 1 || sets >= 1,
            "should find at least one rise or set"
        );
    }

    #[test]
    fn culminations_finds_sun_extrema() {
        let site = greenwich();
        let mjd_start = crate::time::ModifiedJulianDate::new(60000.0);
        let mjd_end = crate::time::ModifiedJulianDate::new(60001.0);
        let window = Interval::new(mjd_start, mjd_end);

        let culms = culminations(&Sun, &site, window, SearchOpts::default());

        // Expect upper and lower culmination in 24h
        assert!(!culms.is_empty(), "should find culminations");
        let maxima = culms
            .iter()
            .filter(|c| c.kind == CulminationKind::Max)
            .count();
        let minima = culms
            .iter()
            .filter(|c| c.kind == CulminationKind::Min)
            .count();
        assert!(maxima >= 1, "should find at least one upper culmination");
        assert!(minima >= 1, "should find at least one lower culmination");
    }

    #[test]
    fn above_threshold_sun_day_periods() {
        let site = greenwich();
        let mjd_start = crate::time::ModifiedJulianDate::new(60000.0);
        let mjd_end = crate::time::ModifiedJulianDate::new(60007.0);
        let window = Interval::new(mjd_start, mjd_end);

        let days = above_threshold(
            &Sun,
            &site,
            window,
            Degrees::new(0.0),
            SearchOpts::default(),
        );

        assert!(!days.is_empty(), "should find daytime periods in 7 days");
        for p in &days {
            assert!(p.length() > Days::new(0.0));
            assert!(p.length() < Days::new(1.0), "each day period < 24h");
        }
    }

    #[test]
    fn below_threshold_sun_night_periods() {
        let site = greenwich();
        let mjd_start = crate::time::ModifiedJulianDate::new(60000.0);
        let mjd_end = crate::time::ModifiedJulianDate::new(60007.0);
        let window = Interval::new(mjd_start, mjd_end);

        let nights = below_threshold(
            &Sun,
            &site,
            window,
            Degrees::new(-18.0), // astronomical twilight
            SearchOpts::default(),
        );

        assert!(!nights.is_empty(), "should find night periods");
    }

    #[test]
    fn public_sun_below_threshold_matches_solar_specialization() {
        let site = greenwich();
        let window = Interval::new(
            crate::time::ModifiedJulianDate::new(60000.0),
            crate::time::ModifiedJulianDate::new(60031.0),
        );

        let below = below_threshold(
            &Sun,
            &site,
            window,
            Degrees::new(-18.0),
            SearchOpts::default(),
        );
        let specialized = crate::event::solar::solar_below_threshold_impl(
            site,
            window,
            Degrees::new(-18.0),
            InternalSearchConfig::default(),
        );

        assert_eq!(below.len(), specialized.len());
        for (actual, expected) in below.iter().zip(specialized.iter()) {
            assert!((actual.start().raw() - expected.start().raw()).abs() < Days::new(1e-6));
            assert!((actual.end().raw() - expected.end().raw()).abs() < Days::new(1e-6));
        }
    }

    #[test]
    fn altitude_ranges_twilight_band() {
        let site = greenwich();
        let mjd_start = crate::time::ModifiedJulianDate::new(60000.0);
        let mjd_end = crate::time::ModifiedJulianDate::new(60002.0);
        let window = Interval::new(mjd_start, mjd_end);

        let twilight = altitude_ranges(
            &Sun,
            &site,
            window,
            Degrees::new(-18.0),
            Degrees::new(-12.0),
            SearchOpts::default(),
        );

        // Should find nautical-to-astronomical twilight bands
        assert!(!twilight.is_empty(), "should find twilight bands");
    }

    #[test]
    fn threshold_period_identities_hold_for_solar_sites() {
        let threshold = Degrees::new(-18.0);
        let standard_window = Interval::new(
            utc_datetime_as_tt_mjd(2026, 1, 1, 0, 0, 0),
            utc_datetime_as_tt_mjd(2026, 1, 8, 0, 0, 0),
        );
        let cta_s_window = Interval::new(
            utc_datetime_as_tt_mjd(2025, 1, 1, 12, 0, 0),
            utc_datetime_as_tt_mjd(2025, 1, 8, 12, 0, 0),
        );
        let polar_window = Interval::new(
            utc_datetime_as_tt_mjd(2026, 6, 20, 0, 0, 0),
            utc_datetime_as_tt_mjd(2026, 6, 23, 0, 0, 0),
        );

        assert_solar_threshold_identities(greenwich(), standard_window, threshold);
        assert_solar_threshold_identities(roque_like(), standard_window, threshold);
        assert_solar_threshold_identities(cta_s(), cta_s_window, threshold);
        assert_solar_threshold_identities(polar_summer(), polar_window, threshold);
    }

    #[test]
    fn moon_above_horizon_7_days() {
        let site = greenwich();
        let mjd_start = crate::time::ModifiedJulianDate::new(60000.0);
        let mjd_end = crate::time::ModifiedJulianDate::new(60007.0);
        let window = Interval::new(mjd_start, mjd_end);

        let periods = above_threshold(
            &Moon,
            &site,
            window,
            Degrees::new(0.0),
            SearchOpts::default(),
        );

        assert!(
            !periods.is_empty(),
            "should find moon-up periods over 7 days"
        );
    }
}
