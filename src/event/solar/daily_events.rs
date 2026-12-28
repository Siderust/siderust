// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Threshold crossings of the solar altitude.
//!
//! The Sun is highest near noon and lowest near midnight, and its altitude
//! changes in one direction in between. The search evaluates the precise
//! altitude at these culminations and at the ends of the window. Two consecutive
//! values on different sides of a threshold bracket exactly one crossing.
//!
//! A compact solar model gives the time of each culmination to a few seconds.
//! Where the altitude there is close to a threshold, that is not enough to decide
//! the side, so the turning point is located with the precise altitude.

use crate::astro::earth_rotation::gmst_from_tt;
use crate::coordinates::centers::Geodetic;
use crate::coordinates::frames::ECEF;
use crate::event::altitude::search::{InternalSearchConfig, DIURNAL_CHEBY_SCAN_STEP};
use crate::event::altitude::{CrossingDirection, CrossingEvent};
use crate::event::search::crossings::{
    clamp_crossings, crossing_between, find_labelled_crossings, CrossingEstimate, Sample,
};
use crate::event::search::extrema;
use crate::event::search::intervals::LabeledCrossing;
use crate::qtty::*;
use crate::time::{Interval, ModifiedJulianDate};
use alloc::vec;
use alloc::vec::Vec;
use core::cell::Cell;
use core::f64::consts::{PI, TAU};

use super::altitude::sun_altitude_rad;

/// Distance to a threshold, in units of sin(altitude), below which a culmination
/// is located with the precise altitude.
///
/// The declination drifts by up to 0.4° a day, so the altitude turns some time
/// before or after the transit. The two values differ by less than 7e-4 at every
/// latitude where the altitude still turns, which is up to about 89.9°. Closer to
/// the poles the altitude only rises or only sets for days, and the sample at the
/// transit is one more point of that slope.
const GRAZE_EPS: f64 = 1e-3;

/// Time tolerance of a turning point located with the precise altitude.
const TURNING_POINT_TOLERANCE: Days = Seconds::new(0.1).to_const::<Day>();

/// Runtime counters for the solar search (tests/benches only).
#[doc(hidden)]
#[cfg_attr(not(feature = "bench-internals"), allow(unreachable_pub))]
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct SolarDailyDiagnostics {
    /// Culminations located with the precise altitude.
    pub grazing_culminations: usize,
    /// Precise altitude evaluations.
    pub precise_evaluations: usize,
}

/// Find labelled threshold crossings for several thresholds in one pass.
///
/// The directions of each list alternate.
pub(crate) fn solar_daily_crossings_for_thresholds_impl(
    site: Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    thresholds: &[Degrees],
    opts: InternalSearchConfig,
) -> (Vec<Vec<LabeledCrossing>>, SolarDailyDiagnostics) {
    if window.end() <= window.start() {
        return (
            vec![Vec::new(); thresholds.len()],
            SolarDailyDiagnostics::default(),
        );
    }
    let evaluations = Cell::new(0);
    let altitude = |t: ModifiedJulianDate| {
        evaluations.set(evaluations.get() + 1);
        sun_altitude_rad(t, &site)
    };
    let signal = |t: ModifiedJulianDate| altitude(t).sin();
    let threshold_sins: Vec<f64> = thresholds
        .iter()
        .map(|threshold| threshold.to::<Radian>().sin())
        .collect();

    let mut grazing_culminations = 0;
    let crossings = if opts.uses_scan_baseline() || opts.generic_solar_engine {
        let generic = |&sin: &f64| {
            find_labelled_crossings(window, DIURNAL_CHEBY_SCAN_STEP, &signal, sin, opts).0
        };
        threshold_sins.iter().map(generic).collect()
    } else {
        let culminations = culminations(site, window);
        let turning = turning_points(window, &culminations, &threshold_sins, &altitude);
        grazing_culminations = turning.grazing;
        let between_culminations = |&sin: &f64| {
            let samples: Vec<Sample> = turning
                .values
                .iter()
                .map(|&(days, value)| Sample {
                    days,
                    residual: value - sin,
                })
                .collect();
            let mut crossings: Vec<LabeledCrossing> = samples
                .windows(2)
                .filter_map(|pair| {
                    crossing_between(
                        pair[0],
                        pair[1],
                        || cosine_estimate(&culminations, pair[0], pair[1]),
                        |days| signal(ModifiedJulianDate::new(days)) - sin,
                        opts.time_tolerance,
                    )
                })
                .collect();
            clamp_crossings(&mut crossings, window);
            crossings
        };
        threshold_sins.iter().map(between_culminations).collect()
    };
    let diagnostics = SolarDailyDiagnostics {
        grazing_culminations,
        precise_evaluations: evaluations.get(),
    };
    (crossings, diagnostics)
}

/// Find labelled threshold crossings of the solar altitude.
pub(crate) fn solar_daily_crossings_impl(
    site: Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: InternalSearchConfig,
) -> (Vec<LabeledCrossing>, SolarDailyDiagnostics) {
    let (mut crossings, diagnostics) =
        solar_daily_crossings_for_thresholds_impl(site, window, &[threshold], opts);
    (crossings.swap_remove(0), diagnostics)
}

/// Public crossing events wrapper around the solar search.
pub(crate) fn solar_daily_crossing_events_impl(
    site: Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: InternalSearchConfig,
) -> Vec<CrossingEvent> {
    let (labelled, _) = solar_daily_crossings_impl(site, window, threshold, opts);
    labelled
        .into_iter()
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

/// Precise sin(altitude) at the ends of a window and at its turning points.
struct TurningPoints {
    /// Time in days and sin(altitude), in order.
    values: Vec<(f64, f64)>,
    /// Culminations located with the precise altitude.
    grazing: usize,
}

fn turning_points(
    window: Interval<ModifiedJulianDate>,
    culminations: &[f64],
    threshold_sins: &[f64],
    altitude: &impl Fn(ModifiedJulianDate) -> Radians,
) -> TurningPoints {
    let sample = |days: f64| (days, altitude(ModifiedJulianDate::new(days)).sin());
    let (start, end) = (window.start().raw().value(), window.end().raw().value());
    let mut values = vec![sample(start)];
    let mut grazing = 0;
    for (index, near) in culminations.windows(3).enumerate() {
        // The altitude turns once between the middles of two half days.
        let lo = midpoint(near[0], near[1]).max(start);
        let hi = midpoint(near[1], near[2]).min(end);
        if lo >= hi {
            continue;
        }
        let (mut days, mut value) = sample(near[1].clamp(lo, hi));
        if threshold_sins
            .iter()
            .any(|sin| (value - sin).abs() < GRAZE_EPS)
        {
            grazing += 1;
            let bracket = Interval::new(ModifiedJulianDate::new(lo), ModifiedJulianDate::new(hi));
            // The list starts at an upper culmination.
            let (turn, extreme) = if index % 2 == 0 {
                extrema::minimize_tol(bracket, altitude, TURNING_POINT_TOLERANCE)
            } else {
                extrema::maximize_tol(bracket, altitude, TURNING_POINT_TOLERANCE)
            };
            (days, value) = (turn.raw().value(), extreme.sin());
        }
        values.push((days, value));
    }
    values.push(sample(end));
    TurningPoints { values, grazing }
}

/// Culminations around a window, in days: upper and lower ones in turn.
///
/// The first and the last one are upper, more than a quarter of a day outside the
/// window. Each upper one is found from the one before it, so none is missed or
/// repeated. A lower one is half-way between its neighbours.
fn culminations(site: Geodetic<ECEF>, window: Interval<ModifiedJulianDate>) -> Vec<f64> {
    let (start, end) = (window.start().raw().value(), window.end().raw().value());
    let mut upper = nearest_transit(site, start - 0.8);
    let mut culminations = vec![upper];
    while upper < end + 0.3 {
        let next = nearest_transit(site, upper + 1.0);
        culminations.extend([midpoint(upper, next), next]);
        upper = next;
    }
    culminations
}

/// Transit of the Sun nearest to an instant, from a compact solar model.
///
/// The model has the largest terms of the equation of the centre (Meeus,
/// *Astronomical Algorithms*, ch. 25) and a mean obliquity.
fn nearest_transit(site: Geodetic<ECEF>, days: f64) -> f64 {
    let t = ModifiedJulianDate::new(days);
    let n = days - crate::J2000.to::<crate::MJD>().raw().value();
    let anomaly = (357.529_11 + 0.985_600_28 * n).to_radians();
    let longitude = (280.466_46
        + 0.985_647_36 * n
        + 1.914_602 * anomaly.sin()
        + 0.019_993 * (2.0 * anomaly).sin()
        + 0.000_289 * (3.0 * anomaly).sin())
    .to_radians();
    let obliquity = (23.439_291 - 0.000_000_36 * n).to_radians();
    let right_ascension = (obliquity.cos() * longitude.sin()).atan2(longitude.cos());

    let sidereal_time =
        gmst_from_tt(t.to::<crate::JD>()).value() + site.longitude().to::<Radian>().value();
    let turns = (sidereal_time - right_ascension) / TAU;
    days - (turns - turns.round())
}

/// Time and slope of a crossing if the altitude followed a cosine between the
/// culminations before and after it.
fn cosine_estimate(culminations: &[f64], left: Sample, right: Sample) -> CrossingEstimate {
    let next = culminations
        .partition_point(|&t| t <= midpoint(left.days, right.days))
        .clamp(1, culminations.len() - 1);
    let from = culminations[next - 1];
    let half_day = culminations[next] - from;
    let cosine = |days: f64| (PI * ((days - from) / half_day).clamp(0.0, 1.0)).cos();
    let (first, last) = (cosine(left.days), cosine(right.days));
    let amplitude = (right.residual - left.residual) / (last - first);
    let phase = (first - left.residual / amplitude).clamp(-1.0, 1.0).acos();
    CrossingEstimate {
        days: from + half_day * phase / PI,
        slope: -amplitude * phase.sin() * PI / half_day,
    }
}

#[inline]
fn midpoint(a: f64, b: f64) -> f64 {
    a + 0.5 * (b - a)
}

/// Batch crossing helper for the standard set of twilight thresholds.
///
/// Returns one sorted `Vec<LabeledCrossing>` per threshold, computed in one pass.
/// Intended for benchmarks and diagnostic callers only; not part of the public API.
#[cfg(feature = "bench-internals")]
pub(crate) fn solar_twilight_profile_impl(
    site: Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    thresholds: &[Degrees],
    opts: InternalSearchConfig,
) -> Vec<Vec<LabeledCrossing>> {
    solar_daily_crossings_for_thresholds_impl(site, window, thresholds, opts).0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::event::search::intervals;
    use chrono::{TimeZone, Utc};

    fn greenwich() -> Geodetic<ECEF> {
        Geodetic::<ECEF>::new(Degrees::new(0.0), Degrees::new(51.4769), Meters::new(0.0))
            .expect("valid geodetic coordinates")
    }

    fn roque() -> Geodetic<ECEF> {
        Geodetic::<ECEF>::new(
            Degrees::new(-17.892),
            Degrees::new(28.762),
            Meters::new(2396.0),
        )
        .expect("valid geodetic coordinates")
    }

    fn cta_s() -> Geodetic<ECEF> {
        Geodetic::<ECEF>::new(
            Degrees::new(-70.406944),
            Degrees::new(-24.627222),
            Meters::new(2100.0),
        )
        .expect("valid geodetic coordinates")
    }

    fn utc_window(days: u32) -> Interval<ModifiedJulianDate> {
        let start = Utc.with_ymd_and_hms(2026, 1, 1, 0, 0, 0).single().unwrap();
        let end = start + chrono::Duration::days(days as i64);
        Interval::new(
            ModifiedJulianDate::from(start),
            ModifiedJulianDate::from(end),
        )
    }

    fn utc_datetime_window(
        start: (i32, u32, u32, u32, u32, u32),
        end: (i32, u32, u32, u32, u32, u32),
    ) -> Interval<ModifiedJulianDate> {
        Interval::new(
            ModifiedJulianDate::from(
                Utc.with_ymd_and_hms(start.0, start.1, start.2, start.3, start.4, start.5)
                    .single()
                    .unwrap(),
            ),
            ModifiedJulianDate::from(
                Utc.with_ymd_and_hms(end.0, end.1, end.2, end.3, end.4, end.5)
                    .single()
                    .unwrap(),
            ),
        )
    }

    fn scan_labelled(
        site: Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
    ) -> Vec<LabeledCrossing> {
        let scan_step = DIURNAL_CHEBY_SCAN_STEP;
        let thr = threshold.to::<Radian>();
        let f = |t: ModifiedJulianDate| sun_altitude_rad(t, &site);
        let mut crossings_t = intervals::find_crossings(window, scan_step, &f, thr);
        intervals::label_crossings(&mut crossings_t, &f, thr)
    }

    fn assert_labelled_close(
        actual: &[LabeledCrossing],
        expected: &[LabeledCrossing],
        threshold: &str,
    ) {
        assert_eq!(
            actual.len(),
            expected.len(),
            "{threshold}: actual={actual:?} expected={expected:?}"
        );
        for (a, e) in actual.iter().zip(expected.iter()) {
            assert!(
                (a.t.raw() - e.t.raw()).abs() < Minutes::new(2.0).to::<Day>(),
                "{threshold}: time mismatch {a:?} vs {e:?}"
            );
            assert_eq!(
                a.direction.signum(),
                e.direction.signum(),
                "{threshold}: direction mismatch {a:?} vs {e:?}"
            );
        }
    }

    // -----------------------------------------------------------------------
    // Direction correctness tests
    // -----------------------------------------------------------------------

    #[test]
    fn crossing_directions_are_correct_for_all_thresholds() {
        let site = greenwich();
        let window = utc_window(7);
        for threshold in [0.0_f64, -6.0, -12.0, -18.0] {
            let thr = Degrees::new(threshold);
            let (crossings, _) =
                solar_daily_crossings_impl(site, window, thr, InternalSearchConfig::default());
            let scan_ref = scan_labelled(site, window, thr);
            assert_eq!(
                crossings.len(),
                scan_ref.len(),
                "threshold {threshold}: count mismatch"
            );
            for (a, e) in crossings.iter().zip(scan_ref.iter()) {
                assert_eq!(
                    a.direction.signum(),
                    e.direction.signum(),
                    "threshold {threshold}: direction mismatch at {:?}",
                    a.t
                );
            }
        }
    }

    #[test]
    fn crossing_directions_correct_for_partial_windows() {
        let site = greenwich();
        let day = utc_window(1);
        let scan = scan_labelled(site, day, Degrees::new(0.0));
        let sunrise = scan.iter().find(|c| c.direction > 0).expect("sunrise").t;
        let sunset = scan.iter().find(|c| c.direction < 0).expect("sunset").t;

        // Partial window spanning sunrise only
        let window_rise = Interval::new(
            sunrise - Minutes::new(20.0).to::<Day>(),
            sunrise + Minutes::new(20.0).to::<Day>(),
        );
        let (rise_only, _) = solar_daily_crossings_impl(
            site,
            window_rise,
            Degrees::new(0.0),
            InternalSearchConfig::default(),
        );
        assert_eq!(rise_only.len(), 1, "expected exactly one crossing");
        assert!(rise_only[0].direction > 0, "expected rising direction");

        // Partial window spanning sunset only
        let window_set = Interval::new(
            sunset - Minutes::new(20.0).to::<Day>(),
            sunset + Minutes::new(20.0).to::<Day>(),
        );
        let (set_only, _) = solar_daily_crossings_impl(
            site,
            window_set,
            Degrees::new(0.0),
            InternalSearchConfig::default(),
        );
        assert_eq!(set_only.len(), 1, "expected exactly one crossing");
        assert!(set_only[0].direction < 0, "expected setting direction");
    }

    #[test]
    fn a_month_of_nights_needs_few_precise_evaluations() {
        let (crossings, diagnostics) = solar_daily_crossings_impl(
            roque(),
            utc_window(30),
            Degrees::new(-18.0),
            InternalSearchConfig::default(),
        );
        assert_eq!(crossings.len(), 60);
        assert_eq!(diagnostics.grazing_culminations, 0);
        // Two culminations a day and about three evaluations per crossing.
        assert!(diagnostics.precise_evaluations < 260, "{diagnostics:?}");
    }

    fn assert_narrow_window_keeps_crossing(
        site: Geodetic<ECEF>,
        wide_window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        direction: CrossingDirection,
    ) {
        let baseline = crate::event::solar::solar_crossings_impl(
            site,
            wide_window,
            threshold,
            InternalSearchConfig::scan_brent_baseline_config(
                crate::event::altitude::SearchOpts::default(),
            ),
        );
        let root = baseline
            .iter()
            .find(|event| event.direction == direction)
            .unwrap_or_else(|| panic!("missing {direction:?} crossing for {threshold:?}"))
            .mjd;

        for half_width in [
            Seconds::new(5.0).to::<Day>(),
            Seconds::new(30.0).to::<Day>(),
            Minutes::new(2.0).to::<Day>(),
        ] {
            let narrow = Interval::new(root - half_width, root + half_width);
            let events = crate::event::solar::solar_crossings_impl(
                site,
                narrow,
                threshold,
                InternalSearchConfig::default(),
            );
            assert_eq!(
                events.len(),
                1,
                "expected one crossing for {threshold:?} {direction:?} in {narrow:?}, got {events:?}"
            );
            assert_eq!(events[0].direction, direction);
            assert!(
                events[0].mjd >= narrow.start() && events[0].mjd <= narrow.end(),
                "root outside narrow window: {:?} not in {:?}",
                events[0],
                narrow
            );
            assert!(
                (events[0].mjd.raw() - root.raw()).abs() < Seconds::new(1.0).to::<Day>(),
                "narrow-window root drifted: {:?} vs {:?}",
                events[0].mjd,
                root
            );
        }
    }

    #[test]
    fn solar_predictor_refines_near_window_candidates_before_filtering() {
        let sites = [greenwich(), cta_s(), roque()];
        let thresholds = [Degrees::new(0.0), Degrees::new(-18.0)];
        let wide_window = utc_window(7);

        for site in sites {
            for threshold in thresholds {
                for direction in [CrossingDirection::Rising, CrossingDirection::Setting] {
                    assert_narrow_window_keeps_crossing(site, wide_window, threshold, direction);
                }
            }
        }
    }

    // -----------------------------------------------------------------------
    // Existing batch test
    // -----------------------------------------------------------------------

    #[test]
    fn solar_daily_batch_returns_one_result_per_threshold() {
        let site = greenwich();
        let window = utc_window(7);
        let thresholds = [
            Degrees::new(0.0),
            Degrees::new(-6.0),
            Degrees::new(-12.0),
            Degrees::new(-18.0),
        ];
        let (batch, _) = solar_daily_crossings_for_thresholds_impl(
            site,
            window,
            &thresholds,
            InternalSearchConfig::default(),
        );
        assert_eq!(batch.len(), thresholds.len());
        for (crossings, &thr) in batch.iter().zip(thresholds.iter()) {
            let (single, _) =
                solar_daily_crossings_impl(site, window, thr, InternalSearchConfig::default());
            assert_labelled_close(crossings, &single, &format!("threshold {}", thr.value()));
            for pair in crossings.windows(2) {
                assert!(
                    pair[0].t <= pair[1].t,
                    "unsorted batch crossings: {crossings:?}"
                );
            }
        }
    }

    #[test]
    fn horizon_crossings_are_found() {
        let site = greenwich();
        let window = utc_window(1);
        let (labelled, diag) = solar_daily_crossings_impl(
            site,
            window,
            Degrees::new(0.0),
            InternalSearchConfig::default(),
        );
        assert!(labelled.len() >= 2, "expected rise and set: {labelled:?}");
        assert!(diag.precise_evaluations < 20, "too many evals: {diag:?}");
    }

    #[test]
    fn a_week_matches_the_scan_baseline() {
        let site = greenwich();
        let window = utc_window(7);
        for threshold in [0.0, -6.0, -12.0, -18.0] {
            let thr = Degrees::new(threshold);
            let (daily, _) =
                solar_daily_crossings_impl(site, window, thr, InternalSearchConfig::default());
            let scan = scan_labelled(site, window, thr);
            assert_labelled_close(&daily, &scan, &format!("threshold {threshold}"));
        }
    }

    #[test]
    fn cta_s_daily_crossings_match_scan_baseline_2025() {
        let site = cta_s();
        let window = utc_datetime_window((2025, 1, 1, 12, 0, 0), (2025, 7, 31, 12, 0, 0));
        let threshold = Degrees::new(-18.0);

        let (daily, diag) =
            solar_daily_crossings_impl(site, window, threshold, InternalSearchConfig::default());
        let scan = scan_labelled(site, window, threshold);

        assert_labelled_close(&daily, &scan, "CTA-S -18 deg 2025");
        assert!(
            daily.len() > 360,
            "expected many twilight crossings for CTA-S Jan-Jul 2025, got {} with diag={diag:?}",
            daily.len()
        );
    }

    #[test]
    fn transits_are_within_seconds_of_the_highest_sun() {
        for longitude in [-179.9, -70.4, 0.0, 120.0, 180.0] {
            let site = Geodetic::<ECEF>::new(
                Degrees::new(longitude),
                Degrees::new(10.0),
                Meters::new(0.0),
            )
            .unwrap();
            for days in [38_000.2, 46_066.6, 52_000.0, 61_041.4, 63_000.9] {
                let transit = nearest_transit(site, nearest_transit(site, days));
                let around = Interval::new(
                    ModifiedJulianDate::new(transit - 0.1),
                    ModifiedJulianDate::new(transit + 0.1),
                );
                let altitude = |t: ModifiedJulianDate| sun_altitude_rad(t, &site);
                let (highest, _) = extrema::maximize_tol(around, &altitude, Days::new(1e-6));
                let offset = Days::new(highest.raw().value() - transit);
                assert!(
                    offset.abs() < Seconds::new(15.0).to::<Day>(),
                    "{offset} at longitude {longitude}, day {days}"
                );
            }
        }
    }

    #[test]
    fn a_night_as_short_as_one_minute_is_found() {
        for latitude in [-89.5, -66.0, 10.0, 47.0, 80.0] {
            let site = Geodetic::<ECEF>::new(
                Degrees::new(100.0),
                Degrees::new(latitude),
                Meters::new(0.0),
            )
            .unwrap();
            let noon = nearest_transit(site, 58_000.0);
            let day = Interval::new(
                ModifiedJulianDate::new(noon),
                ModifiedJulianDate::new(noon + 1.0),
            );
            let altitude = |t: ModifiedJulianDate| sun_altitude_rad(t, &site);
            let (_, lowest) = extrema::minimize_tol(day, &altitude, TURNING_POINT_TOLERANCE);

            for (margin, expected) in [(1e-6, 2), (-1e-6, 0)] {
                let (crossings, diagnostics) = solar_daily_crossings_impl(
                    site,
                    day,
                    (lowest + Radians::new(margin)).to::<Degree>(),
                    InternalSearchConfig::default(),
                );
                assert_eq!(crossings.len(), expected, "latitude {latitude}, {margin}");
                assert_eq!(diagnostics.grazing_culminations, 1);
            }
        }
    }

    #[test]
    fn partial_window_before_sunrise_matches_scan() {
        let site = greenwich();
        let day = utc_window(1);
        let scan = scan_labelled(site, day, Degrees::new(0.0));
        let sunrise = scan.iter().find(|c| c.direction > 0).expect("sunrise").t;
        let window = Interval::new(
            sunrise - Minutes::new(10.0).to::<Day>(),
            sunrise + Minutes::new(30.0).to::<Day>(),
        );
        let (daily, _) = solar_daily_crossings_impl(
            site,
            window,
            Degrees::new(0.0),
            InternalSearchConfig::default(),
        );
        let expected = scan_labelled(site, window, Degrees::new(0.0));
        assert_labelled_close(&daily, &expected, "partial before sunrise");
    }

    #[test]
    fn partial_window_after_sunset_matches_scan() {
        let site = greenwich();
        let day = utc_window(1);
        let scan = scan_labelled(site, day, Degrees::new(0.0));
        let sunset = scan.iter().find(|c| c.direction < 0).expect("sunset").t;
        let window = Interval::new(
            sunset - Minutes::new(30.0).to::<Day>(),
            sunset + Minutes::new(10.0).to::<Day>(),
        );
        let (daily, _) = solar_daily_crossings_impl(
            site,
            window,
            Degrees::new(0.0),
            InternalSearchConfig::default(),
        );
        let expected = scan_labelled(site, window, Degrees::new(0.0));
        assert_labelled_close(&daily, &expected, "partial after sunset");
    }

    #[test]
    fn polar_summer_always_above_twilight() {
        let site =
            Geodetic::<ECEF>::new(Degrees::new(0.0), Degrees::new(80.0), Meters::new(0.0)).unwrap();
        let window = Interval::new(
            ModifiedJulianDate::from(Utc.with_ymd_and_hms(2026, 6, 20, 0, 0, 0).single().unwrap()),
            ModifiedJulianDate::from(Utc.with_ymd_and_hms(2026, 6, 27, 0, 0, 0).single().unwrap()),
        );
        let (daily, _) = solar_daily_crossings_impl(
            site,
            window,
            Degrees::new(-18.0),
            InternalSearchConfig::default(),
        );
        assert!(daily.is_empty());
    }
}
