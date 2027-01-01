// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Ground-station visibility of TLE-backed satellites (issue #148).
//!
//! Window counts, AOS/LOS epochs and maximum elevations are validated against
//! an independent Skyfield/sgp4 reference
//! (`siderust-py` `scripts/validation/satellite_visibility_skyfield.py`) generated with
//! matched conventions:
//!
//! * identical TLEs, WGS-72/AFSPC SGP4,
//! * geometric elevation (no refraction) above the WGS-84 ellipsoid,
//! * UT1 = UTC and zero polar motion, i.e. `siderust::astro::eop::NullEop`.
//!
//! The comparison tolerances below cover *numerical and reduction-model*
//! differences only (TEME→ECEF reduction, nutation model, root refinement);
//! they say nothing about the accuracy of the orbit prediction itself, which is
//! limited by the TLE (typically km-level at epoch and growing with age).

use siderust::astro::eop::{IersEop, NullEop};
use siderust::astro::sgp4::TlePropagator;
use siderust::coordinates::centers::Geodetic;
use siderust::coordinates::frames::ECEF;
use siderust::event::altitude::{
    CulminationKind, OrbitalAltitudeError, OrbitalAltitudeTarget, SearchOpts, TryAltitudeEventsExt,
    TryAltitudeProvider,
};
use siderust::formats::tle::parse_tle;
use siderust::qtty::unit::Second;
use siderust::qtty::*;
use siderust::time::{Interval, ModifiedJulianDate};

mod reference {
    include!("reference_data/satellite_visibility_skyfield.rs");
}
use reference::{RefCase, CASES};

/// AOS/LOS agreement for a threshold crossing.
const CROSSING_TOLERANCE: Seconds = Seconds::new(0.25);
/// Maximum-elevation agreement, degrees.
const MAX_ELEVATION_TOLERANCE_DEG: f64 = 0.005;
/// Culmination epoch agreement (the peak is flat; this checks sanity).
const CULMINATION_TIME_TOLERANCE: Seconds = Seconds::new(10.0);

type NullTarget = OrbitalAltitudeTarget<TlePropagator, NullEop>;

fn target(case: &RefCase) -> NullTarget {
    let tle = parse_tle(case.line1, case.line2).expect("reference TLE parses");
    let orbit = TlePropagator::from_tle(&tle).expect("TLE initialises");
    let estimate = orbit.motion_bounds_estimate().unwrap();
    OrbitalAltitudeTarget::with_estimated_bounds(orbit, estimate, NullEop)
}

fn site(case: &RefCase) -> Geodetic<ECEF> {
    Geodetic::<ECEF>::new(
        Degrees::new(case.lon_deg),
        Degrees::new(case.lat_deg),
        Meters::new(case.height_m),
    )
    .expect("valid geodetic coordinates")
}

fn window(case: &RefCase) -> Interval<ModifiedJulianDate> {
    Interval::new(
        ModifiedJulianDate::new(case.window_start_mjd_tt),
        ModifiedJulianDate::new(case.window_end_mjd_tt),
    )
}

fn seconds(a: f64, b: f64) -> Seconds {
    Days::new((a - b).abs()).to::<Second>()
}

#[test]
fn passes_match_skyfield_reference() {
    for case in CASES {
        let t = target(case);
        let w = window(case);
        let passes = t
            .try_above_threshold(
                &site(case),
                w,
                Degrees::new(case.threshold_deg),
                SearchOpts::default(),
            )
            .unwrap_or_else(|e| panic!("{}: {e}", case.name));

        assert_eq!(
            passes.len(),
            case.passes.len(),
            "{}: window count differs: got {passes:?}",
            case.name
        );
        for (got, want) in passes.iter().zip(case.passes) {
            let (s, e) = (got.start().raw().value(), got.end().raw().value());
            if want.clipped_start {
                assert_eq!(s, case.window_start_mjd_tt, "{} clipped start", case.name);
            } else {
                let d = seconds(s, want.start_mjd_tt);
                assert!(
                    d < CROSSING_TOLERANCE,
                    "{} AOS off by {:.3} s",
                    case.name,
                    d.value()
                );
            }
            if want.clipped_end {
                assert_eq!(e, case.window_end_mjd_tt, "{} clipped end", case.name);
            } else {
                let d = seconds(e, want.end_mjd_tt);
                assert!(
                    d < CROSSING_TOLERANCE,
                    "{} LOS off by {:.3} s",
                    case.name,
                    d.value()
                );
            }
        }
        let mut worst = Seconds::new(0.0);
        for (got, want) in passes.iter().zip(case.passes) {
            if !want.clipped_start {
                let d = seconds(got.start().raw().value(), want.start_mjd_tt);
                if d > worst {
                    worst = d;
                }
            }
            if !want.clipped_end {
                let d = seconds(got.end().raw().value(), want.end_mjd_tt);
                if d > worst {
                    worst = d;
                }
            }
        }
        eprintln!(
            "{}: {} passes, worst AOS/LOS deviation {:.3} s",
            case.name,
            passes.len(),
            worst.value()
        );
        // Sorted and non-overlapping by construction.
        for pair in passes.windows(2) {
            assert!(
                pair[0].end() <= pair[1].start(),
                "{} overlapping windows",
                case.name
            );
        }
    }
}

#[test]
fn crossings_are_the_pass_boundaries() {
    for case in CASES {
        let t = target(case);
        let events = t
            .try_crossings(
                &site(case),
                window(case),
                Degrees::new(case.threshold_deg),
                SearchOpts::default(),
            )
            .unwrap();
        let expected: usize = case
            .passes
            .iter()
            .map(|p| usize::from(!p.clipped_start) + usize::from(!p.clipped_end))
            .sum();
        assert_eq!(events.len(), expected, "{}", case.name);
        // Alternating Rising/Setting, chronological.
        for pair in events.windows(2) {
            assert!(pair[0].mjd < pair[1].mjd);
            assert_ne!(pair[0].direction, pair[1].direction, "{}", case.name);
        }
    }
}

#[test]
fn culminations_match_reference_maximum_elevation() {
    for case in CASES {
        let t = target(case);
        let culms = t
            .try_culminations(&site(case), window(case), SearchOpts::default())
            .unwrap();
        for want in case.passes.iter().filter(|p| p.max_is_interior) {
            let got = culms
                .iter()
                .filter(|c| c.kind == CulminationKind::Max)
                .min_by(|a, b| {
                    seconds(a.mjd.raw().value(), want.max_mjd_tt)
                        .partial_cmp(&seconds(b.mjd.raw().value(), want.max_mjd_tt))
                        .unwrap()
                })
                .unwrap_or_else(|| panic!("{}: no maximum culmination", case.name));
            let dt = seconds(got.mjd.raw().value(), want.max_mjd_tt);
            assert!(
                dt < CULMINATION_TIME_TOLERANCE,
                "{}: culmination {:.2} s from reference",
                case.name,
                dt.value()
            );
            let de = (got.altitude.value() - want.max_elevation_deg).abs();
            assert!(
                de < MAX_ELEVATION_TOLERANCE_DEG,
                "{}: max elevation {} vs {} ({de:.5}°)",
                case.name,
                got.altitude.value(),
                want.max_elevation_deg
            );
        }
    }
}

#[test]
fn range_and_complement_are_consistent_with_above_threshold() {
    for case in CASES {
        let t = target(case);
        let w = window(case);
        let thr = Degrees::new(case.threshold_deg);
        let opts = SearchOpts::default();
        let above = t.try_above_threshold(&site(case), w, thr, opts).unwrap();
        let below = t.try_below_threshold(&site(case), w, thr, opts).unwrap();
        let ranged = t
            .try_altitude_ranges(&site(case), w, thr, Degrees::new(90.0), opts)
            .unwrap();
        assert_eq!(above.len(), ranged.len(), "{}", case.name);
        for (a, r) in above.iter().zip(&ranged) {
            assert!(seconds(a.start().raw().value(), r.start().raw().value()) < Seconds::new(1e-3));
            assert!(seconds(a.end().raw().value(), r.end().raw().value()) < Seconds::new(1e-3));
        }
        let total: f64 = above
            .iter()
            .chain(&below)
            .map(|i| i.end().raw().value() - i.start().raw().value())
            .sum();
        assert!(
            (total - (case.window_end_mjd_tt - case.window_start_mjd_tt)).abs() < 1e-9,
            "{}: above + below must tile the window",
            case.name
        );
    }
}

#[test]
fn window_boundaries_clip_passes() {
    let case = CASES.iter().find(|c| c.name == "leo_iss_madrid").unwrap();
    let t = target(case);
    let pass = &case.passes[2];
    let mid = 0.5 * (pass.start_mjd_tt + pass.end_mjd_tt);
    // Window starts in the middle of a pass and ends in the middle of the next.
    let next = &case.passes[3];
    let end = 0.5 * (next.start_mjd_tt + next.end_mjd_tt);
    let w = Interval::new(ModifiedJulianDate::new(mid), ModifiedJulianDate::new(end));
    let got = t
        .try_above_threshold(
            &site(case),
            w,
            Degrees::new(case.threshold_deg),
            SearchOpts::default(),
        )
        .unwrap();
    assert_eq!(got.len(), 2);
    assert_eq!(got[0].start().raw().value(), mid);
    assert!(seconds(got[0].end().raw().value(), pass.end_mjd_tt) < CROSSING_TOLERANCE);
    assert!(seconds(got[1].start().raw().value(), next.start_mjd_tt) < CROSSING_TOLERANCE);
    assert_eq!(got[1].end().raw().value(), end);
}

#[test]
fn grazing_pass_is_detected() {
    let case = CASES.iter().find(|c| c.name == "leo_iss_grazing").unwrap();
    let shortest = case
        .passes
        .iter()
        .map(|p| Days::new(p.end_mjd_tt - p.start_mjd_tt).to::<Second>())
        .fold(
            Seconds::new(f64::INFINITY),
            |a, b| if a < b { a } else { b },
        );
    assert!(
        shortest < Seconds::new(40.0),
        "fixture must contain a short pass ({:.1} s)",
        shortest.value()
    );
    // `passes_match_skyfield_reference` already requires the exact window count
    // and sub-second agreement for this case.
}

#[test]
fn no_visibility_and_continuous_visibility() {
    let never = CASES
        .iter()
        .find(|c| c.name == "geo_stationary_never_visible")
        .unwrap();
    let t = target(never);
    assert!(t
        .try_above_threshold(
            &site(never),
            window(never),
            Degrees::new(never.threshold_deg),
            SearchOpts::default()
        )
        .unwrap()
        .is_empty());
    let below = t
        .try_below_threshold(
            &site(never),
            window(never),
            Degrees::new(never.threshold_deg),
            SearchOpts::default(),
        )
        .unwrap();
    assert_eq!(below.len(), 1);

    let always = CASES
        .iter()
        .find(|c| c.name == "geo_stationary_continuous")
        .unwrap();
    let t = target(always);
    let up = t
        .try_above_threshold(
            &site(always),
            window(always),
            Degrees::new(always.threshold_deg),
            SearchOpts::default(),
        )
        .unwrap();
    assert_eq!(up.len(), 1);
    assert_eq!(up[0].start().raw().value(), always.window_start_mjd_tt);
    assert_eq!(up[0].end().raw().value(), always.window_end_mjd_tt);
}

#[test]
fn trajectory_evaluations_are_far_fewer_than_a_resolved_scan() {
    let case = CASES.iter().find(|c| c.name == "leo_iss_madrid").unwrap();
    let t = target(case);
    let w = window(case);
    let n = t
        .count_evaluations(
            &site(case),
            w,
            Degrees::new(case.threshold_deg),
            SearchOpts::default(),
        )
        .unwrap();
    let dense_1s = Days::new(case.window_end_mjd_tt - case.window_start_mjd_tt)
        .to::<Second>()
        .value() as usize;
    assert!(
        n * 20 < dense_1s,
        "{n} evaluations vs {dense_1s} for a 1 s scan"
    );
}

// ---------------------------------------------------------------------------
// Explicit errors
// ---------------------------------------------------------------------------

#[test]
fn missing_earth_orientation_data_is_an_error() {
    let case = &CASES[0];
    let tle = parse_tle(case.line1, case.line2).unwrap();
    let strict: OrbitalAltitudeTarget<_, IersEop> = OrbitalAltitudeTarget::heuristic(
        TlePropagator::from_tle(&tle).unwrap(),
        IersEop,
        Seconds::new(30.0),
    )
    .unwrap();
    let err = strict
        .try_above_threshold(
            &site(case),
            window(case),
            Degrees::new(10.0),
            SearchOpts::default(),
        )
        .unwrap_err();
    assert!(
        matches!(err, OrbitalAltitudeError::EarthOrientation(_)),
        "{err}"
    );
    assert!(strict
        .try_altitude_at(
            &site(case),
            ModifiedJulianDate::new(case.window_start_mjd_tt)
        )
        .is_err());
}

#[test]
fn propagation_failure_is_an_error_not_an_empty_result() {
    // Heavily decaying orbit (Vallado verification case 28350): SGP4 fails
    // once the perigee falls below the surface.
    let tle = parse_tle(
        "1 28350U 04020A   06167.21788666  .16154492  76267-5  18678-3 0  8894",
        "2 28350  64.9977 345.6130 0024870 260.7578  99.9590 16.47856722116490",
    )
    .unwrap();
    let t: NullTarget = OrbitalAltitudeTarget::heuristic(
        TlePropagator::from_tle(&tle).unwrap(),
        NullEop,
        Seconds::new(30.0),
    )
    .unwrap();
    let epoch_mjd = (Days::new(53_902.217_886_66) + Seconds::new(65.184).to::<Day>()).value(); // 2006 day 167.2179 UTC → TT
    let w = Interval::new(
        ModifiedJulianDate::new(epoch_mjd),
        ModifiedJulianDate::new(epoch_mjd + 400.0),
    );
    let site =
        Geodetic::<ECEF>::new(Degrees::new(0.0), Degrees::new(45.0), Meters::new(0.0)).unwrap();
    let err = t
        .try_above_threshold(&site, w, Degrees::new(0.0), SearchOpts::default())
        .unwrap_err();
    assert!(matches!(err, OrbitalAltitudeError::Trajectory(_)), "{err}");
}

#[test]
fn non_finite_window_is_an_error() {
    let case = &CASES[0];
    let t = target(case);
    let w = Interval::new(
        ModifiedJulianDate::new(f64::NEG_INFINITY),
        ModifiedJulianDate::new(case.window_end_mjd_tt),
    );
    let err = t
        .try_above_threshold(&site(case), w, Degrees::new(0.0), SearchOpts::default())
        .unwrap_err();
    assert!(matches!(err, OrbitalAltitudeError::InvalidEpoch));
}
