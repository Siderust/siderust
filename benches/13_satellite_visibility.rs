// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Satellite visibility prediction: motion-bounded search vs. a resolved scan.
//!
//! For each orbit class the benchmark first prints (once, to stderr) the number
//! of trajectory evaluations and the completeness/accuracy of the production
//! search against a *reference* made of a uniform 1 s elevation scan whose
//! sign changes are refined by bisection to 1 ms.  Only then does Criterion
//! time both procedures.  The reference is the sufficiently resolved baseline
//! of issue #148: any pass longer than 1 s is found by it.
//!
//! Run with `cargo bench --bench satellite_visibility`.

use criterion::{criterion_group, criterion_main, Criterion};
use siderust::astro::eop::NullEop;
use siderust::astro::sgp4::TlePropagator;
use siderust::coordinates::centers::Geodetic;
use siderust::coordinates::frames::ECEF;
use siderust::event::altitude::{
    OrbitalAltitudeTarget, SearchOpts, TryAltitudeEventsExt, TryAltitudeProvider,
};
use siderust::formats::tle::parse_tle;
use siderust::qtty::unit::Second;
use siderust::qtty::*;
use siderust::time::{Interval, ModifiedJulianDate};
use std::hint::black_box;

type Target = OrbitalAltitudeTarget<TlePropagator, NullEop>;

struct Scenario {
    name: &'static str,
    line1: &'static str,
    line2: &'static str,
    site: (f64, f64, f64),
    /// Window start, MJD (UTC). Converted to TT at build time.
    start_utc: f64,
    days: f64,
    threshold: f64,
}

/// TT − UTC for the 2006–2008 Vallado cases (TAI − UTC = 33 s).
const TT_MINUS_UTC: Seconds = Seconds::new(65.184);

const SCENARIOS: &[Scenario] = &[
    Scenario {
        name: "leo_iss",
        line1: "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
        line2: "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
        site: (40.4168, -3.7038, 650.0),
        start_utc: 54_729.517_825_28,
        days: 1.0,
        threshold: 10.0,
    },
    Scenario {
        name: "meo_gps",
        line1: "1 28129U 03058A   06175.57071136 -.00000104  00000-0  10000-3 0   459",
        line2: "2 28129  54.7298 324.8098 0048506 266.2640  93.1663  2.00562768 18443",
        site: (-25.7461, 28.1881, 1300.0),
        start_utc: 53_910.570_711_36,
        days: 1.0,
        threshold: 10.0,
    },
    Scenario {
        name: "heo_molniya",
        line1: "1 08195U 75081A   06176.33215444  .00000099  00000-0  11873-3 0   813",
        line2: "2 08195  64.1586 279.0717 6877146 264.7651  20.2257  2.00491383225656",
        site: (55.7558, 37.6173, 150.0),
        start_utc: 53_911.332_154_44,
        days: 1.0,
        threshold: 10.0,
    },
    Scenario {
        name: "geo_inclined",
        line1: "1 24208U 96044A   06177.04061740 -.00000094  00000-0  10000-3 0  1600",
        line2: "2 24208   3.8536  80.0121 0026640 311.0977  48.3000  1.00778054 36119",
        site: (0.0, 0.0, 0.0),
        start_utc: 53_912.040_617_40,
        days: 1.0,
        threshold: 0.0,
    },
];

fn build(s: &Scenario) -> (Target, Geodetic<ECEF>, Interval<ModifiedJulianDate>) {
    let tle = parse_tle(s.line1, s.line2).unwrap();
    let orbit = TlePropagator::from_tle(&tle).unwrap();
    let estimate = orbit.motion_bounds_estimate().unwrap();
    let target = OrbitalAltitudeTarget::with_estimated_bounds(orbit, estimate, NullEop);
    let site = Geodetic::<ECEF>::new(
        Degrees::new(s.site.1),
        Degrees::new(s.site.0),
        Meters::new(s.site.2),
    )
    .unwrap();
    let start = (Days::new(s.start_utc) + TT_MINUS_UTC.to::<Day>()).value();
    let window = Interval::new(
        ModifiedJulianDate::new(start),
        ModifiedJulianDate::new((Days::new(start) + Days::new(s.days)).value()),
    );
    (target, site, window)
}

/// Uniform 1 s scan + bisection of every sign change to 1 ms.
/// Returns (above-threshold intervals as `(start, end)` in MJD, evaluations).
fn reference(
    target: &Target,
    site: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold_deg: f64,
) -> (Vec<(f64, f64)>, usize) {
    let thr = threshold_deg.to_radians();
    let start = window.start().raw().value();
    let end = window.end().raw().value();
    let mut evals = 0usize;
    let mut f = |t: f64| -> f64 {
        evals += 1;
        target
            .try_altitude_at(site, ModifiedJulianDate::new(t))
            .unwrap()
            .value()
            - thr
    };
    let step = Seconds::new(1.0).to::<Day>().value();
    let n = ((end - start) / step).floor() as usize;
    let mut out = Vec::new();
    let mut prev_t = start;
    let mut prev = f(prev_t);
    let mut open = (prev > 0.0).then_some(start);
    for i in 1..=n {
        let t = if i == n { end } else { start + i as f64 * step };
        let cur = f(t);
        if (prev > 0.0) != (cur > 0.0) {
            let (mut lo, mut hi, mut flo) = (prev_t, t, prev);
            for _ in 0..17 {
                let mid = 0.5 * (lo + hi);
                let fm = f(mid);
                if (fm > 0.0) == (flo > 0.0) {
                    lo = mid;
                    flo = fm;
                } else {
                    hi = mid;
                }
            }
            let root = 0.5 * (lo + hi);
            if cur > 0.0 {
                open = Some(root);
            } else if let Some(s) = open.take() {
                out.push((s, root));
            }
        }
        prev_t = t;
        prev = cur;
    }
    if let Some(s) = open {
        out.push((s, end));
    }
    (out, evals)
}

fn report(s: &Scenario) {
    let (target, site, window) = build(s);
    let opts = SearchOpts::default();
    let thr = Degrees::new(s.threshold);
    let evals = target.count_evaluations(&site, window, thr, opts).unwrap();
    let found = target
        .try_above_threshold(&site, window, thr, opts)
        .unwrap();
    let (reference, ref_evals) = reference(&target, &site, window, s.threshold);

    let mut worst_s = 0.0_f64;
    for (a, (rs, re)) in found.iter().zip(&reference) {
        worst_s = worst_s
            .max(
                Days::new((a.start().raw().value() - rs).abs())
                    .to::<Second>()
                    .value(),
            )
            .max(
                Days::new((a.end().raw().value() - re).abs())
                    .to::<Second>()
                    .value(),
            );
    }
    eprintln!(
        "[{}] windows {} (reference {}), evaluations {} vs {} ({:.1}x fewer), worst AOS/LOS difference {:.3} s",
        s.name,
        found.len(),
        reference.len(),
        evals,
        ref_evals,
        ref_evals as f64 / evals.max(1) as f64,
        worst_s,
    );
    assert_eq!(found.len(), reference.len(), "completeness check failed");
}

fn benchmark(c: &mut Criterion) {
    let mut group = c.benchmark_group("satellite_visibility");
    group
        .sample_size(10)
        .warm_up_time(std::time::Duration::from_secs(1))
        .measurement_time(std::time::Duration::from_secs(5));
    for s in SCENARIOS {
        report(s);
        let (target, site, window) = build(s);
        let thr = Degrees::new(s.threshold);
        group.bench_function(format!("{}/motion_bounded_search", s.name), |b| {
            b.iter(|| {
                black_box(
                    target
                        .try_above_threshold(&site, window, thr, SearchOpts::default())
                        .unwrap(),
                )
            })
        });
        group.bench_function(format!("{}/scan_1s_plus_bisection", s.name), |b| {
            b.iter(|| black_box(reference(&target, &site, window, s.threshold)))
        });
    }
    group.finish();
}

criterion_group!(benches, benchmark);
criterion_main!(benches);
