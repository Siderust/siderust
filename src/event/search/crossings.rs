// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Crossings of a smooth altitude signal and a threshold.
//!
//! The signal is `sin(altitude(t))`. It is sampled at the ends of short time
//! segments and at every turning point in between, so each change of side
//! between two samples brackets exactly one crossing. A Chebyshev fit of each
//! segment locates the turning points and gives a first estimate of the
//! crossing. The precise signal decides the side of every sample and refines
//! every crossing. A segment that the fit does not describe well is split, and
//! finally sampled at a fixed step.

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};
use alloc::vec::Vec;
use sinum::{fit_dyn_from_fn, ChebySeriesDyn};

use crate::event::altitude::search::InternalSearchConfig;
use crate::event::search::intervals::LabeledCrossing;
use crate::event::search::scan_fallback;
use crate::qtty::{Day, Quantity};
use crate::time::{Interval, ModifiedJulianDate};

type Days = Quantity<Day>;
type Mjd = ModifiedJulianDate;

pub(crate) const POLY_ZERO_TOL: f64 = 1e-12;
const MIN_SEGMENT_DAYS: f64 = 1e-6;
const TAIL_NORM_COEFFS: usize = 4;
/// Secant steps before a refinement only halves its bracket.
const MAX_SECANT_STEPS: usize = 8;
const MAX_REFINEMENT_STEPS: usize = 64;
/// Halvings of a unit interval that reach the resolution of `f64`.
const UNIT_BISECTIONS: usize = 52;

/// Runtime counters for crossing searches.
#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct SearchDiagnostics {
    /// Chebyshev segments attempted.
    pub(crate) segments: usize,
    /// Segments sampled at a fixed step because the fit was not good enough.
    pub(crate) fallback_segments: usize,
    /// Precise signal evaluations performed by this search layer.
    pub(crate) precise_evaluations: usize,
}

/// The precise signal minus the threshold at one instant, in days.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Sample {
    pub(crate) days: f64,
    pub(crate) residual: f64,
}

impl Sample {
    pub(crate) fn is_above(self) -> bool {
        self.residual > 0.0
    }
}

/// Time of a crossing and slope of the signal there, per day.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CrossingEstimate {
    pub(crate) days: f64,
    pub(crate) slope: f64,
}

/// The crossing between two samples on different sides of the threshold.
///
/// The signal must not turn between the samples, so there is one crossing at
/// most. Secant steps start at the estimate. They stay inside the bracket, which
/// is halved when they do not settle.
pub(crate) fn crossing_between(
    left: Sample,
    right: Sample,
    estimate: impl FnOnce() -> CrossingEstimate,
    mut residual: impl FnMut(f64) -> f64,
    time_tolerance: Days,
) -> Option<LabeledCrossing> {
    let rising = right.is_above();
    if left.is_above() == rising {
        return None;
    }
    let crossing = |days: f64| {
        Some(LabeledCrossing {
            t: mjd_from_days(days),
            direction: if rising { 1 } else { -1 },
        })
    };

    let tolerance = time_tolerance.value().max(f64::EPSILON * right.days.abs());
    let (mut lo, mut hi) = (left.days, right.days);
    let CrossingEstimate {
        days: mut t,
        mut slope,
    } = estimate();
    let mut previous: Option<Sample> = None;
    for step in 0..MAX_REFINEMENT_STEPS {
        if hi - lo <= tolerance {
            break;
        }
        if !(lo < t && t < hi) || step >= MAX_SECANT_STEPS {
            t = lo + 0.5 * (hi - lo);
        }
        let sample = Sample {
            days: t,
            residual: residual(t),
        };
        if sample.is_above() == rising {
            hi = t;
        } else {
            lo = t;
        }
        if let Some(previous) = previous {
            slope = (sample.residual - previous.residual) / (sample.days - previous.days);
        }
        previous = Some(sample);
        // A slope of the wrong sign points away from the crossing.
        if slope.is_finite() && slope != 0.0 && (slope > 0.0) == rising {
            let next = t - sample.residual / slope;
            if (next - t).abs() <= tolerance {
                return crossing(next.clamp(lo, hi));
            }
            t = next;
        } else {
            t = f64::NAN;
        }
    }
    crossing(lo + 0.5 * (hi - lo))
}

/// Internal primitive: find labelled crossings of a precise `sin_altitude` signal.
///
/// The directions alternate, and the first one leaves the side of the start of
/// the period. The flag tells whether that start is above the threshold.
pub(crate) fn find_labelled_crossings<F>(
    period: Interval<Mjd>,
    fallback_step: Days,
    signal: &F,
    threshold_sin: f64,
    opts: InternalSearchConfig,
) -> (Vec<LabeledCrossing>, bool, SearchDiagnostics)
where
    F: Fn(Mjd) -> f64,
{
    let mut diagnostics = SearchDiagnostics::default();
    if period.end() <= period.start() {
        return (Vec::new(), false, diagnostics);
    }
    let fallback_step = opts.fallback_scan_step(fallback_step);

    if opts.uses_scan_baseline() {
        let start_above = eval_signal(signal, period.start(), &mut diagnostics) > threshold_sin;
        diagnostics.fallback_segments = 1;
        let crossings = scan_fallback::scan_labelled_crossings(
            period,
            fallback_step,
            signal,
            threshold_sin,
            opts.time_tolerance,
            opts.chebyshev.max_residual,
            &mut diagnostics,
        );
        return (crossings, start_above, diagnostics);
    }

    let (start, end) = (mjd_days(period.start()), mjd_days(period.end()));
    let mut search = SegmentSearch {
        signal,
        threshold_sin,
        fallback_step: fallback_step.value().max(MIN_SEGMENT_DAYS),
        opts,
        last: Sample {
            days: start,
            residual: 0.0,
        },
        crossings: Vec::new(),
        diagnostics,
    };
    search.last = search.sample(start);
    let start_above = search.last.is_above();
    while search.last.days < end {
        let next = (search.last.days + opts.chebyshev.segment_length.value()).min(end);
        search.advance_segment(next, 0);
    }
    clamp_crossings(&mut search.crossings, period);
    (search.crossings, start_above, search.diagnostics)
}

/// Keep crossings inside a period whose ends have more digits than one `f64`.
pub(crate) fn clamp_crossings(crossings: &mut [LabeledCrossing], period: Interval<Mjd>) {
    for crossing in crossings {
        if crossing.t < period.start() {
            crossing.t = period.start();
        } else if crossing.t > period.end() {
            crossing.t = period.end();
        }
    }
}

/// State of a search that moves through a period from sample to sample.
struct SegmentSearch<'a, F> {
    signal: &'a F,
    threshold_sin: f64,
    fallback_step: f64,
    opts: InternalSearchConfig,
    last: Sample,
    crossings: Vec<LabeledCrossing>,
    diagnostics: SearchDiagnostics,
}

impl<F> SegmentSearch<'_, F>
where
    F: Fn(Mjd) -> f64,
{
    fn sample(&mut self, days: f64) -> Sample {
        let residual =
            precise_residual_days(self.signal, days, self.threshold_sin, &mut self.diagnostics);
        Sample { days, residual }
    }

    /// Take the next sample and record the crossing before it, if there is one.
    fn advance(&mut self, days: f64, estimate: impl FnOnce(Sample, Sample) -> CrossingEstimate) {
        let (left, right) = (self.last, self.sample(days));
        let crossing = crossing_between(
            left,
            right,
            || estimate(left, right),
            |t| precise_residual_days(self.signal, t, self.threshold_sin, &mut self.diagnostics),
            self.opts.time_tolerance,
        );
        self.crossings.extend(crossing);
        self.last = right;
    }

    fn advance_segment(&mut self, end: f64, depth: usize) {
        self.diagnostics.segments += 1;
        let start = self.last.days;
        let half_span = 0.5 * (end - start);
        if 2.0 * half_span < MIN_SEGMENT_DAYS {
            self.advance_by_steps(end);
            return;
        }

        let chebyshev = self.opts.chebyshev;
        let fit = fit_dyn_from_fn(chebyshev.degree.clamp(4, 64), |x| {
            self.sample(start + half_span * (x + 1.0)).residual
        });
        let Ok(fit) = fit else {
            self.advance_by_steps(end);
            return;
        };
        let tail_norm = fit.tail_norm(TAIL_NORM_COEFFS);
        if !tail_norm.is_finite() || tail_norm > chebyshev.max_tail_norm {
            if chebyshev.adaptive_split && depth < chebyshev.max_split_depth {
                self.advance_segment(start + half_span, depth + 1);
                self.advance_segment(end, depth + 1);
            } else {
                self.advance_by_steps(end);
            }
            return;
        }

        let derivative = fit.derivative();
        let estimate = |left: Sample, right: Sample| {
            let unit = |days: f64| (days - start) / half_span - 1.0;
            let x = root_between(&fit, unit(left.days), unit(right.days), right.is_above());
            CrossingEstimate {
                days: start + half_span * (x + 1.0),
                slope: derivative.evaluate(x) / half_span,
            }
        };
        for x in sign_changes(&derivative) {
            self.advance(start + half_span * (x + 1.0), estimate);
        }
        self.advance(end, estimate);
    }

    fn advance_by_steps(&mut self, end: f64) {
        self.diagnostics.fallback_segments += 1;
        while self.last.days < end {
            let next = (self.last.days + self.fallback_step).min(end);
            self.advance(next, |left, right| {
                let slope = (right.residual - left.residual) / (right.days - left.days);
                CrossingEstimate {
                    days: left.days - left.residual / slope,
                    slope,
                }
            });
        }
    }
}

/// Points of `[-1, 1]` where a series changes sign, in order.
///
/// The step is a quarter of the shortest distance expected between the zeros of
/// a well-resolved series of this degree.
fn sign_changes(series: &ChebySeriesDyn<f64>) -> Vec<f64> {
    let intervals = 4 * series.coeffs().len();
    let node = |k: usize| 2.0 * k as f64 / intervals as f64 - 1.0;
    let mut changes = Vec::new();
    let mut left = series.evaluate(-1.0) > 0.0;
    for k in 1..=intervals {
        let right = series.evaluate(node(k)) > 0.0;
        if left != right {
            changes.push(root_between(series, node(k - 1), node(k), right));
        }
        left = right;
    }
    changes
}

/// Zero of a series that is monotonic between two points, by bisection.
///
/// Without a zero in between, the result is the end closest to one.
fn root_between(series: &ChebySeriesDyn<f64>, mut lo: f64, mut hi: f64, rising: bool) -> f64 {
    for _ in 0..UNIT_BISECTIONS {
        let middle = 0.5 * (lo + hi);
        if (series.evaluate(middle) > 0.0) == rising {
            hi = middle;
        } else {
            lo = middle;
        }
    }
    0.5 * (lo + hi)
}

pub(crate) fn eval_signal<F>(signal: &F, t: Mjd, diagnostics: &mut SearchDiagnostics) -> f64
where
    F: Fn(Mjd) -> f64,
{
    diagnostics.precise_evaluations += 1;
    signal(t)
}

pub(crate) fn precise_residual_days<F>(
    signal: &F,
    days: f64,
    threshold_sin: f64,
    diagnostics: &mut SearchDiagnostics,
) -> f64
where
    F: Fn(Mjd) -> f64,
{
    eval_signal(signal, mjd_from_days(days), diagnostics) - threshold_sin
}

#[inline]
fn mjd_days(t: Mjd) -> f64 {
    t.raw().value()
}

#[inline]
fn mjd_from_days(days: f64) -> Mjd {
    ModifiedJulianDate::new(days)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::event::altitude::search::{ChebyshevSearchConfig, SearchOpts};

    fn period(a: f64, b: f64) -> Interval<Mjd> {
        Interval::new(ModifiedJulianDate::new(a), ModifiedJulianDate::new(b))
    }

    #[test]
    fn labelled_crossings_match_sine_wave() {
        let opts = InternalSearchConfig {
            chebyshev: ChebyshevSearchConfig {
                segment_length: Days::new(0.5),
                degree: 14,
                max_tail_norm: 1e-10,
                max_residual: 1e-10,
                ..ChebyshevSearchConfig::default()
            },
            ..InternalSearchConfig::default()
        };
        let signal = |t: Mjd| (2.0 * core::f64::consts::PI * (t.raw().value() + 0.05)).sin();
        let (crossings, start_above, diagnostics) =
            find_labelled_crossings(period(0.0, 1.0), Days::new(0.02), &signal, 0.0, opts);

        assert!(start_above);
        assert_eq!(crossings.len(), 2, "{crossings:?} {diagnostics:?}");
        assert_eq!(crossings[0].direction, -1);
        assert_eq!(crossings[1].direction, 1);
        assert!((crossings[0].t.raw().value() - 0.45).abs() < 1e-8);
        assert!((crossings[1].t.raw().value() - 0.95).abs() < 1e-8);
        assert_eq!(diagnostics.fallback_segments, 0);
    }

    #[test]
    fn explicit_scan_uses_fallback_path() {
        let opts = InternalSearchConfig::scan_brent_baseline_config(SearchOpts::default());
        let signal = |t: Mjd| t.raw().value() - 0.5;
        let (crossings, _, diagnostics) =
            find_labelled_crossings(period(0.0, 1.0), Days::new(0.1), &signal, 0.0, opts);
        assert_eq!(crossings.len(), 1);
        assert_eq!(diagnostics.fallback_segments, 1);
    }

    #[test]
    fn a_poor_fit_is_sampled_at_a_fixed_step() {
        let opts = InternalSearchConfig {
            chebyshev: ChebyshevSearchConfig {
                segment_length: Days::new(1.0),
                degree: 6,
                max_tail_norm: 1e-15,
                adaptive_split: false,
                ..ChebyshevSearchConfig::default()
            },
            ..InternalSearchConfig::default()
        };
        let signal = |t: Mjd| (10.0 * t.raw().value()).sin();
        let (crossings, start_above, diagnostics) =
            find_labelled_crossings(period(0.1, 1.0), Days::new(0.05), &signal, 0.0, opts);
        assert!(start_above && diagnostics.fallback_segments == 1);
        assert_eq!(crossings.len(), 3, "{crossings:?}");
        for (n, crossing) in crossings.iter().enumerate() {
            let expected = (n + 1) as f64 * core::f64::consts::PI / 10.0;
            assert!((crossing.t.raw().value() - expected).abs() < 1e-8);
            assert_eq!(crossing.direction, if n % 2 == 0 { -1 } else { 1 });
        }
    }

    /// Reproducible values between two limits (SplitMix64).
    struct Values(u64);

    impl Values {
        fn between(&mut self, low: f64, high: f64) -> f64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            low + (high - low) * ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
        }
    }

    #[test]
    fn every_crossing_of_a_daily_wave_is_found() {
        let mut values = Values(1);
        for _ in 0..5_000 {
            let start = values.between(40_000.0, 60_000.0);
            let end = start + values.between(0.01, 6.0);
            let highest = start + values.between(0.0, 1.0);
            // The level is as close as 1e-8 to the top or the bottom of the wave.
            let distance = 10.0_f64.powf(values.between(-8.0, 0.0));
            let level = if values.between(0.0, 1.0) < 0.5 {
                1.0 - distance
            } else {
                distance - 1.0
            };
            let half_width = level.acos() / core::f64::consts::TAU;
            let expected: Vec<(f64, i32)> = (-1..8)
                .map(|day| highest + f64::from(day))
                .flat_map(|top| [(top - half_width, 1), (top + half_width, -1)])
                .filter(|&(time, _)| start < time && time < end)
                .collect();

            let signal = |t: Mjd| (core::f64::consts::TAU * (t.raw().value() - highest)).cos();
            let (crossings, start_above, _) = find_labelled_crossings(
                period(start, end),
                Days::new(0.02),
                &signal,
                level,
                InternalSearchConfig::default(),
            );
            assert_eq!(start_above, signal(Mjd::new(start)) > level);
            assert_eq!(
                crossings.len(),
                expected.len(),
                "start {start} end {end} highest {highest} level {level}"
            );
            for (crossing, (time, direction)) in crossings.iter().zip(expected) {
                assert!((crossing.t.raw().value() - time).abs() < 5e-9);
                assert_eq!(crossing.direction, direction);
            }
        }
    }

    #[test]
    fn a_crossing_is_refined_from_any_estimate() {
        let sample = |days: f64, residual: f64| Sample { days, residual };
        // The slope of the cube is zero at its root, where secant steps are slow.
        let cube = |t: f64| (t - 0.3).powi(3);
        for (days, slope) in [(0.31, 1.0), (0.9, 1e-9), (-4.0, 1.0), (f64::NAN, f64::NAN)] {
            let crossing = crossing_between(
                sample(0.0, cube(0.0)),
                sample(1.0, cube(1.0)),
                || CrossingEstimate { days, slope },
                cube,
                Days::new(1e-9),
            )
            .unwrap();
            assert!((crossing.t.raw().value() - 0.3).abs() < 1e-6);
            assert_eq!(crossing.direction, 1);
        }
        let same_side = crossing_between(
            sample(0.0, 1.0),
            sample(1.0, 2.0),
            || unreachable!(),
            cube,
            Days::new(1e-9),
        );
        assert!(same_side.is_none());
    }

    #[test]
    fn crossing_near_segment_start_is_found() {
        let opts = InternalSearchConfig {
            chebyshev: ChebyshevSearchConfig {
                segment_length: Days::new(0.25),
                ..ChebyshevSearchConfig::default()
            },
            ..InternalSearchConfig::default()
        };
        let signal = |t: Mjd| t.raw().value() - 0.01;
        let (crossings, _, _) =
            find_labelled_crossings(period(0.0, 0.5), Days::new(0.02), &signal, 0.0, opts);
        assert_eq!(crossings.len(), 1);
        assert!((crossings[0].t.raw().value() - 0.01).abs() < 1e-6);
    }
}
