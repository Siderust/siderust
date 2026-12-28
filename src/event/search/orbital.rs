// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Motion-bounded crossing discovery for fast orbital targets.
//!
//! ## Scientific scope
//!
//! The Chebyshev engine used for the Moon, stars and planets assumes a
//! signal that is smooth over several hours.  The elevation of a
//! low-Earth-orbit satellite over a ground station is not: it can sweep the
//! whole sky in a few minutes and has a kink-like peak for near-zenith passes.
//! A hint on the scan step alone cannot give any guarantee of finding a short
//! or grazing pass.
//!
//! This module instead exploits the *relative geometry* of the target.  For an
//! observer fixed in the rotating Earth frame and a target at slant range
//! `ρ(t)` moving with relative speed at most `V`, the direction cosine of the
//! line of sight rotates at most at `V / ρ` rad/s, and so does the elevation:
//!
//! ```text
//! |dh/dt| ≤ |dρ̂/dt| ≤ V / ρ(t)
//! ρ(t) ≥ max(ρ_min, ρ_a − V (t − t_a), ρ_b − V (t_b − t))   for t ∈ [t_a, t_b]
//! ```
//!
//! Given two samples `(t_a, h_a, ρ_a)` and `(t_b, h_b, ρ_b)` the elevation on
//! `[t_a, t_b]` is therefore bracketed by the Piyavskii–Shubert envelope
//!
//! ```text
//! (h_a + h_b − L Δ)/2  ≤  h(t)  ≤  (h_a + h_b + L Δ)/2,    L = V / ρ_lo
//! ```
//!
//! Intervals whose envelope lies strictly on one side of the threshold are
//! *certified* to contain no crossing and are discarded.  All other intervals
//! are bisected, so effort concentrates on the neighbourhood of passes and
//! grazing geometry, and short passes cannot hide between samples as long as
//! the supplied motion bounds hold.  Bracketed crossings are refined with the
//! shared Brent routine.
//!
//! ## Technical scope
//!
//! The module is independent of any propagator: callers provide a fallible
//! sampling closure returning elevation and slant range for a TT
//! [`ModifiedJulianDate`], plus [`MotionBounds`].  Evaluation failures are
//! propagated verbatim; a sample pair that contradicts the declared bounds is
//! reported as [`OrbitalSearchError::BoundsViolated`] instead of silently
//! producing a possibly incomplete answer.
//!
//! The numerical root finders still work in scalar MJD / elevation space; the
//! crate-internal types at the module boundary are typed quantities.
//!
//! ## References
//!
//! - Piyavskii, S. A. (1972). *An algorithm for finding the absolute extremum
//!   of a function*. USSR Comput. Math. Math. Phys. 12(4).
//! - Shubert, B. O. (1972). *A sequential method seeking the global maximum of
//!   a function*. SIAM J. Numer. Anal. 9(3).
//! - Brent, R. P. (1973). *Algorithms for Minimization without Derivatives*.

use alloc::vec::Vec;
use core::cell::RefCell;

use crate::event::search::intervals::LabeledCrossing;
use crate::event::search::scan_fallback::brent_f64;
use crate::qtty::unit::{Meter, Second};
use crate::qtty::velocity::Velocity;
use crate::qtty::{Days, Meters, Radians, Seconds};
#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};
use crate::time::{Interval, ModifiedJulianDate};

type Mjd = ModifiedJulianDate;
/// Observer-relative speed in the Earth-fixed frame.
type MetresPerSecond = Velocity<Meter, Second>;

/// Deduplicate crossings closer than this in TT.
const CROSSING_DEDUPE: Days = Days::new(1e-10);
/// Floor protecting `V/ρ` when a range sample collapses.
const RANGE_GUARD: Meters = Meters::new(1.0);

/// One evaluation of the target geometry.
#[derive(Debug, Clone, Copy)]
pub(crate) struct OrbitalSample {
    /// Elevation above the local horizon.
    pub(crate) elevation: Radians,
    /// Slant range observer → target.
    pub(crate) range: Meters,
}

/// Conservative kinematic envelope of the target relative to the observer.
#[derive(Debug, Clone, Copy)]
pub(crate) struct MotionBounds {
    /// Upper bound of the observer-relative speed in the Earth-fixed frame.
    pub(crate) max_relative_speed: MetresPerSecond,
    /// Lower bound of the slant range over the whole window.
    pub(crate) min_range: Meters,
    /// Orbital period. Sets the coarse seeding resolution.
    pub(crate) period: Days,
}

/// Tunable (crate-internal) numerical controls.
#[derive(Debug, Clone, Copy)]
pub(crate) struct OrbitalSearchConfig {
    /// Root/extremum time tolerance.
    pub(crate) time_tolerance: Days,
    /// Number of coarse seeding intervals per orbital period.
    pub(crate) seeds_per_period: u32,
    /// Interval width below which an interval with endpoints on the same side
    /// is resolved by a local extremum search instead of bisection.
    pub(crate) resolution_floor: Seconds,
    /// Interval width, as a fraction of the period, at which a bracketed
    /// single crossing is handed to the root finder.
    pub(crate) bracket_fraction_of_period: f64,
}

impl OrbitalSearchConfig {
    pub(crate) fn new(time_tolerance: Days) -> Self {
        Self {
            time_tolerance,
            seeds_per_period: 16,
            resolution_floor: Seconds::new(1.0),
            bracket_fraction_of_period: 1.0 / 400.0,
        }
    }
}

/// Failure of the motion-bounded search.
#[derive(Debug)]
pub(crate) enum OrbitalSearchError<E> {
    /// The sampling closure failed.
    Evaluation(E),
    /// Two samples contradict the declared motion bounds.
    BoundsViolated {
        /// Mid-point of the offending interval (TT).
        mjd: ModifiedJulianDate,
        /// Observed `|Δh|`.
        observed: Radians,
        /// Maximum change allowed by the bounds.
        allowed: Radians,
    },
}

/// Counters useful for tests and benchmarks.
#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct OrbitalSearchStats {
    /// Number of trajectory evaluations performed.
    pub(crate) evaluations: usize,
}

/// Result of crossing discovery.
#[derive(Debug)]
pub(crate) struct OrbitalCrossings {
    pub(crate) crossings: Vec<LabeledCrossing>,
    pub(crate) start_above: bool,
    pub(crate) stats: OrbitalSearchStats,
}

#[derive(Debug, Clone, Copy)]
struct Sample {
    t: Mjd,
    h: Radians,
    rho: Meters,
}

struct Search<'a, F, E>
where
    F: Fn(Mjd) -> Result<OrbitalSample, E>,
{
    eval: &'a F,
    threshold: Radians,
    bounds: MotionBounds,
    cfg: OrbitalSearchConfig,
    bracket: Seconds,
    out: Vec<LabeledCrossing>,
    stats: OrbitalSearchStats,
}

/// Find all crossings of `elevation = threshold` inside `window`.
pub(crate) fn find_orbital_crossings<F, E>(
    window: Interval<Mjd>,
    threshold: Radians,
    eval: &F,
    bounds: MotionBounds,
    cfg: OrbitalSearchConfig,
) -> Result<OrbitalCrossings, OrbitalSearchError<E>>
where
    F: Fn(Mjd) -> Result<OrbitalSample, E>,
{
    let bracket = (bounds.period * cfg.bracket_fraction_of_period).to::<Second>();
    let bracket = if bracket > cfg.resolution_floor {
        bracket
    } else {
        cfg.resolution_floor
    };
    let mut search = Search {
        eval,
        threshold,
        bounds,
        cfg,
        bracket,
        out: Vec::new(),
        stats: OrbitalSearchStats::default(),
    };

    let first = search.sample(window.start())?;
    let start_above = first.h > threshold;
    if window.end() <= window.start() {
        return Ok(OrbitalCrossings {
            crossings: Vec::new(),
            start_above,
            stats: search.stats,
        });
    }

    let span = window.end().raw() - window.start().raw();
    let period_seed = bounds.period / f64::from(cfg.seeds_per_period);
    let min_seed = Days::new(1e-6);
    let seed = if period_seed > min_seed {
        period_seed
    } else {
        min_seed
    };
    let n = (span.value() / seed.value()).ceil().max(1.0) as usize;
    let mut prev = first;
    for i in 1..=n {
        let t = if i == n {
            window.end()
        } else {
            Mjd::new((window.start().raw() + span * (i as f64) / (n as f64)).value())
        };
        let next = search.sample(t)?;
        search.process(prev, next)?;
        prev = next;
    }

    let mut crossings = search.out;
    crossings.sort_by(|a, b| a.t.partial_cmp(&b.t).unwrap_or(core::cmp::Ordering::Equal));
    crossings.dedup_by(|a, b| {
        a.direction == b.direction && (a.t.raw() - b.t.raw()).abs() < CROSSING_DEDUPE
    });
    Ok(OrbitalCrossings {
        crossings,
        start_above,
        stats: search.stats,
    })
}

impl<F, E> Search<'_, F, E>
where
    F: Fn(Mjd) -> Result<OrbitalSample, E>,
{
    fn sample(&mut self, t: Mjd) -> Result<Sample, OrbitalSearchError<E>> {
        self.stats.evaluations += 1;
        let s = (self.eval)(t).map_err(OrbitalSearchError::Evaluation)?;
        Ok(Sample {
            t,
            h: s.elevation,
            rho: s.range,
        })
    }

    /// Lipschitz constant of the elevation on `[a, b]`, rad/s.
    fn rate_bound(&self, a: Sample, b: Sample, dt: Seconds) -> f64 {
        let v = self.bounds.max_relative_speed.value();
        let dt_s = dt.value();
        let rho_lo =
            ((a.rho.value() + b.rho.value() - v * dt_s) * 0.5).max(self.bounds.min_range.value());
        v / rho_lo.max(RANGE_GUARD.value())
    }

    fn process(&mut self, a: Sample, b: Sample) -> Result<(), OrbitalSearchError<E>> {
        let dt = (b.t.raw() - a.t.raw()).to::<Second>();
        if dt.value() <= 0.0 {
            return Ok(());
        }
        let l = self.rate_bound(a, b, dt);

        // Consistency of the declared bounds with the observed samples.
        let observed = (b.h.value() - a.h.value()).abs();
        let allowed = l * dt.value();
        if observed > allowed * (1.0 + 1e-9) + 1e-9 {
            return Err(OrbitalSearchError::BoundsViolated {
                mjd: Mjd::new(0.5 * (a.t.raw().value() + b.t.raw().value())),
                observed: Radians::new(observed),
                allowed: Radians::new(allowed),
            });
        }

        let ga = a.h.value() - self.threshold.value();
        let gb = b.h.value() - self.threshold.value();
        let a_above = ga > 0.0;
        let b_above = gb > 0.0;

        if a_above == b_above {
            let upper = 0.5 * (ga + gb + allowed);
            let lower = 0.5 * (ga + gb - allowed);
            if !a_above && upper <= 0.0 {
                return Ok(()); // certified below
            }
            if a_above && lower > 0.0 {
                return Ok(()); // certified above
            }
            if dt <= self.cfg.resolution_floor {
                return self.resolve_unseparated(a, b, a_above);
            }
        } else if dt <= self.bracket {
            return self.emit_bracketed(a, b);
        }

        let mid = self.sample(Mjd::new(0.5 * (a.t.raw().value() + b.t.raw().value())))?;
        self.process(a, mid)?;
        self.process(mid, b)
    }

    /// Endpoints on the same side of the threshold at the resolution floor:
    /// run a local extremum search to catch a sub-resolution excursion.
    fn resolve_unseparated(
        &mut self,
        a: Sample,
        b: Sample,
        above: bool,
    ) -> Result<(), OrbitalSearchError<E>> {
        let sign = if above { -1.0 } else { 1.0 };
        let err: RefCell<Option<OrbitalSearchError<E>>> = RefCell::new(None);
        let count = RefCell::new(0usize);
        let thr = self.threshold.value();
        let eval = self.eval;
        let f = |t: f64| -> f64 {
            if err.borrow().is_some() {
                return 0.0;
            }
            *count.borrow_mut() += 1;
            match eval(Mjd::new(t)) {
                Ok(s) => sign * (s.elevation.value() - thr),
                Err(e) => {
                    *err.borrow_mut() = Some(OrbitalSearchError::Evaluation(e));
                    0.0
                }
            }
        };
        let (t_ext, v_ext) = golden_max(
            &f,
            a.t.raw().value(),
            b.t.raw().value(),
            self.cfg.time_tolerance.value(),
        );
        self.stats.evaluations += *count.borrow();
        if let Some(e) = err.into_inner() {
            return Err(e);
        }
        if v_ext > 0.0 && t_ext > a.t.raw().value() && t_ext < b.t.raw().value() {
            let m = self.sample(Mjd::new(t_ext))?;
            // For `above` endpoints the excursion goes below: the first
            // crossing is a setting, the second a rising.
            let (first_dir, second_dir) = if above { (-1, 1) } else { (1, -1) };
            if let Some(t) = self.refine(a, m)? {
                self.out.push(LabeledCrossing {
                    t,
                    direction: first_dir,
                });
            }
            if let Some(t) = self.refine(m, b)? {
                self.out.push(LabeledCrossing {
                    t,
                    direction: second_dir,
                });
            }
        }
        Ok(())
    }

    fn emit_bracketed(&mut self, a: Sample, b: Sample) -> Result<(), OrbitalSearchError<E>> {
        let direction = if a.h <= self.threshold { 1 } else { -1 };
        if let Some(t) = self.refine(a, b)? {
            self.out.push(LabeledCrossing { t, direction });
        }
        Ok(())
    }

    /// Refine the single sign change of `h − threshold` in `[a, b]`.
    fn refine(&mut self, a: Sample, b: Sample) -> Result<Option<Mjd>, OrbitalSearchError<E>> {
        let ga = a.h.value() - self.threshold.value();
        let gb = b.h.value() - self.threshold.value();
        if (ga > 0.0) == (gb > 0.0) {
            return Ok(None);
        }
        let err: RefCell<Option<OrbitalSearchError<E>>> = RefCell::new(None);
        let count = RefCell::new(0usize);
        let thr = self.threshold.value();
        let eval = self.eval;
        let f = |t: f64| -> f64 {
            if err.borrow().is_some() {
                return 0.0;
            }
            *count.borrow_mut() += 1;
            match eval(Mjd::new(t)) {
                Ok(s) => s.elevation.value() - thr,
                Err(e) => {
                    *err.borrow_mut() = Some(OrbitalSearchError::Evaluation(e));
                    0.0
                }
            }
        };
        let tol = self.cfg.time_tolerance.value().max(1e-12);
        // Residual tolerance chosen so that time tolerance governs convergence.
        let root = brent_f64(a.t.raw().value(), b.t.raw().value(), ga, gb, &f, tol, 1e-13)
            .unwrap_or_else(|| bisect(&f, a.t.raw().value(), b.t.raw().value(), ga, tol));
        self.stats.evaluations += *count.borrow();
        if let Some(e) = err.into_inner() {
            return Err(e);
        }
        Ok(Some(Mjd::new(root)))
    }
}

fn bisect<G: Fn(f64) -> f64>(f: &G, mut lo: f64, mut hi: f64, f_lo: f64, tol: f64) -> f64 {
    let lo_neg = f_lo <= 0.0;
    for _ in 0..80 {
        if hi - lo <= tol {
            break;
        }
        let mid = 0.5 * (lo + hi);
        let neg = f(mid) <= 0.0;
        if neg == lo_neg {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Golden-section maximisation of `f` on `[lo, hi]` (unimodal assumed).
fn golden_max<G: Fn(f64) -> f64>(f: &G, lo: f64, hi: f64, tol: f64) -> (f64, f64) {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - INV_PHI * (b - a);
    let mut d = a + INV_PHI * (b - a);
    let mut fc = f(c);
    let mut fd = f(d);
    for _ in 0..80 {
        if (b - a) <= tol {
            break;
        }
        if fc > fd {
            b = d;
            d = c;
            fd = fc;
            c = b - INV_PHI * (b - a);
            fc = f(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + INV_PHI * (b - a);
            fd = f(d);
        }
    }
    if fc > fd {
        (c, fc)
    } else {
        (d, fd)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qtty::{Day, Minutes};
    use core::convert::Infallible;

    /// Synthetic pass: h(t) = h_max·sech-like bump centred at t_c (days).
    fn bump(t_c: f64, width: Seconds, peak: Radians, base: Radians) -> impl Fn(Mjd) -> Radians {
        move |t: Mjd| {
            let x = (t.raw() - Days::new(t_c)).to::<Second>().value() / width.value();
            Radians::new(base.value() + (peak.value() - base.value()) / (1.0 + x * x))
        }
    }

    fn bounds(lipschitz_rad_per_s: f64, period: Days) -> MotionBounds {
        // Choose V and ρ such that V / ρ_min = L.
        let range = Meters::new(1.0e6);
        MotionBounds {
            max_relative_speed: MetresPerSecond::new(lipschitz_rad_per_s * range.value()),
            min_range: range,
            period,
        }
    }

    fn window(a: f64, b: f64) -> Interval<Mjd> {
        Interval::new(Mjd::new(a), Mjd::new(b))
    }

    #[test]
    fn finds_short_grazing_pass_between_coarse_samples() {
        // Peak 0.01 rad above threshold, ~20 s wide, in a 1-day window with a
        // 90-minute "period": a plain 6-minute scan would miss it.
        let t_c = 0.123_456;
        let f = bump(
            t_c,
            Seconds::new(12.0),
            Radians::new(0.01),
            Radians::new(-0.8),
        );
        let eval = |t: Mjd| -> Result<OrbitalSample, Infallible> {
            Ok(OrbitalSample {
                elevation: f(t),
                range: Meters::new(1.0e6),
            })
        };
        let b = bounds(0.05, Minutes::new(90.0).to::<Day>());
        let out = find_orbital_crossings(
            window(0.0, 1.0),
            Radians::new(0.0),
            &eval,
            b,
            OrbitalSearchConfig::new(Days::new(1e-9)),
        )
        .unwrap();
        assert_eq!(out.crossings.len(), 2, "{:?}", out.crossings);
        assert_eq!(out.crossings[0].direction, 1);
        assert_eq!(out.crossings[1].direction, -1);
        let mid = 0.5 * (out.crossings[0].t.raw().value() + out.crossings[1].t.raw().value());
        assert!((mid - t_c).abs() < 1e-8);
        assert!(!out.start_above);
        assert!(out.stats.evaluations < 5_000);
    }

    #[test]
    fn no_pass_returns_no_crossings() {
        let f = bump(
            0.4,
            Seconds::new(600.0),
            Radians::new(-0.05),
            Radians::new(-0.9),
        );
        let eval = |t: Mjd| -> Result<OrbitalSample, Infallible> {
            Ok(OrbitalSample {
                elevation: f(t),
                range: Meters::new(1.0e6),
            })
        };
        let out = find_orbital_crossings(
            window(0.0, 1.0),
            Radians::new(0.0),
            &eval,
            bounds(0.02, Days::new(0.0625)),
            OrbitalSearchConfig::new(Days::new(1e-9)),
        )
        .unwrap();
        assert!(out.crossings.is_empty());
    }

    #[test]
    fn evaluation_error_is_propagated() {
        let eval = |t: Mjd| -> Result<OrbitalSample, &'static str> {
            if t.raw().value() > 0.3 {
                Err("boom")
            } else {
                Ok(OrbitalSample {
                    elevation: Radians::new(-0.5),
                    range: Meters::new(1.0e6),
                })
            }
        };
        let err = find_orbital_crossings(
            window(0.0, 1.0),
            Radians::new(0.0),
            &eval,
            bounds(0.02, Days::new(0.0625)),
            OrbitalSearchConfig::new(Days::new(1e-9)),
        )
        .unwrap_err();
        assert!(matches!(err, OrbitalSearchError::Evaluation("boom")));
    }

    #[test]
    fn violated_bounds_are_reported() {
        // Elevation jumps by 1 rad within seconds while the bound says <= 1e-6 rad/s.
        let eval = |t: Mjd| -> Result<OrbitalSample, Infallible> {
            let phase = t.raw().to::<Second>().value() / 5.0;
            Ok(OrbitalSample {
                elevation: Radians::new(phase.sin()),
                range: Meters::new(1.0e6),
            })
        };
        let err = find_orbital_crossings(
            window(0.0, 0.1),
            Radians::new(2.0),
            &eval,
            bounds(1e-6, Days::new(0.0625)),
            OrbitalSearchConfig::new(Days::new(1e-9)),
        )
        .unwrap_err();
        assert!(matches!(err, OrbitalSearchError::BoundsViolated { .. }));
    }

    #[test]
    fn continuous_visibility_has_no_crossings() {
        let eval = |_t: Mjd| -> Result<OrbitalSample, Infallible> {
            Ok(OrbitalSample {
                elevation: Radians::new(0.5),
                range: Meters::new(3.6e7),
            })
        };
        let out = find_orbital_crossings(
            window(0.0, 2.0),
            Radians::new(0.1),
            &eval,
            MotionBounds {
                max_relative_speed: MetresPerSecond::new(3.0e3),
                min_range: Meters::new(3.5e7),
                period: Days::new(1.0),
            },
            OrbitalSearchConfig::new(Days::new(1e-9)),
        )
        .unwrap();
        assert!(out.crossings.is_empty());
        assert!(out.start_above);
        assert!(out.stats.evaluations < 100);
    }
}
