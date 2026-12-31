//! Transits and occultations of circular disks, on the TT time axis.
//!
//! At reception time t, let d be the separation of the two observer-relative
//! directions and a, b their angular radii. External contacts satisfy
//! d = a + b. Internal contacts satisfy d = |a − b|. A smaller foreground
//! disk entirely inside the target produces an annular event (a transit).
//! The obscured fraction uses the planar angular lens shared with
//! [`crate::mission::geometry::occultation_fraction`], appropriate for
//! small disks of uniform brightness. No diffraction or limb darkening.
//!
//! The caller supplies a single coherent geometry model. For geometric
//! positions evaluate all three centers simultaneously. For apparent
//! geometry supply consistently corrected observer-relative rays, including
//! any light time, aberration and parallax. No corrections, horizon filter
//! or ephemeris fallback are applied by the search. See the executable
//! `32_mercury_transit` example and Meeus, *Astronomical Algorithms*,
//! 2nd edition, on planetary transits.

use super::search::{extrema::minimize_tol, root_finding::brent_tol};
use crate::mission::geometry::occultation::disk_overlap;
use crate::qtty::{unit::Meter, Days, Meters, Radians, Ratios, Seconds};
#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};
use crate::time::{Interval, ModifiedJulianDate as Mjd};
use affn::{cartesian::Position, ReferenceCenter, ReferenceFrame};
use alloc::vec::Vec;
use core::cell::Cell;

/// Failure of the geometry provider or numerical search.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// Non-finite or reversed bounds, invalid sampling or unresolvable time tolerance.
    #[error("invalid occultation search window or resolution")]
    Resolution,
    /// Invalid radius, range or direction.
    #[error("invalid disk geometry")]
    Geometry,
    /// Caller could not evaluate the requested TT epoch.
    #[error("unavailable occultation geometry at {0:?}")]
    Unavailable(Mjd),
    /// The two bodies cannot be ordered during alignment.
    #[error("ambiguous foreground ordering")]
    Ordering,
    /// A bracket could not be refined.
    #[error("contact refinement failed")]
    Refinement,
}

/// Disk geometry as seen by one observer at one epoch.
#[derive(Debug, Clone, Copy)]
pub struct Geometry {
    /// Great-circle separation of the centers.
    pub separation: Radians,
    /// Angular radius of the luminous disk. Zero denotes a point source.
    pub target: Radians,
    /// Angular radius of the potentially intervening disk.
    pub occulter: Radians,
    /// Observer to target center.
    pub target_range: Meters,
    /// Observer to occulter center.
    pub occulter_range: Meters,
}

impl Geometry {
    /// Project spherical limbs using asin(radius / distance). Supply
    /// simultaneous positions for geometric results. An observer at the
    /// geocentric origin gives geocentric directions. A site position in
    /// the same frame at this epoch includes diurnal parallax.
    ///
    /// # Errors
    /// Rejects non-finite data, negative radii, a zero-size occulter, or
    /// an observer on or inside either body.
    pub fn from_positions<C: ReferenceCenter<Params = ()>, F: ReferenceFrame>(
        observer: &Position<C, F, Meter>,
        target: &Position<C, F, Meter>,
        target_radius: Meters,
        occulter: &Position<C, F, Meter>,
        occulter_radius: Meters,
    ) -> Result<Self, Error> {
        let a = target - observer;
        let b = occulter - observer;
        let target_range = a.magnitude();
        let occulter_range = b.magnitude();
        let u = a.normalize().map_err(|_| Error::Geometry)?;
        let v = b.normalize().map_err(|_| Error::Geometry)?;
        // Half-angle formula retains precision when the centers coincide.
        let norm = |x: f64, y: f64, z: f64| (x * x + y * y + z * z).sqrt();
        let minus = norm(u.x() - v.x(), u.y() - v.y(), u.z() - v.z());
        let plus = norm(u.x() + v.x(), u.y() + v.y(), u.z() + v.z());
        Self {
            separation: Radians::new(2. * minus.atan2(plus)),
            target: Radians::new((target_radius.value() / target_range.value()).asin()),
            occulter: Radians::new((occulter_radius.value() / occulter_range.value()).asin()),
            target_range,
            occulter_range,
        }
        .checked()
    }

    fn checked(self) -> Result<Self, Error> {
        use core::f64::consts::{FRAC_PI_2, PI};
        if !(0.0..=PI).contains(&self.separation.value())
            || !(0.0..FRAC_PI_2).contains(&self.target.value())
            || !(0.0..FRAC_PI_2).contains(&self.occulter.value())
            || self.occulter.value() == 0.
            || [self.target_range, self.occulter_range]
                .iter()
                .any(|r| !r.value().is_finite() || r.value() <= 0.)
        {
            return Err(Error::Geometry);
        }
        Ok(self)
    }

    fn external(self) -> f64 {
        self.separation.value() - (self.target.value() + self.occulter.value())
    }
    fn internal(self) -> f64 {
        self.separation.value() - (self.target.value() - self.occulter.value()).abs()
    }
    fn fraction(self) -> f64 {
        if self.target.value() == 0. {
            return if self.external() < 0. { 1. } else { 0. };
        }
        disk_overlap(
            self.target.value(),
            self.occulter.value(),
            self.separation.value(),
        )
    }
}

/// Classification of the deepest phase observed within the search window.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// External tangency without a resolved overlap interval.
    Grazing,
    /// No sustained interval of containment, possibly an internal tangent.
    Partial,
    /// Target fully hidden.
    Total,
    /// Foreground disk contained within the target.
    Annular,
    /// Only a contact at a window edge was observed.
    Boundary,
}

/// One connected alignment with the nearer body in front.
#[derive(Debug, Clone)]
pub struct Event {
    /// First observed TT epoch, clipped to the query.
    pub start: Mjd,
    /// Last observed TT epoch, clipped to the query.
    pub end: Mjd,
    /// Actual external contacts in chronological order. A tangent appears once.
    pub external: Vec<Mjd>,
    /// Internal contacts, including isolated internal tangencies. Empty for points.
    pub internal: Vec<Mjd>,
    /// Epoch of minimum separation within the observed portion.
    pub closest: Mjd,
    /// Angular geometry and ranges at closest approach.
    pub geometry: Geometry,
    /// An epoch of greatest obscuration, potentially different from closest approach.
    pub peak: Mjd,
    /// Maximum fraction of the target area hidden, from zero to one.
    pub obscured: f64,
    /// Classification within the query.
    pub kind: Kind,
}

/// Independent discovery and refinement controls.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Maximum scan cell width.
    pub step: Seconds,
    /// Requested time resolution for bracket and extremum refinement.
    pub tolerance: Seconds,
    /// Absolute angular dead band for distinguishing tangency from a miss.
    pub grazing: Radians,
}

type Span = Interval<Mjd>;
struct Search<F> {
    sample: F,
    step: Days,
    tol: Days,
    epsilon: f64,
}

/// Find events on the **closed** TT window from start through end.
///
/// The provider must be deterministic and continuous, with fixed target
/// identity and foreground ordering during each overlap. A zero-radius
/// target stays a point. Choose the step so each contact function has at
/// most one turning point per cell and separation and negative overlap
/// are unimodal or monotonic there. Equal-sign cell endpoints are probed
/// for an intervening extremum, including a tangent without a sign change.
/// Faster structure may be missed. Contacts within the angular dead band
/// are indistinguishable. A flat extremum has no unique epoch.
/// For grazing tracks choose the time tolerance small enough that the
/// change in gap over that duration at the minimum is below the angular
/// dead band. Neither tolerance accounts for ephemeris or limb errors.
///
/// # Errors
/// Returns the first provider error or a geometry, ordering, refinement
/// or resolution failure. Time tolerance must be positive, smaller than
/// the step and greater than four machine epsilons times the largest
/// absolute MJD (at least one). The angular dead band must be in [0, π).
pub fn search(
    start: Mjd,
    end: Mjd,
    options: Options,
    sample: impl Fn(Mjd) -> Result<Geometry, Error>,
) -> Result<Vec<Event>, Error> {
    let step = options.step.to::<crate::qtty::unit::Day>();
    let tol = options.tolerance.to::<crate::qtty::unit::Day>();
    let epsilon = options.grazing.value();
    let scale = start
        .raw()
        .value()
        .abs()
        .max(end.raw().value().abs())
        .max(1.);
    if ![
        scale,
        start.raw().value(),
        end.raw().value(),
        step.value(),
        tol.value(),
        epsilon,
    ]
    .iter()
    .all(|x| x.is_finite())
        || start >= end
        || tol.value() <= 4. * f64::EPSILON * scale
        || step <= tol
        || !(0.0..core::f64::consts::PI).contains(&epsilon)
    {
        return Err(Error::Resolution);
    }
    let engine = Search {
        sample,
        step,
        tol,
        epsilon,
    };
    let window = Span::new(start, end);
    let mut result = Vec::new();
    for span in engine.spans(window, Geometry::external)? {
        if let Some(event) = engine.event(span, window)? {
            result.push(event);
        }
    }
    Ok(result)
}

impl<F: Fn(Mjd) -> Result<Geometry, Error>> Search<F> {
    fn at(&self, t: Mjd) -> Result<Geometry, Error> {
        (self.sample)(t)?.checked()
    }

    // Bridge the infallible numerical kernels while retaining the first
    // provider failure. No further provider calls after an error.
    fn refine<T>(
        &self,
        metric: impl Fn(Geometry) -> f64,
        solve: impl FnOnce(&dyn Fn(Mjd) -> Ratios) -> T,
    ) -> Result<T, Error> {
        let failure = Cell::new(None);
        let value = |t| {
            if failure.get().is_some() {
                return Ratios::new(0.);
            }
            match self.at(t) {
                Ok(g) => Ratios::new(metric(g)),
                Err(e) => {
                    failure.set(Some(e));
                    Ratios::new(0.)
                }
            }
        };
        let result = solve(&value);
        match failure.get() {
            Some(e) => Err(e),
            None => Ok(result),
        }
    }

    fn minimum(&self, cell: Span, metric: impl Fn(Geometry) -> f64) -> Result<Mjd, Error> {
        self.refine(metric, |f| minimize_tol(cell, &f, self.tol).0)
    }

    fn root(&self, cell: Span, a: f64, b: f64, gap: fn(Geometry) -> f64) -> Result<Mjd, Error> {
        // Scale angular residuals to keep Brent's absolute value stopping
        // threshold well below the angular precision of the geometry.
        let scale = 1e9;
        self.refine(
            |g| gap(g) * scale,
            |f| {
                brent_tol(
                    cell,
                    Ratios::new(a * scale),
                    Ratios::new(b * scale),
                    f,
                    self.tol * 0.5,
                )
            },
        )?
        .ok_or(Error::Refinement)
    }

    fn spans(&self, window: Span, gap: fn(Geometry) -> f64) -> Result<Vec<Span>, Error> {
        let mut spans: Vec<Span> = Vec::new();
        let zero = |v: f64| if v.abs() <= self.epsilon { 0. } else { v };
        let mut left = window.start();
        let mut a = zero(gap(self.at(left)?));
        while left < window.end() {
            let right = if window.end() - left <= self.step {
                window.end()
            } else {
                left + self.step
            };
            let b = zero(gap(self.at(right)?));
            // A single turning point can hide two crossings between
            // like-signed samples. Split there before looking for roots.
            let middle = if a == 0. && b == 0. {
                // Both grid points are contacts. Distinguish the inside
                // of a transit from the gap between two alignments.
                let t = left + (right - left) * 0.5;
                Some((t, zero(gap(self.at(t)?))))
            } else if a * b >= 0. {
                let sign = if a < 0. || b < 0. { -1. } else { 1. };
                let t = self.minimum(Span::new(left, right), |g| sign * gap(g))?;
                let v = zero(gap(self.at(t)?));
                (sign * v < (sign * a).min(sign * b)).then_some((t, v))
            } else {
                None
            };
            let mut previous = (left, a);
            for (hi, y) in middle.into_iter().chain([(right, b)]) {
                let (lo, x) = previous;
                previous = (hi, y);
                let (start, end) = if x <= 0. && y <= 0. {
                    (lo, hi)
                } else if x > 0. && y > 0. {
                    continue;
                } else if x == 0. {
                    (lo, lo)
                } else if y == 0. {
                    (hi, hi)
                } else {
                    let root = self.root(Span::new(lo, hi), x, y, gap)?;
                    if x < 0. {
                        (lo, root)
                    } else {
                        (root, hi)
                    }
                };
                if let Some(last) = spans.last_mut().filter(|s| s.end() == start) {
                    *last = Span::new(last.start(), end);
                } else {
                    spans.push(Span::new(start, end));
                }
            }
            left = right;
            a = b;
        }
        Ok(spans)
    }

    fn contacts(
        &self,
        span: Span,
        window: Span,
        gap: fn(Geometry) -> f64,
    ) -> Result<Vec<Mjd>, Error> {
        let mut times = Vec::new();
        if span.start() > window.start() || gap(self.at(span.start())?).abs() <= self.epsilon {
            times.push(span.start());
        }
        if span.end() != span.start()
            && (span.end() < window.end() || gap(self.at(span.end())?).abs() <= self.epsilon)
        {
            times.push(span.end());
        }
        Ok(times)
    }

    fn event(&self, span: Span, window: Span) -> Result<Option<Event>, Error> {
        let mut closest = span.start();
        let mut geometry = self.at(closest)?;
        if geometry.occulter_range > geometry.target_range {
            return Ok(None);
        }
        if geometry.occulter_range == geometry.target_range {
            return Err(Error::Ordering);
        }
        let mut peak = closest;
        let mut obscured = geometry.fraction();
        let mut left = span.start();
        while left < span.end() {
            let right = if span.end() - left <= self.step {
                span.end()
            } else {
                left + self.step
            };
            let cell = Span::new(left, right);
            for t in [
                right,
                self.minimum(cell, |g| g.separation.value())?,
                self.minimum(cell, |g| -g.fraction())?,
            ] {
                let g = self.at(t)?;
                if g.occulter_range >= g.target_range {
                    return Err(Error::Ordering);
                }
                if g.separation < geometry.separation {
                    closest = t;
                    geometry = g;
                }
                if g.fraction() > obscured {
                    peak = t;
                    obscured = g.fraction();
                }
            }
            left = right;
        }
        let external = self.contacts(span, window, Geometry::external)?;
        let mut internal = Vec::new();
        let mut kind = Kind::Partial;
        if span.start() == span.end() {
            kind = if span.start() == window.start() || span.end() == window.end() {
                Kind::Boundary
            } else {
                Kind::Grazing
            };
            obscured = 0.;
        } else if geometry.target.value() == 0. {
            kind = Kind::Total;
        } else {
            for inner in self.spans(span, Geometry::internal)? {
                internal.extend(self.contacts(inner, span, Geometry::internal)?);
                let t = inner.start() + inner.length() * 0.5;
                let g = self.at(t)?;
                if inner.start() < inner.end() {
                    if g.occulter >= g.target {
                        kind = Kind::Total;
                    } else if kind != Kind::Total {
                        kind = Kind::Annular;
                    }
                }
                if g.fraction() > obscured {
                    peak = t;
                    obscured = g.fraction();
                }
            }
        }
        Ok(Some(Event {
            start: span.start(),
            end: span.end(),
            external,
            internal,
            closest,
            geometry,
            peak,
            obscured,
            kind,
        }))
    }
}
