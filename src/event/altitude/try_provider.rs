// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Fallible altitude providers and event search
//!
//! ## Scientific scope
//!
//! Targets such as artificial satellites are evaluated by numerical
//! propagators and Earth-orientation data that can legitimately fail: a
//! decayed orbit, an epoch outside the model's validity, a leap-second label
//! with no nominal Julian date, or a missing EOP table.  The infallible
//! [`AltitudeProvider`](super::AltitudeProvider) cannot report such conditions
//! and must not be used to hide them behind `NaN` values or empty windows.
//!
//! ## Technical scope
//!
//! [`TryAltitudeProvider`] is the fallible, additive counterpart of
//! `AltitudeProvider`.  Its default event methods reuse the shared crossing
//! and extremum searches: the first evaluation error is captured, the search
//! is allowed to unwind quickly, and the error is returned instead of a
//! (possibly meaningless) result.
//! Providers with specialised engines override the hidden `try_event_*`
//! methods, exactly as the infallible providers do.
//!
//! The existing infallible API is unchanged.
//!
//! ## Time scale
//!
//! As for the infallible API, `ModifiedJulianDate` values are on the TT axis.

use super::events::{
    crossing_events_from_labelled, culminations_for_altitude, labelled_crossings_for_altitude,
};
use super::search::{
    resolve_scan_step, InternalSearchConfig, SearchOpts, DEFAULT_SCAN_STEP, EXTREMA_SCAN_STEP,
};
use super::types::{CrossingEvent, CulminationEvent};
use crate::coordinates::centers::Geodetic;
use crate::coordinates::frames::ECEF;
use crate::event::search::periods as threshold_periods;
use crate::qtty::*;
use crate::time::{Interval, ModifiedJulianDate};
use alloc::vec::Vec;
use core::cell::RefCell;

/// Unified fallible interface for evaluating the topocentric altitude of a
/// target whose position can fail to be computed.
///
/// See the module documentation for the error-handling contract.
pub trait TryAltitudeProvider {
    /// Error reported when the target geometry cannot be evaluated.
    type Error;

    /// Altitude (elevation) of the target at a single TT instant, radians.
    ///
    /// # Errors
    ///
    /// Returns the provider-specific error when propagation, time conversion
    /// or a required transformation fails.
    fn try_altitude_at(
        &self,
        observer: &Geodetic<ECEF>,
        mjd: ModifiedJulianDate,
    ) -> Result<Radians, Self::Error>;

    /// Hint for the scan step used by fallback searches.
    fn scan_step_hint(&self) -> Option<Days> {
        None
    }

    #[doc(hidden)]
    fn try_event_above_threshold(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<Interval<ModifiedJulianDate>>, Self::Error> {
        generic_try_above_threshold(self, observer, window, threshold, opts)
    }

    #[doc(hidden)]
    fn try_event_below_threshold(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<Interval<ModifiedJulianDate>>, Self::Error> {
        let above = self.try_event_above_threshold(observer, window, threshold, opts)?;
        Ok(threshold_periods::complement_threshold_periods(
            window, &above,
        ))
    }

    #[doc(hidden)]
    fn try_event_altitude_ranges(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        h_min: Degrees,
        h_max: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<Interval<ModifiedJulianDate>>, Self::Error> {
        generic_try_altitude_ranges(self, observer, window, h_min, h_max, opts)
    }

    #[doc(hidden)]
    fn try_event_crossings(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<CrossingEvent>, Self::Error> {
        generic_try_crossings(self, observer, window, threshold, opts)
    }

    #[doc(hidden)]
    fn try_event_culminations(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        opts: SearchOpts,
    ) -> Result<Vec<CulminationEvent>, Self::Error> {
        generic_try_culminations(self, observer, window, opts)
    }
}

// ---------------------------------------------------------------------------
// Error-capturing adapter
// ---------------------------------------------------------------------------

/// Search engines expect infallible closures. The first evaluation error is
/// captured here, subsequent evaluations return a neutral constant so the
/// search terminates promptly, and the error replaces the discarded result.
pub(super) struct ErrorSlot<E>(RefCell<Option<E>>);

impl<E> ErrorSlot<E> {
    pub(super) fn new() -> Self {
        Self(RefCell::new(None))
    }

    /// Evaluate `r`, remembering the first error and mapping failures to 0.
    pub(super) fn value(&self, r: Result<Radians, E>) -> Radians {
        match r {
            Ok(v) if self.0.borrow().is_none() => v,
            Ok(_) => Radians::new(0.0),
            Err(e) => {
                let mut slot = self.0.borrow_mut();
                if slot.is_none() {
                    *slot = Some(e);
                }
                Radians::new(0.0)
            }
        }
    }

    pub(super) fn finish<R>(self, value: R) -> Result<R, E> {
        match self.0.into_inner() {
            Some(e) => Err(e),
            None => Ok(value),
        }
    }
}

fn scan_step_for_try<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    opts: &InternalSearchConfig,
) -> Days {
    resolve_scan_step(target.scan_step_hint(), opts, DEFAULT_SCAN_STEP)
}

fn generic_try_labelled<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Radians,
    opts: InternalSearchConfig,
) -> Result<(Vec<crate::event::search::intervals::LabeledCrossing>, bool), T::Error> {
    let slot = ErrorSlot::new();
    let f = |t: ModifiedJulianDate| slot.value(target.try_altitude_at(observer, t));
    let step = scan_step_for_try(target, &opts);
    let result = labelled_crossings_for_altitude(window, step, &f, threshold, opts);
    slot.finish(result)
}

pub(super) fn generic_try_above_threshold<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Result<Vec<Interval<ModifiedJulianDate>>, T::Error> {
    let cfg = InternalSearchConfig::from_public_opts(opts);
    let (labeled, start_above) =
        generic_try_labelled(target, observer, window, threshold.to::<Radian>(), cfg)?;
    Ok(threshold_periods::assemble_above_threshold_periods(
        &labeled,
        window,
        start_above,
    ))
}

pub(super) fn generic_try_altitude_ranges<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    h_min: Degrees,
    h_max: Degrees,
    opts: SearchOpts,
) -> Result<Vec<Interval<ModifiedJulianDate>>, T::Error> {
    let cfg = InternalSearchConfig::from_public_opts(opts);
    let (above_min, start_above_min) =
        generic_try_labelled(target, observer, window, h_min.to::<Radian>(), cfg)?;
    let (above_max, start_above_max) =
        generic_try_labelled(target, observer, window, h_max.to::<Radian>(), cfg)?;
    Ok(threshold_periods::assemble_in_range_periods(
        &above_min,
        start_above_min,
        &above_max,
        start_above_max,
        window,
    ))
}

pub(super) fn generic_try_crossings<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Result<Vec<CrossingEvent>, T::Error> {
    let cfg = InternalSearchConfig::from_public_opts(opts);
    let (labeled, _) =
        generic_try_labelled(target, observer, window, threshold.to::<Radian>(), cfg)?;
    Ok(crossing_events_from_labelled(&labeled))
}

pub(super) fn generic_try_culminations<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    opts: SearchOpts,
) -> Result<Vec<CulminationEvent>, T::Error> {
    let slot = ErrorSlot::new();
    let f = |t: ModifiedJulianDate| slot.value(target.try_altitude_at(observer, t));
    let step = target.scan_step_hint().unwrap_or(EXTREMA_SCAN_STEP);
    let result = culminations_for_altitude(window, step, opts.time_tolerance, &f);
    slot.finish(result)
}

// ---------------------------------------------------------------------------
// Public event functions
// ---------------------------------------------------------------------------

/// Fallible counterpart of [`super::crossings`].
///
/// # Errors
///
/// Returns the provider error of the first failed trajectory evaluation.
pub fn try_crossings<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Result<Vec<CrossingEvent>, T::Error> {
    target.try_event_crossings(observer, window, threshold, opts)
}

/// Fallible counterpart of [`super::culminations`].
///
/// # Errors
///
/// Returns the provider error of the first failed trajectory evaluation.
pub fn try_culminations<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    opts: SearchOpts,
) -> Result<Vec<CulminationEvent>, T::Error> {
    target.try_event_culminations(observer, window, opts)
}

/// Fallible counterpart of [`super::altitude_ranges`].
///
/// # Errors
///
/// Returns the provider error of the first failed trajectory evaluation.
pub fn try_altitude_ranges<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    h_min: Degrees,
    h_max: Degrees,
    opts: SearchOpts,
) -> Result<Vec<Interval<ModifiedJulianDate>>, T::Error> {
    target.try_event_altitude_ranges(observer, window, h_min, h_max, opts)
}

/// Fallible counterpart of [`super::above_threshold`].
///
/// # Errors
///
/// Returns the provider error of the first failed trajectory evaluation.
pub fn try_above_threshold<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Result<Vec<Interval<ModifiedJulianDate>>, T::Error> {
    target.try_event_above_threshold(observer, window, threshold, opts)
}

/// Fallible counterpart of [`super::below_threshold`].
///
/// # Errors
///
/// Returns the provider error of the first failed trajectory evaluation.
pub fn try_below_threshold<T: TryAltitudeProvider + ?Sized>(
    target: &T,
    observer: &Geodetic<ECEF>,
    window: Interval<ModifiedJulianDate>,
    threshold: Degrees,
    opts: SearchOpts,
) -> Result<Vec<Interval<ModifiedJulianDate>>, T::Error> {
    target.try_event_below_threshold(observer, window, threshold, opts)
}

/// Method-style fallible event API for every [`TryAltitudeProvider`].
pub trait TryAltitudeEventsExt: TryAltitudeProvider {
    /// Find periods where this target altitude is above `threshold`.
    ///
    /// # Errors
    ///
    /// See [`try_above_threshold`].
    fn try_above_threshold(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<Interval<ModifiedJulianDate>>, Self::Error> {
        try_above_threshold(self, observer, window, threshold, opts)
    }

    /// Find periods where this target altitude is below `threshold`.
    ///
    /// # Errors
    ///
    /// See [`try_below_threshold`].
    fn try_below_threshold(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<Interval<ModifiedJulianDate>>, Self::Error> {
        try_below_threshold(self, observer, window, threshold, opts)
    }

    /// Find periods where this target altitude lies within `[h_min, h_max]`.
    ///
    /// # Errors
    ///
    /// See [`try_altitude_ranges`].
    fn try_altitude_ranges(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        h_min: Degrees,
        h_max: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<Interval<ModifiedJulianDate>>, Self::Error> {
        try_altitude_ranges(self, observer, window, h_min, h_max, opts)
    }

    /// Find altitude threshold crossings for this target.
    ///
    /// # Errors
    ///
    /// See [`try_crossings`].
    fn try_crossings(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        threshold: Degrees,
        opts: SearchOpts,
    ) -> Result<Vec<CrossingEvent>, Self::Error> {
        try_crossings(self, observer, window, threshold, opts)
    }

    /// Find altitude culminations for this target.
    ///
    /// # Errors
    ///
    /// See [`try_culminations`].
    fn try_culminations(
        &self,
        observer: &Geodetic<ECEF>,
        window: Interval<ModifiedJulianDate>,
        opts: SearchOpts,
    ) -> Result<Vec<CulminationEvent>, Self::Error> {
        try_culminations(self, observer, window, opts)
    }
}

impl<T: TryAltitudeProvider + ?Sized> TryAltitudeEventsExt for T {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::ModifiedJulianDate as Mjd;

    /// Sinusoidal altitude with a configurable failure epoch.
    struct Wave {
        fail_after: Option<f64>,
    }

    impl TryAltitudeProvider for Wave {
        type Error = &'static str;

        fn try_altitude_at(
            &self,
            _observer: &Geodetic<ECEF>,
            mjd: ModifiedJulianDate,
        ) -> Result<Radians, Self::Error> {
            let t = mjd.raw().value();
            if self.fail_after.is_some_and(|limit| t > limit) {
                return Err("epoch outside validity");
            }
            Ok(Radians::new(0.5 * (core::f64::consts::TAU * t).sin()))
        }
    }

    fn site() -> Geodetic<ECEF> {
        Geodetic::<ECEF>::new(Degrees::new(0.0), Degrees::new(0.0), Meters::new(0.0))
            .expect("valid geodetic coordinates")
    }

    fn window(a: f64, b: f64) -> Interval<ModifiedJulianDate> {
        Interval::new(Mjd::new(a), Mjd::new(b))
    }

    #[test]
    fn generic_fallible_search_matches_expected_crossings() {
        let wave = Wave { fail_after: None };
        let xs = wave
            .try_crossings(
                &site(),
                window(0.0, 2.0),
                Degrees::new(0.0),
                SearchOpts::default(),
            )
            .unwrap();
        // sin(2πt) crosses zero at 0.5, 1.0, 1.5 inside (0, 2).
        assert!(xs.len() >= 3, "{xs:?}");
        let above = wave
            .try_above_threshold(
                &site(),
                window(0.0, 2.0),
                Degrees::new(0.0),
                SearchOpts::default(),
            )
            .unwrap();
        assert_eq!(above.len(), 2);
    }

    #[test]
    fn first_error_is_returned_instead_of_a_result() {
        let wave = Wave {
            fail_after: Some(0.7),
        };
        let err = wave
            .try_above_threshold(
                &site(),
                window(0.0, 2.0),
                Degrees::new(0.0),
                SearchOpts::default(),
            )
            .unwrap_err();
        assert_eq!(err, "epoch outside validity");
        assert_eq!(
            wave.try_culminations(&site(), window(0.0, 2.0), SearchOpts::default())
                .unwrap_err(),
            "epoch outside validity"
        );
    }
}
