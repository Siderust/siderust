// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Unified Altitude Computation & Event API
//!
//! ## Scientific scope
//!
//! Topocentric altitude *h(t)* of a celestial body as observed from a
//! geodetic site on Earth, evaluated on the canonical TT axis. The body's
//! apparent direction is taken from the underlying analytical or numerical
//! engine (VSOP87/ELP2000/JPL ephemerides for solar-system bodies; ICRS
//! catalogue position for stars), so the regime of validity is bounded by
//! that of the chosen engine. Atmospheric refraction is **not** applied
//! here; thresholds such as `−0.833°` must be supplied by the caller.
//!
//! Event detection (rise/set crossings, culminations, time inside an
//! altitude band) compares the precise altitude at consecutive turning points
//! with the threshold, so every crossing in between is found; temporal accuracy
//! is limited by the chosen `time_tolerance`.
//!
//! ## Technical scope
//!
//! A clean, user‑friendly API for computing target altitude vs time and
//! finding events (crossings, culminations, altitude ranges) for **any**
//! celestial target.
//!
//! ## Module Structure
//!
//! - `types`, Core type definitions (events, queries, periods)
//! - `search`, Search options and configuration constants
//! - `events`, Event finding (crossings, culminations, ranges)
//! - `provider`, Trait-based dispatch for bodies
//! - `try_provider`, Fallible provider trait and event functions
//! - `orbital`, Orbital (satellite) target over a [`crate::trajectory`] provider
//!
//! ## Public Functions
//!
//! | Function | Purpose |
//! |----------|---------|
//! | [`crossings`] | Threshold crossings in a time window |
//! | [`culminations`] | All local maxima/minima of altitude |
//! | [`altitude_ranges`] | Intervals where altitude is within `[h_min, h_max]` |
//! | [`above_threshold`] | Intervals where altitude is above threshold |
//! | [`below_threshold`] | Intervals where altitude is below threshold |
//!
//! All inputs/outputs are typed with `qtty` (`Degrees`, `JulianDate`, etc.).
//!
//! ## Time Scale
//!
//! `ModifiedJulianDate` / `Interval<ModifiedJulianDate>` values in this API are interpreted on
//! the TT axis. If your inputs are UTC timestamps, convert them with
//! `tempoch::Time::<tempoch::UTC>::from_chrono(...).to::<tempoch::TT>().into()`
//! into `ModifiedJulianDate` first.
//!
//! ## Trait-Based API
//!
//! The [`AltitudeProvider`] trait provides a unified interface for evaluating
//! topocentric altitude of any celestial body. Implementations exist for
//! [`Sun`](crate::bodies::solar_system::Sun),
//! [`Moon`](crate::bodies::solar_system::Moon),
//! [`Star`](crate::bodies::Star), and
//! [`direction::ICRS`](crate::coordinates::spherical::direction::ICRS).
//!
//! Period semantics are expressed only through the three public functions
//! [`above_threshold`], [`below_threshold`], and [`altitude_ranges`], which are
//! generic over `AltitudeProvider`.
//!
//! ## Fallible providers and orbital targets
//!
//! [`TryAltitudeProvider`] is the additive, fallible counterpart of
//! [`AltitudeProvider`] for targets whose position can fail to be evaluated.
//! [`try_above_threshold`], [`try_below_threshold`], [`try_altitude_ranges`],
//! [`try_crossings`] and [`try_culminations`] (also available as methods through
//! [`TryAltitudeEventsExt`]) return the first evaluation error instead of a
//! result. [`OrbitalAltitudeTarget`] adapts any
//! [`GeocentricTrajectory`](crate::trajectory::GeocentricTrajectory), for
//! example a [`TlePropagator`](crate::astro::sgp4::TlePropagator), to
//! ground-station geometric elevation and predicts AOS/LOS windows with a
//! target-aware search. See the
//! [satellite visibility guide](https://github.com/Siderust/siderust/blob/main/doc/guides/satellite-visibility.md).
//!
//! ## Examples
//!
//! Astronomical night (Sun below −18°):
//!
//! ```rust,ignore
//! below_threshold(&Sun, &site, window, Degrees::new(-18.0), SearchOpts::default());
//! ```
//!
//! Nautical twilight band (−18° to −12°):
//!
//! ```rust,ignore
//! altitude_ranges(&Sun, &site, window, Degrees::new(-18.0), Degrees::new(-12.0), SearchOpts::default());
//! ```
//!
//! Moon above the horizon:
//!
//! ```rust,ignore
//! above_threshold(&Moon, &site, window, Degrees::new(0.0), SearchOpts::default());
//! ```
//!
//! ## References
//! None.

// ---------------------------------------------------------------------------
// Submodules
// ---------------------------------------------------------------------------

mod events;
mod orbital;
mod provider;
pub(crate) mod search;
mod try_provider;
mod types;

// ---------------------------------------------------------------------------
// Re-exports: Types
// ---------------------------------------------------------------------------

pub use types::{CrossingDirection, CrossingEvent, CulminationEvent, CulminationKind};

// ---------------------------------------------------------------------------
// Re-exports: Search Options
// ---------------------------------------------------------------------------

pub use search::SearchOpts;

// ---------------------------------------------------------------------------
// Re-exports: Core Computation
// ---------------------------------------------------------------------------

// fixed_star_altitude_rad moved to stellar module

// ---------------------------------------------------------------------------
// Re-exports: Event Finding
// ---------------------------------------------------------------------------

pub use events::{
    above_threshold, altitude_ranges, below_threshold, crossings, culminations, AltitudeEventsExt,
};

// ---------------------------------------------------------------------------
// Re-exports: Trait & Provider Functions
// ---------------------------------------------------------------------------

pub use provider::AltitudeProvider;

// ---------------------------------------------------------------------------
// Re-exports: Fallible providers and orbital targets
// ---------------------------------------------------------------------------

pub use orbital::{
    InvalidOrbitalSearchStep, LookAngles, LookWindowError, OrbitalAltitudeError,
    OrbitalAltitudeTarget,
};
pub use try_provider::{
    try_above_threshold, try_altitude_ranges, try_below_threshold, try_crossings, try_culminations,
    TryAltitudeEventsExt, TryAltitudeProvider,
};
