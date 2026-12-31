// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Traits and epochs needed by most programs
//!
//! ```
//! use siderust::prelude::*;
//! ```
//!
//! The prelude contains the traits whose methods are otherwise invisible, the
//! transform context they take, and the epoch types. It has no free functions
//! and no model types: a scientific model is always named by its own path.
//!
//! A name is added here only when most programs need it. Adding one is a
//! compatible change; removing one is a breaking change.
//!
//! ```
//! use siderust::bodies::Sun;
//! use siderust::catalogs::observatories::ROQUE_DE_LOS_MUCHACHOS;
//! use siderust::event::altitude::SearchOpts;
//! use siderust::prelude::*;
//! use siderust::qtty::{Days, Degrees};
//!
//! let start = J2000.to::<MJD>();
//! let window = Interval::new(start, start + Days::new(1.0));
//! let site = ROQUE_DE_LOS_MUCHACHOS.geodetic();
//! let nights = Sun.below_threshold(&site, window, Degrees::new(-18.0), SearchOpts::default());
//! assert!(!nights.is_empty());
//! ```

pub use crate::coordinates::transform::{
    AstroContext, DirectionAstroExt, PositionAstroExt, SphericalDirectionAstroExt, VectorAstroExt,
};
pub use crate::event::altitude::{
    AltitudeEventsExt, AltitudeProvider, TryAltitudeEventsExt, TryAltitudeProvider,
};
pub use crate::event::azimuth::AzimuthProvider;
pub use crate::time::{Interval, JulianDate, ModifiedJulianDate, Time, J2000, JD, MJD, TT, UTC};
pub use crate::trajectory::{
    BoundedTrajectory, FiniteTrajectory, GeocentricTrajectory, PiecewiseTrajectory,
    StateTrajectory, Trajectory,
};
