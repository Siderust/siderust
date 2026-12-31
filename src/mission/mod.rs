// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Mission-analysis building blocks
//!
//! ## Scientific scope
//!
//! Typed primitives for mission analysis: instrument field-of-view
//! geometry, terrain masking, observer-to-target line-of-sight solutions,
//! eclipse classification, orbit-relative geometry, and the runtime
//! context that aggregates these objects for operational use. These are
//! the math and metadata layers; mission-control execution, scheduling,
//! REST services, and operator-console workflows belong in **SatOps**.
//!
//! ## Technical scope
//!
//! - [`geometry`]: Line-of-sight azimuth/elevation/range, FoV
//!   containment, terrain masks, eclipse state, and orbit-relative
//!   geometry (beta angle, LST, LTAN).
//! - [`context`]: [`context::MissionContext`] — runtime mission-analysis
//!   context aggregating instrument and site catalogs.
//! - [`site`]: [`site::Location`] — observation-site / ground-station
//!   metadata.
//! - [`spacecraft`]: shared epoch-valid attitude and initial mass inputs for
//!   sensors and maneuvers.
//! - [`pointing`]: prescribed Sun, Earth, terrestrial and celestial pointing
//!   with yaw steering.
//! - [`maneuver`]: maneuver scheduling, piecewise trajectories and propagator
//!   capability checks.
//! - [`environment`]: explicit atmosphere, radiation, gravity and magnetic
//!   adapters for attitude-dependent drag, SRP, propulsion and torques.
//! - [`attitude`]: prescribed and dynamic attitude trajectories, optional
//!   coupled orbit-attitude propagation, and shared sensor, communication
//!   and force consumers.
//!
//! ## References
//!
//! - Vallado, D. A. (2013). *Fundamentals of Astrodynamics and
//!   Applications*, 4th ed. §1.2, §3.4, §3.7.
//! - Wertz, J. R. (2011). *Mission Geometry; Orbit and Constellation
//!   Design and Management*. §10.

#![forbid(unsafe_code)]

pub mod attitude;
pub mod context;
pub mod environment;
pub mod geometry;
pub mod maneuver;
pub mod pointing;
pub mod site;
pub mod spacecraft;

/// Trajectory, attitude and pointing vocabulary of mission programs.
///
/// ```
/// use siderust::mission::prelude::*;
/// ```
///
/// Models, policies and force-specific inputs are named by their own path.
pub mod prelude {
    pub use super::attitude::{AttitudeSample, AttitudeTrajectory};
    pub use super::geometry::{CircularFov, PointedCone, WindowSearch};
    pub use super::pointing::{PointingRequest, TargetPointing};
    pub use super::spacecraft::SpacecraftContext;
    pub use crate::prelude::*;
    pub use crate::trajectory::{
        ErasedTrajectory, EventSide, InFrame, InstantaneousTrajectory, KeplerTrajectory, Segment,
        TrajectoryError, Validity,
    };
    pub use principia::attitude::Provider as AttitudeProvider;
}
