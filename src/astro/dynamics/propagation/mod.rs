// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! High-level propagation helpers built on `principia`.

pub mod propagator;
mod trajectory;

pub use principia::propagation::{
    EventDetector, EventOccurrence, PropagationError, PropagationResult, RadialThresholdEvent,
};
pub use propagator::{
    Dop853Propagator, Dopri5Propagator, FixedRk4Adapter, Propagator, PropagatorConfig,
    Rk4Propagator,
};
pub use trajectory::{NumericalTrajectory, NumericalTrajectoryError};
