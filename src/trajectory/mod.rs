// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Canonical trajectory contracts shared by every propagator and consumer.
//!
//! ## Scientific scope
//!
//! A *trajectory* maps a TT epoch onto the geocentric motion of one object.
//! Propagators differ in what they can state honestly: an interpolated
//! ephemeris may know only positions, SGP4 knows TEME position and velocity,
//! a maneuver plan has velocity jumps, and a mean-element theory reconstructs
//! a state that must not drive attitude-dependent loads. The contracts below
//! separate those capabilities so that a provider implements exactly what it
//! can support and a consumer requires exactly what it needs.
//!
//! ## Contracts
//!
//! | Trait | Promise | Typical consumer |
//! |-------|---------|------------------|
//! | [`GeocentricTrajectory`] | Position at an epoch | Visibility, overflight, coverage |
//! | [`StateTrajectory`] | Position **and** velocity at an epoch | Pointing, switching laws |
//! | [`BoundedTrajectory`] | Conservative [`OrbitMotionBounds`] | Certified event search |
//! | [`FiniteTrajectory`] | Closed [`Validity`] interval | Planning windows |
//! | [`PiecewiseTrajectory`] | Discontinuities and one-sided states | Maneuver analysis |
//! | [`InstantaneousTrajectory`] | The state is an instantaneous Cartesian solution | Attitude-dependent loads |
//!
//! | Provider | Frame | Position | State | Bounds | Finite | Piecewise | Instantaneous |
//! |----------|-------|:--:|:--:|:--:|:--:|:--:|:--:|
//! | [`DynamicsState`](principia::DynamicsState) (its own epoch only) | any | ✓ | ✓ | | | | ✓ |
//! | [`KeplerTrajectory`] | quasi-inertial | ✓ | ✓ | ✓ | | | ✓ |
//! | [`TlePropagator`](crate::astro::sgp4::TlePropagator) (SGP4) | TEME | ✓ | ✓ | ✓ | | | |
//! | `DsstTrajectory` (feature `dsst`) | ICRS | ✓ | ✓ | ✓ | | | |
//! | [`NumericalTrajectory`](crate::astro::dynamics::propagation::NumericalTrajectory) | any | ✓ | ✓ | | ✓ | | ✓ |
//! | [`ManeuverTrajectory`](crate::mission::maneuver::ManeuverTrajectory) | inertial | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
//! | [`CoupledTrajectory`](crate::mission::attitude::CoupledTrajectory) | ICRS | ✓ | ✓ | | ✓ | | ✓ |
//! | [`PrescribedOrbitTrajectory`](crate::mission::attitude::PrescribedOrbitTrajectory) | ICRS | ✓ | ✓ | | ✓ | | ✓ |
//!
//! Attitude keeps its own contract,
//! [`AttitudeTrajectory`](crate::mission::attitude::AttitudeTrajectory). An
//! object that carries both, such as a coupled propagation, implements both.
//!
//! ## Conventions
//!
//! * **Epochs** are [`Time<TT>`](crate::time::Time). Julian dates and modified
//!   Julian dates convert without loss through `Into`.
//! * **Center** is always [`Geocentric`](crate::coordinates::centers::Geocentric).
//!   Every current consumer relates the object to the Earth.
//! * **Frame** is the provider's native frame. It is never converted
//!   implicitly. Use [`InFrame`] to change it explicitly.
//! * **Errors** keep the provider's own type. [`ErasedTrajectory`] converts it
//!   to [`TrajectoryError`] when different providers share one collection.
//! * **Discontinuities** are never crossed by interpolation. An epoch on a
//!   boundary has two one-sided values selected with [`EventSide`].
//!
//! Apside's `TrajectoryProvider` is a different contract: it is indexed by
//! *elapsed seconds* from an implicit origin and feeds the Lambert transfer
//! search. Siderust consumers need absolute epochs, hence this module.
//!
//! ## Implementing a provider
//!
//! ```
//! use siderust::coordinates::{cartesian::Position, centers::Geocentric, frames::ICRS};
//! use siderust::qtty::unit::Kilometer;
//! use siderust::time::{Time, TT};
//! use siderust::trajectory::GeocentricTrajectory;
//!
//! /// A table lookup that knows positions only, so it implements only
//! /// `GeocentricTrajectory` and cannot be passed where a velocity is needed.
//! struct Fixed;
//!
//! impl GeocentricTrajectory for Fixed {
//!     type Frame = ICRS;
//!     type Error = core::convert::Infallible;
//!
//!     fn position_at(
//!         &self,
//!         _epoch: Time<TT>,
//!     ) -> Result<Position<Geocentric, ICRS, Kilometer>, Self::Error> {
//!         Ok(Position::new(42_164.0, 0.0, 0.0))
//!     }
//! }
//! ```
//!
//! A position-only provider cannot be used where velocity is required:
//!
//! ```compile_fail,E0277
//! # use siderust::coordinates::{cartesian::Position, centers::Geocentric, frames::ICRS};
//! # use siderust::qtty::unit::Kilometer;
//! # use siderust::time::{Time, TT};
//! # use siderust::trajectory::{GeocentricTrajectory, StateTrajectory};
//! # struct Fixed;
//! # impl GeocentricTrajectory for Fixed {
//! #     type Frame = ICRS;
//! #     type Error = core::convert::Infallible;
//! #     fn position_at(&self, _: Time<TT>) -> Result<Position<Geocentric, ICRS, Kilometer>, Self::Error> {
//! #         Ok(Position::new(42_164.0, 0.0, 0.0))
//! #     }
//! # }
//! fn needs_velocity(_: &impl StateTrajectory) {}
//! needs_velocity(&Fixed);
//! ```
//!
//! ## References
//!
//! - Vallado, D. A. (2013). *Fundamentals of Astrodynamics and Applications*,
//!   4th ed., §3.7 (frames) and §9.6 (mean and osculating elements).

mod bounds;
mod contracts;
mod erased;
mod frame;
mod kepler;
mod segment;
mod validity;

pub use bounds::{OrbitMotionBounds, OrbitMotionBoundsError};
pub use contracts::{
    BoundedTrajectory, FiniteTrajectory, GeocentricTrajectory, InstantaneousTrajectory,
    PiecewiseTrajectory, SingleEpochError, StateTrajectory,
};
pub use erased::{ErasedTrajectory, TrajectoryError};
pub use frame::{gcrs_to_icrs_axes, icrs_to_gcrs_axes, InFrame, QuasiInertialFrame};
pub use kepler::{KeplerTrajectory, KeplerTrajectoryError};
pub use segment::{Segment, SegmentError};
pub(crate) use validity::is_finite;
pub use validity::{EventSide, Validity, ValidityError};
