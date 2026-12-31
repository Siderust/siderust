// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Coordinates Module
//!
//! This module defines strongly typed spherical and cartesian coordinate systems used in astronomy.
//! The coordinate systems are implemented using Rust's type system with phantom types
//! to enforce compile-time safety. These phantom types represent the **frame** and **center** of
//! the coordinate system, ensuring that operations between incompatible coordinate systems are
//! disallowed unless explicitly converted. Moreover, thanks to the Unit module we can distinguish
//! the different vector types such as Directions (unitless), Position (length units) and Velocity
//! (Velocity Units), that enforce the compiler to validate any transformation of coordinates.

//! ## Key Concepts
//! - **Position, Direction and Velocity Types**: Both spherical and cartesian coordinates are parameterized
//!   by a reference center (e.g., `Heliocentric`, `Geocentric`), a reference frame (e.g., `EclipticMeanJ2000`, `EquatorialMeanJ2000`, `ICRS`),
//!   and a measure unit (`Dimensionless`, `LengthUnit`, `VelocityUnit`). This ensures that only compatible coordinates can be used together.
//! - **Phantom Types**: The `Center`, `Frame` and `Unit`types are zero-cost markers that encode coordinate semantics at compile time.
//! - **Type Safety**: Operations between coordinates are only allowed when their type parameters match, preventing accidental mixing of frames, centers or magnitude.
//! - **Conversions**: Seamless conversion between spherical and cartesian forms, and between different frames and centers, is provided via `From`/`Into` and the `Transform` trait.
//!
//! ## Compile-Time vs Runtime Safety
//!
//! **Most** reference centers (`Barycentric`, `Heliocentric`, `Geocentric`) use `Params = ()`,
//! so all coordinate invariants are enforced at **compile time** with no runtime overhead.
//!
//! **Parameterized** centers (`Topocentric`, `Bodycentric`, `SurfaceObserver`) carry runtime data
//! (e.g., [`Geodetic<ECEF>`](centers::Geodetic), [`BodycentricParams`](centers::BodycentricParams),
//! [`SurfaceObserverParams`](surface::SurfaceObserverParams)).
//! For these, the *center type* is still checked at compile time (you can't mix `Topocentric`
//! and `Geocentric` positions), but the specific *site/body parameters* are checked at **runtime**.
//!
//! | Center kind         | Params    | Frame/Center type safety | Parameter equality  |
//! |---------------------|-----------|--------------------------|---------------------|
//! | `Geocentric` etc.   | `()`      | compile-time             | compile-time (trivial `()`) |
//! | `Topocentric`       | `Geodetic<ECEF>`    | compile-time     | **runtime** (`assert!` or `Result`) |
//! | `Bodycentric`       | `BodycentricParams` | compile-time   | **runtime** (`assert!` or `Result`) |
//! | `SurfaceObserver<B>`| `SurfaceObserverParams` | compile-time (body in `B`) | **runtime** |
//!
//! Generic body-surface Alt/Az lives in [`surface`] and
//! [`transform::surface_horizontal`].
//!
//! Operations that require matching parameters (e.g., `Position - Position`, `distance_to`)
//! **panic** by default on mismatch in all build profiles. Non-panicking alternatives are
//! available via `checked_sub()` and `try_distance_to()`.
//!
//! Use [`Geodetic::<ECEF>::from_canonical`](affn::ellipsoidal::Position::from_canonical)
//! to validate geographic coordinates before constructing topocentric positions.
//!
//! Positions with different centers cannot be subtracted, and quantities with
//! different dimensions cannot be mixed:
//!
//! ```compile_fail,E0308
//! use siderust::coordinates::{cartesian::Position, centers::{Geocentric, Heliocentric}, frames::ICRS};
//! use siderust::qtty::unit::Kilometer;
//! fn mixed(
//!     a: Position<Geocentric, ICRS, Kilometer>,
//!     b: Position<Heliocentric, ICRS, Kilometer>,
//! ) {
//!     let _ = a - b;
//! }
//! ```
//!
//! ```compile_fail
//! use siderust::qtty::{Kilometers, Seconds};
//! let _ = Kilometers::new(1.0) + Seconds::new(1.0);
//! ```
//!
//! ## Module Organization
//!
//! The coordinate system is organized into several modules:
//!
//! ### Core Modules
//!
//! - **Reference frames and centers**: Trait definitions for orientation and origin in [`frames`] and [`centers`]
//! - **Cartesian types**: Vector, Direction, Position, Velocity in [`cartesian`]
//! - **Spherical types**: Direction, Position with astronomical extensions in [`spherical`]
//!
//! ### Additional Modules
//!
//! - **transform**: Generic transformations between coordinate systems and frames
//! - **observation**: Observer-dependent effects like aberration
//! - **horizontal**: Convention conversion helpers for horizontal (alt-az) coordinates
//!
//! The coordinate types are built on top of the `affn` crate (the pure geometry kernel).
//! Astronomy-specific frames, centers, and convenience methods are defined in this module.
//!
//! ## Coordinate Transform Architecture
//!
//! The coordinate system maintains a clean separation of concerns:
//!
//! - **Center transforms** (translations): Apply only to positions. Moving from geocentric to
//!   heliocentric is a pure vector subtraction. No observation effects.
//!
//! - **Frame transforms** (rotations): Apply to positions, directions, and velocities.
//!   Changing from ecliptic to equatorial is a pure rotation matrix.
//!
//! - **Observation transforms** (in [`observation`] module): Observer-dependent effects like
//!   aberration. These require explicit `ObserverState` and produce directions with explicit
//!   observational state (`Astrometric` or `Apparent`).
//!
//! ## Supported Reference Frames and Centers
//! - **Frames**: `EquatorialMeanJ2000`, `EquatorialMeanOfDate`, `EquatorialTrueOfDate`, `EclipticMeanJ2000`, `Horizontal`, `ICRS`, `ECEF`
//! - **Centers**: `Heliocentric`, `Geocentric`, `Barycentric`, `Topocentric`, `Bodycentric`
//!
//! ## Example
//! ```rust
//! use siderust::coordinates::spherical;
//! use siderust::coordinates::cartesian;
//! use siderust::coordinates::frames::EclipticMeanJ2000;
//! use siderust::qtty::*;
//!
//! // Create an ecliptic spherical direction (frame-only, no center)
//! let spherical = spherical::Direction::<EclipticMeanJ2000>::new(
//!     45.0 * DEG, 7.0 * DEG
//! ).unwrap();
//!
//! // Convert to cartesian coordinates
//! let cartesian: cartesian::Direction<EclipticMeanJ2000> = spherical.to_cartesian().expect("valid Cartesian projection");
//!
//! // Convert back to spherical coordinates
//! let spherical_converted: spherical::Direction<EclipticMeanJ2000> =
//!     spherical::Direction::from_cartesian(&cartesian);
//!
//! println!("Spherical -> Cartesian -> Spherical: {:?}", spherical_converted);
//! ```
//!
//! ## Submodules
//! - **frames**: Reference frame definitions (EclipticMeanJ2000, EquatorialMeanJ2000, ICRS, etc.)
//! - **centers**: Reference center definitions (Heliocentric, Geocentric, etc.)
//! - **cartesian**: Cartesian coordinate types and astronomical type aliases
//! - **spherical**: Spherical coordinate types and astronomical extensions
//! - **transform**: Generic transformations between coordinate systems and frames
//! - **observation**: Observational state types (`Astrometric`, `Apparent`), aberration, and the shared geometric/astrometric/apparent pipeline
//!
//! ## Prelude
//!
//! For ergonomic imports of extension traits:
//! ```rust,ignore
//! use siderust::coordinates::prelude::*;
//! ```

pub mod cartesian;
pub mod centers;
pub mod frames;
pub mod horizontal;
pub mod observation;
pub mod sampling;
pub mod spherical;
pub mod surface;
pub mod transform;
pub mod types;

pub use sampling::{SkyGrid, SkyGridCell};

/// Prelude module for convenient imports.
///
/// Import this to get access to all coordinate extension traits and common
/// coordinate type aliases:
///
/// ```rust
/// use siderust::coordinates::prelude::*;
/// ```
///
/// This includes:
/// - [`DirectionAstroExt`](transform::DirectionAstroExt) - Frame transforms for directions
/// - [`VectorAstroExt`](transform::VectorAstroExt) - Frame transforms for vectors
/// - [`PositionAstroExt`](transform::PositionAstroExt) - Frame and center transforms for positions
/// - [`AstroContext`](transform::AstroContext) - Context for transformations
/// - All concise type aliases from [`types`] (e.g. `IcrsDir`, `GeographicPos`, etc.)
pub mod prelude {
    pub use super::transform::{AstroContext, DirectionAstroExt, PositionAstroExt, VectorAstroExt};
    pub use super::types::*;
}
