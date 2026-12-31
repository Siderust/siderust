// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Siderust
//!
//! Strongly typed astronomy, astrodynamics, and mission analysis.
//!
//! Compose typed scientific providers, trajectories, and analysis workflows
//! on stable public contracts. The
//! [Siderust manual](https://github.com/Siderust/siderust/tree/main/doc)
//! covers usage, model selection, scientific conventions, and validation evidence.
//!
//! ## Scientific scope
//!
//! - Strongly-typed coordinates (center + frame + unit encoded in the type system)
//! - Ephemerides (full or compact VSOP87/ELP2000; runtime JPL DE4xx)
//! - Observation planning (altitude periods, crossings, culminations, azimuth windows)
//! - Atmospheric refraction and extinction (airmass, optical depth, scattering)
//! - Sky brightness and lunar photometry (phase geometry, albedo, spectral radiance)
//! - Time handling (via the `tempoch` crate, re-exported as [`time`])
//! - Keplerian / conic orbits and satellite mechanics
//! - Photometric passbands and throughput (optional `photometry` feature)
//!
//! ## API pillars
//!
//! - **Coordinates**: `cartesian::{Position, Direction, Velocity, ...}` and
//!   `spherical::{Position, Direction}` parameterized by `Center`, `Frame`, and `Unit`.
//! - **Transforms**: frame rotations + center shifts with compile-time guarantees.
//! - **Altitude API**: `AltitudeProvider` plus `above_threshold`, `below_threshold`,
//!   and `altitude_ranges` for crossings, culminations, and altitude periods.
//! - **Ephemeris backends**: static [`ephemeris::Ephemeris`] models and
//!   borrowed [`ephemeris::DynEphemeris`] providers, including runtime JPL DE4xx.
//! - **Serde**: optional `serde` feature for public types.
//!
//! ## Import paths
//!
//! Every item has one canonical path, inside the module that owns it, for
//! example [`event::altitude::crossings`]. The crate root re-exports only the
//! modules, the public dependencies and the epoch names [`J2000`],
//! [`JulianDate`] and [`ModifiedJulianDate`] with their format markers.
//!
//! - [`prelude`] brings the extension and provider traits into scope.
//! - [`coordinates::prelude`] adds the coordinate type aliases.
//! - [`mission::prelude`] adds the trajectory, attitude and pointing types.
//!
//! The [stability policy](https://github.com/Siderust/siderust/blob/main/doc/reference/stability.md)
//! states which items downstream code can rely on.
//!
//! ## Crate composition
//!
//! `siderust` is an orchestration crate that composes the specialized
//! Siderust sub-crates. Each sub-crate owns a distinct concern:
//!
//! | Crate | Owns |
//! |-------|------|
//! | `siderust` | Astronomy API, coordinate transforms, observation planning, ephemeris front-end, satellite workflows, POD |
//! | [`siderust_archive`] | Scientific datasets, manifests, checksums, provenance, generated coefficient snapshots |
//! | `tempoch` | Time scales (TT/TAI/UTC/UT1/TDB/TCG/TCB), ΔT, EOP, active time-data status |
//! | `qtty` | Physical units and typed quantity arithmetic |
//! | `affn` | Typed affine geometry, coordinate and frame types |
//! | `sinum` | Chebyshev / polynomial interpolation |
//! | `apside` | Keplerian orbital primitives |
//! | `principia` | Dynamics and physical force-model primitives |
//! | `optica` | Photometry and optics primitives |
//!
//! ## Crate Modules
//!
//! - [`coordinates`]             : Cartesian & Spherical coordinate types and transformations; includes the [`SkyGrid`](coordinates::SkyGrid) sampling utility
//! - [`healpix`]                 : Typed HEALPix full-sky grid, index, and map primitives
//! - [`starlight`]               : Stellar surface-brightness HEALPix map builder and validators
//! - [`targets`]                 : `CoordinateWithPM<T>` + `Trackable` trait for observation targets
//! - [`time`]                    : Thin re-export facade over `tempoch`; adds TT-default [`JulianDate`] / [`J2000`] aliases
//! - [`astro`]                   : Aberration, nutation, precession, sidereal time, conic helpers, event support, orbits, orbital mechanics, and optional DSST adapters and trajectories
//! - [`ephemeris`]               : Ephemeris traits and backends (VSOP87, ELP2000, DE4xx, Pluto); coefficient tables from [`siderust_archive`]
//! - [`event`]                   : Altitude/azimuth/lunar/solar/stellar event-search APIs
//! - [`bodies`]                  : Planets, stars, satellites, asteroids, comets, and built-in catalogs
//! - [`mission`]                 : Mission geometry, runtime context, site metadata, spacecraft attitude, target pointing, maneuver trajectories, attitude environment loads, and attitude or coupled spacecraft trajectories
//! - [`trajectory`]              : Trajectory contracts shared by propagators, event searches, pointing, maneuvers, and attitude
//! - [`catalogs`]`::observatories` : Predefined observatory locations (Roque, Paranal, Mauna Kea, La Silla)
//! - [`prelude`]                 : Traits needed by most programs
//! - [`qtty`]                    : Re-exports of typed quantity newtypes from the `qtty` crate
//! - [`formats`]                 : Low-level binary file-format parsers (e.g. SPICE DAF/SPK)
//! - `atmosphere` *(optional)* : Atmospheric refraction, extinction, airmass, and optical-depth models (`atmosphere` feature)
//! - `photometry` *(optional)* : Astronomical photometric passbands and throughput unit (`photometry` feature)
//! - Dataset catalog, manifests, and runtime ephemeris download: [`siderust_archive`] crate
//!
//! ## Public dependencies
//!
//! Crates whose types form part of Siderust's public API are re-exported so
//! applications do not need to add matching direct dependencies merely to name
//! those types: [`affn`], [`apside`], [`chrono`], [`optica`], [`principia`], and [`tempoch`].
//! Typed quantities are available through Siderust's compatibility-enhanced
//! [`qtty`] facade.
//!
//! ## Error-handling conventions
//!
//! `siderust` deliberately uses three distinct error-reporting patterns;
//! they are not interchangeable.  The choice tells you something about the
//! contract of the function:
//!
//! | Pattern                        | Meaning                                                        |
//! |--------------------------------|----------------------------------------------------------------|
//! | `-> Result<T, ConcreteError>`  | A *recoverable, domain-specific* failure (bad input, no convergence, dataset out of range). The error type is module-local and documented. |
//! | `-> Option<T>`                 | A *lookup* that may legitimately have no answer (e.g. no event in the requested window, parameter outside the table's interpolation range). The `None` semantics are documented in the `# Returns` section of every public `Option`-returning function. |
//! | `panic!` / `unwrap` / `expect` | A **bug or contract violation**: a non-finite Julian Date, an inverse of a singular rotation, an inconsistent type-system state, or a corrupt build-time table. Public functions that may panic carry a `# Panics` section. |
//!
//! When extending the public API, prefer `Result` over `Option` whenever the
//! caller might want to know *why* there is no answer (e.g. "out of EOP
//! range" vs "no event").  Reserve panics for true invariant violations,
//! and document the trigger in the `# Panics` section.
//!
//! ## Minimal Example
//!
//! ```rust
//! # #[cfg(feature = "full-ephemeris")]
//! # fn main() {
//! use siderust::{bodies::Mars, J2000};
//!
//! let mars = Mars::vsop87e(J2000);
//! println!("{mars:?}");
//! # }
//! # #[cfg(not(feature = "full-ephemeris"))]
//! # fn main() {}
//! ```
//!
//! For a runnable tour of the library, see the `examples/` directory.
//!
//! ## `std` / `no_std`
//!
//! Defaults enable `std`, `serde`, `full-ephemeris` and `full-nutation`.
//! With defaults disabled, select `full-ephemeris` or `embedded-compact`.
//! For example, a compact `no_std` + `alloc` dependency is
//!
//! ```toml
//! siderust = { version = "0.19", default-features = false, features = ["embedded-compact"] }
//! ```
//!
//! Filesystem, OS I/O, and `Utc::now` require `std`. Features such as
//! `runtime-data`, `spice`, and `pod` imply `std`.

#![cfg_attr(not(feature = "std"), no_std)]
#![cfg_attr(not(feature = "std"), allow(unused_imports))]

extern crate alloc;

pub(crate) use ::qtty as ext_qtty;

// Keep public dependency types reachable through the exact crate instances
// used to compile Siderust. This follows the same pattern as `affn::qtty` and
// avoids making consumers declare these crates solely to name API types.
pub use affn;
pub use apside;
pub use chrono;
pub use optica;
pub use principia;
pub use tempoch;

pub mod astro;
#[cfg(feature = "atmosphere")]
pub mod atmosphere;
pub mod bodies;
pub mod catalogs;
pub mod checksum;
pub mod coordinates;
#[cfg(not(any(feature = "full-ephemeris", feature = "embedded-compact")))]
compile_error!("enable full-ephemeris or embedded-compact");

pub mod ephemeris;
pub mod event;
pub mod formats;
pub mod healpix;
pub mod mission;
#[cfg(feature = "photometry")]
pub mod photometry;
#[cfg(feature = "pod")]
pub mod pod;
pub mod prelude;
pub mod qtty;
#[cfg(feature = "spice")]
pub mod spice;
pub mod starlight;
pub mod targets;
pub mod time;
pub mod trajectory;

pub(crate) use siderust_archive as archive;

// The epoch types every API takes. Everything else is named through its module
// or through `prelude`.
pub use time::{JulianDate, ModifiedJulianDate, J2000, JD, MJD};

pub(crate) mod macros;

#[cfg(feature = "bench-internals")]
#[doc(hidden)]
#[path = "../benches/support/internals.rs"]
pub mod bench_internals;

// Compile the Rust blocks of the manual with the documentation tests, so the
// published snippets follow the API. The migration guide is not listed because
// its blocks are fragments.
#[cfg(all(doctest, feature = "full-ephemeris", feature = "full-nutation"))]
mod manual {
    #[doc = include_str!("../README.md")]
    mod readme {}
    #[doc = include_str!("../doc/getting-started/quickstart.md")]
    mod quickstart {}
    #[doc = include_str!("../doc/guides/coordinate-transformations.md")]
    mod coordinate_transformations {}
    #[doc = include_str!("../doc/guides/satellite-visibility.md")]
    mod satellite_visibility {}
    #[doc = include_str!("astro/dynamics/README.md")]
    mod dynamics {}
    #[doc = include_str!("astro/sgp4/README.md")]
    mod sgp4 {}
    #[doc = include_str!("event/solar/README.md")]
    mod solar {}
}
