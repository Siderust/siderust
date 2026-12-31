# Siderust

[![Crates.io](https://img.shields.io/crates/v/siderust.svg)](https://crates.io/crates/siderust)
[![Docs.rs](https://docs.rs/siderust/badge.svg)](https://docs.rs/siderust)
[![CI](https://github.com/Siderust/siderust/actions/workflows/github-ci.yml/badge.svg)](https://github.com/Siderust/siderust/actions/workflows/github-ci.yml)
[![License: AGPL-3.0-only](https://img.shields.io/badge/license-AGPL--3.0--only-blue)](LICENSE)

> **Strongly typed astronomy, astrodynamics, and mission analysis in Rust.**

Siderust provides composable APIs for coordinate transformations, planetary and lunar ephemerides, time scales, observation, and mission analysis. Reference centers, frames, and physical units are represented in types, so many invalid combinations are compile-time errors. Automated tests, documented physical conventions, and reproducible computational workflows support the [public API stability commitment](doc/reference/stability.md).

**[API documentation](https://docs.rs/siderust) · [Runnable examples](examples/README.md) · [Crates.io](https://crates.io/crates/siderust) · [Report an issue](https://github.com/Siderust/siderust/issues)**

The [satellite region example](examples/33_surface_windows.rs) predicts overflight and circular nadir sensor coverage on a configurable sphere.

## Quick Start

Add Siderust to a Rust project:

```bash
cargo add siderust
```

Calculate the Earth–Mars separation at the J2000 epoch using the bundled VSOP87 model:

```rust
use siderust::bodies::solar_system::{Earth, Mars};
use siderust::time::J2000;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let earth = Earth::vsop87a(J2000);
    let mars = Mars::vsop87a(J2000);

    println!("Earth–Mars separation at J2000: {}", earth.try_distance_to(&mars)?);
    Ok(())
}
```

Or run a complete example from the repository:

```bash
git clone https://github.com/Siderust/siderust.git
cd siderust
cargo run --example 08_solar_system
```

No external JPL kernel is required for these VSOP87 examples. For more workflows, see the [example gallery](examples/README.md).

## Why Siderust?

- **Catch coordinate mistakes early.** Positions carry their reference center, frame, and units in Rust types; incompatible coordinate operations cannot be mixed silently.
- **Start without downloading large datasets.** Analytical VSOP87 planetary and ELP2000 lunar ephemerides are available by default; JPL DE4xx BSP kernels can be loaded separately at runtime.
- **Go beyond ephemerides.** Work with coordinate transformations, observatory sites, altitude windows, TLE/SGP4 workflows, and optional precise orbit determination.
- **Choose your environment.** Use the [portability matrix](doc/reference/portability.md) to choose between the default host build and offline `no_std` builds with `alloc`.

**Scientific use:** Accuracy and coverage depend on the chosen model, epoch, time data, and reference frame. See the [tests](tests/), [dataset guidance](doc/reference/features-and-data.md), and [benchmark methodology](benches/README.md) before selecting a backend for a precision-sensitive workflow.

## Documentation map

- **Upgrading:** [Migrate from Siderust 0.19](doc/guides/migrating-from-0.19.md) · [Migrate to affn 0.13](doc/guides/affn-013-migration.md) · [API stability](doc/reference/stability.md)
- **Getting started:** [Installation](#installation) · [Examples](#examples) · [Supported feature flags](#supported-feature-flags)
- **Core concepts:** [Features](#features) · [Coordinate systems](#coordinate-systems) · [Units and physical quantities](#units--physical-quantities)
- **Data and internals:** [Scientific archive](#scientific-archive) · [Crate layout](#crate-layout) · [Benchmarks](benches/README.md)
- **Community:** [Roadmap](#roadmap) · [Contributing](#contributing) · [License](#license) · [Acknowledgments](#acknowledgments)

---

## Supported Feature Flags

| Feature        | Default | What it enables |
|----------------|---------|-----------------|
| `std`          | ✔       | Standard library (filesystem, OS I/O, `Utc::now`); implies heap via always-on `alloc` |
| `serde`        | ✔       | Serialization support and runtime TOML observatory catalogs (default) |
| `full-ephemeris` | ✔ | Full VSOP87 and ELP2000-82B series |
| `full-nutation` | ✔ | IAU 2000A and 2006A nutation models |
| `embedded-compact` | | Truncated series with [bounded coverage](doc/guides/embedded.md) |
| `atmosphere`   |         | Atmospheric tables and radiative transfer helpers |
| `photometry`   |         | Photometric passbands and throughput unit (Johnson–Cousins UBVRI) |
| `spice`        |         | High-level SPICE kernel context (`SpiceContext`, `KernelSet`); implies `std` |
| `terrain`      |         | Build a geometric horizon from supplied elevations on WGS84 or a sphere. Enables `std` and `geographiclib-rs`. See the [terrain example](examples/34_terrain_horizon.rs). |
| `gnss`         |         | Ground receiver visibility and unweighted dilution of precision (DOP). Enables `std` and `faer`. |
| `pod`          |         | Precise Orbit Determination toolkit (WLS, EKF, force models, I/O); implies `std` |
| `pod-parquet`  |         | Parquet residuals writer (implies `pod`) |
| `pod-doris`    |         | DORIS RINEX observation parser (implies `pod`) |
| `dsst`         |         | Explicit adapters from Siderust providers to Apside DSST models, plus mean propagation and osculating trajectory sampling |
| `runtime-data` |         | Runtime dataset-loading helpers via `siderust-archive`; implies `std` |

> **`no_std`:** disable defaults and select `embedded-compact` or `full-ephemeris`.
> The library requires `alloc`. Byte-oriented
> parsers (TLE, SCK, SPICE SPK from `&[u8]`) and analytical ephemerides remain
> available; filesystem/I/O format helpers and POD require `std`.
> C ABI bindings live in the separate `siderust-ffi` crate.
> `f128` quad-precision is not supported.

---

## Features

| Category                | What you get                                                                                                                                                                  |
| ----------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Coordinate Systems**  | `Position` and spherical `Direction` types parameterised by `ReferenceCenter`, `ReferenceFrame`, and `Unit`. Compile‑time guarantees prevent mixing frames by accident.       |
| **Target Tracking**     | `Target<T>` couples any coordinate with an observation epoch and optional `ProperMotion`, enabling extrapolation & filtering.                                                  |
| **Physical Units**      | Strongly typed `Mass`, `Length`, `Angle`, `Velocity`, `Duration` & more via the [`qtty`](https://crates.io/crates/qtty) crate, dimensional correctness at compile time.       |
| **Celestial Mechanics** | VSOP87 & ELP2000 theories, Pluto (Meeus/Williams), light‑time & aberration, nutation & precession, apparent Sun & Moon, culmination searches, full Vallado/AFSPC SGP4/SDP4 from TLE. |
| **Planetary / lunar orientation** | Generic `body_orientation` over IAU body, ephemeris, geocentric/topocentric center, and equatorial sky frame; Mars/Saturn conveniences; lunar bright-limb position angle. |
| **Ephemeris Backends**  | Pluggable `Ephemeris` / `DynEphemeris` traits: `Vsop87Ephemeris` (default), `CompactEphemeris` (opt-in) and [`RuntimeEphemeris`](https://docs.rs/siderust/latest/siderust/ephemeris/struct.RuntimeEphemeris.html) for JPL DE4xx BSP files at runtime. |
| **Trajectories**        | SGP4, Kepler, numerical, maneuver and DSST trajectories share the capabilities in `trajectory`. Visibility, coverage and physical analyses require the capabilities relevant to each calculation. |
| **Altitude API**        | Unified `AltitudeProvider` trait for Sun, Moon, stars, and arbitrary ICRS directions; find crossings, culminations, `altitude_ranges`, `above_threshold`, and `below_threshold` periods.|
| **Catalogs & Bodies**   | Built‑in Sun→Neptune, asteroids (Ceres, Bennu, Apophis), comets (Halley, Encke, Hale-Bopp), a starter star catalog, typed Gaia DR3 raw/domain ingestion, + helpers for custom datasets. |
| **Starlight & Photometry** | HEALPix stellar surface-brightness maps, S10 diagnostics, passband-aware Gaia XP sampled-spectrum photon-flux integration, and typed passband-integrated stellar source records. |
| **Observatories**       | TOML-backed built-in and runtime-extensible sites using one typed `Observatory` model.                                                                                       |

Coordinate algebra and reusable conic geometry are provided by [`affn`](https://crates.io/crates/affn); Kepler-equation solving and domain-neutral conic propagation live in [`apside`](https://crates.io/crates/apside); `siderust` adds astronomy-specific time, frame transforms, ephemeris backends, and body/observer orchestration on top.

### API Design Pillars

Siderust is built on two cross-cutting principles documented in
[the authoring guide](doc/contributing/documentation.md):

1. **Typed physical operations.** Quantities and coordinate types preserve
   units, time scales, reference frames and centers across operations.
   Dimensionless coefficients and numerical tolerances can use scalar types.

2. **Explicit model selection.** Use type parameters for statically selected
   models, for example `to_frame_as::<EquatorialFrame, Iau2006A>(jd)`.
   Borrowed or shared scientific providers support runtime model and dataset
   selection where applications need it.

### Astrometry Compliance Note

- Stellar aberration uses the full special-relativistic (Lorentz) formula per IERS Conventions (2020, §7.2). Annual aberration uses barycentric Earth velocity from the configured ephemeris. Topocentric aberration adds the diurnal `ω×r` term.
- The Earth-orientation chain now exposes public frame transforms for `GCRS ↔ CIRS ↔ TIRS ↔ ITRF/ECEF`, plus the usual inertial and operational frames (`ICRS`, `ICRF`, `EME2000`, `TEME`, `Galactic`, planetary body-fixed).
- Local orbital frames (`RTN`, `LVLH`, `VNC`) and covariance transport in those frames are first-class via [`astro::dynamics::frames::LocalOrbitalFrame`] and [`astro::dynamics::covariance::StateCovariance`], built from a typed [`OrbitState`].

---

## Scientific Archive

Large scientific datasets — VSOP87, IAU 2000A nutation, ELP2000-82B,
Sun-Earth Lagrange Chebyshev kernels, SPICE time/frame/constants kernels,
and dataset generators/validators — live in the separate
[`Siderust/archive`](https://github.com/Siderust/archive) repository. It is
maintained independently rather than as a Git submodule.

All archive metadata uses **TOML** (`MANIFEST.toml`, per-family
`manifest.toml`). Binary payloads use their authoritative formats (SPICE
`.bsp`, Siderust Chebyshev Kernel `.sck`, raw `.dat`). The archive layout,
manifest schema, and regeneration recipes are documented in
[Archive README](https://github.com/Siderust/archive/blob/main/README.md) and
[archive manifest schema](https://github.com/Siderust/archive/blob/main/schema/archive-manifest-v1.md).

The default `siderust` build does **not** require a separate archive checkout.
Large scientific datasets (VSOP87, ELP2000, nutation, gravity, atmosphere, Pluto)
are embedded via the [`siderust-archive`](https://crates.io/crates/siderust-archive)
crate which is a regular Cargo dependency.  JPL DE4xx kernels are resolved at
runtime from the local filesystem or downloaded on demand via `runtime-data`.

---

## Installation

Add to your `Cargo.toml`:

```toml
[dependencies]
siderust = "0.19"
```

VSOP87/ELP2000 coefficients, nutation tables, and EOP data are provided by
[`siderust-archive`](https://crates.io/crates/siderust-archive) (scientific
datasets, manifests, checksums, provenance) and
[`tempoch`](https://crates.io/crates/tempoch) (UTC/TAI/TT/UT1/TDB time scales,
ΔT, and EOP freshness). Optional JPL kernels are downloaded on demand when the
corresponding feature is enabled; see [dataset guidance](doc/reference/features-and-data.md).

### Ephemeris Backends

With `full-ephemeris`, the default backend is `Vsop87Ephemeris` (VSOP87 and ELP2000-82B). With only `embedded-compact`, it is `CompactEphemeris`. See [features and data](doc/reference/features-and-data.md) for model selection and coverage.

JPL DE440/DE441 (and other NAIF BSP kernels) are provided at **runtime** via [`RuntimeEphemeris`](https://docs.rs/siderust/latest/siderust/ephemeris/struct.RuntimeEphemeris.html):

```toml
[dependencies]
siderust = { version = "0.19", features = ["runtime-data"] }
```

```rust,no_run
use siderust::ephemeris::{DynEphemeris, RuntimeEphemeris};
use siderust::time::J2000;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let eph = RuntimeEphemeris::from_bsp("/path/to/de440.bsp")?;
    let earth = eph.earth_heliocentric(J2000);
    println!("{earth}");
    Ok(())
}
```

With `runtime-data`, [`siderust_archive::jpl::DatasetManager`](https://docs.rs/siderust-archive/latest/siderust_archive/jpl/struct.DatasetManager.html) can download kernels on first use (see example `12_runtime_ephemeris`).

Full analytical series with `no_std` and `alloc`:

```toml
[dependencies]
siderust = { version = "0.19", default-features = false, features = ["full-ephemeris", "full-nutation"] }
```

Combine with other features (for example `serde`):

```toml
[dependencies]
siderust = { version = "0.19", features = ["runtime-data", "serde"] }
```

### JPL datasets (runtime, not compile-time features)

DE kernels are **not** embedded at compile time. Typical files:

- `de440.bsp` (~120 MB)
- `de441_part-2.bsp` (~1.65 GB)

Prefetch into a persistent cache (optional):

```bash
export SIDERUST_DATASETS_DIR="$HOME/.cache/siderust"
# optional: from the Siderust root, with a separate archive clone at ../archive
../archive/scripts/prefetch_datasets.sh --de440
```

`cargo test --all-features` does **not** download JPL kernels by itself. Use `cargo test --features runtime-data` when exercising download paths, or point `SIDERUST_BSP_PATH` at a local BSP for integration tests (see `tests/test_jpl_real_backend.rs`).

CI sets `SIDERUST_JPL_STUB=all` for deterministic `--all-features` jobs. For local parity:

```bash
SIDERUST_JPL_STUB=all cargo test --all-features
```

Real-kernel validation (manual / optional workflow):

```bash
SIDERUST_BSP_PATH=/path/to/de440.bsp cargo test --test test_jpl_real_backend
SIDERUST_BSP_PATH=/path/to/de440.bsp cargo bench --bench de441
```

Coverage:
- Fallible JPL APIs such as `try_position`, `try_velocity`, and `try_position_velocity` return an error outside the Chebyshev segment coverage.
- The legacy infallible JPL APIs are retained for compatibility and panic with an explicit out-of-range message instead of silently extrapolating.
- Earth-orientation lookups are keyed by UTC/MJD. The default IERS provider uses `tempoch`'s bundled EOP data and reports missing coverage rather than fabricating zero EOP values. Use `NullEop` only when a documented zero-EOP approximation is intended.

---

## Coordinate Systems

Siderust encodes both the **origin** and the **orientation** of every coordinate at the type level:

```rust
use siderust::coordinates::{cartesian, centers::*, frames::*};
use siderust::qtty::unit::AstronomicalUnit;

// Position of Mars in the Heliocentric Ecliptic frame
let mars_helio = cartesian::Position::<Heliocentric, EclipticMeanJ2000, AstronomicalUnit>::new(1.5, 0.0, 0.0);
```

Impossible states (e.g. adding heliocentric and geocentric positions) simply do not compile.

The public frame set includes:
- inertial / catalogue frames: `ICRS`, `ICRF`, `EquatorialMeanJ2000`, `EME2000`, `EquatorialMeanOfDate`, `EquatorialTrueOfDate`, `FK4B1950`, `Galactic`
- Earth-rotation chain frames: `GCRS`, `CIRS`, `TIRS`, `ITRF`, `ECEF`
- operational / mission frames: `TEME`, `Horizontal`, and the planetary body-fixed frames

### Compile-Time vs Runtime Safety

For most centers (`Barycentric`, `Heliocentric`, `Geocentric`) all invariants are
enforced at **compile time** with zero runtime cost (`Params = ()`).

**Surface observers** (`SurfaceSite::<Moon>`, `SurfaceObserver<B>`, …) provide
geometric Alt/Az from Earth, Moon, Mars, and other supported bodies through one
ENU pipeline. Start with `examples/22_moon_surface_quickstart.rs`, then
`examples/21_body_surface_horizontal.rs`. Earth also keeps the distinct
`Topocentric` / GMST–GAST path (`examples/19_horizontal_coordinates.rs`).
Longitude is always east-positive internally; Mars SPICE planetographic
longitudes are west-positive and must be converted explicitly
(`BodySurfaceModel::east_positive_longitude`). Azimuth is north through east;
altitude is above the reference-surface horizon (not terrain-occulted). Lunar
observations use the analytical NAIF `IAU_MOON` Mean-Earth model
(`MoonIauMeanEarth`; legacy alias `MoonPrincipalAxes`), **not** JPL DE
`MOON_PA` / binary-PCK `MOON_ME`. Finite `Position<C,F,U>` targets include
parallax; a distance-free `Direction<F>` does not invent a range.

**Batch horizon observations** use
[`coordinates::transform::horizontal::batch`](src/coordinates/transform/horizontal/batch.rs).
Use `at_epoch` for a catalog of fixed mean J2000 directions or `over_epochs`
for one direction on a TT time grid. Both return altitude and azimuth in
input order, with an explicit result per sightline. The geometric projection
requires Earth orientation coverage from the selected provider.

**Parameterized centers** (`Topocentric`, `Bodycentric`, `SurfaceObserver`) carry runtime data
(e.g., a `Geodetic<ECEF>` site). The *center type* is still checked at compile time, but
*parameter equality* (e.g., "are these two positions at the same site?") is
checked at **runtime**:

| API | Behaviour with parameterized centers |
|-----|-----------------------|
| `pos_a - pos_b` | Does not compile. The operator needs a center without parameters |
| `checked_sub` | Returns `CenterParamsMismatchError` for different sites |
| `try_distance_to` | Returns `PositionError` for different sites |
| `Geodetic::<ECEF>::new` | Normalizes longitude and latitude, returns `Result` |

---

## Units & Physical Quantities

Siderust uses the [`qtty`](https://crates.io/crates/qtty) crate for dimensionally
typed quantities. The compiler prevents mixing incompatible units:

```rust
use siderust::qtty::{length::AstronomicalUnits, Days};

let distance = AstronomicalUnits::new(1.523); // Mars semi-major axis
let period   = Days::new(686.97);

// distance + period → compile error (length + time)
```

Common unit types: `AstronomicalUnit` (`Au`), `Kilometer` (`Km`), `Meter`,
`Degree`, `Radian`, `Day`, `Second`, `AuPerDay`, and many more.

---

## Examples

The `examples/` directory is a curated tour of the crate’s major building blocks
(coordinates, transforms, altitude periods, ephemeris backends, serialization).

- Browse: [examples/README.md](examples/README.md)
- Run one: `cargo run --example 01_basic_coordinates`

Feature-gated examples:

```bash
# Runtime JPL ephemeris (BSP path argument or runtime-data download)
cargo run --example 12_runtime_ephemeris -- /path/to/de440.bsp
cargo run --features runtime-data --example 12_runtime_ephemeris

# Serde
cargo run --example 11_serde_serialization --features serde
```

## Observatory catalogs

Siderust uses one public `Observatory` model for both bundled sites and custom
sites loaded at runtime. The bundled scientific values are generated from the
canonical `data/observatories.toml` catalog and embedded at build time; no data
file lookup is needed after installation. With the default `serde` feature,
`ObservatoryCatalog::from_toml` and `ObservatoryCatalog::from_path` accept the
same `[[observatory]]` representation for user-provided catalogs.

Downstream crates should consume these Siderust records instead of maintaining
duplicate observatory coordinate registries. Site-specific calibrations remain
the downstream crate's responsibility.

## Crate Layout

| Module | Contents |
| --- | --- |
| `coordinates` | Cartesian and spherical types, frames, centers, transforms and observation corrections |
| `time`, `qtty` | Time scales from `tempoch` and quantities from `qtty` |
| `ephemeris` | `Ephemeris` and `DynEphemeris` with analytical, compact and JPL backends |
| `bodies`, `targets`, `catalogs` | Solar System bodies, stars, tracked targets, observatories and Gaia records |
| `event` | Altitude, azimuth, twilight, lunar phase, planetary orientation and occultation searches |
| `astro` | Earth orientation, precession, nutation, aberration, orbits, SGP4, numerical dynamics and DSST |
| `trajectory` | Contracts shared by propagators, searches, pointing, maneuvers and attitude |
| `mission` | Sites, sensors, coverage, pointing, maneuvers, attitude and environment loads |
| `formats` | TLE, SPICE, CCSDS, RINEX and other file formats |
| `healpix`, `starlight`, `atmosphere`, `photometry` | Sky maps and optical models |
| `pod`, `spice` | Orbit determination and SPICE kernel contexts |
| `prelude` | Traits needed by most programs |

Import each item from the module that owns it. The
[stability policy](doc/reference/stability.md) states what downstream code can
rely on.

---

## Roadmap

* [ ] GPU acceleration via `wgpu` (experiment)

Scientific validation and planned features are tracked in the
[issues](https://github.com/Siderust/siderust/issues).

---

## Contributing

Contributions are welcome, including documentation fixes, runnable examples, reference-data comparisons, and bug reports. Start with the [open issues](https://github.com/Siderust/siderust/issues) or the [examples](examples/README.md).

1. Fork and clone the repository; create a feature branch.
2. Follow the [authoring conventions](doc/contributing/documentation.md) for public APIs and scientific documentation.
3. Run `cargo test && cargo clippy -- -D warnings` and add tests for behavioral changes.
4. Open a pull request describing the problem, approach, and validation performed.

For numerical discrepancies, please include the epoch, reference center/frame, units, selected model, and an independent reference when available.

By participating you agree to follow the [Rust Code of Conduct](https://www.rust-lang.org/policies/code-of-conduct).

If Siderust helps your work, [star the repository](https://github.com/Siderust/siderust) or share a reproducible example to help others discover it.

---

## Citation

If you use Siderust in scientific work, cite the software using
[CITATION.cff](CITATION.cff) (or GitHub's **Cite this repository** menu).
Record the exact software version and cite the underlying astronomical
models and datasets relevant to your analysis.

---

## License

Copyright (C) 2026 Vallés Puig, Ramon

This project is licensed under the **GNU Affero General Public License v3.0 (AGPL-3.0)**.
The AGPL-3.0 ensures that:

- Any modifications and redistributions of the code (including as a network service) remain free and open.
- End users have access to the full source code, including any improvements or extensions made.

> **Note for commercial or proprietary use:**
> If you wish to incorporate this code into a closed-source or otherwise differently licensed project, a **dual-licensing** arrangement can be negotiated. Please contact the authors to discuss terms and conditions for a commercial or proprietary license that suits your needs.

---

## Acknowledgments

Big thanks to **Màrius Montón** ([@mariusmm](https://github.com/mariusmm)) for inviting me to his three-week Rust intro course at the Universitat Autònoma de Barcelona (UAB) in 2024 that nudge set this project in motion.
