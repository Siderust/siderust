# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed

- Find every crossing in the altitude searches. `above_threshold`, `below_threshold`,
  `altitude_ranges`, `crossings` and their `try_` counterparts lost one when a target
  culminated close to the threshold. For the Sun they also lost one near the ends of a
  window or near the 180° meridian. A period was then missing, or lasted until the end of
  the window. The searches now compare the precise altitude with the threshold at every
  turning point.

### Changed

- Searches of a year are faster for the Sun and the Moon, and for `altitude_ranges`.

## [0.19.0]

### Added

- Opt-in compact VSOP87E and ELP2000-82B backend for offline observations in 2020–2050.
- Lunar phase and bright-limb geometry from precomputed topocentric positions.
- Context-aware frame rotations preserve parameterized centers, including the observer site of a topocentric position.
- `project_position_with` and `project_direction_with` provide geometric true-of-date horizon projection. `unproject_position_with` and `unproject_direction_with` reverse it using the same epoch, observer and context.

- Epoch-aware stellar catalog cross-matching with typed angular distances,
  candidate counts, and explicit missing-proper-motion policies.
- Satellite visibility prediction (#148). `event::altitude::TryAltitudeProvider` and
  `TryAltitudeEventsExt` add fallible `try_above_threshold`, `try_below_threshold`,
  `try_altitude_ranges`, `try_crossings` and `try_culminations`, so propagation,
  time-conversion and Earth-orientation failures are returned instead of hidden.
  `OrbitalAltitudeTarget` adapts any `GeocentricTrajectory` to geometric
  ground-station elevation; `TlePropagator` implements the trajectory trait.
  Orbital targets use a target-aware, motion-bounded crossing search that finds
  short and grazing passes with far fewer trajectory evaluations than a resolved
  scan. `TlePropagator` exposes typed `mean_motion` (`AngularRate<Turn, Day>`) and
  `eccentricity` (`keplerian::Eccentricity`). The `AltitudeProvider` API and its
  behavior are unchanged.
  See the [satellite visibility guide](doc/guides/satellite-visibility.md).

### Changed

- Context-aware Earth horizon projection includes DUT1, polar motion, and observed CIP offsets. True-of-date equatorial frame rotations use the selected model equinox. The terrestrial chain applies observed celestial pole offsets directly to the CIP.
- Cached lunar altitudes use the same terrestrial orientation and local horizon basis as direct observations.
- Generic callers of the combined `PositionAstroExt::to` and `to_with` methods need the source-center bound `ReferenceCenter<Params = ()>`.
- Builds that disable defaults must explicitly select `full-ephemeris` or `embedded-compact`. Add `full-nutation` to retain the IAU 2006A default when disabling defaults.
- Topocentric lunar phase uses the selected ephemeris for both directions and distances.

- Correct the Earth rotation sign for observer parallax and align the CIO rotation with SOFA.

### Removed

- Removed `event::horizontal` helpers `geocentric_j2000_to_apparent_topocentric` and `geocentric_j2000_to_apparent_topocentric_with_ctx`. Compose `TransformCenter::to_center_with(site, tt, &ctx)` and `PositionAstroExt::to_frame_with::<EquatorialTrueOfDate, _>(&tt, &ctx)`, then convert to spherical coordinates if needed.
- Removed `equatorial_to_horizontal`, `equatorial_to_horizontal_true_of_date`, and `equatorial_to_horizontal_true_of_date_with_ctx` from the same module. Use `project_position_with(&equatorial, tt, &ctx)` and the observer stored in the position. Recompute the center translation to change observers. Use `project_direction_with` for a free sightline with an explicitly supplied site.

### Fixed

- Catalog proper-motion propagation uses the local ICRS tangent basis to
  preserve eastward motion at and near the poles.

## [0.18.1] - 2026-10-31

### Fixed

- Adopt `tempoch` 0.11.2 so EOP lookups reject fractional UTC MJDs beyond
  the final IERS sample and non-finite epochs, without changing valid
  in-coverage interpolation or leap-second-aware UT1 handling.

### Changed

- Synchronize `siderust` and `siderust-ffi` at 0.18.1, update the direct
  `tempoch` and `tempoch-ffi` dependencies to 0.11.2, and advance the
  reported FFI version to 1801 without changing public ABI layouts.


## [0.18.0]

Release preparation; no release date has been assigned.

### Added

- `CenterShiftProvider::try_shift`, `CenterShiftError` and
  `transform::try_to_center_with` for standard-center positions. Missing
  planetary capabilities and evaluation errors propagate through direct,
  reverse and composed shifts without substituting another model.
- `Ephemeris::try_pluto_barycentric` and checked legacy runtime segment
  construction; unsupported Pluto returns an explicit body-center error.

### Fixed

- Normalize public VSOP87A/E positions and velocities, and post-Laskar ELP82B
  positions, to the canonical IAU 2006 J2000 ecliptic using their separate
  published FK5 ties. ELP evaluates its documented TDB time argument.
- Planetary center translations consult the selected backend, including Pluto.
  Supported default-model calculations retain their existing model choices.
- ICRF-only SPK loaders reject mixed frames and unsupported types consistently
  for raw and parsed input. A selected higher-priority segment with invalid
  coefficients or an unavailable center chain no longer exposes stale data.
- Public J2000 frame-bias extensions share the transform pipeline's IAU 2006 matrix.

### Changed

- Analytical ephemeris numbers change while coordinate signatures remain
  backend-independent. FFI layouts remain unchanged; the ABI version reports 1800.
- Consolidate the physical conventions in [Frames and centers](doc/concepts/coordinates-and-frames.md).
  Permanent Cargo reference tests/fixtures remain; development-only reports,
  comparison utilities and datasets are removed.

### Breaking changes and migration

- `MoonIauMeanEarth` and `MoonPrincipalAxes` are distinct types. Migrate
  analytical `IAU_MOON` coordinates/transforms to `MoonIauMeanEarth`. Actual
  principal-axes realizations require data-backed SPICE orientation.
- Custom `CenterShiftProvider` implementations must implement `try_shift`
  returning `Result`. The existing `shift` and infallible coordinate transforms
  delegate to that implementation and panic on errors; use `try_to_center_with`
  or `try_shift` when missing capabilities or coverage must be handled.
- Custom Pluto backends implement `try_pluto_barycentric`; overriding only the
  infallible wrapper no longer supplies a center transformation. Planetary
  capability failures never implicitly select VSOP87 or catalogue data.
- ICRF-only SPK loaders now reject any unsupported frame/type, including unrelated
  segments; use frame-aware SPICE operations for kernels outside that contract.
  Runtime DE fixed-body chains reject alternate centers instead of ignoring them.

## [0.17.0] - 2026-10-29

### Added

- Binary PCK Type 2 lunar orientation, IEEE little/big-endian DAF indexing,
  FK `ANGLES` rotations, frame-chain composition and explicit coverage errors.
- `spice::LunarObserver` / `LunarTarget`: geometric Sun/Earth Alt/Az and range
  from an explicitly selected binary-PCK lunar frame and immutable SPK kernel
  set, with radial or existing `SurfaceSite<Moon>` geometry, typed TDB epochs
  and kernel provenance. Existing analytical lunar frames retain their meaning.
- DE440 CSPICE regressions with small kernel excerpts, external-kernel checks,
  a reproducible reference generator, and `24_spice_lunar` example. See
  [SPICE lunar geometry](doc/guides/spice-kernels.md) for conventions and
  [the CSPICE regression report](tests/fixtures/lunar_de440/README.md) for residuals.

### Fixed

- SPICE context SPK chaining across kernels now applies per-target segment
  priority and accumulates offsets at the common centre, retaining lunar
  parallax without subtracting large barycentric Earth/Moon positions.
- Reject cyclic/oversized DAF summary chains, inconsistent byte-order markers,
  invalid FK rotations and non-finite query epochs. Parse NAIF text-kernel
  Fortran `D` exponents, as used in `pck00011.tpc`.

## [0.16.0] - 2026-10-27

### Added

- Generic celestial-body surface observers and geometric Alt/Az transforms:
  `SurfaceSite<B>`, `ReferenceSurface`, `BodySurfaceModel`,
  `SurfaceObserver<B>`, and `coordinates::transform::surface_horizontal`
  (`position_to_horizontal`, `direction_to_horizontal`, inverse helpers,
  `SurfaceHorizontalExt`). One ENU pipeline serves Earth, Moon, Mars, and
  other rocky bodies with documented reference surfaces; gas giants omit
  `BodySurfaceModel` unless a mission supplies an explicit surface.
- First-class lunar and Martian surface Alt/Az using existing
  `Selenocentric` / `MoonIauMeanEarth` (legacy `MoonPrincipalAxes`) and
  `Marscentric` / `MarsFixed` orientation providers (IAU WGCCRE).
  Finite-distance parallax is applied only to positions; direction-only
  inputs do not invent a range.
- Explicit east-positive longitude storage with
  `PlanetographicLongitudeSense`, `east_positive_from_planetographic`, and
  `SurfaceSite::from_planetographic_longitude` for NAIF SPICE interoperability
  (Mars/Mercury/Pluto planetographic longitudes are west-positive).
- Composite lunar Alt/Az validation: CSPICE `IAU_MOON` orientation plus
  independent ENU geometry, with regeneration script
  the [CSPICE reference generator](scripts/cspice/README.md).
- Scale-free zenith/nadir azimuth singularity (`32 ε`) so exact vertical
  lines of sight report the documented `0°` azimuth convention without
  inventing noise-driven bearings.
- Preferred `MoonIauMeanEarth` position aliases alongside the legacy
  `MoonPrincipalAxes` names; documentation no longer describes the analytical
  model as a true principal-axes frame.
- Default surfaces with documented provenance: WGS84 (Earth), IAU mean
  sphere 1737.4 km (Moon), IAU ellipsoid a = 3396.19 km (Mars), plus Mercury,
  Venus, and Pluto mean spheres. Planetocentric vs planetographic latitude
  conventions are explicit.
- `SurfaceObserverParams::try_origin` as the fallible counterpart to `Default`
  (affn still requires `Params: Default`; the trait contract is that
  `default_surface` admits an origin site).

### Changed

- Surface sites are parameterized directly by solar-system body markers
  (`SurfaceSite::<Moon>`, `SurfaceSite::<Mars>`, …). Redundant pre-release
  `*Surface` type aliases were removed.
- `BodySurfaceModel` no longer exposes runtime `has_reference_surface` /
  `ensure_supported` checks; unsupported bodies simply do not implement the
  trait.
- Observer-tagged horizontal direction results through `SurfaceHorizontalExt`;
  observer parameters now carry the body at the type level, preventing
  accidental site and body mismatches in checked inverse transforms.
- Examples `21_body_surface_horizontal` and beginner-friendly
  `22_moon_surface_quickstart`, plus offline scientific validation
  tests (`tests/body_surface_horizontal.rs`) covering zenith, cardinals,
  poles, parallax, epoch rotation, forward/inverse round-trips, and
  invalid inputs.
- EquatorialMeanJ2000 ↔ planetary body-fixed frame rotations via the ICRS hub.
- Add `CITATION.cff` for scholarly software citations and document how to
  cite Siderust in the README.

### Fixed

- Correct the pre-existing IAU body-fixed → ICRS active ZXZ rotation
  convention; pin the Moon/Mars poles and prime meridians to independent
  J2000 reference vectors.
- Bring the lunar analytical IAU_MOON orientation in line with the NAIF
  text-PCK: all 13 periodic arguments and the quadratic term in W, with
  multi-epoch pole and prime-meridian vector regression cases.
- Use a consistent east-positive Cartesian Horizontal Y axis in both new
  surface and legacy Earth-only transforms, matching affn's spherical
  azimuth semantics (north through east). Previously Cartesian azimuth was
  mirrored against spherical azimuth.
- Make the ellipsoid surface normal the geometric vertical for both
  planetocentric and planetographic site representations; height is measured
  along that normal in either convention.
- Validate deserialized reference surfaces, sites, and observer parameters;
  permit subsurface heights up to the documented normal-coordinate singularity.
- Stabilize small-angle round-trip assertions without loosening tolerances;
  reject zero/non-finite inverse directions; preserve range for extremely
  distant targets and scale-independent normals for tiny/large ellipsoids.
  Reject requested units that overflow or erase an observer position.
- Convert lunar orientation epochs from TT to TDB using tempoch and validate
  all three axes against offline CSPICE references spanning 1900--2050.

### Changed

- Synchronize `siderust` and unpublished `siderust-ffi` metadata at 0.16.0,
  including the internal dependency and C ABI version 1600.
- Document generic surface observers in `doc/frames_and_centers.md` and
  `doc/architecture_decisions.md`. Earth `Topocentric` / GAST horizontal
  APIs remain unchanged for backward compatibility.

### Notes

- Geometric Alt/Az only: no refraction, aberration, light deflection,
  light-time, or terrain masking in the new path.
- The backward-compatible `MoonPrincipalAxes` frame marker now uses
  NAIF's analytical `IAU_MOON` (IAU 2009) Mean-Earth/Polar-Axis orientation;
  `MoonIauMeanEarth` is a clearer alias for this implementation. It is
  **not** JPL DE `MOON_PA`, nor DE-specific binary-PCK `MOON_ME`.
  The change corrects the orientation of existing `MoonPrincipalAxes`
  coordinates. Lunar time arguments use TDB, explicitly converted from TT
  by tempoch; this analytical model must not be marketed as DE-level precision.

## [0.15.1] - 2026-10-24

### Fixed

- Resolve broken `DefaultEphemeris` intra-doc links in the Mars and Saturn
  orientation APIs that prevented docs.rs from documenting v0.15.0.
- Mark the SGP4 `Time<UTC>` name as inline code to avoid a rustdoc invalid-HTML
  warning.
- Add documentation build checks for all features to CI and release
  preflight, denying broken intra-doc links and invalid HTML tags.

### Changed

- Synchronize `siderust` and unpublished `siderust-ffi` metadata at 0.15.1,
  including the internal dependency and C ABI version 1501.

## [0.15.0]

### Breaking Changes

- Upgrade the public `affn` dependency to 0.12 across the workspace, retaining
  its features. Downstream crates that share public geometry types must use a
  compatible `affn` version. Keplerian, Optica, Principia, and Tempoch are
  updated for the same geometry stack.

### Added

- Generic planetary physical-orientation API:
  `body_orientation::<Body, E, C, F>(input)` over IAU body, `PlanetState`
  ephemeris, geocentric/topocentric center, and equatorial sky frame
  (`EquatorialTrueOfDate`, `EquatorialMeanJ2000`, `ICRS`). Convenience wrappers
  `mars_orientation` / `Mars::orientation` and `saturn_ring_orientation` /
  `Saturn::ring_orientation` keep geocentric true-of-date defaults; Saturn rings
  reuse shared `ObservationGeometry` via `saturn_rings`. IAU poles are ICRS at
  the light-time emission epoch; observer–planet range drives light-time
  (including topocentric sites). Policy is `ORIENTATION_CORRECTIONS` =
  light-time only (no aberration/deflection). Ring openings are
  `Option<Radians>` (`ring_opening_observer`, `ring_opening_sun`); sky-plane
  bearings may be `None`. Validated against Meeus ch. 42/45.

- Full Vallado/AFSPC SGP4/SDP4 propagation, replacing the secular J2
  approximation with a native Rust numerical core on the existing
  affn/qtty/tempoch stack (no new dependency). Preserves typed TLE, minutes,
  UTC epochs and geocentric TEME states, the `Sgp4Propagator` alias, and FFI
  model codes. Includes BSTAR drag, periodic terms, lunar/solar perturbations,
  and deep-space resonances.
- Validation against all 668 Vallado verification cases and 363 independent C++
  reference states at component errors below 1e-6 km / 1e-9 km/s. Explicit
  selection of WGS-72/AFSPC, WGS-72/IAU, or WGS-84/IAU (no implicit WGS-84
  default on the WGS-72/IAU path). Retains `no_std + alloc` and embedded
  support.
- Nominal UTC-minute semantics across leap seconds without large Julian-date
  subtraction. Rejects invalid elements, leap-second labels,
  non-finite/out-of-range offsets, and divergent states. Documents scalar JD
  precision and the approximately ±292-year calendar-offset limit. Predictions
  intentionally differ from the former J2 approximation, including at epoch.
  See `src/astro/sgp4/README.md` for numerical conventions and API notes.
- Explicit Tempoch `TimeContext` constructors for SGP4 propagators, preserving
  typed QTTY mean-motion and propagation-offset conversions.

- `moon_bright_limb_position_angle::<E, C>(input)` and the default-backend
  `Moon::bright_limb_position_angle::<C>(input)`. `LunarObservationCenter`
  dispatches at compile time: `Geocentric` takes a TT Julian Date; `Topocentric`
  takes `(JulianDate, Geodetic<ECEF>)`. Both bodies use the selected ephemeris
  and a shared observer/frame; affn computes the north-through-east bearing and
  returns `None` for undefined orientations. Greatest defect is derived by
  adding a typed half-turn without reevaluating the ephemeris.

- `LayeredAtmosphere`, explicit constituent optics, and exact partial vertical
  optical-depth columns over Optica coefficients. Validates spectral/height
  domains, aerosol SSA, mutated coefficient states, and overflow. Profile
  mapping requires declared layer fractions and preserves observer-local
  pressure semantics.
- `atmosphere::NormalizedPhaseTable`, a typed adapter over Optica phase tables
  with finite nonnegative data, positive wavelengths, full angular coverage,
  analytic interpolant normalization checks, and strict fallible queries,
  including analytic regressions and a 95% line coverage gate.

### Changed

- Synchronize `siderust` and `siderust-ffi` at 0.15.0, including the internal
  dependency requirement and reported C API version 1500.
- Reuse keplerian eccentricity validation in the SGP4 TLE adapter and retain
  only the calendar epoch after model initialization, dropping the redundant
  full NativeElements copy. Preserve UTC nominal-minute semantics, all gravity
  modes, public typed states, and unchanged numerical/FFI reference gates.
- Consolidate elliptic/hyperbolic true-anomaly conversion in keplerian and
  perifocal rotation in affn. `PreparedOrbit` caches affn rotation
  coefficients; public orbital types, Serde formats, coordinate return types,
  and FFI stay stable.
- Clarify that TEME vector rotation does not transform coordinate velocities.
- Reuse Optica's Rayleigh phase kernel behind the existing atmospheric API.
  Generic `TabulatedPhaseFunction` correction tables retain clamping behavior.

### Fixed

- Import QTTY's `Real` trait in the existing Mie/extinction no-std paths so
  `atmosphere` builds without `std`; add host/embedded feature checks.

## [0.14.1] - 2026-10-14

### Added

- Add `reflected_lunar_spectral_irradiance_jones2013` with a typed spectral
  irradiance return value. Retain the legacy radiance-named helper and document
  its historical unit-marker mismatch for existing callers.

### Fixed

- Remove duplicate lunar distance dilution from the Jones 2013 photometry helper,
  restoring inverse-square rather than inverse-fourth-power scaling.
- Avoid applying altitude dilution twice to observer-local surface pressure in
  `AtmosphereProfile` Rayleigh optical depths. Preserve the low-level helper's
  reference-pressure and altitude semantics.

### Changed

- Synchronize `siderust` and `siderust-ffi` at 0.14.1 and advance the reported
  C API version to 1401.

## [0.14.0] - 2026-10-12

### Changed

- Temporarily pin Principia to the 0.6.0 preparation commit until its crates.io release.

- **Breaking:** upgrade `tempoch` and `tempoch-ffi` to 0.10 and `principia` to 0.6, sharing public time types throughout the dependency graph.
- Synchronize `siderust` and `siderust-ffi` at 0.14.0 and advance the reported C API version to 1400.

## [0.13.0] - Unreleased

### Breaking changes

- Upgrade `affn` to `0.11`. Public geometry types and traits now use this version;
  downstream crates must use the same compatible `affn` version.
- Adopt `tempoch` and `tempoch-ffi` 0.8.0 and `principia` 0.4.0. UTC JD/MJD
  are civil coordinates with 86,400 nominal seconds per day. Construction,
  conversion and extraction use upstream fallible context-aware APIs;
  leap-second instants cannot be encoded as civil JD/MJD. TT/TAI remain
  continuous scales with infallible day formats.
- EOP lookup APIs now accept `tempoch::JulianDate<UTC>` rather than the
  TT-default Siderust alias. C04 interpolation takes a `TimeContext` and
  returns `Result<Option<EopRecord>, ConversionError>`.
- Remove time constructor/chrono wrappers, the deprecated Julian-year alias,
  and the approximate/fixed-point TT-to-UTC helpers. Use tempoch's generic
  APIs and qtty's constants directly. Remove `EopValues::jd_ut1`, which
  represented UTC/UT1 coordinates with a TT phantom type.

### Changed

- TLE propagation consistently uses civil UTC model minutes (1,440 per day),
  rather than SI elapsed minutes. Each propagator retains one `TimeContext`;
  its C API shares that snapshot and reports encoding/decoding failures.
- CPF preserves native UTC civil leap-second labels and fractional seconds;
  invalid leap-second dates report conversion errors.
- Interpolate C04 UT1-TAI across leap boundaries, then recover DUT1 using
  context-decoded UTC offsets; invalid EOP fields now report format errors.
- Supplied DUT1 is applied relative to native UTC; the coarse IERS policy
  derives DUT1 from the monthly UT1 model when observations are unavailable.
- Earth-rotation, ERA, GMST/GAST and precise horizontal APIs carry
  `JulianDate<UT1>` separately from TT. FFI decodes each scale explicitly.
- Use published Principia 0.4 from crates.io. No tempoch 0.7 dependency remains.
  The native UTC offset API and split-coordinate civil precision fixes are
  available in tempoch 0.9; UTC history stays upstream.
- Remove the redundant `gmst_default` alias; use `gmst_from_tt`.
- Upgrade `keplerian` and `optica` to `0.4`, `principia` to `0.5`, and
  `tempoch` / `tempoch-ffi` to `0.9`, including the Siderust FFI dependencies.
- Resolve the upgraded dependencies from crates.io; remove all temporary Git patches
  and the unused FFI `tokio` dependency.
- Synchronize the Siderust FFI ABI version with package version `0.13.0` (1300).
- Use the typed distance API in the orbit example instead of applying scalar powers
  to dimensional quantities.

## [0.12.0] - 2026-09-30

### Added

- First-class `no_std` + `alloc` support: `default = ["std", "serde"]`;
  `--no-default-features` builds as `no_std` + `alloc`. Filesystem / OS I/O,
  `Utc::now`, `runtime-data`, `spice` path loading, and `pod` require `std`.
- CI check for host `no_std` and `thumbv7em-none-eabihf` bare-metal builds.
- Add `ObservatoryCatalog` with deterministic bundled catalog access and
  validated runtime loading from `[[observatory]]` TOML records.
- Add `ObservatoryCatalog::extend` so downstream crates can compose the
  bundled catalog with additional validated records without re-parsing.

### Changed

- Bump orchestration dependencies to the `no_std`-capable ecosystem:
  `affn` 0.10, `keplerian` 0.3, `optica` 0.3, `tempoch` 0.7,
  `siderust-archive` 0.1.5, `principia` 0.3, `cheby` 0.4.1.
- Forward `std` / serde features to those crates with `default-features = false`.
- Replace `std::collections::HashMap` with `hashbrown` and use `spin::Once` for
  lazy tables so core astronomy works without `std`.
- Gate I/O-heavy format modules (`ccsds`, `igs`, `ilrs`, `rinex`, `iers`, `vlbi`)
  and Path-based SPICE/BSP helpers behind the `std` feature.
- Move `approx` to dev-dependencies; bump `toml` to 1.1 and `wide` to 1.7.
- Generate the existing named observatory constants from the canonical
  `data/observatories.toml` source while preserving their public names and
  scientific values. `Observatory::name` is now `Cow<'static, str>` so the
  same domain type can safely own names loaded at runtime.
- Route fixed ICRS and `Star` altitude-event searches through the specialized
  stellar analytical bracket predictor, retaining full-precision boundary
  refinement and caller-provided search tolerances.

## [0.11.1] - 2026-09-03

### Added

- Add ergonomic `EquatorialTrueOfDate` ↔ `Horizontal` transformations for
  Cartesian and spherical directions, including precise UT1+TT variants,
  reverse transformations, and topocentric position aliases.
- Add `HealpixGrid::pixel_center_spherical` for retrieving HEALPix pixel
  centers directly as typed spherical coordinates.

### Changed

- Align `siderust` and `siderust-ffi` release metadata with version `0.11.1`
  and report FFI version `1101` from `siderust_ffi_version()`.

## [0.11.0] - 2026-07-03

### Added

- Add typed tabulated Cartesian ephemerides with cubic Hermite interpolation,
  multi-body lookup, coverage queries, and TDB CCSDS OEM loading.
- Add a reusable POD helper for one-way inter-satellite range with a light-time
  correction.
- Add a LISA POD example using the tabulated ephemeris provider and range helper.
- Add typed HEALPix primitives for reusable full-sky maps: validated `Nside`,
  `HealpixIndex`, `HealpixOrdering`, `HealpixGrid`, and frame-typed
  `HealpixMap<F, T>`.
- Add frame-neutral HEALPix pixelization from typed Cartesian `Direction<F>`
  values, with a documented private RING kernel using HEALPix `theta`, `phi`,
  and `z = cos(theta)` terminology.
- Add integrated-starlight map APIs for Galactic HEALPix surface-brightness maps,
  including catalogue records, apparent-magnitude validation, S10 photometry,
  provenance metadata, deterministic CSV serialization, and scientific
  validators for generated map assets.
- Add Gaia DR3 typed catalogue support with a strict raw/domain split, typed
  ICRS astrometry, Gaia quality metadata, local CSV row parsing, passband-aware
  XP sampled-spectrum photon-flux integration, and passband-integrated stellar
  source records for downstream starlight products.

### Changed

- Update `affn` to 0.8, `optica` to 0.2, `parquet` to 59, and the FFI dependency
  to the crates.io `tempoch-ffi` 0.6.6 release.
- Make stable-toolchain FFI builds reuse the checked-in C header while retaining
  header generation on nightly toolchains.
- Document the new HEALPix and starlight modules with scientific scope,
  technical scope, and primary references, following the workspace
  `missing_docs = "deny"` policy.
- Reuse canonical `qtty` Julian-year quantities, angular rates, and
  `astro::proper_motion::ProperMotion` in Gaia DR3 astrometry instead of local
  unit wrappers.
- Align proper-motion propagation and `StarSpaceMotion` with Julian-year catalogue
  conventions (Gaia/Hipparcos).
- Reuse `qtty::velocity::C` and `qtty::Nanometers` in Gaia photometry instead of
  local physical-constant and wavelength wrappers.

## [0.10.1] - 2026-06-20

### Added

* Added fixed ICRS ↔ Galactic direction-frame transforms.
* Added composed EquatorialMeanJ2000 ↔ Galactic and EclipticMeanJ2000 ↔ Galactic direction-frame transforms.
* Added spherical `Direction` frame-transform coverage for Galactic coordinates through the existing Cartesian round-trip blanket implementation.
* Added Galactic frame regression tests covering round-trip stability, SOFA reference matrix values, and the IAU Galactic north-pole direction.

### Changed

* Isolated the IAU/Hipparcos Galactic realization in `coordinates::transform::frames::galactic`, keeping the J2000 `bias` module focused on frame-bias and obliquity helpers.

### Fixed

* Avoided requiring nightly/cbindgen header generation for regular `siderust-ffi` builds when a checked-in FFI header is available.

## [0.10.0] - 2026-06-07

### Added

- Internal solar daily predictor for solar altitude threshold events.
- Internal Chebyshev-first generic crossing engine using `cheby 0.4`.
- Internal local scan+Brent fallback baseline.
- `bench-internals` feature for Criterion baseline comparisons.

### Changed

- Public altitude period API standardized on [`altitude_ranges`], [`above_threshold`], and [`below_threshold`], plus event-level [`crossings`] and [`culminations`].
- [`SearchOpts`] follows Option A and contains only `time_tolerance`.
- [`AltitudeProvider`] now only represents single-point altitude evaluation.
- Solar altitude events use an internal daily predictor with precise Brent validation and local fallback.
- Lunar altitude events use `MoonAltitudeContext` + Chebyshev-first crossing discovery.
- FFI [`SiderustSearchOpts`] mirrors public [`SearchOpts`] (time tolerance only).

### Removed

- `unstable-event-search` feature and experimental algorithm/tuning hooks.
- FFI `_v2` altitude/crossing functions and v2 tuning structs.
- Public algorithm/tuning structs and public scan-step override.
- `AltitudeQuery`, `AltitudePeriodsProvider`, `altitude_periods`, `compute_altitude_periods`, and target-specific legacy period wrappers.
- Local Chebyshev root code superseded by `cheby`.

## [0.9.1] - 2026-06-06

### Changed

- Speed up solar altitude, daylight, twilight, and night-period searches by using directed threshold crossings that avoid extra midpoint classification probes.
- Route default apparent-altitude threshold searches through provider-optimized paths when custom scan options are not requested.
- Update solar altitude benchmarks to cover the optimized night-event search path.

### Added

- Add directed above-threshold and in-range interval search helpers, with regression coverage against the existing generic scan implementation.

## [0.9.0] - 2026-06-01

### Changed

- Siderust is now a clean orchestration crate: canonical scientific datasets live in the [`siderust-archive`](https://crates.io/crates/siderust-archive)
  dependency; time-scale conversion, leap seconds, ΔT, and EOP ownership belong to [`tempoch`](https://crates.io/crates/tempoch).
- Removed `siderust::datasets`, `siderust::archive`, and the former `src/data/` tree. Dataset catalog and optional runtime acquisition are
  provided by `siderust-archive` (`siderust_archive::datasets`, `siderust_archive::runtime`).
- Dropped legacy Cargo features `archive-data`, `embedded-data`, `generated-tables`, and `external-data`. The `runtime-data` feature now
  enables `siderust-archive/fetch` for on-demand kernel download.
- The `lagrange-centers` feature is consumer-only: it enables archive-backed Sun–Earth Lagrange SCK kernels via `siderust-archive/lagrange`. Generation
  lives in `siderust-archive/tools/generate-lagrange-cheby`; Siderust no longer ships a local generator binary or build-time data mutation.
- Earth-rotation helpers delegate UTC/EOP indexing to `tempoch`'s active bundle. `try_jd_utc_from_tt` and `try_gmst_with_eop` fail when no runtime EOP
  is loaded; `gmst_default` uses the ΔT model only. `jd_utc_from_tt` remains as a ΔT-based compatibility wrapper.
- VSOP87/ELP coefficient tables are consumed from `siderust-archive` static snapshots; Siderust does not regenerate them at build time.
- Generic grid/spectrum/math ownership delegated to `optica`; orbital mechanics integration/STM/covariance delegated to `principia`.
- Reorganized internal namespaces: former `calculus::*` responsibilities moved into `event::*`, `ephemeris::*`, and `astro::*`; `spectra` renamed to  `photometry`.
- Force-model and propagation APIs use typed `qtty` quantities (`GravitationalParameter`, `Second`, …) instead of raw scalars.
- Default features are now `serde` only; POD lives behind the explicit `pod` feature family (`pod-parquet`, `pod-doris`).
- Extend runtime ephemeris loading to distinguish SPK data types and resolve Type 2/Type 3 segments consistently.
- Update runtime ephemeris internals to use stacked SPK segments for Sun, EMB, Moon, and optional Earth chains.
- Document required runtime satellite SPKs for exact Mars-through-Neptune planet-center chains.
- Clarify ERA implementation against the ERFA/SOFA `era00` split-date algorithm and avoid fractional-day double counting.

### Added

- Dependency on `siderust-archive` for embedded ephemeris tables, nutation, gravity, atmosphere, Pluto, and optional runtime fetch.
- `spice` feature with `siderust::spice` / `formats::spice` for SPICE kernels and `SpiceContext`.
- `pod` feature folding the former `siderust-pod` crate into `siderust::pod` (force models, propagation, estimation, QC, products, I/O).
- Spacecraft dynamics under `astro::dynamics`, SGP4/TLE/OMM support, and mission/format modules (CCSDS, IGS, ILRS, RINEX, VLBI).
- Lagrange-center support via archive-backed Chebyshev kernels.
- FFI dynamics bindings and tests.
- Add SPK Type 3 segment support, including velocity coefficient handling and Type 3-aware position/velocity evaluation.
- Add runtime SPK kernel management via `SpkKernelSet`, enabling dynamic loading and target-center geometric state resolution.
- Support multiple SPK segments per target/center pair through segment stacks, improving handling of overlapping kernel coverage.
- Add runtime planet-center SPK support for Mars, Jupiter, Saturn, Uranus, and Neptune satellite offset kernels.
- Add `de440` feature flag and register `de441`, `spk_perf`, and `sidereal` Criterion benchmarks.
- Add SPK parsing/evaluation/runtime benchmarks and dedicated sidereal GMST/GAST benchmarks.

### Removed

- Local canonical dataset regeneration (`regen-data`, `build.rs` archive generation, `scripts/generate-lagrange-cheby.rs`, and related build deps).
- `siderust::numeric`, `siderust::calculus`, `siderust::tables`, and the standalone `siderust-pod` crate.
- Build-time embedding of IERS EOP; EOP is runtime-loaded through `tempoch`.
- Deprecated `siderust::time::JULIAN_YEAR_DAYS` (use `qtty::time::JULIAN_YEAR.to::<qtty::unit::Day>()`).

### Fixed

- Earth-rotation/EOP paths no longer equate UT1 with UTC when no runtime EOP bundle is active.
- RINEX NAV parsing is strict by default; ILRS/CPF doctest paths corrected.
- Improve SPK segment validation and error handling for invalid segment parameters.
- Reorder SPICE imports for consistency.
- Update tests for new ephemeris paths, `Interval` usage, satellite coverage, SPK runtime behavior, and IAU compliance.

## [0.8.0] - 2026-05-18

### Added

* `siderust::JulianDate` and `siderust::ModifiedJulianDate` re-exported at
  crate root so user code can write `siderust::JulianDate::new(…)` without
  an additional `use siderust::time::…` import.

### Changed

* **Dependency**: `qtty` upgraded from `0.7` to `0.8`.
* **Dependency**: `tempoch` upgraded from `0.4` to `0.6`.
  `siderust-ffi` dependencies updated to `qtty 0.8`, `tempoch 0.6`, and
  `tempoch-ffi 0.6`.
* `JulianDate::new(f64)` and `ModifiedJulianDate::new(f64)` are now the
  canonical constructors throughout the codebase; `from_raw_unchecked` and
  the fallible `try_new` variants are no longer used internally.
* Internal time-period durations are now computed via `.end()` / `.start()`
  accessors rather than raw-value arithmetic.
* Internal time calculations use the `julian_centuries()` method for
  consistency.
* All public code examples (doctests) updated to use the unambiguous
  `JulianDate::new(2451545.0)` / `ModifiedJulianDate::new(60000.0)` form.

### Removed

* **`siderust-ffi` dynamics module** (`siderust_ffi::dynamics`) and its
  entire C ABI surface have been removed.  The orbital/satellite-propagation
  FFI layer is no longer part of the crate.

### Fixed

* Resolved 17 doctest compilation errors caused by passing
  `qtty::Day::new(x)` (a typed quantity) where the `f64` argument of
  `JulianDate::new` / `ModifiedJulianDate::new` is expected.  Affected
  modules: `calculus::altitude`, `calculus::azimuth`,
  `calculus::lunar::phase`, `calculus::lunar::moon_equations`,
  `calculus::solar`, `coordinates::transform`, `astro::orbit`, and
  `targets`.

## [0.7.0] - 2026-05-07

This release contains **breaking API changes** throughout the public surface.
Callers must migrate before upgrading.

### Added

* **New dimensionless `qtty` newtypes** in `crate::qtty` (re-exported from
  `siderust::qtty`):
  `OpticalDepth` / `OpticalDepths`, `Airmass` / `Airmasses`,
  `Albedo` / `Albedos`, `IlluminationFraction` / `IlluminationFractions`,
  `Refractivity` / `Refractivities`, `CipCoordinate` / `CipCoordinates`.
  All carry dimensional safety at compile time — accidental raw-`f64` mixing
  is now a type error.
* **`Asteroid::with_albedo(albedo: Albedos) -> Self`** const builder.
  The optional `albedo: Option<Albedos>` field is now part of `Asteroid`,
  matching the existing pattern on `Planet` and `Satellite`.
* **`DEFAULT_SCALE_HEIGHT: Kilometers`** constant in
  `siderust::atmosphere::rayleigh` replaces the deprecated
  `DEFAULT_SCALE_HEIGHT_KM: f64` (which remains with `#[deprecated]` for one
  cycle).
* **Crate-wide academic documentation sweep**: every module now has structured
  `## Scientific scope`, `## Technical scope`, and `## References`
  (BibTeX-style citations) sections.
* **Authoring-convention reference** at `doc/conventions.md` formalises the
  documentation and API style rules now followed throughout the crate.

### Changed

* **`EarthOrientationModel` runtime enum removed** from
  `coordinates::transform::context` and from the `pub use` in
  `coordinates::transform`.
  Model selection is now fully static via phantom-typed dispatch:
  * `to_frame_as::<F2, Nut: NutationModel>(jd)` on `DirectionAstroExt`,
    `SphericalDirectionAstroExt`, `VectorAstroExt`, and `PositionAstroExt`.
  * `to_as::<C2, F2, Nut>(jd)` on `PositionAstroExt` for a simultaneous
    center + frame transform.
  * The default nutation marker (`DefaultNutationModel`) is `Iau2006A`.
    No runtime branch, no heap allocation — all dispatch is monomorphised.

* **`rayleigh_optical_depth_bodhaine99` signature** (in
  `siderust::atmosphere::rayleigh`) now takes typed quantities:
  * `pressure_hpa: f64` → `pressure: Hectopascals`
  * `scale_height_km: f64` → `scale_height: Kilometers`

* **`AtmosphereProfile.rayleigh_scale_height_km: f64`** renamed and retyped to
  `rayleigh_scale_height: Kilometers`.

* **`astro::cio::CipCio`** fields `x` and `y` retyped from `f64` to
  `CipCoordinates`. `cip_xy()` now returns `(CipCoordinates, CipCoordinates)`.
  `cio_locator_s` accepts `CipCoordinates` arguments.

* **`astro::iers_data::lookup`** now accepts `Days` instead of `f64` for the
  Julian-date offset argument, ensuring callers cannot silently pass a raw
  number in the wrong time scale.

* **`astro::orbit::PreparedOrbit.mean_motion`** is now typed as
  `AngularRate<Radian, Day>`.

* **`astro::conic::MeanMotionOrbit.mean_motion`** is now typed as
  `AngularRate<Degree, Day>`.

* **`calculus::lunar::phase::MoonPhaseGeometry.illuminated_fraction`**
  retyped from `f64` to `IlluminationFractions`.
  `Moon::illumination_above`, `illumination_below`, and `illumination_range`
  now accept `IlluminationFractions` thresholds instead of bare `f64`.

### Removed

* `EarthOrientationModel` enum and all `to_*_model(...)` helper methods
  (added in 0.6.1). Replaced by the phantom-typed `to_frame_as` / `to_as`
  API described above.

### Migration

#### 1 — Frame transforms (nutation model)

```rust
// 0.6.x (runtime enum, removed)
use siderust::coordinates::transform::EarthOrientationModel;
let equatorial = ecliptic.to_frame(jd, EarthOrientationModel::Iau2006A);

// 0.7.0 (compile-time phantom type)
use siderust::astro::nutation::Iau2006A;
let equatorial = ecliptic.to_frame_as::<EquatorialFrame, Iau2006A>(jd);

// Using the default (Iau2006A) via DefaultNutationModel:
use siderust::coordinates::transform::context::DefaultNutationModel;
let equatorial = ecliptic.to_frame_as::<EquatorialFrame, DefaultNutationModel>(jd);
```

#### 2 — Rayleigh optical depth

```rust
// 0.6.x (raw f64 parameters, removed)
let tau = rayleigh_optical_depth_bodhaine99(wavelength, co2_ppm, 744.0, latitude, 8.0);

// 0.7.0 (typed quantities)
use siderust::qtty::{Hectopascals, Kilometers};
let tau = rayleigh_optical_depth_bodhaine99(
    wavelength,
    co2_ppm,
    Hectopascals::new(744.0),
    latitude,
    Kilometers::new(8.0),
);
```

#### 3 — Rayleigh scale height constant

```rust
// 0.6.x (deprecated f64 constant)
use siderust::atmosphere::rayleigh::DEFAULT_SCALE_HEIGHT_KM;
let h: f64 = DEFAULT_SCALE_HEIGHT_KM;

// 0.7.0 (typed constant)
use siderust::atmosphere::rayleigh::DEFAULT_SCALE_HEIGHT;
let h: Kilometers = DEFAULT_SCALE_HEIGHT;
```

#### 4 — AtmosphereProfile field

```rust
// 0.6.x
profile.rayleigh_scale_height_km   // f64

// 0.7.0
profile.rayleigh_scale_height      // Kilometers
```

#### 5 — Illuminated fraction

```rust
// 0.6.x
let fraction: f64 = geometry.illuminated_fraction;

// 0.7.0
use siderust::qtty::IlluminationFractions;
let fraction: IlluminationFractions = geometry.illuminated_fraction;
let raw: f64 = fraction.value();
```

#### 6 — IERS lookup

```rust
// 0.6.x
let entry = iers_data::lookup(jd_value_f64);

// 0.7.0
use siderust::qtty::Days;
let entry = iers_data::lookup(Days::new(jd_value_f64));
```

### Fixed

* Resolved all `cargo doc --no-deps` intra-doc link warnings (64 warnings → 0):
  * Removed link brackets from private submodule references in `calculus::altitude`,
    `calculus::azimuth`, `calculus::solar`, `calculus::lunar`, and `astro::nutation`.
  * Removed link brackets from private function references in `calculus::solar`,
    `calculus::lunar`, `calculus::math_core::root_finding`, `astro::earth_rotation_provider`,
    and `astro::proper_motion`.
  * Qualified previously-unresolved links: `[crate::qtty]`, `[crate::targets::Target]`,
    `[crate::coordinates::frames::ICRF]`, `[crate::coordinates::frames::EclipticMeanJ2000]`,
    `[crate::astro::orientation::IauRotationParams]`, and `[crate::astro::precession::…]`.
  * Replaced non-existent `[IersEop::from_entries]` / `[IersEop::from_file]` references
    with accurate prose pointing to `IersEop::new`.
  * Converted feature-gated links (`atmosphere`, `runtime-data`, `spectra`, `tables`)
    to plain text to avoid unresolved-link warnings in the default doc build.
  * Fixed eight redundant explicit link targets (e.g. `[Foo](path::Foo)` → `[path::Foo]`).
  * Replaced unresolvable generic-parameter links (e.g. `` [`Direction<Horizontal>`] ``)
    with code-formatted backtick spans.
* Removed unused imports that triggered `dead_code` / `unused-imports` compiler warnings:
  `MJD` (seven files in `calculus/`), `CoordinateScale` in `calculus/jpl/eval.rs`, and
  `Second` in `coordinates/observation/observer_state.rs`.
* Replaced deprecated API calls throughout:
  * `EncodedTime::value()` → `.jd_value()` (six call sites).
  * `Rotation3::from_matrix` → `from_matrix_unchecked` (three const statics).
  * `SphericalPosition::new_raw` → `new_unchecked` (thirteen call sites).
  * `SphericalPosition::new_raw_with_params` → `new_unchecked_with_params` (four call sites).
  * `SphericalDirection::new_raw` → `new_unchecked` (nine call sites).
* Updated altitude benchmarks (`benches/solar_altitude.rs`, `moon_altitude.rs`,
  `star_altitude.rs`, `altitude_comparison.rs`) to use `ModifiedJulianDate::from_chrono`
  (replaces the removed `from_utc`) and `Period<ModifiedJulianDate>` (replaces `Period<MJD>`).
* Removed erroneous `Eq` derive from `ConicError`: the `OutOfRange { value: f64 }` variant
  contains an `f64` which does not implement `Eq`.
* Fixed `build.rs` to eliminate duplicate `jpl_daf` / `jpl_pipeline` / `jpl_spk` module
  declarations that caused `E0428` errors when both `de440` and `de441` features are enabled.
* Added `de441 = []` to `[features]` in `Cargo.toml` and wired full `de441` build support
  in `build.rs` (matching the existing `de440` pipeline), resolving `unexpected cfg condition
  value: de441` warnings and `siderust_mock_de441` cfg check-cfg errors.

### Added
* **Generic 1D and 2D gridded tables** under the new optional `tables`
  feature (`siderust::tables`). Provides `Grid1D<X, V>` and `Grid2D<X, Y, V>`
  with strict-monotonic axis validation, per-axis `OutOfRange` policy
  (clamp / zero / error), and untyped `algo::{linear_1d, bilinear,
  bilinear_unit}` `f64` kernels for callers needing bit-for-bit parity
  with `numpy`-style table lookups (e.g. NSB's Leinert zodiacal lookup).
* **Atmospheric optics primitives** under the new optional `atmosphere`
  feature (`siderust::atmosphere`). Provides:
  * `airmass(zenith: Radians, formula)` with the named
    `AirmassFormula::{PlaneParallel, Young1994, Rozenberg1966,
    KrisciunasSchaefer1991}` variants.
  * Rayleigh optical depth `rayleigh_optical_depth_bodhaine99`
    (Bodhaine et al. 1999) with parameterizable scale height, plus
    `rayleigh_phase`.
  * Mie / aerosol optical depth via the Patat 2011 power law
    (`MieParams { tau0, alpha, lambda_ref }`) with a
    `MieParams::PARANAL` preset.
  * Beer-Lambert `transmission(tau, airmass)`.
* **Shared `OutOfRange` and `Provenance` types** at the crate root
  (`siderust::interp::OutOfRange`, `siderust::provenance::{Provenance,
  DataSource}`) so the `spectra` and `tables` features can share
  validation, boundary, and dataset-metadata vocabulary. The
  `siderust::spectra` re-exports preserve the existing public API.
* **Johnson B/V passband convenience accessors** in
  `siderust::spectra::passbands`: `johnson_b()` and `johnson_v()`
  alias the Bessell (1990) realization (PASP 102, 1181), which
  Bessell & Murphy (2012, PASP 124, 140) recommend as the canonical
  Johnson–Cousins reference. Lets downstream consumers (e.g. NSB's
  zodiacal component) replace nearest-grid-point B/V wavelength hacks
  with real filter integrals without committing to a specific dataset
  module name.
* **Generic typed sampled spectra** under the new optional `spectra` feature
  (`siderust::spectra`). Provides `SampledSpectrum<X: Unit, Y: Unit, S = f64>`
  with strict-monotonic validation, configurable `Interpolation` (linear) and
  `OutOfRange` (clamp / zero / error) policies, trapezoidal `integrate` /
  `integrate_range` / `integrate_weighted` (returning unit-correct
  `Quantity<Prod<Y, X>>`), `Provenance` / `DataSource` metadata, and a
  generic ASCII two-column loader (`spectra::loaders::ascii::two_column`).
  Untyped `f64` numerical kernels are exposed under `spectra::algo` for
  callers that need bit-for-bit `numpy.interp`/trapezoid parity.
* **Conic orbit API** for propagation models that are not plain elliptic Kepler elements.
  * `astro::conic::{ConicOrbit, MeanMotionOrbit, ConicError}` plus re-exported `ConicKind`
  * `calculus::conic_equations::{calculate_conic_position, calculate_mean_motion_position}`
  * `ConicOrbit::position_at(...)` for elliptic and hyperbolic propagation (`ParabolicUnsupported` for `e == 1`)
* `PreparedOrbit` for repeated elliptic propagation with cached mean motion, precomputed orientation trig, and a fast `position_at(...)` path.
* `astro::units::{GaussianYear, GaussianYears, GAUSSIAN_YEAR}` for AU-day / Gaussian-year orbital period work.
* Crate-root re-exports for `KeplerianOrbit`, `PreparedOrbit`, `ConicOrbit`, `MeanMotionOrbit`, `ConicError`, `ConicKind`, `twilight`, and `Twilight`.
* **FFI orbit extensions** in `siderust-ffi`.
  * New C structs: `siderust_mean_motion_orbit_t` and `siderust_conic_orbit_t`
  * New propagation APIs: `siderust_kepler_position_ex`, `siderust_mean_motion_position`, and `siderust_conic_position`
  * New prepared-orbit handle lifecycle: `siderust_prepared_orbit_create`, `siderust_prepared_orbit_position`, and `siderust_prepared_orbit_destroy`
* New type-level IAU nutation model markers in `astro::nutation`: `Iau2000A`, `Iau2000B`, `Iau2006`, and `Iau2006A`, plus shared runtime identifiers via `NutationModelId`.
* Runtime Earth-orientation model selection via `EarthOrientationModel`, including ergonomic `to_*_model(...)` coordinate transform methods for model-specific rotation paths.
* New nutation model showcase example `examples/14_nutation_models.rs`, covering default transforms and custom `AstroContext::with_model::<...>()` usage.
* Checked-in FFI bindings matrix at `doc/ffi_bindings_matrix.md`, tracking canonical Rust concepts across `qtty-ffi`, `tempoch-ffi`, `siderust-ffi`, and the C++/Python/JS adapters.
* **FFI transform contexts and richer target payloads** in `siderust-ffi`.
  * New opaque `SiderustContext` handle plus `SiderustEarthOrientationModel`
    for model-sensitive frame and horizontal transforms.
  * New context-aware transform entry points and explicit TT/UT1 horizontal APIs.
  * New canonical `siderust_generic_target_create(...)` constructor that accepts
    tagged spherical-direction, spherical-position, or cartesian-position payloads.

### Changed
* `astro::orbit::Orbit` has been renamed to `KeplerianOrbit`, making the elliptic-only semantics explicit across public builders, body constants, examples, and `BodycentricParams`.
* Orbit construction now exposes validated `try_new(...)` entry points for `KeplerianOrbit`, `MeanMotionOrbit`, and `ConicOrbit`, while unchecked `new(...)` remains available for trusted compile-time constants.
* Orbital shape and orientation data now flow through `affn` conic primitives; `siderust` keeps the astronomy-specific epoch, anomaly, and propagation semantics on top.
* Terminology now consistently uses `argument_of_periapsis` / `arg_periapsis_deg` instead of perihelion-specific naming in both Rust and FFI orbit types.
* `siderust_kepler_position` is now documented as a legacy FFI entry point; `siderust_kepler_position_ex` should be preferred when the orbit reference center matters.
* Transform defaults now use `Iau2006A` as `DefaultNutationModel`, while keeping opt-in support for `Iau2000A`, `Iau2000B`, and `Iau2006` through typed model contexts.
* `siderust-ffi` is now aligned with `tempoch-ffi 0.4.x`, bumps its ABI version to `400`, and generates its C header into both Cargo `OUT_DIR` and `include/` for consistent adapter consumption.
* `siderust-ffi` now follows the `tempoch-ffi 0.4` scalar carrier contract for JD/MJD values and extends `SiderustSphericalPos` with an explicit `length_unit`, so target payloads preserve distance-unit semantics at the ABI boundary.

### Removed
* Legacy compatibility namespaces `coordinates::types::direction` and `coordinates::types::position`; use the explicit aliases or the `coordinates::spherical::{direction, position}` modules instead.
* `calculus::horizontal::equatorial_to_horizontal_with_ctx`; use `equatorial_to_horizontal_true_of_date_with_ctx` instead.

### Fixed
* FFI orbit propagation can now preserve the declared orbit reference center in output metadata via `siderust_kepler_position_ex`, instead of always tagging results as heliocentric.
* Implemented `serde::Serialize` / `serde::Deserialize` for `time::JulianDate`
  and `time::ModifiedJulianDate` under the `serde` feature flag; these types
  are now serialisable when derived in downstream structs (`ConicOrbit`,
  `MeanMotionOrbit`, `CoordinateWithPM`, etc.).
* Replaced manual `>= &&<=` range checks in `atmosphere::mie` tests with
  `RangeInclusive::contains` (`clippy::manual_range_contains`).
* Replaced `.max(0).min(35)` clamp pattern in `tables::grid2d` with
  `clamp(0, 35)` (`clippy::manual_clamp`).
* Removed unused `use serde_json;` import from `tests/test_serde.rs`
  (`clippy::unused_imports` with `--all-features`).

## [0.6.1] - 2026-05-09

## [0.6.0] - 08/03/2026

### Added
* **Moon phase module** (`calculus::lunar::phase`) with continuous photometric geometry and discrete 8-label classification
  * `moon_phase_geocentric<E>()`, phase angle, illuminated fraction, elongation, waxing flag (generic over `Ephemeris` backend)
  * `moon_phase_topocentric<E>()`, same with observer parallax correction
  * `MoonPhaseGeometry` struct with `.label()` → `MoonPhaseLabel` (8 classical names)
  * `find_phase_events<E>()`, locate New Moon, First Quarter, Full Moon, Last Quarter instants via scan + Brent root-finding
  * `MoonPhaseSeries<E>::sample()` / `sample_topocentric()`, batch sampling for plotting
  * `PhaseThresholds` for customizable label bin widths
  * `PhaseKind`, `PhaseEvent`, `PhaseSearchOpts` types
* Re-exports of the full phase API at crate root for ergonomic access
* Integration test suite `tests/test_moon_phase.rs` with layered validation (L1–L7)

* **Unified Azimuth API** (`calculus::azimuth`) providing azimuth-based
  event finding and interval queries analogous to the existing altitude API
  (crossings, extrema, and in-range periods).
  * `AzimuthProvider` trait: `azimuth_at(...)` and `azimuth_periods(&AzimuthQuery)`.
  * Free functions: `azimuth_periods()`, `azimuth_crossings()`, `azimuth_extrema()`,
    `azimuth_ranges()`, `in_azimuth_range()`, `outside_azimuth_range()`.
  * Types: `AzimuthQuery`, `AzimuthCrossingEvent`, `AzimuthExtremum`,
    `AzimuthExtremumKind`, and re-use of `CrossingDirection` semantics.
  * Body implementations for `Sun`, `Moon`, `Star<'_>`, and `direction::ICRS`.
  * Per-body scalar engines: `calculus::solar::sun_azimuth_rad`,
    `calculus::lunar::moon_azimuth_rad`, and
    `calculus::stellar::fixed_star_azimuth_rad` (delegates to
    `calculus::horizontal::star_horizontal`).
  * Robust handling of the 0°/360° discontinuity:
    - Crossing detection uses `sin(az − bearing)` to avoid wrap artifacts.
    - Range queries use a midpoint-cosine transform `cos(az − mid)`.
    - Extrema detection uses a stateful unwrapping closure that accumulates
      ±2π offsets and wraps results back into `[0°,360°)`.
  * Crate-root re-exports for ergonomic access and a new integration test
    suite `tests/test_azimuth_api.rs` covering trait and free-function APIs.

* **C ABI / FFI layer**: new workspace crate `siderust-ffi` exposing a flat C API (generated header `siderust-ffi/include/siderust_ffi.h` via `cbindgen`) for coordinate transforms, ephemeris queries, altitude/azimuth events and periods, moon-phase sampling, observatories, and target tracking.
* VSOP87 planets (Mercury–Neptune) now implement `AltitudeProvider` and `AzimuthProvider`, enabling altitude/azimuth queries and event finding for planets via the unified APIs.

### Changed
* Center-shift transformations are unified under `coordinates::transform::centers::TransformCenter` (`pos.to_center(...)` / `pos.to_center_with(...)`), replacing the previous per-center extension traits and legacy `to_*centric` modules.
* The topocentric expert API is now exposed as `coordinates::transform::to_topocentric_with_ctx(...)` (free function) instead of `ToTopocentricExt::to_topocentric_with_ctx(...)`.
* `Transform` blanket impl for `Position` is restricted to standard centers (`Params = ()`); parameterised centers (Topocentric/Bodycentric) require explicit parameters via `to_center(...)`.
* Example suite reorganized and expanded: renamed/renumbered examples under `examples/` and updated `examples/README.md`.
* Workspace and dependency updates: `siderust` is now a workspace with `siderust-ffi` member; dependency bumps (notably `qtty` 0.4 and `affn` 0.3.3); local development now patches `cheby` and `tempoch` to `dev-deps/` via `[patch.crates-io]`.
* Core ephemeris API refactor: `Ephemeris` methods `sun_barycentric`,
  `earth_barycentric` and `earth_heliocentric` now return a plain
  `Position<...>` instead of `CoordinateWithPM<Position<...>>`. This
  simplifies consumers that only needed instantaneous positions and
  eliminates unnecessary proper-motion wrappers in the coordinate
  transform pipeline.
* VSOP87 API changes: `vsop87a` and `vsop87e` generated helpers now
  return `Position<...>` directly (and `vsop87*_pos_vel` return
  `(Position, Velocity)`). Call sites across transforms, tests and
  examples were updated to use the direct `Position` return values.
* JPL body helpers under `calculus::jpl::bodies` now return
  `Position<...>` directly (instead of `CoordinateWithPM::new_static(...)`).
* `Trackable` / solar-system unit integration: VSOP87-backed
  `Trackable` implementations now wrap the returned `Position` into a
  `CoordinateWithPM::new_static(..., jd)` when a `CoordinateWithPM` is
  still required by the `Trackable` trait, keeping the public
  `Trackable` contract intact while removing the wrapper from the
  ephemeris primitives.
* Tests and examples: updated numerous `.get_position()` usages,
  dereferences and formatting to match the new return types for
  `vsop87a`/`vsop87e` and JPL helpers.

### Fixed
* Compilation and doc examples updated to reflect the API change
  (e.g. printing or inspecting a `Position` no longer accesses
  `.position` field). All tests run locally after the refactor.

## [0.5.2] - 19/02/2026

### Added
* IERS Earth Orientation Parameters integration via `astro::eop` with `IersEop`, `EopProvider`, `EopValues`, and `NullEop`
* Build-time IERS `finals2000A.all` ingestion pipeline under `scripts/iers/`, with generated embedded EOP tables
* `astro::earth_rotation` helpers for TT→UT1 conversion and GMST wrappers (`jd_ut1_from_tt`, `gmst_from_tt`, `gmst_from_tt_eop`)
* New Earth-orientation modules in `astro`: `cio`, `era`, `polar_motion`, and `light_deflection`
* IAU integration coverage in `tests/test_iau_compliance.rs` for the full GCRS→ITRS chain and model consistency checks
* Horizontal coordinate transforms (`EquatorialTrueOfDate` ↔ `Horizontal`) via `coordinates::transform::horizontal::{ToHorizontal, FromHorizontal}` with UT1+TT support
* Ecliptic-of-date direction transforms via `coordinates::transform::ecliptic_of_date::{ToEclipticTrueOfDate, FromEclipticTrueOfDate}`
* `SphericalDirectionAstroExt` for time-dependent frame transformations on `spherical::Direction<F>`
* New conversion examples: `examples/all_center_conversions.rs` and `examples/all_frame_conversions.rs`
* Regression suite `tests/test_high_precision_earth_rotation_regression.rs` with SOFA reference vectors for true-of-date horizontal and topocentric site-vector paths
* ECEF-first coordinate aliases in `coordinates::types`: `EcefSphericalDir` and `EcefPos`

### Changed
* Migrated precession to IAU 2006 and nutation to IAU 2000B across core astronomy and transform pipelines
* Updated sidereal-time computation to ERA-based IAU 2006 functions (`gmst_iau2006`, `gast_iau2006`) with explicit UT1/TT handling
* `AstroContext` now defaults to `IersEop` (`DefaultEop`) for EOP-aware transformations
* Horizontal/topocentric, lunar, and stellar calculations now consume the updated IAU/EOP-based Earth-rotation flow
* Geodetic/topocentric APIs now use `Geodetic<ECEF>` directly (including `to_topocentric*`, horizontal transforms, altitude providers, and observatory constants)
* Earth-fixed → equatorial rotation is now centralized in `astro::earth_rotation_provider` and shared across topocentric/observer pipelines
* `calculus::horizontal` true-of-date conversion now uses `GAST` (via `gast_iau2006`) instead of `GMST` for `EquatorialTrueOfDate` inputs
* New context-aware APIs: `ToTopocentricExt::to_topocentric_with_ctx(...)`
* New context-aware APIs: `ObserverState::topocentric_with_ctx(...)`
* New context-aware APIs: `calculus::horizontal::{geocentric_j2000_to_apparent_topocentric_with_ctx, equatorial_to_horizontal_true_of_date_with_ctx}`
* Topocentric translation and diurnal-velocity rotation now default to the full IAU 2006 terrestrial→celestial chain (`W · R3(ERA) · Q`) with EOP (`dut1`, `xp`, `yp`, `dx`, `dy`) from `AstroContext::default()`
* Fast/approx behavior remains selectable by supplying a context with `NullEop`
* Coordinate extension traits (`DirectionAstroExt`, `PositionAstroExt`, `VectorAstroExt`) now provide context-free IAU defaults, plus `_with` variants and `.using(&AstroContext)` for overrides
* Coordinate transformation APIs and examples migrated to `EclipticMeanJ2000` naming
* Coordinate transformation examples now primarily use spherical coordinates for frame/center conversions
* Altitude API docs now explicitly state that `ModifiedJulianDate` / `Period<MJD>` are interpreted on the TT axis
* Proper-motion API now requires explicit RA convention selection via `ProperMotion::from_mu_alpha(...)` (`µα`) or `ProperMotion::from_mu_alpha_star(...)` (`µα⋆ = µα cosδ`)

### Removed
* Legacy geodetic site type `coordinates::centers::ObserverSite` (and `ObserverSiteError`) in favor of `Geodetic<ECEF>`
* Legacy spherical geographic aliases (`Geographic`, `GeographicDir`, `GeographicPos`, `GeographicCartDir`, `GeographicCartPos`) in favor of `Geodetic<ECEF>` and `Ecef*` aliases

### Fixed
* Center-shift transforms now correctly convert AU shifts into the destination length unit
* Fixed `tests/test_astro_nights_roque_2026.rs` UTC-vs-TT regression by converting reference UTC-MJD endpoints (and test windows) to TT before comparison
* Fixed RA proper-motion propagation when using catalog `µα⋆` values by converting to true `µα` with epoch declination, with an explicit near-pole error guard (`cos(dec)≈0`)
* Corrected `astro::light_deflection::solar_deflection_magnitude` normalization to the physically consistent first-order model `Δθ = (2GM/c²R) * cot(θ/2)`:
  - at `90°` elongation and `1 AU`: `~0.00407″` (4.07 mas), not `~1.75″`
  - at the solar limb (`~959.63″`): `~1.75″`
* Updated light-deflection documentation and tests to match the corrected physics, including scalar-vs-vector consistency checks
* **Offline-by-default build**: VSOP87, ELP2000, and IERS EOP tables are now pre-generated and committed under `src/generated/`; `build.rs` no longer downloads anything during a normal build (fixes docs.rs build failure)
* Generated files are refreshed via `SIDERUST_REGEN=1 cargo build` or the helper script `scripts/update_generated_tables.sh`
* Added `.github/workflows/update-datasets.yml`, scheduled (weekly) workflow that regenerates committed tables and opens a PR when sources change

## [0.5.1] - 19/02/2026

### Changed
* Development-only git submodules (`affn`, `cheby`, `qtty`, `tempoch`) are now under `dev-deps/` and excluded from the published crate package.
* Added `dev-deps/README.md` clarifying that published `siderust` must always use crates.io dependencies (no committed `path` overrides).

## [0.5.0] - 12/02/2026

### Added

#### Ephemeris Backends
* `Ephemeris` trait abstraction (`calculus::ephemeris`) with pluggable backends and `DefaultEphemeris` auto-selection (DE441 > DE440 > VSOP87)
* `de440` Cargo feature with `De440Ephemeris` backend (JPL DE440, 1550–2650 CE)
* `de441` Cargo feature with `De441Ephemeris` backend (JPL DE441 part-2, extended coverage)
* Build-time DE440/DE441 pipelines under `scripts/jpl/` with NAIF `.bsp` support and Git LFS datasets
* `calculus::jpl` shared DE4xx infrastructure: `DeData` trait, `DeEphemeris<D>` generic backend, Chebyshev segment evaluation
* `cheby` workspace crate, Chebyshev polynomial toolkit (DCT fitting, Clenshaw evaluation, segment tables)
* Build system `SIDERUST_JPL_STUB` env var and `siderust_mock_de441` cfg flag for CI stub backends

#### Unified Altitude API
* `event::altitude` module: `AltitudeProvider` trait for finding time intervals when celestial bodies are within specific altitude ranges
* `AltitudeProvider` implementations for `Sun`, `Moon`, `Star<'_>`, and `direction::ICRS`
* Free functions: `crossings()`, `culminations()`, `altitude_ranges()`, `above_threshold()`, `below_threshold()`
* `SearchOpts`, `CrossingEvent`, `CrossingDirection`, `CulminationEvent`, `CulminationKind` types
* Crate-root re-exports of the entire altitude API (`siderust::{above_threshold, crossings, ...}`)

#### Body-Specific Altitude Engines
* `calculus::stellar`, analytical sinusoidal model exploiting Earth's rotation for fixed-star altitude periods
* `event::lunar`, Moon altitude search with topocentric parallax via `above_threshold`, `below_threshold`, and `altitude_ranges`
* Moon Chebyshev cache (`moon_cache`) for optimized repeated ephemeris evaluation
* `calculus::horizontal`, shared equatorial→horizontal coordinate pipeline factored out of Sun/Moon engines

#### Numerical Engine
* `calculus::math_core` module: astronomy-agnostic numerical algorithms
  - `root_finding`: Brent's method with pre-computed endpoint values, plus bisection solver
  - `extrema`: golden-section minimiser/maximiser
  - `intervals`: interval assembly from roots
  - `bracketing`: seed/bracket generation policies

#### Celestial Bodies
* `bodies::Asteroid` type with `AsteroidBuilder`, `AsteroidClass` enum, and presets: `CERES_AST`, `BENNU`, `APOPHIS`
* `bodies::Comet` type with `CometBuilder`, `OrbitFrame` enum, `period_years()` helper, and presets: `HALLEY`, `ENCKE`, `HALE_BOPP`
* `calculus::pluto`, Meeus/Williams Pluto heliocentric ephemeris (42-43 periodic terms, ~0.5″ accuracy 1885–2099)

#### Coordinates & Frames
* `Galactic` reference frame (re-exported from `affn`)
* `coordinates::types` module with concise type aliases (`IcrsDir`, `EclipticDir`, `GeographicPos`, `HorizontalPos`, etc.) and prelude
* `coordinates::observation` module: `Astrometric<D>` / `Apparent<D>` wrapper types and `ObserverState` for explicit geometric/observed direction separation
* Horizontal coordinate convention helpers following IAU Alt-Az convention

#### Observatories
* La Silla Observatory (`observatories::LA_SILLA_OBSERVATORY`, ESO, Chile: −29.2584°, −70.7346°, 2400 m)

#### Examples
* New `jpl_precise_ephemeris`, unified DE440/DE441 backend comparison (replaces separate DE440/DE441 examples)
* New altitude-provider example, comprehensive `AltitudeProvider` trait demonstration
* New `compare_sun_moon_star`, generic body comparison via trait polymorphism
* New `night_quality_scoring`, practical observing planner scoring nights by darkness and Moon interference
* New `star_observability`, multi-star observing planner with visibility windows and peak altitudes
* New full-year astronomical night example (`06_night_events.rs`), CLI support for week-long and year-long horizons

#### Benchmarks
* New `ephemeris_comparison`, comparative benchmark: VSOP87 vs DE440 vs DE441 across all `Ephemeris` trait methods
* New `altitude_comparison`, comparative benchmark: Sun vs Moon vs Star for single-point eval and period searches (7/30/365-day)
* New `moon_altitude`, detailed lunar altitude benchmarks (single eval, above/below horizon, altitude ranges, algorithm comparison)
* New `star_altitude`, fixed-star altitude benchmarks (single eval, thresholds, crossings)
* New `elp2000`, ELP2000-82B evaluation benchmarks at multiple epochs
* New `de441`, DE441 ephemeris body-query benchmarks (feature-gated)

#### Tests
* Comprehensive ephemeris backend tests (`test_ephemeris.rs`, 879 lines) covering all backends and multiple epochs
* Unified altitude API tests (`test_altitude_api.rs`, `test_altitude_provider.rs`), crossings, culminations, thresholds, ranges
* Domain B invariant tests (`test_domain_b.rs`), aberration separation, Astrometric/Apparent states, topocentric parallax
* Stellar engine tests (`test_stellar.rs`), circumpolar, rise/set, never-visible edge cases
* Asteroid/Comet body tests (`test_asteroid.rs`)

### Changed
* `Satellite` type now uses `Cow<'a, str>` for the name field with `new_const()` and `new()` constructors
* `DefaultEphemeris` selection prefers DE441 when `de441` is enabled, then DE440, then VSOP87
* DE440/DE441 examples consolidated into single `jpl_precise_ephemeris.rs` with `#[cfg]` gates
* `solar_altitude_culminations` example removed (functionality covered by the night-events example)
* Examples README reorganized by theme: Getting Started, Observational Astronomy, Solar System, Ephemeris Backends, Serialization
* Benchmarks README updated to document comparative vs per-module benchmarks
* `time` module fully migrated to `tempoch` crate with typed time scales (`Time<S>`)
* Quantities throughout the codebase migrated from raw `f64` to `qtty` typed quantities

### Fixed
* README: stale import paths (`astro::JulianDate` → `time::JulianDate`), placeholder `#TBD` accuracy data removed, removed references to deleted `units` module, updated crate layout to reflect actual module structure
* `src/lib.rs` docs: removed false claims about `#![no_std]` support and `f128` quad precision
* CHANGELOG 0.3.0: merged duplicate "Changed" section, fixed typos ("Geographic", "Conversion")

## [0.4.0] - 19/01/2026

### Added
* External `qtty` crate dependency for dimensional analysis
* New `affn` geometry kernel integration for coordinate algebra (cartesian + spherical)
* Reference frames (`coordinates::frames`) and centers (`coordinates::centers`), plus astronomical type aliases in `coordinates::{cartesian,spherical}`
* Body-centric and topocentric transformations (including Geocentric ↔ Topocentric and Horizontal frame support)
* Transformation context/providers API (`coordinates::transform`) and observer-dependent helpers (`coordinates::observation`)
* Extensive coordinate documentation (`src/coordinates/README.md`) and new runnable examples under `examples/`
* Local CI helper script `ci-local.sh`
* Explicit equatorial frame split into `EquatorialMeanJ2000`, `EquatorialMeanOfDate`, and `EquatorialTrueOfDate`, including frame-bias (ICRS↔J2000), precession, and nutation rotations with helper matrices (e.g., `precession_rotation_from_j2000`)
* Velocity-aware aberration helpers (`apply/remove_aberration_*_with_velocity`) for supplying arbitrary observer velocities alongside the VSOP87E annual model
* Added the generic event-search interval engine with Sun-specific wrappers (`solar_*_impl`), high-precision root-finding helpers, a new `examples/06_night_events.rs`, and Roque de los Muchachos regression tests backed by JSON reference data for night/day/twilight windows
* Introduced the `time` module with the `TimeInstant` trait, generic `Period<T>` intervals, serde-serializable `ModifiedJulianDate`, and the `examples/time_periods.rs` showcase (plus the new `serde`/`serde_json` tooling for reference data)

### Changed
* Migrated from internal `units` module to external `qtty` crate (v0.2.0), updating APIs, docs, and examples
* Direction types are now frame-only (no reference center), and the coordinate module layout was consolidated around `Position`, `Displacement`, `Vector`, `Velocity`, and `Direction`
* Refactored coordinate transformations toward a unified `Transform`-based API with extension traits in `coordinates::prelude`
* Annual aberration now uses a Lorentz transform with exact AU/day light speed and the barycentric VSOP87E Earth velocity, operating in mean-J2000 equatorial space with machine-precision round-trips
* Frame rotations now include the ICRS↔J2000 frame bias, use mean obliquity of date for ecliptic transforms, and route equatorial transforms through the new mean-of-date/true-of-date frames

### Removed
* Internal `src/units/` module (angular.rs, frequency.rs, length.rs, mass.rs, power.rs, time.rs, unitless.rs, velocity.rs)
* Deprecated transformation APIs: `TransformToTopocentric` and the legacy `to_horizontal` helper
* Deprecated spherical coordinate extension modules replaced by the `coordinates::spherical` wrapper types
### Fixed
* Build/CI tooling improvements (Git LFS support, stub cleanup, improved local CI scripts)

## [0.3.1-3] - 04/09/2025

### Added
* LFS (vsop/elp) data

### Changed
* Build process offline

### Removed
* Unused imports

### Fixed
* Doc compilation

## [0.3.0] - 04/09/2025

### Added
- Coordinate macro checkers
- `spherical::Direction`, `cartesian::Direction`, `cartesian::Velocity`
- Build scripts to fetch VSOP87 coefficients and auto-generate static Rust arrays
- Conversion functions from/to `Position`/`Direction`
- `apply_aberration_to_direction` / `remove_aberration_from_direction`
- Compute VSOP87 velocity
- Implement `Unit` trait
- Expand bodies catalog (Lagrange Points and other major bodies)
- `Direction` implements `Display`

### Changed
- Geographic constructor order
- Refactor `radial_distance` → `distance`
- Refactor `distance_from_origin()` → `distance()`
- `SphericalCoord` → `spherical::Position`
- `CartesianCoord` → `cartesian::Position`
- Compute aberration using VSOP87 Earth velocity
- Spherical distance is no longer `Optional`
- `JulianDay` & `ModifiedJulianDay` → `JulianDate` & `ModifiedJulianDate`
- Coordinate constructors handle any angular/distance unit

### Removed
- `SphericalBuilder`
- Hardcoded VSOP coefficients
- Ron–Vondrák velocity series

### Fixed
- Mismatch addition of units in coordinate center transformation

## [0.2.0] - 31/05/2025

### Added
- Implement arithmetic operators `Add`, `Sub`, `Div`, `Mul` for `CartesianCoord`

### Changed
- Geocentric coordinates now account for aberration

## [0.1.0] - 15/05/2025

### Added
- Initial commit
- Target, Coordinates, Astro, Calculus, Observatories and Units modules
- AGPL-3 license
