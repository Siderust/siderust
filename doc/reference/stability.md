# API stability policy

Siderust is a 0.x crate and follows Cargo's rules for such versions. A
release that increases the minor number, for example 0.19 to 0.20, can break
source compatibility. A patch release does not. Breaking changes are
declared in the commit, listed in the changelog and explained in a
[migration guide](../guides/migrating-from-0.19.md).

The policy covers the Rust API of `siderust`. The
[C interface](../../siderust-ffi/README.md) has its own version number.
Scientific accuracy is a separate question, covered by
[model accuracy](../concepts/accuracy-and-models.md).

## Levels

| Level | Items | Commitment |
| --- | --- | --- |
| Stable | Everything public that is not listed below. Includes `coordinates`, `time`, `trajectory`, `event`, `ephemeris`, `bodies`, `targets`, `catalogs`, `astro`, `mission` and the preludes. | Kept unless a change has a clear long-term benefit. When a replacement can coexist, the old item is deprecated for at least one minor release before removal. |
| Experimental | Features `pod`, `pod-doris`, `pod-parquet`, `gnss` and `spice`. The modules `astro::dsst`, `mission::attitude`, `mission::environment` and `mission::maneuver`. | Usable and tested. Can change in any minor release without a deprecation period. Independent scientific qualification of several of these models is pending. |
| Internal | `bench-internals`, `#[doc(hidden)]` items and `scripts/`. | None. |
| Deprecated | Items with `#[deprecated]`. The attribute names the replacement. | Removed in a later minor release. |

## Traits that you can implement

Adding a required method to these traits is a breaking change. New methods
have a default body, and only if a default is scientifically correct for
every implementor. Otherwise a new capability gets its own trait.

- Trajectories: `GeocentricTrajectory`, `StateTrajectory`,
  `BoundedTrajectory`, `FiniteTrajectory`, `PiecewiseTrajectory`,
  `InstantaneousTrajectory`, `AttitudeTrajectory`.
- Data and models: `EopProvider`, `DensityProvider`, `GravityFieldProvider`,
  `MagneticFieldProvider`, `Ephemeris`, `DynEphemeris`.
- Events: `AltitudeProvider`, `TryAltitudeProvider`, `AzimuthProvider`.

Extension traits such as `PositionAstroExt` and `AltitudeEventsExt` are for
calling. Siderust can add methods to them. `NutationModel`, `EclipseModel`
and `QuasiInertialFrame` are sealed. Code outside Siderust can name them in
bounds but cannot implement them.

## What can change in a compatible release

- New variants in `#[non_exhaustive]` enums and new fields in
  `#[non_exhaustive]` structs.
- New `with_*` methods on requests, policies and contexts. Defaults of
  existing settings do not change without notice.
- The text of error messages, including `reason` and similar `&'static str`
  fields. Match on the variant instead.
- `Debug` output.
- Numerical results within the documented model error, when an algorithm
  becomes more accurate. The changelog records it.

## What counts as a breaking change

- Removing or renaming a public item, or changing its signature or bounds.
- Changing a unit, frame, center, time scale or sign convention.
- Changing the default scientific model of an existing call.
- Replacing an error with an approximation, or the reverse.
- Removing a Cargo feature or adding `std` to a profile in the
  [portability matrix](portability.md).
- Changing the serialized form of a type.

## Public dependencies

The types of `affn`, `apside`, `chrono`, `optica`, `principia`, `qtty` and
`tempoch` appear in Siderust signatures and are re-exported. A minor update of
one of them in the 0.x series is a breaking change for Siderust too. Use the
re-exports, for example `siderust::affn`, to stay on matching versions.

## Checks

- A pull request that breaks the API relative to its base must declare it.
  CI compares both revisions with `cargo-semver-checks` for all features and
  for `embedded-compact`.
- [`tests/trajectory_contracts.rs`](../../tests/trajectory_contracts.rs)
  fixes which capability each trajectory provider has.
- [The portable consumer](../../scripts/portable) builds against Siderust from
  its own workspace, without `std`.
- `compile_fail` examples in Rustdoc cover mixed units, frames, centers and
  state types.
- CI regenerates the C header and rejects a different declaration.

`cargo-semver-checks` does not see every change. Generic bounds, types from
dependencies and scientific meaning still need review.
