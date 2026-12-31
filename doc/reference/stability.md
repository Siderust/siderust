# API stability policy

Siderust's public APIs carry a compatibility commitment by default. The
stabilization release establishes the baseline for compatible maintenance.
Cargo places pre-1.0 breaking changes in a new minor release. A new minor
version alone does not authorize an incompatibility. After stabilization,
a breaking change requires a specific, reviewed exception, a migration path
and the appropriate version increment. Compatible new functionality also
receives the version increment appropriate to its scope.

This policy covers the Rust API of `siderust`. The
[C interface](../../siderust-ffi/README.md) has its own version and ABI checks.

## Public API classifications

| Category | Commitment |
| --- | --- |
| Stable | The default for documented public APIs, including DSST, maneuvers, attitude, environment, POD, GNSS and SPICE. When a replacement can coexist, deprecate the old item for at least one minor release before removal. |
| Experimental | Reserved for a specifically identified public contract whose design is unsettled. Its documentation must describe the design problem and why the interface needs to be public. |
| Deprecated | The attribute documents the replacement. The migration guide explains changes that require more than substituting a name. Removal requires the breaking-change process. |
| Internal | Benchmark support under `bench-internals`, `#[doc(hidden)]` items and repository tooling under `scripts/`. |

## Scientific evidence

API stability and scientific evidence are tracked independently. An
**implemented** capability is functional and documented. A **tested**
capability has automated checks. **Independent validation** compares it with a
scientific reference developed separately. **Qualification** checks defined
requirements and operational acceptance criteria over an agreed domain.

| Capability | Evidence and applicable limits |
| --- | --- |
| DSST mean and osculating workflows | Automated [context](../../tests/dsst_context.rs) and [trajectory](../../tests/dsst_trajectory.rs) tests. Independent validation and reproducible comparisons remain open in [#160](https://github.com/Siderust/siderust/issues/160) and [#161](https://github.com/Siderust/siderust/issues/161). |
| Impulsive and finite-burn maneuvers | Automated [maneuver tests](../../tests/maneuver_trajectory.rs) exercise state resets, scheduling and sampled results. Independent validation is tracked in [#165](https://github.com/Siderust/siderust/issues/165). |
| Prescribed attitude and rotational dynamics | Automated [attitude tests](../../tests/attitude_propagation.rs) exercise composability and sample semantics. Independent validation is tracked in [#170](https://github.com/Siderust/siderust/issues/170). |
| Attitude-dependent environment | Automated [environment tests](../../tests/attitude_environment.rs) exercise supplied providers and the resulting loads. The [environment guide](../guides/attitude-environment.md) documents the physical approximations. |
| POD | The [synthetic workflow](../../tests/pod_smoke.rs) exercises the problem and estimation contracts with in-memory data. The [measurement tests](../../tests/observation_units.rs) combine GNSS code and range rate in standardized rows. |
| GNSS | Automated [tracking regressions](../../tests/gnss_tracking.rs) and tests in the [geometry solver](../../src/mission/geometry/gnss.rs) cover separate processing and geometry contracts. |
| SPICE | The [DE440 lunar fixtures](../../tests/fixtures/lunar_de440/README.md) compare specific kernel configurations, time conversions and observables against CSPICE. The [kernel guide](../guides/spice-kernels.md) defines supported segment and frame types. |
| Portable profiles | The [portability matrix](portability.md) records host and firmware checks. Qualification and resource evidence is tracked in [#175](https://github.com/Siderust/siderust/issues/175). |

See [model accuracy](../concepts/accuracy-and-models.md) for reproduction
details and the domains covered by additional reference comparisons.

## Public extension contracts

Adding a required method to an externally implementable trait breaks
implementors. A new default method needs a scientifically valid implementation
for every existing implementor. An independent capability can have its own
trait when that is the stronger contract.

- Trajectories expose `Trajectory<T, S>`, `GeocentricTrajectory`, `StateTrajectory`,
  `BoundedTrajectory`, `FiniteTrajectory`, `PiecewiseTrajectory` and
  `AttitudeTrajectory`.
- Data, force and attitude models expose focused provider traits. Examples
  include `EopProvider`, `AltitudeDensity`, `DensityProvider`, `GravityFieldProvider`,
  `MagneticFieldProvider`, `Ephemeris` and `DynEphemeris`.
- Impulse schedules accept restartable `Coast` models. POD exposes
  `Observation` and `ProviderBundle` for typed measurements and corrections.
- Events use `AltitudeProvider`, `TryAltitudeProvider` and `AzimuthProvider`.

Blanket extension traits such as `PositionAstroExt` and `AltitudeEventsExt`
provide methods on existing types. `NutationModel`, `EclipseModel`, and `QuasiInertialFrame` describe
library-owned sets of models or frames. Owners of custom axes can implement
`NonRotatingFrame` when their basis is fixed throughout the modeled domain.

## Compatible changes

- New variants in `#[non_exhaustive]` enums and new fields in
  `#[non_exhaustive]` structs.
- New configuration methods with unchanged existing defaults.
- Error diagnostics and `Debug` output. Callers can match on structured
  variants and read error sources.
- Numerical refinements within documented model and validity bounds. Record
  material result changes in the changelog.

## Breaking changes

- Removing public capabilities, modifying signatures or strengthening bounds,
  including public dependency type identity.
- Changing units, axes, origin, time scales or sign conventions.
- Changing the default scientific model, coverage or fallback policy,
  including replacing an error with an approximation.
- Removing Cargo features or narrowing a supported [profile](portability.md).
- Changing documented serialized forms or C ABI declarations and semantics.

## Public dependencies

Coordinates and frames retain `affn` identity, epochs retain `tempoch`
identity, and quantities retain `qtty` identity. `apside`, `principia`
and `optica` types appear where orbital, dynamical and optical contracts are
shared. Use the root re-exports or `siderust::qtty` to select the same
dependency instances. `chrono` represents calendar fields in public formats.
`sinum` supplies the re-exported surface-search error, and
`ephemeris::provenance` exposes archive metadata. These exposures carry a
compatibility obligation. Incompatible public dependency upgrades require a
migration review even when the affected Siderust signatures look identical.
Numerical implementation dependencies such as `faer` and `wide` stay behind
the public interface.

## Compatibility review

During stabilization, document intentional incompatibilities and their
migration paths in the PR and the [migration guide](../guides/migrating-from-0.19.md).
After publication, use the released version as the maintenance baseline.
Review each proposed breaking change individually and record its rationale,
approval and migration path before integration.

The [local comparison commands](../../scripts/README.md#public-api-checks)
can check the published version and the PR base. Review the default,
all-feature, compact and full analytical profiles separately.

`cargo-semver-checks` detects a subset of source-level incompatibilities.
The [portable consumer](../../scripts/portable) and Rustdoc compile-time
tests exercise downstream type contracts. To compare the C declarations
with the published 0.19.0 header, run

```sh
git diff -I '^ *//' v0.19.0 -- siderust-ffi/include/siderust_ffi.h
```

Serialization, public dependency compatibility,
and scientific semantics also need review and relevant public-workflow
regressions.
