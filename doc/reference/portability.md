# Portable capability matrix

**Revision 2 · Siderust 0.19.0 · source baseline `b1bce3a`**.
The [workspace lockfile](../../Cargo.lock) fixes the dependency versions for
this snapshot. Use the matrix shipped with the revision you build. The
[feature reference](features-and-data.md) describes the scientific models,
data sources and defaults.

## Choose a profile

| Profile | Consumer contract | Siderust entry point |
| --- | --- | --- |
| `std` | Host services and heap available | Keep defaults for full analytical series, full nutation and serialization. |
| `alloc` | `#![no_std]` with allocation support, caller-supplied time and offline data | Disable defaults and select one of the analytical backends below. Provide an allocator for heap operations. |
| `core` | `#![no_std]` with no global allocator | Use individually verified foundation kernels. The complete Siderust crate requires `alloc` even for paths that allocate nothing. |

For a compact dependency in a Rust 2021 application use

```toml
[dependencies]
siderust = { version = "0.19", default-features = false, features = ["embedded-compact"] }
```

For the full series replace the feature list with
`["full-ephemeris", "full-nutation"]`. Disabling defaults without an
ephemeris is a compile error. Adding `embedded-compact` to an ordinary default
build keeps the full backend as the default and enables both sets of tables.
Use the [compact guide](../guides/embedded.md) for checked TT queries, the
TDB coverage interval and the approximations in the offline example.
Without `full-nutation` the default nutation model is IAU 2000B.

## Minimum profiles by capability

The minimum below applies **through Siderust**. It describes the build
boundary. A library check alone cannot show whether a particular call runs
on a device, fits memory or achieves the required accuracy.

| Module or workload | Minimum | Conditions and exclusions |
| --- | --- | --- |
| `qtty`, `coordinates`, `astro`, `time` | alloc | Typed quantities, transforms, Earth rotation and time conversions. Supply epochs and suitable time and EOP data. Check table coverage. A clock or file loader requires std. |
| `ephemeris`, `bodies`, `targets` | alloc | Compact or full analytical series. Use the checked backend within its domain. Runtime file access and downloads require std. |
| `astro::orbit`, `astro::dynamics`, `astro::sgp4` | alloc | Orbital mechanics and TLE propagation including SDP4. Supply elements, gravity model and times. No orbit firmware execution is claimed here. |
| `mission`, `event`, `healpix` | alloc | Geometry (including fixed-size observation covariance), searches (including disk contacts and spherical region windows) and sky indexing. The [shared spacecraft context](../../examples/README.md#shared-spacecraft-attitude) uses caller-supplied attitude and mass properties. Budget for collections. Applying a `TerrainMask` needs only alloc. The optional `gnss` solver requires std. |
| `starlight`, `catalogs`, `checksum`, `formats` | alloc | In-memory data and TLE, SCK and SPK bytes. Filesystem access, CCSDS, IERS, IGS, ILRS, RINEX (including GPS phase tracking and LNAV evaluation) and VLBI modules require std. |
| `atmosphere`, `photometry`, Lagrange centers | alloc candidates | Opt in with `atmosphere`, `photometry` or `lagrange-centers` respectively. The last enables serde. Only the atmosphere combination listed below was checked here. |
| `terrain` | std | Generating a mask uses `geographiclib-rs` for direct geodesics. The caller provides elevations. |
| `runtime-data`, `spice`, `gnss`, `pod` and its extensions | std | Download/cache, kernel context, GNSS linear algebra and orbit determination enable std. `pod-doris` enables `doris` and `pod`. |
| `siderust-ffi`, host tools and benchmarks | std | Keep separate from firmware. `bench-internals` has no stable consumer contract. |

## Dependency profiles

The compact target graph below records the versions and selected capabilities
in the aggregate build. The last column describes a separate Cortex-M
check with **all defaults disabled** on a single direct dependency.
A bare library check with no named std or alloc features is a core candidate
only. A core claim requires a linked workload without a global allocator.

| Dependency | Role and aggregate selection | Isolated check |
| --- | --- | --- |
| qtty 0.10.1 | Quantities, alloc, astronomy, density, frequency, radiometry and satellite units | Passed, see the linked range conversion below |
| affn 0.13.0 | Frames, affine geometry and spherical regions with alloc and astro | Passed, core candidate |
| tempoch 0.12.1 | Time scales and offline tables with alloc | Passed, core candidate |
| sinum 0.5.1 | Numerical kernels with alloc, approx and calculus | Passed, core candidate |
| principia 0.8.0 | Dynamics and force models with alloc | Passed, core candidate |
| apside 0.6.0 | Orbital representations and solvers with alloc | Passed, core candidate |
| optica 0.6.0 | Optical models with alloc | Passed, core candidate |
| siderust-archive 0.3.2 | Bundled datasets listed below | Passed with transitive alloc features |

To repeat an isolated check, start in the checkout after running `cargo +1.99.0 fetch --locked`
and installing the Cortex-M target as shown below. Substitute the exact package and version from the table.
The first command that resolves dependencies prunes a copy of the root lock.
The empty library tests dependency compilation only.

```bash
probe=$(mktemp -d)
mkdir "$probe/src"
echo '#![no_std]' > "$probe/src/lib.rs"
cp Cargo.lock "$probe/"
cat > "$probe/Cargo.toml" <<'TOML'
[package]
name = "probe"
version = "0.0.0"
edition = "2021"
[dependencies]
qtty = { version = "=0.10.1", default-features = false }
TOML
args=(--manifest-path "$probe/Cargo.toml" --target thumbv7em-none-eabihf --offline)
cargo +1.99.0 tree "${args[@]}" -e normal,no-proc-macro --format '{p} {f}'
cargo +1.99.0 check "${args[@]}" --locked
```

Surface regions, trajectories and apside share affn 0.13.0 and qtty 0.10.1.
ECEF positions use the same kilometre type across those APIs.
The current lock uses apside for the role
previously tracked under keplerian and sinum for numerical work including
the former cheby dependency. The compact Archive graph includes
`atmosphere,bundled-time,elp-compact,gravity,jpl,nutation,pluto,time,vsop-compact`.
Enabled data families do not measure bytes retained by the linker.

## Build evidence and reproduction

Local checks use Rust and Cargo **1.99.0** on Linux x86-64. This is a
reproduction pin, independent of the project's minimum compiler policy.
[CI](../../.github/workflows/github-ci.yml) also follows stable Rust.

| Target | Feature selection | Evidence at this revision |
| --- | --- | --- |
| `x86_64-unknown-linux-gnu` | Defaults | Library checked. |
| Linux host | Compact only | Three compact tests passed and example 25 ran. The executable uses host std. |
| `thumbv7em-none-eabihf` (Cortex-M) | Compact only, full pair, full pair plus serde and atmosphere | All three library checks passed. CI additionally checks the full pair with each option separately. |
| `riscv32imac-unknown-none-elf` | Compact only | Library checked locally. CI builds the offline consumer. |
| `riscv32imc-unknown-none-elf` (ESP32-C3 class) | Compact only | Unsupported with this lockfile. The graph passes, but `spin 0.12.3` fails with E0599 at `AtomicU8::compare_exchange`. |
| `xtensa-esp32-none-elf` | [Compact ESP32 harness](../../scripts/compact-esp32) | Experimental. Needs Espressif Rust with build-std for core and alloc. No verified toolchain or run in this snapshot. Its null global allocator still supplies an allocator. |

Here “full pair” means `full-ephemeris,full-nutation`. Every explicit
selection in this table disables defaults. The library checks stop before
linking. Other combinations are unverified unless covered by a separate
contract.

Run from the checkout root. Use the same feature selection for inspection
and compilation.

```bash
export RUSTUP_TOOLCHAIN=1.99.0
rustup toolchain install 1.99.0 --profile minimal
rustup target add thumbv7em-none-eabihf riscv32imac-unknown-none-elf riscv32imc-unknown-none-elf
cargo check --locked -p siderust --lib
for target in thumbv7em-none-eabihf riscv32imac-unknown-none-elf; do
  bash scripts/check-compact-features.sh "$target"
  cargo check --locked -p siderust --lib --target "$target" --no-default-features --features embedded-compact
done
for features in full-ephemeris,full-nutation full-ephemeris,full-nutation,serde,atmosphere; do
  cargo check --locked -p siderust --lib --target thumbv7em-none-eabihf --no-default-features --features "$features"
done
cargo test --locked -p siderust --test compact_ephemeris --no-default-features --features embedded-compact
cargo run --locked -p siderust --example 25_embedded_compact --no-default-features --features embedded-compact
```

To reproduce the ESP32-C3 limitation separately, run
`cargo check --locked -p siderust --lib --target riscv32imc-unknown-none-elf --no-default-features --features embedded-compact`.

The [compact guard](../../scripts/check-compact-features.sh) checks normal
target edges, requires both compact series and rejects `std`, Archive fetch
and full series. Inspect renamed features and custom platform code separately.
For a downstream app, repeat the graph check in its own workspace using
`cargo tree --locked --target TARGET -e normal,no-proc-macro --format '{p} {f}'`
with the actual consumer features. Use `-i PACKAGE@VERSION` to find the
requesting paths. Test combined dependencies as well as each isolated profile.

## Standalone consumer checks

The [consumer](../../scripts/portable/Cargo.toml) has its own workspace and
[lockfile](../../scripts/portable/Cargo.lock) so the host workspace cannot
enable features on its behalf. Reproduce the revision 2 checks from the
repository root with Rust 1.101.0 on Linux x86-64 or run the same CI job
with stable Rust.

```bash
rustup target add thumbv7em-none-eabihf riscv32imac-unknown-none-elf
manifest=scripts/portable/Cargo.toml
cargo test --locked --manifest-path "$manifest" --lib --features offline
for target in thumbv7em-none-eabihf riscv32imac-unknown-none-elf; do
  bash scripts/check-compact-features.sh "$target" core
  bash scripts/check-compact-features.sh "$target" offline
  cargo build --locked --manifest-path "$manifest" --target "$target" --release --bin core-distance
  cargo build --locked --manifest-path "$manifest" --target "$target" --lib --features offline
done
```

The [core binary](../../scripts/portable/src/bin/core-distance.rs) linked
on both targets without a global allocator. It converts a runtime input
from kilometres to metres using qtty alone. It has no board startup or
memory map. This evidence covers only that operation. Siderust itself
still requires alloc.

The [offline library](../../scripts/portable/src/offline.rs) built on both
targets. It needs an allocator in the final application, including for
owned TLE data. Four host tests passed, including the range conversion.
The host tests exercise these additional contracts.

- For fixed mean J2000 directions, pass a UTC provider by value to
  `AstroContext::<CompactEphemeris, _>::from_eop`. The checked batch path
  uses the supplied TT epoch, bundled time conversions and IAU 2000B.
  A synthetic DUT1 change of 0.4 s shifts equatorial altitude by about
  6 arcseconds in this geometry. The test allows 1% and checks that a
  missing sample returns an error.
- The [compact Moon model](../guides/embedded.md) uses the caller's TT
  epoch. The first DE440s lunar range must agree within 150 km and the
  exclusive TDB upper bound must fail.
- Supply a TLE, a Tempoch time context and nominal UTC minutes since epoch.
  WGS-72/AFSPC propagation checks TEME components for Vallado cases 00005
  and 04632 against the [reference vectors](../../tests/fixtures/sgp4/README.md)
  within 1e-6 km and 1e-9 km/s, covering near and deep space respectively.

The guard inspects normal target dependencies including the consumer.
It rejects named std, clock and parallel features, legacy cheby, selected
host packages and unexpected Siderust features. Core also rejects alloc.
No target execution, firmware fit, stack, heap or timing budget follows
from these builds. See the [validation guide](../../scripts/validation/README.md)
for independent host references.

## Maintaining the matrix

- Update affected rows, example commands, evidence revision and CI in the
  same PR as any change to a module, feature, dependency or data family.
  Increment the matrix revision when the contract changes. Preserve defaults
  unless a reviewed migration documents the change. Revision 2 preserves the defaults.
- On portable dependency edges set `default-features = false` and select
  only required capabilities. Forward `alloc` explicitly where optional.
  Let `std` include heap support and forward `dependency/std` or
  `dependency?/std` for an already selected optional dependency. A crate such
  as Siderust with unconditional alloc need not expose an empty feature.
- Isolate filesystem, network, OS clocks, threading, bindings and tooling
  behind host features or separate packages. Build scripts and procedural
  macros may use host std. Use resolver 2 or later and verify that generated
  code and normal target dependencies remain portable. Reject incompatible
  combinations explicitly. Cargo adds requests for the same package version.
- New coverage, DSST, attitude and maneuver work must declare a minimum
  profile, input data, model validity, memory needs and failure behavior.
  Share typed kernels across profiles. Prefer fixed capacity or caller buffers
  for core and report exhaustion. Require explicit selection and independent
  validation for approximations or smaller datasets.
- For release evidence record the candidate revision and lockfile, toolchain,
  target, features, workload, model and dataset versions, commands, results
  and known gaps. Separate compile, link, emulator and hardware evidence.
  Link real consumers with the shared DevOps checks when available. Run
  numerical comparisons and measure image size, RAM, stack, heap and timing
  against stated budgets before promoting a device profile. Keep expensive
  hardware measurements in dedicated qualification runs.
