# Portable capability matrix

**Revision 8 · Siderust 0.19.0**. The baseline library checks below are
from `b1bce3a`. Revision 4 adds the optional `dsst` adapter row. Revision 5
records DSST mean propagation and osculating trajectory sampling. Revision 6
records attitude-dependent environment loads. Revision 7 records public
attitude trajectories and optional coupled spacecraft propagation. Revision 8
adds the shared trajectory contracts. The standalone firmware checks use the consumer in this revision.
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
| `astro::orbit`, `astro::dynamics`, `astro::sgp4` | alloc | Orbital mechanics and TLE propagation including SDP4. Supply elements, gravity model and times. See the firmware smoke cases below for two exercised TEME states. |
| `trajectory` | alloc | Contracts and Kepler, frame and type-erased adapters. The [portable consumer](../../scripts/portable/src/offline.rs) compiles a visibility call over them for the bare-metal targets. A host test runs it with a trajectory defined outside Siderust. The firmware does not execute it. |
| `astro::dsst` | alloc | Optional `dsst` adapters and trajectory sampling. Callers supply gravity, EOP, ephemeris, atmosphere, illumination, spacecraft properties, models and numerical policy. Tesseral spin uses ERA only. Mean and osculating outputs stay distinct. |
| `mission`, `event`, `healpix` | alloc | Geometry (including fixed-size observation covariance), searches (including disk contacts and spherical region windows) and sky indexing. The [shared spacecraft context](../../examples/README.md#shared-spacecraft-attitude) uses caller-supplied attitude and mass properties. [Target pointing](../../examples/README.md#target-pointing-and-yaw-steering) uses a caller-supplied trajectory, ephemeris and Earth-orientation context. [Maneuver trajectories](../../examples/README.md#maneuver-trajectories) keep sampling controls and propagator capability explicit. [Attitude environment loads](../../examples/README.md#attitude-environment-loads) borrow explicit atmosphere, radiation, gravity and magnetic providers. [Attitude trajectories](../../examples/README.md#attitude-trajectories-and-coupled-propagation) keep prescribed and dynamic samples distinct and reuse the shared attitude provider. Budget for collections. Applying a `TerrainMask` needs only alloc. The optional `gnss` solver requires std. |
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
| `riscv32imac-unknown-none-elf` | Compact only | Library checked locally. The offline firmware also runs in QEMU. |
| `riscv32imc-unknown-none-elf` (ESP32-C3) | Core firmware | Linked with the ESP32-C3 runtime and linker layout. Board execution is unverified. Compact Siderust remains unsupported with this lockfile because `spin 0.12.3` needs atomic compare-and-swap. |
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
for features in full-ephemeris,full-nutation full-ephemeris,full-nutation,serde,atmosphere full-ephemeris,full-nutation,dsst; do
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

## Standalone firmware smoke tests

The [consumer](../../scripts/portable/Cargo.toml) has its own workspace and
[lockfile](../../scripts/portable/Cargo.lock). Startup, memory maps and serial
reporting live in the consumer. The firmware runs without a filesystem,
network or clock. Only the QEMU status messages and exit codes use semihosting.

| Target | Board configuration | Workload and evidence |
| --- | --- | --- |
| `thumbv7em-none-eabihf` | QEMU `mps2-an386` (Cortex-M4F) | Core and offline firmware linked and executed. |
| `riscv32imac-unknown-none-elf` | QEMU RV32 `virt`, one hart in machine mode | Core and offline firmware linked and executed. |
| `riscv32imc-unknown-none-elf` | ESP32-C3, `esp-hal` 1.2.2, UART | Core firmware ELF linked. Flashing and execution are unverified. |

Use Rust **1.101.0** and QEMU **11.0.3** to reproduce the local runs on Linux.
[CI](../../.github/workflows/github-ci.yml) uses stable Rust and the runner's
QEMU packages `qemu-system-arm` and `qemu-system-riscv` on Ubuntu 26.04.
Run from the repository root:

```bash
rustup target add thumbv7em-none-eabihf riscv32imac-unknown-none-elf riscv32imc-unknown-none-elf
cargo test --locked --manifest-path scripts/portable/Cargo.toml --lib --features offline
bash scripts/portable/smoke-firmware.sh thumbv7em-none-eabihf
bash scripts/portable/smoke-firmware.sh riscv32imac-unknown-none-elf
bash scripts/portable/smoke-firmware.sh riscv32imc-unknown-none-elf
```

The [smoke script](../../scripts/portable/smoke-firmware.sh) checks each target
dependency graph and links separate release ELFs. For the emulated boards it
runs QEMU and requires a zero exit status and the expected line from each
binary:

```text
PASS core-distance: 7000000 m
PASS offline-astronomy: EOP, compact Moon, SGP4 and SDP4
```

- [Core distance](../../scripts/portable/src/bin/core-distance.rs) converts a
  runtime value of 7000 km to exactly 7,000,000 m using qtty and links without
  a global allocator. The ESP32-C3 build leaves the ELF at
  `scripts/portable/target/riscv32imc-unknown-none-elf/release/core-distance`
  by default. On an ESP32-C3 connected to UART, the expected success line is
  the same as in QEMU.
- [Offline astronomy](../../scripts/portable/src/bin/offline-astronomy.rs)
  supplies a 64 KiB static heap and uses bundled time data and compact
  ephemerides. The [same checks](../../scripts/portable/src/offline/checks.rs)
  run on the host and in both emulators.
  - At JD TT 2460310.25, a synthetic UTC sample changes DUT1 by 0.4 s near
    the equator. Earth's rotation shifts the geometric altitude of a fixed
    mean J2000 direction by about 6 arcseconds. The test allows 1% and
    expects a coverage error at an epoch one second outside the sample.
  - The compact ELP geocentric range at JD TDB 2458849.5 is within 150 km
    of the first DE440s lunar range (403,859.527 km) in
    [the compact reference fixture](../../tests/fixtures/compact_reference.csv).
    The exclusive upper coverage bound returns an error.
  - TLEs and nominal UTC minutes since epoch come from the
    [Vallado reference vectors](../../tests/fixtures/sgp4/README.md).
    A caller-supplied Tempoch context and WGS-72/AFSPC propagation give
    TEME position and velocity for both the near-Earth (00005) and deep-space
    (04632) cases. The component tolerances are 1e-6 km and 1e-9 km/s.

These runs cover the listed smoke cases. Hardware execution, flashed image
and partition fit, peak stack and heap, and execution-time budgets remain
unmeasured. See the [validation guide](../../scripts/validation/README.md)
for independent host references and broader scientific coverage.

## Maintaining the matrix

- Update affected rows, example commands, evidence revision and CI in the
  same PR as any change to a module, feature, dependency or data family.
  Increment the matrix revision when the contract changes. Preserve defaults
  unless a reviewed migration documents the change. Revision 4 preserves the defaults.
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
