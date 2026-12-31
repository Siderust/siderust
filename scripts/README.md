# Developer tooling

Run these commands from the repository root unless the tool's instructions
specify another directory.

| Tool | Purpose | Prerequisites |
| --- | --- | --- |
| [Release CLI](#releases) | Maintainer preflight, notes, and crates.io publication | Cargo |
| [CSPICE references](cspice/README.md) | Reproduce or verify independent lunar and surface references | siderust-py checkout and local NAIF kernels |
| [Compact and SGP4 references](validation/README.md) | Reproduce independent DE440s/ERFA and Vallado vectors | siderust-py checkout and pinned reference libraries |
| [Satellite visibility](validation/README.md#satellite-visibility) | Reproduce Skyfield/sgp4 AOS/LOS fixtures | siderust-py checkout and pinned Skyfield/sgp4 |
| [Compact target features](check-compact-features.sh) | Check the [portable dependency graph](../doc/reference/portability.md) for a target triple | Bash, Cargo, awk |
| [Portable consumers](portable) | [Run and link bare-metal firmware smoke tests](../doc/reference/portability.md#standalone-firmware-smoke-tests) | Rust with Cortex-M and RISC-V targets, QEMU for execution |
| [ESP32 harness](compact-esp32) | Build the compact workload for hardware measurements | Espressif Xtensa toolchain |
| [Public API check](release/src/bin/check-public-api.rs) | Check the Rust API against a published release and PR base using scoped approvals | Cargo, Git, [cargo-semver-checks](https://github.com/obi1kenobi/cargo-semver-checks) |
| [Markdown link checker](release/src/bin/check-doc-links.rs) | Check relative links and heading fragments in the manuals and reports | Cargo |

Run the Markdown checker with
`cargo run --locked -p siderust-release --bin check-doc-links`.

## Public API checks

With `cargo-semver-checks` 0.52.0 installed, run the compatibility check locally:

```sh
SIDERUST_JPL_STUB=all cargo run --locked -p siderust-release --bin check-public-api -- origin/main
```

The checker reads `.github/public-api.toml` and resolves the argument to the
base commit. It also checks the exact published crates.io version set in that
policy. The checker compares each compatibility finding with its approved
lint, item, source file, profile and occurrence count. It prints findings
needing review as tab-separated rows shared across profiles. For example:

```text
all=1,default=1	function_missing	function siderust::example, previously in file src/lib.rs
```

An exception lists a findings file, a review PR URL, a rationale, and a
migration guide relative to the repository root. Set its baseline to
`pr-base` or to `published:<version>`. In maintenance mode, land the reviewed
exception on the base in a policy PR before using it. See the
[API stability policy](../doc/reference/stability.md) for activation and
baseline updates.

## Releases

```sh
cargo run --locked -p siderust-release -- validate
cargo run --locked -p siderust-release -- validate --tag v0.19.0 --require-tag
cargo run --locked -p siderust-release -- extract-changelog --tag v0.19.0 -o /tmp/siderust-notes.md
cargo run --locked -p siderust-release -- publish --dry-run
```

Local validation checks workspace versions, dependency sources, and the
matching changelog section. Tagged validation and live publication reject
Cargo patches.
Use `--check-published` to include a read-only crates.io lookup. The
`already-published NAME VERSION` subcommand exits with 0 for an existing
version, 1 for a confirmed absence, 2 for incorrect usage, and 3 when the
lookup cannot be verified.

The dry run queries crates.io and runs Cargo packaging checks for missing
versions. A live `publish` requires `CARGO_REGISTRY_TOKEN` and can upload the
primary crate. Both modes skip versions already on crates.io and stop on
unverifiable registry responses. The FFI crate requires `--confirm-ffi`
and a manifest that permits crates.io publication. Publish jobs in GitHub
Actions run only on release tag pushes.

## Adding tools

Use Rust for repository automation and keep tooling out of the library's
runtime dependencies. Set `publish = false` on tooling crates. Document the
inputs, external effects, and verification command beside each tool.
