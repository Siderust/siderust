# Choose an ephemeris backend

| Need | Backend | Setup |
| --- | --- | --- |
| Bundled analytical positions | `Vsop87Ephemeris`, using VSOP87A/E and ELP2000-82B | Default Cargo features. No kernels. |
| A small offline build with a bounded observing interval | `CompactEphemeris` | Enable [`embedded-compact`](embedded.md). Check the epoch before computing dependent quantities. |
| Numerical JPL body states | `RuntimeEphemeris` through `DynEphemeris` | Load an ICRF Type 2/3 BSP file or its bytes. Bind it to an `AstroContext` and share it with a `DynamicsContext`. |
| Arbitrary target and observer chains or kernel-defined lunar orientation | `SpkKernelSet` for compatible SPK chains, or `SpiceContext` for [lunar observation](spice-kernels.md) | Supply the required target, center, and orientation kernels. |

`AstroContext::new()` uses the full analytical backend if both analytical
features are enabled. Construct a different context to choose another backend.
Direct theory calls such as `Mars::vsop87a` select that theory independently
of context. Frame-only operations accept `AstroContext::from_providers((), eop)`.

## Share loaded data across operations

```rust
use std::sync::Arc;
use siderust::astro::dynamics::{DynamicsContext, SharedEphemeris};
use siderust::coordinates::transform::AstroContext;
use siderust::ephemeris::RuntimeEphemeris;
use siderust::time::TimeContext;

# fn main() -> Result<(), Box<dyn std::error::Error>> {
let ephemeris: SharedEphemeris = Arc::new(RuntimeEphemeris::from_bsp("de440.bsp")?);
let eop = Arc::new(TimeContext::with_builtin_eop());
let astronomy = AstroContext::from_providers(ephemeris.clone(), eop.clone());
let dynamics = DynamicsContext::builder()
    .with_ephemeris(ephemeris)
    .with_eop(eop)
    .build();
assert!(Arc::ptr_eq(astronomy.ephemeris(), dynamics.require_ephemeris()?));
# Ok(())
# }
```

The EOP snapshot captures the active Tempoch data at construction. Load the
required IERS data before capturing it. Strict callers report missing,
incomplete, or non-finite parameters. Infallible transform routines use the
provider's documented approximation policy. For an executable propagation,
physical-load, visibility, and observation workflow, see
[example 43](../../examples/43_provider_configuration.rs).

## Load a JPL kernel

From the checkout, run the [runtime example](../../examples/12_runtime_ephemeris.rs)
with a local modern DE BSP that covers J2000:

```sh
cargo run --example 12_runtime_ephemeris -- /path/to/de440.bsp
```

`RuntimeEphemeris::from_bsp` requires `std`. `from_bytes` accepts bytes
supplied by the application. Enable `runtime-data` to inspect the cache
with `DatasetManager`. To download DE440 when it is missing, run:

```sh
cargo run --features runtime-data --example 12_runtime_ephemeris -- --download
```

See [features and data](../reference/features-and-data.md) for provenance
and cache configuration.

Check parsing and evaluation separately. A valid file can lack coverage at
the query epoch. Prefer the checked `DynEphemeris::try_*` methods. The
runtime front-end needs Sun/SSB, Earth–Moon barycenter (EMB)/SSB and Moon/EMB
chains, where SSB is the Solar System barycenter. It uses the explicit Earth/EMB chain when present, otherwise it
derives the Earth offset from Moon/EMB with a fixed mass ratio. This
interface converts TT to ET using a built-in periodic approximation. It
also resolves loaded major-planet and Pluto chains. Use `SpkKernelSet`
directly for arbitrary supported target and observer IDs. See [kernel validation and precedence](../reference/guarantees.md#runtime-kernel-selection).

## Match the physical target

For geocentric comparisons, subtract the same definition of Earth's origin
from each target. A planetary system barycenter and the planet's center of
mass can be distinct SPK targets (for example, Mars system `4` and Mars
`499`). Use a compatible satellite SPK if the planetary kernel only has the
system barycenter and the calculation requires the body center. Check
coverage of both kernels over the requested dates. The compact Mars through
Neptune comparisons use system-barycenter references, and the compact
series supplies no separate satellite offsets.

Mercury-through-Neptune origin shifts request the selected backend's
planet capability. The lunar origin combines geocentric Moon and
barycentric Earth states from that same backend. Pluto uses a coarse catalog
orbit plus the Sun in the full default backend, while a custom backend must
supply its own Pluto capability. A missing capability returns an error on
checked paths. For comparisons across backends, also match
[axes, time, and correction settings](../concepts/accuracy-and-models.md).

With the `lagrange-centers` feature, context-based translations solve the
Sun–Earth equilibrium with the context's ephemeris. To use the embedded
Chebyshev archive, select `try_sun_earth_lagrange_barycentric` explicitly.
