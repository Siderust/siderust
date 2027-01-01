# Migrate from Siderust 0.19

This guide covers the public Rust API changes since published 0.19.0.
Most programs can start with the import table.

Coordinate, quantity and time changes from dependency updates are covered
in the [affn 0.13 guide](affn-013-migration.md). Apply that guide first.

## Checklist

1. Update import paths that used the crate root.
2. Add a wildcard arm to every `match` on a Siderust error enum.
3. Build `SearchOpts` and `PhaseSearchOpts` with their methods.
4. Implement `try_eop_at` in custom Earth-orientation providers.
5. Treat `EopValues::dx`, `dy` and `lod` as optional.

## Import paths

Import each item from the module that owns it. The root exports
only modules, dependency crates and `J2000`, `JulianDate`,
`ModifiedJulianDate`, `JD` and `MJD`.

| Items previously at the root | Module |
| --- | --- |
| `above_threshold`, `below_threshold`, `altitude_ranges`, `crossings`, `culminations`, `AltitudeProvider`, `AltitudeEventsExt`, `CrossingDirection`, `CrossingEvent`, `CulminationEvent`, `CulminationKind`, `SearchOpts` | `event::altitude` |
| `azimuth_crossings`, `azimuth_extrema`, `azimuth_ranges`, `in_azimuth_range`, `outside_azimuth_range`, `AzimuthProvider`, `AzimuthQuery`, `AzimuthCrossingDirection`, `AzimuthCrossingEvent`, `AzimuthExtremum`, `AzimuthExtremumKind` | `event::azimuth` |
| `compute_azimuth_periods` | `event::azimuth::azimuth_periods` |
| `twilight`, `Twilight`, `twilight_classification`, `TwilightPhase` | `event::solar` |
| `find_phase_events`, `illumination_above`, `illumination_below`, `illumination_range`, `moon_phase_geocentric`, `moon_phase_topocentric`, `MoonPhaseGeometry`, `MoonPhaseLabel`, `MoonPhaseSeries`, `PhaseEvent`, `PhaseKind`, `PhaseSearchOpts`, `PhaseThresholds` | `event::lunar::phase` |
| `lunar_albedo_jones2013`, `lunar_full_moon_albedo_jones2013`, `lunar_phase_attenuation_jones2013`, `reflected_lunar_spectral_irradiance_jones2013`, `reflected_lunar_spectral_radiance_jones2013` | `event::lunar::photometry` |
| `moon_bright_limb_position_angle`, `LunarObservationCenter` | `event::lunar::position_angle` |
| `body_orientation`, `mars_orientation`, `saturn_ring_orientation`, `saturn_rings`, `BodyOrientation`, `MarsOrientation`, `ObservationGeometry`, `PlanetaryObservationCenter`, `SaturnRingOrientation`, `SkyOrientationFrame`, `ORIENTATION_CORRECTIONS` | `event::planetary` |
| `ConicError`, `ConicOrbit`, `MeanMotionOrbit` | `astro::conic` |
| `ConicKind` | `affn::conic` |
| `KeplerianOrbit`, `PreparedOrbit` | `astro::orbit` |
| `SkyGrid`, `SkyGridCell` | `coordinates` |
| `CoordinateWithPM`, `Trackable` | `targets` |

```rust
// 0.19.0
use siderust::{above_threshold, AltitudeProvider, SearchOpts, J2000};

// Now
use siderust::event::altitude::{above_threshold, AltitudeProvider, SearchOpts};
use siderust::J2000;
```

`coordinates::prelude` is unchanged.

## Search options

`SearchOpts` and `PhaseSearchOpts` can gain settings later without a break,
so a struct literal no longer compiles outside Siderust.

```rust
// 0.19.0
let opts = SearchOpts { time_tolerance: Days::new(1e-8), ..Default::default() };

// Now
let opts = SearchOpts::default().with_time_tolerance(Days::new(1e-8));
```

`PhaseSearchOpts` also has `with_scan_step`. The defaults did not change.

## Errors

Public error enums and the format and model enums that can grow are
`#[non_exhaustive]`. Add a wildcard arm to a `match` that lists every variant.

Causes are available from `Error::source`. Format an error with `{}` and
follow `source()` instead of searching its text.

## Scientific providers

Bind a runtime ephemeris with `AstroContext::from_providers(ephemeris, eop)`.
Use the same `Arc<dyn DynEphemeris + Send + Sync>` in
`DynamicsContext::builder().with_ephemeris(ephemeris.clone())` to share a
dataset across observations, origin shifts, pointing and physical loads.
For a custom static backend, `AstroContext::default()` now also requires
`Eph: Default`. Use `from_providers(MyEphemeris, eop)` to bind a value
without that requirement.

`EopProvider::try_eop_at` is the required method. The former default
wrapped the infallible method and could return success outside coverage.
Implement the lookup and report missing or incomplete data:

```rust
use siderust::astro::eop::{EopError, EopProvider, EopValues};
use siderust::tempoch::{JulianDate, UTC};

impl EopProvider for MyTable {
    fn try_eop_at(&self, utc: JulianDate<UTC>) -> Result<EopValues, EopError> {
        self.lookup(utc).ok_or(EopError::NoData { epoch: utc })
    }
}
```

Override `eop_at` when infallible callers need a different approximation
from the default zero corrections. For topocentric `ObservationRequest`
calls, a checked EOP sample is required by default. Choose
`with_approximate_eop()` to invoke the provider's approximation policy.
`IersEop` reports a missing pole coordinate separately from epochs outside
coverage. `EopError::NoData` now carries `epoch`, a `JulianDate<UTC>`, in
place of the `jd_utc` and `mjd_utc` numbers.

An owned `tempoch::TimeContext::with_builtin_eop()` can serve as a fixed
EOP snapshot. Share it through a reference or `Arc` when a computation
must retain the same EOP data across runtime refreshes. See
[ephemeris and provider configuration](ephemeris-backends.md).

### Partial Earth-orientation samples

`EopValues::dx`, `dy` and `lod` are `Option` values. UT1 − UTC and polar motion
stay mandatory.

```rust
// 0.19.0
let offset = sample.dx;

// Now
let offset: Option<MilliArcseconds> = sample.dx;
```

Wrap supplied values in `Some` when building a sample. Use `None` when the
source does not publish them. Where `dX` or `dY` is `None`, the GCRS to CIRS
rotation applies the IAU 2006/2000A model without that correction, which is
typically about 1 cm at the Earth's surface. To fail instead, wrap the
provider:

```rust
use siderust::astro::eop::{IersEop, RequireCipOffsets};

let provider = RequireCipOffsets(IersEop::new());
```

### Checked coordinate transforms

Use `position.try_to_with::<Center, Frame, _>(&jd, &context)?` with a
runtime ephemeris. Its two stages share one validated Earth-orientation
sample when the route needs it. Use `try_to_center_with` for standard-center
translation or `try_frame_rotation_with` for the matrix alone. EOP failures
are available through `FrameRotationError::EarthOrientation`; combined and
center transforms wrap rotation errors in `CenterShiftError::Rotation`.

The convenience `to_with` takes a static ephemeris and uses the configured
provider's infallible Earth-orientation policy. `using(&context).try_to(...)`
and `try_to_center(...)` offer the checked paths through the context wrapper.

If you implement a rotation or center-shift provider for an external frame,
declare whether the route needs Earth orientation in `REQUIRES_EOP`.
Implement `try_shift_with_eop_policy` for translations. The default checked
entry point supplies the validated sample before invoking that method.
