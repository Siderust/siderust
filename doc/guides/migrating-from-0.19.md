# Migrate from Siderust 0.19

This guide covers the public Rust API changes since published 0.19.0.
Most programs can start with the import table.

Coordinate, quantity and time changes from dependency updates are covered
in the [affn 0.13 guide](affn-013-migration.md). Apply that guide first.

## Checklist

1. Update import paths that used the crate root.
2. Add a wildcard arm to every `match` on a Siderust error enum.
3. Build `SearchOpts` and `PhaseSearchOpts` with their methods.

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
