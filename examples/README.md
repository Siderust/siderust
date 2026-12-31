# Siderust Examples

Runnable examples organized by theme. Run any example with:

```bash
cargo run --example <name>
```

Feature-gated examples list the required feature in the command.

## Find an example by task

| Task | Example | Feature |
| --- | --- | --- |
| Build typed coordinates | [`01_basic_coordinates`](01_basic_coordinates.rs) | |
| Transform frames and centers | [`02_coordinate_transformations`](02_coordinate_transformations.rs) | |
| Query planetary and lunar ephemerides | [`08_solar_system`](08_solar_system.rs), [`07_moon_properties`](07_moon_properties.rs) | |
| Observe from a site with explicit corrections | [`35_apparent_observation`](35_apparent_observation.rs) | |
| Plan observations | [`09_star_observability`](09_star_observability.rs) | |
| Propagate a TLE | [`17_sgp4_from_tle`](17_sgp4_from_tle.rs) | |
| Find satellite passes | [`27_satellite_visibility`](27_satellite_visibility.rs) | |
| Find surface coverage windows | [`33_surface_windows`](33_surface_windows.rs) | |
| Propagate mean elements with DSST | [`42_dsst_trajectory`](42_dsst_trajectory.rs) | `dsst` |
| Apply maneuvers | [`38_maneuver_trajectory`](38_maneuver_trajectory.rs) | |
| Follow a prescribed attitude | [`37_target_pointing`](37_target_pointing.rs), [`40_attitude_propagation`](40_attitude_propagation.rs) | |
| Propagate attitude dynamics | [`40_attitude_propagation`](40_attitude_propagation.rs) | |
| Couple orbit and attitude | [`40_attitude_propagation`](40_attitude_propagation.rs) | |
| Configure data and environment providers | [`43_provider_configuration`](43_provider_configuration.rs) | |
| Use one consumer with several propagators | [`44_trajectory_composition`](44_trajectory_composition.rs) | |
| Run offline without `std` | [`25_embedded_compact`](25_embedded_compact.rs) | `embedded-compact` |

[`43_provider_configuration`](43_provider_configuration.rs) reuses the
same ephemeris and EOP in propagation, observations and attitude loads.
Run without arguments for the analytical model or pass a BSP file for
runtime kernel data. The example also shows the error for a missing provider.
[`44_trajectory_composition`](44_trajectory_composition.rs) passes SGP4,
Kepler, numerical and maneuver trajectories to the same visibility function
with search policies appropriate to each trajectory.

```bash
cargo run --example 43_provider_configuration
cargo run --example 44_trajectory_composition
```

## Body-surface Alt/Az (start here for Moon / Mars)

Beginner path for geometric altitude/azimuth on celestial bodies:

1. `22_moon_surface_quickstart` — **start here**. Minimal lunar site + ICRS
   direction → geometric Alt/Az. No downloads. Explains site, ICRS, directions
   (no parallax), epoch, Alt/Az, and `AstroContext`.
2. `21_body_surface_horizontal` — progressive Moon (finite targets with
   parallax) → Mars (direction-only) → Earth (WGS84) workflow.
3. `23_lunar_landing_site_navigator` — typed Sun/Earth lunar Alt/Az at six-hour
   intervals over two days, with a small command-line site/date interface.
4. `19_horizontal_coordinates` — Earth-only equatorial ↔ horizontal using
   `Topocentric` with **GMST** (positions) / **GAST** (directions). Scientifically
   distinct from the generic body-surface ENU pipeline.

Lunar orientation is the NAIF `IAU_MOON` analytical Mean-Earth model
(`MoonIauMeanEarth`), not a JPL DE `MOON_PA` / binary-PCK `MOON_ME` realization.
Longitude is east-positive; Mars SPICE planetographic longitudes are
west-positive and must be converted explicitly. Results are geometric (no
refraction, aberration, light-time, or terrain).

```bash
cargo run --example 22_moon_surface_quickstart
cargo run --example 21_body_surface_horizontal
cargo run --example 23_lunar_landing_site_navigator
cargo run --example 19_horizontal_coordinates
```

## Core Coordinates

- `01_basic_coordinates`: coordinate centers, frames, and typed units.
- `02_coordinate_transformations`: frame and center transforms.
- `03_all_frames_conversions`: supported frame rotations and round-trip checks.
- `04_all_center_conversions`: supported center shifts and round-trip checks.
- `13_coordinate_operations`: angular separation, distances, and displacement algebra.
- `14_nutation_models`: default and custom nutation-model transform paths.
- `19_horizontal_coordinates`: Earth-only equatorial ↔ horizontal (GMST/GAST).
- `21_body_surface_horizontal`: complete Moon/Mars/Earth geometric Alt/Az workflow.
- `22_moon_surface_quickstart`: minimal lunar geometric Alt/Az (no downloads).
- `23_lunar_landing_site_navigator`: lunar Sun/Earth geometric horizon sampling CLI.

```bash
cargo run --example 01_basic_coordinates
cargo run --example 02_coordinate_transformations
cargo run --example 03_all_frames_conversions
cargo run --example 04_all_center_conversions
cargo run --example 13_coordinate_operations
cargo run --example 14_nutation_models
cargo run --example 19_horizontal_coordinates
cargo run --example 22_moon_surface_quickstart
cargo run --example 21_body_surface_horizontal
cargo run --example 23_lunar_landing_site_navigator
```

## Lunar Landing Site Navigator (NASA Space Apps 2026)

`23_lunar_landing_site_navigator` demonstrates the [Lunar Landing Site Navigator
challenge](https://www.spaceappschallenge.org/2026/challenges/lunar-landing-site-navigator/)
using the same typed `SurfaceSite<Moon>`, `position::EclipticMeanJ2000`,
`TransformCenter` and `qtty` quantities as the rest of Siderust.

```bash
# South-polar default site, two days sampled every six hours
cargo run --example 23_lunar_landing_site_navigator

# LAT_DEG LON_EAST_DEG START_JD_TT
cargo run --example 23_lunar_landing_site_navigator -- -89.5 0 2461358.5
```

Latitude is planetocentric and longitude east-positive, both in degrees.
Time is a Julian Date in **TT** (not UTC). The output directly prints typed
altitude and azimuth quantities with degree units and indicates whether each
object's centre lies above the reference-sphere geometric horizon. To explore
other sites or dates, change the arguments; the sample interval is deliberately
fixed to keep the example focused on the Siderust API.

This is a geometric demonstration, **not** a terrain-aware or mission-grade
landing-site assessment. It does not model LOLA topography, partial solar-disc
visibility, aberration, light-time, antenna masks, power availability, or
communications link quality. The lunar orientation uses analytical `IAU_MOON`
rather than a JPL DE binary-PCK realization.

## Observing Workflows

- `05_target_tracking`: timestamped targets and proper-motion propagation.
- `06_night_events`: night and twilight event calculations.
- `07_moon_properties`: Moon position and illumination helpers.
- `09_star_observability`: star altitude windows at an observatory.
- `35_apparent_observation`: geometric, astrometric, and apparent Vega and Mars places.

```bash
cargo run --example 05_target_tracking
cargo run --example 06_night_events
cargo run --example 07_moon_properties
cargo run --example 09_star_observability
cargo run --example 35_apparent_observation
```

## Stellar Catalogs

`cargo run --example 26_stellar_cross_match` compares synthetic Gaia-style
astrometry with a historical catalog and reports ambiguous candidates. See the
[stellar cross-matching guide](../doc/guides/stellar-cross-matching.md).

## Transits and occultations

Run [the 2019 Mercury transit](32_mercury_transit.rs) with
`cargo run --locked --example 32_mercury_transit` (default features).
Times are TT seconds after midnight on November 11. The example uses
barycentric VSOP87E positions, a geocentric observer and two light-time
iterations for each disk. It reports the external and internal contacts,
closest approach and maximum fraction of the Sun hidden by Mercury.
The [published geocentric prediction](https://www.eclipsewise.com/oh/oh-figures/tm2019-Fig01.pdf)
uses UT1 and DE430. Run `cargo test --locked --example 32_mercury_transit`
for the comparison with the published conversion to TT.

For a terrestrial site, pass its time-dependent position in the same frame
and center as both bodies to `Geometry::from_positions`. The search includes
parallax but does not check whether the event is above the local horizon.

## Terrain horizon

Run [the terrain example](34_terrain_horizon.rs) with
`cargo run --locked --features terrain --example 34_terrain_horizon`.
It samples a synthetic WGS84 landscape every 2° in azimuth and every
100 m out to 5 km. The instrument is 102 m above the ellipsoid, 2 m
above the plain. At azimuth 90° the ridge rises to about 12.40°, hiding
a star at 5.19° geometric altitude. No download or refraction model is needed.
When substituting a real DEM, convert heights to the site's datum and
return an error for voids. Narrow ridges can fall between samples.

## Surface overflight and sensor coverage

Run [the ISS region example](33_surface_windows.rs) with
`cargo run --locked --example 33_surface_windows` using default features.
It reports half-open intervals in TT seconds from the historical TLE epoch.
The circular sensor reaches the region before the ground track enters and
loses it after the track exits. The 10 s scan can miss brief events even
with 0.01 s boundary refinement. The model uses a 6371 km sphere, radial
nadir and zero Earth orientation corrections. Independent GeographicLib
window times for synthetic Earth-fixed tracks are recorded in
[the validation notes](../scripts/validation/README.md#spherical-surface-windows).

To migrate a client, parse geographic files and select the region in the
application. Pass open lists of typed ECEF vertices to
`Polygon::try_from_vertices`, including holes, then group the polygons with
`SurfaceRegion::try_new`. Each edge follows the shorter great-circle arc.
Check ring orientation and convert geodetic coordinates to the intended
spherical convention explicitly. Replace point-in-polygon and crossing
loops with `overflight_windows` and `coverage_windows`. Keep operational
filters in the application.

## Satellite Visibility

`cargo run --example 27_satellite_visibility` turns a TLE into ground-station
passes (AOS/LOS, maximum elevation) with the fallible altitude-event API. See the
[satellite visibility guide](../doc/guides/satellite-visibility.md).

## Observation covariance

Run [the observation covariance example](30_observation_covariance.rs) with
`cargo run --locked --example 30_observation_covariance`. Two independent
satellite snapshots show how a 10 m position uncertainty per axis affects
GCRS sky pointing and ECEF-based azimuth, elevation, range and range rate.
Angular standard deviations refer to tangent offsets. The first includes
the cosine of declination or elevation. No external data are required.

## GPS broadcast navigation

Run [the offline GPS example](31_gps_broadcast.rs) with
`cargo run --locked --example 31_gps_broadcast`. It evaluates G02 at
00:15 GPST on 2010-07-01 and prints the ECEF state, clock and group delay.
The [fixture](data/g02.rnx) retains the coefficients from lines 17–24 of
[IGS brdc1820.10n](https://github.com/tomojitakasu/RTKLIB/blob/71db0ffa0d9735697c6adfd06fdf766d0e5ce807/test/data/rinex/brdc1820.10n#L17-L24)
with the header, epoch and field indentation converted to RINEX 3.
Broadcast orbits typically have metre-scale errors. Compare the independent
[implementation and precise orbit checks](../tests/gps_broadcast.rs)
before interpreting the printed precision.

## GNSS geometry

`cargo run --locked --features gnss --example 28_gnss_geometry` prints
satellite bearings, elevation mask decisions and five DOP factors for a fixed
receiver at three TT epochs. The synthetic ECEF snapshots illustrate how a
rising satellite changes geometry. No navigation files or network are needed.

## GPS phase tracking

`cargo run --locked --example 29_gnss_tracking` uses the default features.
A synthetic one-cycle L1 step produces one suspected slip and four arcs
(two per carrier). Append `-- path/to/receiver.rnx` for GPS-time RINEX 3
input with L1C and L2W. The illustrative 31 s gap limit assumes 30 s
sampling. Tune both metre thresholds for receiver noise and observing
conditions before using arc IDs to assign POD ambiguity parameters.
See [the example](29_gnss_tracking.rs) for the policy.

## Solar System And Time

- `08_solar_system`: solar-system body positions and comparisons.
- `10_time_periods`: `tempoch` time scales and periods re-exported by `siderust`.

```bash
cargo run --example 08_solar_system
cargo run --example 10_time_periods
```

## Optional Features

- `11_serde_serialization`: JSON round-trips for time and coordinate values.
- `12_runtime_ephemeris`: runtime JPL ephemeris loading from a local file or the dataset cache.
- `18_lisa_pod`: load LISA CCSDS OEM samples and compute a light-time-corrected inter-spacecraft range.
- `20_mars_saturn_orientation`: geocentric Mars pole/bright-limb and Saturn ring orientation via the generic planetary orientation API.

```bash
cargo run --example 11_serde_serialization --features serde
cargo run --example 12_runtime_ephemeris -- /path/to/de440.bsp
cargo run --features runtime-data --example 12_runtime_ephemeris -- --download
cargo run --example 18_lisa_pod --features pod
cargo run --example 20_mars_saturn_orientation
```

## DE440 lunar geometry with binary orientation

`cargo run --features spice --example 24_spice_lunar -- /path/to/kernels`
loads a DE440 SPK/BPC/FK configuration and prints geometric Sun/Earth Alt/Az
and slant range for an explicitly radial lunar site. See
[the full kernel, frame, time and validation guide](../doc/guides/spice-kernels.md).

## DSST environment adapters

`cargo run --locked --features dsst --example 41_dsst_context` translates the
bundled low-degree gravity field, VSOP87/ELP2000 ephemerides, a constant
density and an explicit zero-correction EOP provider into Apside DSST inputs.
The example prints the recovered J2, tesseral count, ERA, Sun distance and a
LEO density sample. It does not propagate a trajectory.

## DSST trajectory sampling

`cargo run --locked --features dsst --example 42_dsst_trajectory` initializes a
circular LEO state, propagates the two-body mean state for one hour and prints
the reconstructed osculating ICRS position. The example also reports the
residual against two-body Kepler propagation. See the
[DSST propagation guide](../doc/guides/dsst-propagation.md).

## Compact offline ephemerides

`cargo run --locked --example 25_embedded_compact --no-default-features --features embedded-compact`
runs the offline Sun, Moon, and Mars workflow. See the
[compact guide](../doc/guides/embedded.md) for coverage and assumptions.

## Bare-metal firmware

Run the allocation-free distance and offline astronomy examples on emulated
Cortex-M and RISC-V. The firmware guide lists the targets, commands, expected
output and the ESP32-C3 link-only configuration.
[Standalone firmware smoke tests](../doc/reference/portability.md#standalone-firmware-smoke-tests).

## Shared spacecraft attitude

`cargo run --locked --example 36_spacecraft_context` runs an instantaneous
sensor and impulse example in ICRS axes at a supplied TT epoch. A quarter
turn maps body +X to inertial +Y. The sensor points along +Y and the
constant-mass impulse increases the +Y velocity from 7.5 to 7.55 km/s.
[Example source](36_spacecraft_context.rs).

## Maneuver trajectories

`cargo run --locked --example 38_maneuver_trajectory` applies a 0.2 km/s
transverse impulse on a circular LEO in ICRS axes at TT = 600 s. The example
prints the incoming and outgoing speeds and the reported delta-v.
[Example source](38_maneuver_trajectory.rs). See the
[maneuver guide](../doc/guides/maneuver-propagation.md).

## Target pointing and yaw steering

`cargo run --locked --example 37_target_pointing` evaluates Earth-centre and
Sun pointing for a circular LEO state in ICRS axes at J2000 TT. Earth-centre
pointing with orbit-transverse yaw reuses the shared radial law. The example
selects zero Earth-orientation corrections and geometric Sun directions.
[Example source](37_target_pointing.rs). See the
[pointing guide](../doc/guides/target-pointing.md).

## Attitude environment loads

`cargo run --locked --example 39_attitude_environment` evaluates drag, solar
radiation, gravity-gradient, magnetic and propulsion loads for a circular LEO
state in ICRS axes at J2000 TT. The example selects a constant density, the
two-body Earth field, the 2020 tilted dipole and VSOP87. Pointwise loads
use the available position or kinematic state on the required axes.
[Example source](39_attitude_environment.rs). See the
[attitude environment guide](../doc/guides/attitude-environment.md).

## Attitude trajectories and coupled propagation

`cargo run --locked --example 40_attitude_propagation` evaluates a
prescribed identity attitude, a short torque-free rigid-body arc and a
coupled two-body arc for a circular LEO in ICRS axes at J2000 TT. The
example also reports sensor coverage, a communication link and the
inertial direction of a body force.
[Example source](40_attitude_propagation.rs). See the
[attitude propagation guide](../doc/guides/attitude-propagation.md).
