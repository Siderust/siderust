# Predict satellite visibility from a ground station

This guide shows how to turn a TLE into ground-station visibility windows, AOS
and LOS epochs, and maximum elevations with the same event API used for the
Sun, Moon and stars, and states the conventions and limits of the result.
Search for a runnable version in
[`examples/27_satellite_visibility.rs`](../../examples/27_satellite_visibility.rs).

## Compute the windows

```rust
use siderust::astro::eop::NullEop;
use siderust::astro::sgp4::TlePropagator;
use siderust::coordinates::centers::Geodetic;
use siderust::coordinates::frames::ECEF;
use siderust::event::altitude::{OrbitalAltitudeTarget, SearchOpts, TryAltitudeEventsExt};
use siderust::formats::tle::parse_tle;
use siderust::qtty::*;
use siderust::time::{Interval, ModifiedJulianDate, MJD, TT};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
let tle = parse_tle(
    "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
    "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
)?;
let orbit = TlePropagator::from_tle(&tle)?;
let estimate = orbit.motion_bounds_estimate()?;
let sat = OrbitalAltitudeTarget::with_estimated_bounds(orbit, estimate, NullEop);
let station = Geodetic::<ECEF>::new(Degrees::new(2.17), Degrees::new(41.39), Meters::new(12.0))?;
// Windows are MJD on the TT axis; convert the TLE UTC epoch with tempoch.
let start: ModifiedJulianDate = tle.epoch.to::<TT>().to::<MJD>();
let window = Interval::new(start, start + Days::new(1.0));

let passes = sat.try_above_threshold(&station, window, Degrees::new(10.0), SearchOpts::default())?;
# let _ = passes; Ok(()) }
```

`OrbitalAltitudeTarget` implements `TryAltitudeProvider`, so the five event
methods mirror the astronomical ones with a `try_` prefix and a `Result`
return: `try_above_threshold`, `try_below_threshold`, `try_altitude_ranges`,
`try_crossings` and `try_culminations`. Results are sorted, non-overlapping
`Interval<ModifiedJulianDate>` values clipped to the window, so they compose
with the existing visibility constraints through the interval algebra in
`siderust::time`.

`try_look_angles_at` returns azimuth, elevation and slant range at one epoch,
for example to point an antenna during a pass. An event search on the azimuth
of an orbiting target is not available.

## Conventions

| Item | Convention |
|---|---|
| Time axis | Windows and results are `ModifiedJulianDate` on **TT**, like every altitude event. SGP4 receives UTC derived from TT; a leap-second label is rejected. |
| Frames | SGP4 yields geocentric **TEME**; the position is rotated to **ECEF** with the context nutation model and Earth orientation (UT1, polar motion). |
| Station | `Geodetic<ECEF>`, WGS-84 ellipsoid; elevation is measured from the plane perpendicular to the geodetic normal. |
| Elevation | **Geometric**: no refraction, aberration, light time, antenna or terrain effects. The constant threshold is a geometric elevation mask. |
| AOS / LOS | Rising / setting `CrossingDirection` of the threshold. The start of a pass that is already in progress at the window start is the window start, not an AOS; likewise for LOS. |
| Maximum elevation | `CulminationKind::Max` events from `try_culminations`; a maximum on the window edge is not an interior culmination. |
| Earth orientation | With `IersEop`, an epoch outside the active IERS table produces `OrbitalAltitudeError::EarthOrientation`. Pass `NullEop` to select UT1 ≡ UTC and zero polar motion. |

`NullEop` is a deliberate model choice with an inherent Earth-rotation error of
up to |UT1−UTC| < 0.9 s, which moves a LEO pass boundary by tens of
milliseconds. Use IERS data for operational predictions.

## Errors

Nothing is converted into `NaN`, an empty window or a panic. The first failure
is returned as `OrbitalAltitudeError`:

- `Trajectory(Sgp4Error)` — propagation failure, epoch outside the model,
  time-scale conversion failure;
- `EarthOrientation(EopError)` — required EOP data unavailable;
- `InvalidEpoch` — a non-finite window bound or position;
- `PositionDiscontinuity` — the window touches a declared position jump. Evaluate the continuous arcs individually;
- `MotionBoundsViolated` — the sampled trajectory contradicts its declared
  motion bounds (see below).

The existing infallible `AltitudeProvider` API is unchanged.

## Search strategy and guarantees

A line of sight at slant range ρ and relative speed at most V rotates at
most V/ρ. Adaptive search uses this relationship to exclude intervals whose
elevation envelope is wholly above or below the threshold. This exclusion
depends on the validity of the supplied envelope and the modeled terrestrial
rotation. The search applies finite resolution and uses Brent refinement
inside resolved brackets. A closely spaced sequence of crossings or a
tangential contact can escape detection.

- `with_eop` takes the envelope directly from a `BoundedTrajectory`, such as
  `KeplerTrajectory`. `with_assumed_bounds` takes a caller-justified radius
  and speed envelope. Its values must hold throughout the requested window.
- `with_estimated_bounds` explicitly enables heuristic pruning. SGP4
  estimates radius and speed from TLE mean elements and empirical margins.
  Sample checks can report `MotionBoundsViolated`. Passing those checks
  leaves the behavior between samples unverified.
- `heuristic` takes a uniform scan cadence and refines sign changes between
  evaluated samples. Choose a cadence that resolves the expected passes.
  Shorter excursions can be missed. Numerical and maneuver trajectories
  can use this mode without supplying a period or radius/speed estimate.

Culminations are sampled in every mode. They use the user-selected cadence
for uniform searches and a 30 s cadence for adaptive modes.

### Combined look conditions

Use `OrbitalAltitudeTarget::try_look_windows` with a Sinum sampling step
and transition tolerance. The predicate receives a single `LookAngles`
sample, so elevation, range and azimuth tests share the same position
and EOP lookup. For a sector spanning north, use a disjunction across
the azimuth wrap. This search is sampled even on a bounded target.
It rejects windows touching position jumps and can miss short passes
or tangencies. See [example 44](../../examples/44_trajectory_composition.rs).

## Validation

`tests/satellite_visibility.rs` compares window counts, AOS/LOS and maximum
elevation with an independent Skyfield/sgp4 reference
([siderust-py Skyfield generator](https://github.com/Siderust/siderust-py/blob/7e15f002e461a81af08effa074676f3ae2c3401c/scripts/validation/satellite_visibility_skyfield.py)) for LEO (ISS,
sun-synchronous polar), MEO (GPS), highly eccentric (Molniya, an elliptical
LEO), inclined and stationary GEO, a station that never sees the satellite, a
continuously visible satellite, a grazing 15° mask, and window-edge clipping.
The reference uses matched conventions: identical TLEs and WGS-72 SGP4,
geometric elevation, WGS-84 station, UT1 = UTC and no polar motion.

The asserted tolerances are 0.25 s for AOS/LOS and 0.005° for maximum
elevation (observed agreement is below a millisecond for the LEO, MEO and
HEO cases). They bound **numerical and reduction-model** differences only.
They are unrelated to the accuracy of the orbit prediction, which is set by
the TLE (kilometre-level at epoch and growing with age and drag) and
dominates any operational uncertainty by orders of magnitude.

## Cost

`cargo bench --bench satellite_visibility` prints, before timing, the number of
trajectory evaluations, window-count completeness and the worst AOS/LOS
difference against a uniform 1 s scan whose sign changes are bisected to 1 ms.
Historical conditions: base commit `8e8268e` plus this change, `cargo bench --bench
satellite_visibility -- --quick`, release profile, Intel Core Ultra 5 325, Rust
1.100.0, `NullEop`, 24 h windows from the TLE epoch, default `SearchOpts`:

| Orbit | Windows | Evaluations (search / scan) | Time (search / scan) |
|---|---:|---:|---:|
| LEO (ISS, 10° mask) | 6 | 1 835 / 86 605 | 114 ms / 5.3 s |
| MEO (GPS, 10° mask) | 1 | 82 / 86 435 | 5.3 ms / 5.4 s |
| HEO (Molniya, 10° mask) | 2 | 216 / 86 469 | 14 ms / 5.3 s |
| Inclined GEO (0° mask) | 0 | 18 / 86 401 | 1.2 ms / 4.9 s |

Every search run was checked for window-count completeness against the scan
and agreed on AOS/LOS to better than 1 ms. These figures describe this
benchmark on one machine; they are not a guarantee for other orbits, windows or
thresholds.

## Plug in another trajectory

Implement `Trajectory<Position<Geocentric, F, Kilometer>>` in the native
frame `F`. This supplies `GeocentricTrajectory<F>` automatically. Implement
`BoundedTrajectory<F>` when you
can establish the radius and speed envelope over the full evaluation domain.
Only position continuity is needed for geometric altitude. Impulsive
maneuvers preserve position, so a maneuver trajectory can be searched directly.
Use its one-sided states and segments for calculations sensitive to velocity
or mass discontinuities. See
[trajectory composition](../../examples/44_trajectory_composition.rs).

## Out of scope

RF link budgets, Doppler, optical illumination and eclipses, antenna and
network scheduling, and azimuth-dependent terrain masks. Related work: the
shared observation pipeline (#129) and GNSS visibility with DOP (#137).
