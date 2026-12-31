# Migrate from Siderust 0.19

This guide covers the changes in the public Rust API since the published
`siderust 0.19.0`. Most programs need only new import paths. The last section
is for code that follows the `main` branch and used items that were never
published.

Coordinate, quantity and time changes that come from the dependency updates
are in [the affn 0.13 guide](affn-013-migration.md). Apply that one first.

## What does not change

- Algorithms and default models. The numerical corrections since 0.19.0 come
  from the affn update and are listed under
  [regression checks](affn-013-migration.md#regression-checks-for-downstream-users).
- Cargo features and defaults.
- The C declarations. Functions, structures and status codes of
  `siderust-ffi` keep their names, layout and values.
- The Serde attributes of Siderust types.

## Checklist

1. Update import paths that used the crate root.
2. Add a wildcard arm to every `match` on a Siderust error enum.
3. Build `SearchOpts` and `PhaseSearchOpts` with their methods.
4. Handle the `Result` of `SpacecraftProperties::new`.
5. Read `DynamicsContext` providers through its methods.
6. Match missing providers with `DynamicsError::MissingProvider`.
7. Implement `try_eop_at` in custom Earth-orientation providers.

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

`siderust::prelude` brings the extension traits, the transform context and
the epoch types into scope. `coordinates::prelude` is unchanged.
`mission::prelude` adds trajectory, attitude and pointing vocabulary.

```rust
use siderust::prelude::*;
```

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

| 0.19.0 | Now |
| --- | --- |
| `DynamicsError::GravityFieldUnavailable` | `DynamicsError::MissingProvider(ProviderKind::Gravity)` |
| `EphemerisUnavailable { body: "(any)", source: None }` when no ephemeris was configured | `MissingProvider(ProviderKind::Ephemeris)` |
| `AtmosphereProviderError(_)` when no atmosphere was configured | `MissingProvider(ProviderKind::Atmosphere)` |
| `AltitudeBelowSurface { altitude_km }`, an `f64` | `AltitudeBelowSurface { altitude }`, in `Kilometers` |
| `InvalidStepRequest` when a propagator reached its minimum step or its step limit | `Propagation(PropagationError)`, with the configured limit |
| Other Principia failures reported as `Provider(_)` | `Principia(PrincipiaError)` |
| `EopError::NoData { jd_utc, mjd_utc }`, two `f64` values | `NoData { epoch }`, a `JulianDate<UTC>` |

`EphemerisUnavailable` and `AtmosphereProviderError` now mean that a
configured provider failed. A program can react to each case without reading
the message:

```rust
match propagator.propagate(state, duration) {
    Ok(end) => println!("{end:?}"),
    Err(DynamicsError::MissingProvider(kind)) => eprintln!("configure the {kind} provider"),
    Err(error) => return Err(error.into()),
}
```

## Dynamics context

The fields of `DynamicsContext` are private. Configure providers with the
builder and read them with the method of the same name, or with `require_*`
when a missing provider is an error.

```rust
// 0.19.0
if let Some(gravity) = &ctx.gravity { /* … */ }

// Now
if let Some(gravity) = ctx.gravity() { /* … */ }
let gravity = ctx.require_gravity_field()?;
```

`DynamicsContext` is `Clone`, and a clone shares its providers.
`into_builder` extends a finished context.

The context takes the same `EopProvider` as `AstroContext`. The separate
`EarthOrientationProvider` was removed, because no force model could tell a
missing table from absent data through its `Option`.

These items had no effect on any computation and were removed:

| Removed | Use |
| --- | --- |
| `SolarActivityProvider`, `with_solar_activity` | Pass solar activity to the density model that needs it. |
| `Conventions`, `PrecessionModel`, `TimeScaleHint`, `with_conventions` | Select the nutation and precession model with `AstroContext::with_model`. Epochs carry their time scale in the type. |
| `AtmosphereProvider` type alias | `SharedAtmosphere`, or `dyn DensityProvider` |
| `DynAstroContext` | `Arc<dyn DynEphemeris + Send + Sync>` with `DynamicsContext::builder().with_ephemeris`, or a direct `&dyn DynEphemeris` |

## Spacecraft properties

`SpacecraftProperties::new` returns a `Result` and replaces `try_new`. Fields
are read through methods, so a changed mass cannot leave a stale
area-to-mass ratio.

| 0.19.0 | Now |
| --- | --- |
| `SpacecraftProperties::new(..)`, which could panic | `SpacecraftProperties::new(..)?` |
| `try_new(..)`, with a `String` error | `new(..)`, with `SpacecraftPropertiesError` |
| `properties.mass` | `properties.mass()` |
| `properties.cd`, `properties.cr` | `drag_coefficient()`, `srp_coefficient()` |
| `properties.area_to_mass_drag`, `area_to_mass_srp` | `drag_area_to_mass()`, `srp_area_to_mass()` |

## Custom Earth-orientation providers

`EopProvider::try_eop_at` has no default body. The old default wrapped the
infallible method, so a provider with a limited table reported success
outside it. State the coverage explicitly:

```rust
use siderust::astro::eop::{EopError, EopProvider, EopValues};
use siderust::tempoch::{JulianDate, UTC};

impl EopProvider for MyTable {
    fn try_eop_at(&self, utc: JulianDate<UTC>) -> Result<EopValues, EopError> {
        self.lookup(utc).ok_or(EopError::NoData { epoch: utc })
    }

    fn eop_at(&self, utc: JulianDate<UTC>) -> EopValues {
        self.lookup(utc).expect("epoch inside the table")
    }
}
```

References, `Box` and `Arc` of a provider are providers, so one
`Arc<dyn EopProvider + Send + Sync>` can serve several contexts.

## Propagators

`Propagator` accepts any center and frame that its integrator and force
model support. Geocentric GCRS code does not change. `trajectory` returns a
[trajectory](../../src/trajectory/mod.rs) that visibility, pointing and
environment functions accept. See
[trajectory composition](../../examples/44_trajectory_composition.rs).

## Code that follows `main`

The items below were on `main` after 0.19.0 and were not in a release.

### Trajectories

All trajectory consumers use the traits in `siderust::trajectory`.

| Previous | Now |
| --- | --- |
| `event::altitude::GeocentricTrajectory`, with `position(JulianDate)` and `motion_bounds` | `trajectory::GeocentricTrajectory::position_at(Time<TT>)`, and `BoundedTrajectory` if the provider has bounds |
| `mission::pointing::GeocentricTrajectory<F>` | `trajectory::StateTrajectory` |
| `mission::maneuver::EventSide`, `mission::attitude::Validity` | `trajectory::EventSide`, `trajectory::Validity` |
| `event::altitude::OrbitMotionBounds` | `trajectory::OrbitMotionBounds` |
| `maneuver::PiecewiseTrajectory<F>`, a struct | `maneuver::ManeuverTrajectory<F>`, which implements the `trajectory::PiecewiseTrajectory` trait |
| `state_at(epoch, side)` returning a massive state | `state_on(epoch, side)` for motion, `massive_state_on` for motion and mass |
| `continuous_segments`, `continuous_windows` | `segments()`, `Segment::validity`, `Segment::clip` |
| `OrbitalAltitudeTarget::<_, E>::with_eop(trajectory)`, with a default provider | `OrbitalAltitudeTarget::with_eop(trajectory, eop)` |
| `prescribed.sample(epoch, side)` | `AttitudeTrajectory::attitude_at(epoch, side)` |
| `coupled.sample(..)`, a tuple | `sample_at(..)`, or `state_at` and `attitude_at` |
| `icrs_from_gcrs` in two modules | `trajectory::gcrs_to_icrs_axes` |
| `TrajectoryKind` and `require_instantaneous_cartesian` | Not needed. Only an `InstantaneousTrajectory` is accepted. |

### Requests and policies

| Previous | Now |
| --- | --- |
| `ObservationRequest { .. }` | `ObservationRequest::new(epoch, center, class, &ctx)` and `with_refraction` |
| `PointingRequest::new(epoch, ..)` | No epoch. The state or `TargetPointing::evaluate` supplies it. |
| `SamplingPolicy { .. }`, `ImpulseCommand { .. }`, `IntegrationPolicy { .. }` | Their `new` constructors, which validate the values |
| `DsstTrajectoryPolicy { .. }` | `new(integration, conversion, updates)` and `with_anomaly` |
| `overflight_windows(.., step, tolerance)` with an EOP provider and `Interval<JulianDate>` | `overflight_windows(.., &ctx, window, WindowSearch::new(step, tolerance))` with `Interval<ModifiedJulianDate>`, like other events |
| Altitude and wind policies of `mission::environment` and `astro::dsst` | One `astro::dynamics::AltitudeModel` and `AtmosphereRotation` |

### Errors

The variants `Missing`, `Coverage`, `Unsupported`, `Mismatch`, `Policy` and
`Failed`, which carried static strings, were replaced by variants that name
the failure and carry its values. `RunStatus::Partial` has a typed
`StopCause` with the original error.
