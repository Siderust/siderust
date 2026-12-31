# Migrate from Siderust 0.19

This guide covers the public Rust API changes since published 0.19.0.
Most programs can start with the import table. Trajectory and mission
notes also cover users who adopted unpublished interfaces from `main`.

Coordinate, quantity and time changes from dependency updates are covered
in the [affn 0.13 guide](affn-013-migration.md). Apply that guide first.

## Shared contracts

The C declarations retain their names, layouts and status values.
Valid coordinate and covariance data retain their existing Serde
representations. The [portability matrix](../reference/portability.md)
lists the supported Cargo profiles and checks.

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

## POD observation ranges

Pass ephemerides expressed on the same supported non-rotating axes to
`pod::observation::one_way_light_time_range`. Existing EME2000 OEM
ephemerides can be passed directly. For rotating-frame input, transform both
ephemerides to non-rotating axes at their respective sample epochs before
the range calculation. The shared origin is held fixed during light
propagation in this single-correction approximation.

Match lookup failures on `PodObservationsError::Ephemeris` and inspect the
NAIF body, TDB epoch and provider error. This error replaces the former
`LightTimeNotConverged` mapping for missing data or failed provider queries.
See the [LISA example](../../examples/18_lisa_pod.rs).

Build a weighting system with `NormalEquations::new` and `add_row`.
Inspect individual matrix and right-hand-side coefficients with
`normal_entry` and `rhs_entry`, and read the row count and χ² with
`n_obs()` and `chi2()`. These accessors preserve the accumulator shape
and keep the matrix library behind the solver API.

### Typed residuals and clock corrections

Set the associated unit marker on each implementation of
`pod::observation::Observation`. For ranges, use `qtty::unit::Meter` and
return `qtty::Meters` from both `residual` and `sigma`. For range rate, use
`qtty::unit::Per<Meter, Second>`. The state and observation must share a TT
epoch. For carrier cycles call `GnssCarrierPhaseObs::phase_residual` and
read `residual_m.value()` or `cycles`. A nonpositive or nonfinite carrier
frequency is an error.

`SlrNormalPointObs` now takes satellite position and velocity from the state
passed to `residual`. Remove the two satellite fields from the literal and
supply the state at the normal-point epoch. The model still applies one
linear light-time correction. The station position and elevation remain
measurement inputs.

Use `ObservationBatch::count_at_epoch` to count without evaluation.
Replace `residuals_at_epoch_with` and the `ObsResidual` enum with
`normalized_at_epoch(epoch, &state, &providers)` for mixed observations.
Each result is a dimensionless residual in standard deviations. For a
physical residual, call `Observation::residual` before erasure. Scale the
corresponding partials by the same uncertainty for
`NormalEquations::add_normalized_row`. For correlated components, whiten
both the residual vector and its Jacobian first. See the
[range-rate consumer](../../tests/observation_units.rs).

Clock methods on `ProviderBundle` now return `Result` and both take a TT
epoch. Use `Time<TT>` for observation epochs, batches and all bundle
lookups. Convert input Julian dates with `Into` at ingestion. The batch
compares elapsed TT seconds with a strict 0.5 µs tolerance. A Julian date
already rounded to a single float cannot recover sub-microsecond precision.
Use `ObsType::Custom` for an external model identifier. Missing clocks return `PodObservationsError::MissingClock` by default.
Choose `NullProviderBundle` for explicit zero biases. Station and satellite
lookups are optional and default to `None`.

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

### Atmospheric models

For an altitude-only model, implement `astro::dynamics::AltitudeDensity`
with `model_name` and the existing `density(Kilometers)` function. This
also implements `DensityProvider`. Import `AltitudeDensity` for direct
altitude queries. For a location-dependent model, implement
`DensityProvider::density_at(&AtmosphereRequest)` and `name`.
Use `AtmosphereRequest::new(&state, altitude_model)?.density(provider)`
for a validated query. Use `AtmosphereRequest::from_position(epoch, position, model)`
when only the position is available. The request keeps the TT epoch, GCRS position,
derived height and datum together. The model owns any extra data it needs.
Negative or nonfinite density now produces
`DynamicsError::InvalidDensity { density }`, wrapped in `ContextError::Dynamics`
in DSST. The C callback continues to receive altitude in kilometres.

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
calls, a complete EOP sample is required by default. Choose
`with_approximate_eop()` to invoke the provider's approximation policy.
`IersEop` reports missing Earth-orientation parameters separately from
epochs outside coverage.

An owned `tempoch::TimeContext::with_builtin_eop()` can serve as a fixed
EOP snapshot. Share it through a reference or `Arc` when a computation
must retain the same EOP data across runtime refreshes. See
[ephemeris and provider configuration](ephemeris-backends.md) and
[example 43](../../examples/43_provider_configuration.rs).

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

## Propagators

`Propagator` accepts a compatible center and non-rotating axes.
Geocentric GCRS code continues to use the default. For equations in
rotating coordinates with explicit inertial forces, invoke Principia
directly. `trajectory` returns a
[trajectory](../../src/trajectory/mod.rs) that visibility, pointing and
environment functions accept. See
[trajectory composition](../../examples/44_trajectory_composition.rs).

Construct the accepted-step, step-size and event-output policy with
`PropagatorConfig::default()` and `with_max_steps`, `with_initial_step`,
`with_step_bounds` or `with_event_dt` as needed. Pass tolerances directly to
the adaptive stepper, for example `Dop853::new(tolerances)`. The dedicated
state-transition method retains Principia's own variational solver.

Use `PropagateTo::propagate_to(&initial, epoch)` on a Kepler problem or
a numerical propagator for a restartable Cartesian step. SGP4 and DSST
expose prepared trajectories because their initial conditions differ.
For impulse-only schedules, pass a prepared `KeplerProblem` or numerical
`Propagator` to `mission::maneuver::propagate_impulses_with`. A custom
`Coast` must restart from the supplied post-impulse Cartesian state.
The schedule controls interpolation cadence and reset side. A custom coast
receives the current `MassiveState` and returns motion. Recompute any
mass-dependent coefficients after a propellant-consuming reset. Use
`propagate_schedule` with numerical propagation for finite thrust.

### POD parameter covariance

Construct a parameter covariance with `ParameterCovariance::new(ordering, data)?`.
Read back the immutable ordering and row-major entries with `parameters()`
and `data()`. The constructor and deserializer require one row and column per
parameter and finite entries. The existing `params` and `data` serialized
fields retain their representations. Check symmetry and diagonal
non-negativity with the existing validation methods.

## Trajectories

All trajectory consumers use the traits in `siderust::trajectory`.
`Trajectory<T, S>` selects a sample type and time scale. Use
`evaluate_on(epoch, side)` for a one-sided sample. For an orbit, the
position and state projections follow the existing geocentric contracts.
For a maneuver, request `MassiveState` to include mass. For attitude, request
`AttitudeSample`. `PlanetTrajectory::new(&provider, planet)` borrows a
major-body ephemeris for barycentric TT evaluations. Tabulated Cartesian
states keep their original center, frame and TDB epochs.

Implement `Trajectory<Position<Geocentric, F, Kilometer>>` for a position
provider and `Trajectory<DynamicsState<TT, Geocentric, F>>` for Cartesian
motion. The corresponding `GeocentricTrajectory<F>` and `StateTrajectory<F>`
methods are automatic. A provider with both projections can be used through
either contract. A state-only trait object exposes the state projection.
Use `BoundedTrajectory<F>` for a conservative envelope and
`FiniteTrajectory<S>` for coverage. Implement `PiecewiseTrajectory<T, S>`
for projections with continuous arcs. For prescribed attitude, implement
Principia's `Provider`, `FiniteTrajectory<S>` and the typed attitude
projection. The `AttitudeTrajectory` methods follow automatically.
`InFrame::<Target, _, _, _>::new` infers the source frame from the
position projection. For explicit target types, the final parameter of
`OrbitalAltitudeTarget<T, Eop, F>` identifies the native frame.

| Previous | Now |
| --- | --- |
| Unpublished `event::altitude::GeocentricTrajectory`, with `position(JulianDate)` and `motion_bounds` | `trajectory::GeocentricTrajectory::position_at(Time<TT>)`, and `BoundedTrajectory` if the provider can guarantee bounds |
| Unpublished `mission::pointing::GeocentricTrajectory<F>` | `trajectory::StateTrajectory` |
| `mission::maneuver::EventSide`, `mission::attitude::Validity` | `trajectory::EventSide`, `trajectory::Validity` |
| Unpublished `event::altitude::OrbitMotionBounds` with a period | `trajectory::OrbitMotionBounds::new(min_radius, max_radius, max_speed)`. Use `MotionBoundsEstimate` for empirical envelopes. |
| `maneuver::PiecewiseTrajectory<F>`, a struct | `maneuver::ManeuverTrajectory<F>`, which implements the `trajectory::PiecewiseTrajectory` trait |
| `state_at(epoch, side)` returning a massive state | `state_on(epoch, side)` for motion, `massive_state_on` for motion and mass |
| `continuous_segments`, `continuous_windows` | `segments()`, `Segment::validity`, `Segment::clip` |
| Unpublished `OrbitalAltitudeTarget::new(tle_propagator)` or `with_eop` with a TLE | Obtain `tle_propagator.motion_bounds_estimate()?` and pass it to `OrbitalAltitudeTarget::with_estimated_bounds(tle_propagator, estimate, eop)`. Pass `IersEop` for strict Earth orientation. |
| SGP4 velocity in a propagator result | Continue to use `TlePropagator::propagate_at` for the conventional SGP4 output. The new `StateTrajectory` adapter differentiates the modeled position. |
| Radius and speed values from a trajectory adapter | Use `with_assumed_bounds(trajectory, bounds, eop)` for a caller-justified envelope or `heuristic(trajectory, eop, step)?` for uniform search without bounds. |
| `prescribed.sample(epoch, side)` | `AttitudeTrajectory::attitude_at(epoch, side)` |
| `coupled.sample(..)`, a tuple | `sample_at(..)`, or `state_at` and `attitude_at` |
| Prescribed-orbit integration with a bare Principia law | Wrap the continuous law in `PrescribedTrajectory::new(&law, validity)`. An `AttitudeTrajectory` with declared boundaries restarts at each boundary. |
| `icrs_from_gcrs` in two modules | `trajectory::gcrs_to_icrs_axes`. For supported celestial frames, `InFrame` transports the velocity of the trajectory and preserves the geocenter. |
| `TrajectoryKind` and `require_instantaneous_cartesian` | Pointwise loads take a `GeocentricTrajectory` or `StateTrajectory` on ICRS axes, according to which quantities they use. Propagator configuration determines which feedback models can be integrated. |

Pass a borrowed dynamic attitude law directly to a pointwise sensor or load
function. To store a borrowed, boxed or shared attitude trajectory in
`propagate_prescribed_orbit`, pass `AttitudeHandle::new(pointer)`. It
forwards Principia's provider contract and the trajectory's coverage,
boundaries and one-sided evaluations. A coupled sample rejects an attitude
whose epoch differs from the orbit sample's epoch.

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
