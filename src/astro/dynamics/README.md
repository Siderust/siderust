# `astro/dynamics`

## Scientific scope

This module hosts astronomy-specific spacecraft dynamics on top of the generic
`principia` mechanics kernel. `siderust` keeps the runtime astronomy semantics
here: atmosphere and ephemeris context wiring, Earth gravity helpers,
spacecraft properties, and perturbation models such as drag, SRP, third-body,
geopotential, relativity, and empirical RTN accelerations.

## Module overview

```text
astro/dynamics
├── state.rs              — TT-fixed `OrbitState<C, F>` alias plus spacecraft helpers
├── errors.rs             — `DynamicsError`, `LocalFrameError`
├── context.rs            — `DynamicsContext` provider registry
├── units.rs              — typed aliases such as `GravitationalParameter`
├── density.rs            — density contract, models, altitude and rotation policies
├── forces/               — astronomy-specific perturbations + principia model re-exports
│   ├── mod.rs            — `AccelerationModel`, `CompositeModel`, `TwoBody`, `J2`
│   ├── drag.rs           — atmospheric drag
│   ├── srp.rs            — solar radiation pressure and eclipse models
│   ├── third_body.rs     — Sun and Moon perturbations
│   ├── geopotential.rs   — Earth spherical harmonics wrapper
│   ├── relativity.rs     — central-body 1PN relativity
│   └── empirical.rs      — constant RTN empirical acceleration
├── gravity/              — Earth gravity providers and low-degree models
│   ├── mod.rs            — provider/kernel re-exports from principia
│   └── egm_low_degree.rs — `TwoBodyEarth`, `LowDegreeEarth`
├── propagation/
│   ├── mod.rs            — propagation re-exports
│   ├── propagator.rs     — astronomy-facing `Propagator` facade
│   └── trajectory.rs     — sampled `NumericalTrajectory`
└── covariance.rs         — state covariance and local-frame transport
```

## Typical workflow

```rust
use siderust::astro::dynamics::{
    forces::{TwoBody, J2},
    propagation::{Propagator, PropagatorConfig},
    state::{Position, Velocity},
    DynamicsContext, OrbitState, EARTH_J2, GM_EARTH, R_EARTH,
};
use siderust::principia::{CompositeModel, Dop853, IntegratorTolerances};
use siderust::qtty::Second;
use siderust::trajectory::StateTrajectory;
use siderust::J2000;

let state: OrbitState = OrbitState::new(
    J2000.into(),
    Position::new(7_000.0, 0.0, 0.0),
    Velocity::new(0.0, 7.5, 0.0),
);
let model = CompositeModel::empty()
    .push(Box::new(TwoBody::new(GM_EARTH)))
    .push(Box::new(J2::new(GM_EARTH, R_EARTH, EARTH_J2)));
let config = PropagatorConfig::default();
let propagator = Propagator::new(
    Dop853::new(IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
    model,
    config,
    DynamicsContext::empty(),
);

let orbit = propagator.trajectory(state, Second::new(5_400.0), Second::new(300.0))?;
let later = orbit.state_at(state.epoch + Second::new(60.0))?;
assert!(later.epoch > state.epoch);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Set adaptive tolerances on the selected integrator. Use
`PropagatorConfig` to set the initial step, step bounds, budget, or regular
output cadence for event-recording runs.

## Technical scope

- Public propagated states are `principia::DynamicsState<TT, C, F>` through the
  `OrbitState<C, F>` alias. The numerical facade requires
  `trajectory::NonRotatingFrame` for its axes. Use Principia directly for
  equations explicitly formulated in rotating coordinates.
- Force models that need no astronomy data, covariance helpers and
  local-trajectory frames are re-exported from `principia`. Take integrators,
  composite models and variational kernels from `siderust::principia`.
- Astronomy-specific runtime dependencies stay in `DynamicsContext`; generic
  `principia` models do not own atmosphere, ephemeris, or EOP state.
- Earth low-degree gravity providers remain in `astro/dynamics/gravity`.
- Optional [`astro::dsst`](../dsst/mod.rs) adapters translate the same providers into
  Apside DSST inputs. [`astro::dsst::trajectory`](../dsst/trajectory.rs) then
  propagates a mean state and reconstructs osculating Cartesian samples. The
  adapters install no defaults.
