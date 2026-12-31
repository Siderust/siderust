# Attitude trajectories and coupled spacecraft propagation

Prescribed attitude laws, propagated rigid-body samples and optional
coupled orbit-attitude arcs share Principia's attitude provider. Sensors,
communication links, maneuvers and environment loads consume that same
contract. The public API distinguishes orientation-only samples from
rotational samples, and prescribed laws from dynamic integration.

Run the [attitude propagation example](../../examples/40_attitude_propagation.rs)
with `cargo run --locked --example 40_attitude_propagation`.

## Required context

Supply the body frame, inertial frame, continuous epoch, validity interval
and, for dynamic arcs, the inertia, step and step bound. Coupled and
prescribed-orbit propagation also need mass and a load callback. There is
no hidden default for those controls.

GCRS is not an inertial marker in Principia 0.8. Use ICRS or ICRF. Coupled
samples use geocentric ICRS axes and TT.

## Distinctions

- **Orientation-only.** Instantaneous two-vector laws report a
  body-to-inertial map and leave angular velocity unknown.
- **Rotational.** Fixed holds, slews and propagated samples carry a body
  rate. Angular acceleration is present only when the source supplies it.
- **Prescribed.** The orientation is externally enforced. Coupled
  prescribed propagation ignores applied torque.
- **Dynamic.** Rigid-body and coupled integration advance Euler's
  equations for fixed inertia. Interior samples re-integrate a shortened
  step from the previous accepted endpoint.

## Event sides

Apside switching programs can jump at a dated or orbital event. At that
epoch [`EventSide::Left`](../../src/trajectory/validity.rs) selects the
incoming law and [`EventSide::Right`](../../src/trajectory/validity.rs)
selects the outgoing law. Continuous prescribed and dynamic arcs report
the same sample on both sides. Interpolation never crosses a switch.

## Shared consumers

Every attitude product implements `AttitudeTrajectory`, with `attitude_at`
and `validity`. Coupled and prescribed-orbit products are also
[state trajectories](../../src/trajectory/contracts.rs), so `state_at` gives
the motion and the same value can be passed to a visibility search or a load
function. `sample_at` returns motion and attitude together.

A circular sensor, a body-mounted communication beam and a body force all
evaluate the same provider at the same epoch. Coverage and force direction
therefore change together when the attitude changes.

## Limits

Coupled propagation holds mass and inertia fixed. Variable mass is not
variable inertia. DSST and SGP4 products are not coupled initial states.
Independent Orekit or Basilisk comparisons are outside this increment.

See also [target pointing](target-pointing.md),
[attitude environment loads](attitude-environment.md) and the
[shared spacecraft context](../../examples/README.md#shared-spacecraft-attitude).
