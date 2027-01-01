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

Apside switching programs can jump at a dated or orbital event.
[`EventSide::Left`](../../src/trajectory/validity.rs) selects the incoming
law and orbital state. [`EventSide::Right`](../../src/trajectory/validity.rs)
selects the outgoing law and state. A continuous attitude has the same limit
on both sides. Use the resulting one-epoch attitude sample as the provider
for a sensor or load query that requires a particular side.

Prescribed-orbit integration takes an `AttitudeTrajectory` and restarts at
each of its `attitude_boundaries()`. Its last integration stage on the
incoming arc uses the left attitude. The first stage on the outgoing arc
uses the right attitude. `sample_at` accepts either side at the same
boundary. Wrap a continuous Principia law in `PrescribedTrajectory` with its
declared validity; bind planned changes with `SwitchingTrajectory`.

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

To reuse one attitude trajectory in several consumers, pass a reference to
a pointwise sensor or load function. For prescribed orbit propagation, wrap
a borrowed or shared trajectory with `AttitudeHandle::new(pointer)`. A
dynamic trajectory retains its one-sided samples and boundaries through
the handle. A stale attitude at an integration stage or an output epoch
fails with `AttitudeError::EpochMismatch`.
