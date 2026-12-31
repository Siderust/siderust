# Maneuver propagation and piecewise trajectories

A maneuver schedule coasts between dated actions and records both sides of
every impulse. Kepler coasts accept impulses. Finite burns require numerical
propagation. DSST and SGP4 reject maneuvers until a mean-element reset is
justified.

Run the [impulse example](../../examples/38_maneuver_trajectory.rs) with
`cargo run --locked --example 38_maneuver_trajectory`.

## Required context

Supply the initial massive state, TT end epoch, inertial frame, gravitational
parameter, sampling cadence, finite-burn step, numerical tolerances and the
side used when a single-epoch query lands on an impulse. There is no hidden
default for those controls. `SamplingPolicy::new` rejects values that are not
finite and positive.

GCRS is not an inertial marker in Principia 0.8. Use ICRS or ICRF.

## Discontinuities

An impulse changes velocity at one epoch and leaves position continuous.
Interpolation never crosses that epoch. `state_on(epoch, side)` returns the
state before or after it. `segments()` returns the
[continuous arcs](../../src/trajectory/segment.rs). Run an event search on
each arc, with `Segment::clip` to restrict the query window. An arc returns
an error outside its own interval. Finite-burn ignition and cutoff split the
trajectory even when the Cartesian state is continuous, because the
acceleration changes.

## Reports and partial failure

Each completed action records propellant, scalar delta-v and the active
interval. If a later action fails, the returned trajectory keeps the last
committed coast and reports `RunStatus::Partial`. Its `StopCause` tells
exhausted propellant from a failure and keeps the original error.

## Unsupported combinations

| Propagator | Impulses | Finite burns |
| --- | --- | --- |
| Numerical two-body | yes | yes |
| Analytical Kepler | yes | no |
| DSST | no | no |
| SGP4/SDP4 | no | no |
