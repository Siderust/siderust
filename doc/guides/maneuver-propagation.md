# Maneuver propagation and piecewise trajectories

A maneuver schedule coasts between dated actions and records both sides of
every impulse. Kepler coasts accept impulses. Finite burns require numerical
propagation. DSST and SGP4 reject maneuvers until a mean-element reset is
justified.

Run the [impulse example](../../examples/38_maneuver_trajectory.rs) with
`cargo run --locked --example 38_maneuver_trajectory`.

## Required context

For an impulse-only schedule, use `propagate_impulses_with` with a
prepared `KeplerProblem`, a numerical `Propagator` or a custom `Coast`.
Supply the initial massive state, TT end epoch, schedule, output cadence
and default event side. The coast must return finite motion at the exact
requested epoch. The schedule carries mass and applies each reset.
`Coast::advance` receives the current `MassiveState`, including propellant
consumed at earlier impulses. The built-in numerical implementation uses
its configured parameters. For mass-dependent acceleration, implement
`Coast` and derive the force parameters from the supplied mass each time.
See [example 44](../../examples/44_trajectory_composition.rs).

For `propagate_schedule`, supply the initial massive state, TT end epoch, inertial frame, gravitational
parameter, sampling cadence, finite-burn step, numerical tolerances and the
side used when a single-epoch query lands on an impulse. There is no hidden
default for those controls. `SamplingPolicy::new` rejects values that are not
finite and positive.

GCRS is not an inertial marker in Principia 0.8. Use ICRS or ICRF.

## Discontinuities

An impulse changes velocity at one epoch and leaves position continuous.
Interpolation never crosses that epoch. `state_on(epoch, side)` returns the
state before or after it. Surface overflight and radial-nadir coverage can
search directly across an impulse because their inputs depend only on the
continuous position. For searches or interpolation that require a smooth
state, use [the continuous arcs](../../src/trajectory/segment.rs) from
`segments()` and restrict each query with `Segment::clip`. An arc returns
an error outside its own interval. Finite-burn ignition and cutoff also
split the trajectory because acceleration changes there.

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
