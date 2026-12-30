# DSST propagation and trajectory sampling

DSST keeps a model-bound mean state and reconstructs an osculating Cartesian
sample at each requested TT epoch. Mean equinoctial coordinates and
osculating Cartesian coordinates are different types. Event and visibility
consumers receive the osculating position.

Run the [two-body example](../../examples/38_dsst_trajectory.rs) with
`cargo run --locked --features dsst --example 38_dsst_trajectory`.

## Required inputs

Supply the osculating geocentric state, gravitational parameter, ordered
Apside models, integration limits, conversion tolerances, anomaly-solver
settings and motion bounds. An empty model list is two-body motion. Build
force models from the [environment adapters](../../src/astro/dsst/mod.rs);
those adapters still install no gravity, atmosphere or spacecraft default.

Initialization converts the Cartesian sample to equinoctial elements with
mean longitude and inverts the selected short-period map. Propagation
advances the mean state. Reconstruction applies the short-period terms at
the requested epoch and maps the result to Cartesian position and velocity.

## Frames, time and consumers

Native samples use geocentric ICRS axes and TT. A GCRS sample is accepted by
copying components onto ICRS, following the IAU directional alignment used
by the adapters. [`DsstTrajectory`](../../src/astro/dsst/trajectory.rs)
implements [`GeocentricTrajectory`](../../src/event/altitude/orbital.rs), so
visibility searches can rotate the ICRS position to ECEF with the selected
Earth-orientation provider.

Apside DSST currently accepts prograde ellipses with eccentricity at most
0.8 and inclination at most 90°. Retrograde states fail at initialization.
The trajectory evaluates requested epochs directly and does not interpolate
osculating samples between those epochs.

## Validation scope

The crate tests compare empty-model DSST against two-body Kepler propagation
and check that a J2 reconstruction separates mean and osculating Cartesian
states. Orekit DSST comparisons belong to the later scientific-validation
issue and are not part of this trajectory contract.
