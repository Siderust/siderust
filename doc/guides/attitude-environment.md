# Attitude environment and force–torque loads

Attitude-dependent drag, solar radiation pressure, gravity-gradient torque,
magnetic torque and body-fixed propulsion are evaluated from explicit
providers. The adapters reuse Siderust density models, gravity fields,
ephemerides and body constants, then pass typed samples to Principia.

Run the [instantaneous example](../../examples/39_attitude_environment.rs) with
`cargo run --locked --example 39_attitude_environment`.

## Required context

Supply the geocentric ICRS state, TT epoch, attitude law or propagated
sample, and every environment source the selected load needs. Empty
provider slots stay empty. Solar pressure at 1 AU, the astronomical unit,
altitude model, atmosphere rotation, gravity frame and Earth-rotation
policy are caller-selected. `EnvironmentInputs::with_context` takes the
providers of a [`DynamicsContext`](../../src/astro/dynamics/context.rs), so a
propagator and the loads can share one configuration. A load whose provider
is missing returns `EnvironmentError::Dynamics` with
`DynamicsError::MissingProvider`. See
[provider configuration](../../examples/43_provider_configuration.rs).

Use `trajectory::gcrs_to_icrs_axes` for a GCRS state. The two frames have the
same axes by IAU definition, and the conversion keeps the geocentric origin.
Prescribed laws such as `Fixed` and propagated `attitude::State` samples
both satisfy the attitude contract.

## Supported loads

- **Atmosphere.** The density request carries the TT epoch, GCRS
  position and spherical or WGS-84 identity altitude. Models requiring
  Earth-fixed coordinates must apply their own Earth orientation data.
  Drag, mission loads and DSST use the same request contract. Relative wind uses either an inertial atmosphere or co-rotation
  about inertial +Z.
- **Radiation.** The selected ephemeris supplies the geocentric Sun.
  Eclipse fraction is independent of facet visibility.
- **Gravity.** Field μ feeds the gravity-gradient torque. Spherical
  harmonics use a caller-selected degree and order. Tesseral terms require
  an Earth Rotation Angle rotation.
- **Magnetic field.** Callers supply a provider. The built-in tilted dipole
  uses frozen IGRF-13 coefficients at 2020.0 and is a coarse LEO
  approximation.
- **Propulsion.** Body-fixed mounts produce inertial force and body torque.

## Trajectory input

Drag and the gravity-gradient adapter accept a `StateTrajectory` on
geocentric ICRS axes. Magnetic torque and direct radiation pressure accept
a position-only `GeocentricTrajectory` in the same frame. A DSST reconstruction can be evaluated directly within the fidelity of its
short-period model. SGP4 supplies Cartesian states on TEME axes and requires
a kinematic frame transformation before evaluation. Evaluating loads at a
supplied state does not configure the theory that propagated it.

## Limits

WGS-84 identity altitude treats ICRS coordinates as Earth-fixed and can err
by about 20 km near the poles. Tesseral gravity and the dipole omit polar
motion, precession and nutation. Evaluation borrows providers, facets and
engines; it allocates only when a provider allocates.

See also [target pointing](target-pointing.md),
[attitude trajectories](attitude-propagation.md) and the
[shared spacecraft context](../../examples/README.md#shared-spacecraft-attitude).
