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
policy are caller-selected.

GCRS samples can be copied onto ICRS under the IAU directional alignment.
Prescribed laws such as `Fixed` and propagated `attitude::State` samples
both satisfy the attitude contract.

## Supported loads

- **Atmosphere.** Density is queried at a spherical or WGS-84 identity
  altitude. Relative wind uses either an inertial atmosphere or co-rotation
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

## Unsupported sources

DSST mean elements, DSST osculating reconstructions and SGP4/TLE states are
rejected. Those products do not carry an independent osculating geometry
for facet loads.

## Limits

WGS-84 identity altitude treats ICRS coordinates as Earth-fixed and can err
by about 20 km near the poles. Tesseral gravity and the dipole omit polar
motion, precession and nutation. Evaluation borrows providers, facets and
engines; it allocates only when a provider allocates.

See also [target pointing](target-pointing.md),
[attitude trajectories](attitude-propagation.md) and the
[shared spacecraft context](../../examples/README.md#shared-spacecraft-attitude).
