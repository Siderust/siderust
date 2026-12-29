# Compact ephemeris validation

The [siderust-py reference generator](https://github.com/Siderust/siderust-py/tree/fb8069a2d5710d450d40f1abcbbc3df3960a8f76/scripts/validation#compact-ephemeris)
uses DE440s and ERFA via jplephem and PyERFA. Generate or verify the fixture
by following that guide. Run the Rust regression test with:

```sh
cargo test --locked -p siderust --test compact_ephemeris --no-default-features --features embedded-compact
```

The regression requires geometric and annually aberrated pointing within
one arcminute of the reference for each sampled target, epoch and site.
It uses great-circle separation, including near the horizon, and checks
lunar range and Earth barycentric velocity separately. The samples include
both supported interval edges.

The geometric reference uses shared synthetic DUT1 = 0.4 seconds, xp = 0.15″
and yp = −0.25″, including for future dates. This checks transformations
independently of the availability of measured EOP.


## SGP4 vectors

The [siderust-py SGP4 generator](https://github.com/Siderust/siderust-py/tree/fb8069a2d5710d450d40f1abcbbc3df3960a8f76/scripts/validation#sgp4)
calls Vallado's compiled C++ implementation through the pinned python-sgp4
package. See the [SGP4 fixture notes](../../tests/fixtures/sgp4/README.md)
for provenance and tolerances.

## Apparent observations

`tests/apparent_observation.rs` compares the Vega apparent true-of-date
place at TT JD 2460310.25 with pyerfa 2.0.1.5 `atci13`, after rotating the
CIRS result to the true equinox with the returned equation of the origins.
The acceptance residual is 1 arcsec. The bundled Vega record has no proper
motion or parallax, matching the zero catalogue rates supplied to ERFA.

## Satellite visibility

The [siderust-py Skyfield generator](https://github.com/Siderust/siderust-py/blob/7e15f002e461a81af08effa074676f3ae2c3401c/scripts/validation/satellite_visibility_skyfield.py)
produces geometric AOS/LOS and maximum-elevation fixtures for
`tests/satellite_visibility.rs`. See the
[validation guide](https://github.com/Siderust/siderust-py/tree/7e15f002e461a81af08effa074676f3ae2c3401c/scripts/validation#satellite-visibility)
for pinned packages and the regeneration command. Run the Rust regression with:

```sh
cargo test --locked -p siderust --test satellite_visibility
```


## Spherical surface windows

Run `cargo test --locked -p siderust --test surface_windows --test surface_windows_reference --example 33_surface_windows`.
The analytic ECEF trajectory starts at JD 2451545 TT and travels east at
1°/s. Meridian crossings give exact overflight times. At twice the sphere
radius the horizon is 60° away, so a limb-filling sensor first reaches
longitude 65° at 35 s from a starting longitude of −30°. The ISS example
separately exercises SGP4, TEME to ECEF rotation and NullEop as an
integration check.

Independent window times live in
`tests/reference_data/surface_windows_geographiclib.rs`. Regenerate or
verify them from the repository root with Python 3 and GeographicLib 2.1:

```sh
python3 -m venv /tmp/surface-reference
/tmp/surface-reference/bin/pip install geographiclib==2.1
/tmp/surface-reference/bin/python scripts/validation/surface_windows.py
/tmp/surface-reference/bin/python scripts/validation/surface_windows.py --write \
  tests/reference_data/surface_windows_geographiclib.rs
```

The generator never calls Siderust, affn or sinum. GeographicLib supplies
spherical inverse geodesics and azimuths on a 6371 km sphere. Membership
uses azimuth winding. Distance to a minor-arc edge uses the spherical
cross-track formula. A circular radial-nadir footprint uses the Washburn
central-angle formulae, clipped by the visible limb. Isolated contacts
shorter than 1 µs are dropped.

The cases cover equatorial strips, an off-track triangle, holes and
islands, the antimeridian, a polar cap, horizon-limited coverage, a short
run, an isolated vertex and a higher-altitude sensor. The historical
off-track triangle still enters and exits at 27.723060588 and
32.276939412 TT seconds. The regression allows 1 ms for inward bisection
and 50 µs for epoch conversion (one binary64 Julian day increment near
J2000 is about 40 µs). This checks spherical geometry and timing
independently of the Rust implementation. It does not validate orbit
propagation or measured EOP. Agreement with the earlier analytic checks
is regression evidence, not a substitute for this reference.
