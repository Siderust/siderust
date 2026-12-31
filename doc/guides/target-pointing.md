# Target pointing and yaw steering

Prescribed pointing maps a geocentric spacecraft state at one TT epoch onto a
body-to-inertial attitude. The primary body axis follows the selected target.
The secondary body axis follows the selected yaw reference after projection
perpendicular to the primary, unless exact alignment is requested.

Run the [instantaneous example](../../examples/37_target_pointing.rs) with
`cargo run --locked --example 37_target_pointing`.

## Required context

Supply a trajectory, the inertial frame and a transform context with the
Earth-orientation provider and ephemeris. `point` evaluates one state at its
own epoch. `TargetPointing::evaluate` takes the epoch and accepts any
[state trajectory](../../src/trajectory/contracts.rs) in that frame. The
reference surface defaults to WGS84. Earth-centre pointing with
orbit-transverse yaw reuses Apside's radial `Law::Center`. Other laws use
Principia two-vector alignment. Angular rates are unavailable because the
laws do not differentiate the trajectory.

## Target classes

- **Earth centre** points along `−r / |r|`. This is radial nadir.
- **Surface-normal nadir** points opposite the local vertical of the supplied
  reference surface. On WGS84 this differs from radial nadir away from the
  equator and poles.
- **Terrestrial** targets use an Earth `SurfaceSite` whose surface matches the
  request.
- **Sun** and other Solar-System centres use the selected ephemeris.
- **Inertial** directions are used as supplied.

Geometric celestial directions use reception-epoch geometry. Apparent
directions apply light-time and aberration; non-solar targets also apply
solar deflection. Nearby Earth targets are geometric. Atmospheric refraction
is omitted.

## Visibility, yaw and degeneracy

Sun and celestial lines of sight can be tested against a geocentric
occulting sphere. The default radius is the WGS84 equatorial radius.
Terrestrial visibility requires the spacecraft to lie above the site's
local horizon. Terrain and finite disks are outside those tests.

Yaw references include orbit transverse, velocity, orbit normal, Sun, Earth
centre, and a caller-supplied inertial direction. Parallel or nearly parallel
primary and secondary axes fail. An epoch outside the trajectory fails with
the trajectory's own error as the source.

The resulting attitude can be borrowed by the shared spacecraft context
and by the [attitude trajectory API](attitude-propagation.md).
