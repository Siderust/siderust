# Migrate Rust code to affn 0.13

The trajectory and surface APIs now share one set of coordinate and quantity
types. Pass an ECEF position in kilometres directly to a surface API.
Remove the `affn-regions` alias and any conversions that only copied scalar
values between different versions of the same type.

For applications with direct dependencies, the workspace lock resolves
`affn 0.13.0`, `qtty 0.10.1`, `tempoch 0.12.1`, `principia 0.8.0`,
`optica 0.6.0` and `siderust-archive 0.3.2`. Check for duplicates with
`cargo tree -d`. Rebuild Rust clients and the C library together with
`tempoch-ffi 0.12.1` when using the C interface.

## Coordinates and quantities

| Previous usage | Migration |
| --- | --- |
| Construct a Cartesian direction from components | Handle the result of `Direction::new(x, y, z)`. It normalizes finite nonzero vectors. |
| Read spherical components directly | Use `polar_angle()`, `azimuth_angle()` and `radial_distance()` for positions. Generic spherical `try_new` takes the polar angle before the azimuth. |
| Read geodetic fields | Use `longitude()`, `latitude()` and `ellipsoidal_height()`. Handle errors from `Geodetic::new`. |
| Extract a spherical separation in degrees | Use `a.angular_separation(&b).to::<Degree>().value()`. The native result is in radians. |
| Compute a distance between positions | Use `a.try_distance_to(&b)?` so incompatible center parameters can be reported. |
| Divide quantities in the same unit | Keep the typed ratio until a scalar is required. |

Update custom `Unit` implementations to define `Kind` and `FACTOR`. Match
`ProperMotionError::InvalidCoordinates` when handling propagation errors.

Propagate errors from fallible coordinate conversions, including spherical
directions converted with `to_cartesian()?`. For orbital constants, supply
canonical angles in degrees. Inclination ranges from 0 to 180 inclusive.
Node and periapsis angles range from 0 inclusive to 360 exclusive. Use
`try_new` for orbital elements supplied at runtime.

## Time and geometry

Use `Interval::try_new(start, end)?` for external data. Read the bounds with
`start()` and `end()`. The start is included and the end excluded. Equal
bounds give an empty interval. Reversed or unordered bounds are rejected.

Handle the results of `azimuth_elevation_range`, `beta_angle` and `rtn_diff`.
Coincident points have no pointing direction and radial motion alone cannot
define an orbital plane. Surface search errors now carry typed `Seconds`.
See [the surface window example](../../examples/33_surface_windows.rs).

## Regression checks for downstream users

Check fixtures that use the approximate Sun catalog entry at J2000
(declination −23°), ICRF spherical target inputs through C, or the dynamic
ICRS to Galactic rotation. The rotation now agrees with the direct transform
at the north Galactic pole. Invalid direction inputs at the C boundary
return `InvalidArgument`.
