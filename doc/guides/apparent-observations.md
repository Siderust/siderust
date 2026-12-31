# Geometric, astrometric, and apparent observations

Use [`observe_star`](https://docs.rs/siderust/latest/siderust/coordinates/observation/fn.observe_star.html),
[`observe_direction`](https://docs.rs/siderust/latest/siderust/coordinates/observation/fn.observe_direction.html),
and [`observe_solar_system`](https://docs.rs/siderust/latest/siderust/coordinates/observation/fn.observe_solar_system.html)
when a calculation needs one explicit observation class. Create the request
with `ObservationRequest::new(epoch, center, class, &context)` and add
refraction with `with_refraction`. `at` returns the same request for another
epoch. The context is the same [`AstroContext`](https://docs.rs/siderust/latest/siderust/coordinates/transform/struct.AstroContext.html)
for ephemeris, Earth orientation, and nutation.

```bash
cargo run --example 35_apparent_observation
```

Topocentric observations require one complete EOP sample at the reception
epoch. For an offline approximation, choose `NullEop` when constructing
the context or call `with_approximate_eop()` to use the provider's
infallible policy. Geocentric observations need no EOP lookup. A runtime
ephemeris bound to the context supplies Earth, Sun, Moon, and supported
planet-center states. Missing capabilities and out-of-coverage epochs are
reported by the selected backend.

## What each class means

| Class | Stars | Direction-only targets | Solar-System targets |
| --- | --- | --- | --- |
| Geometric | Catalogue J2000 direction | Input direction | Reception-epoch observer-relative vector |
| Astrometric | Catalogue space motion and annual parallax | Same as geometric; no catalogue motion is available | Light-time retarded geometry |
| Apparent | Astrometric place plus deflection and aberration | Deflection and aberration | Light-time place plus deflection and aberration |

Frame bias, precession, nutation, and Earth rotation only change axes. The
result stores the mean-J2000 sightline, the true-of-date sightline, and, for a
surface site, the horizon direction. Optional Bennett refraction is an
observed-place correction on that horizon altitude. It is not part of the
apparent space-astrometry class.

The composition order is proper motion, parallax or light-time, gravitational
deflection, aberration, Earth-orientation rotations, then refraction. See
IERS Conventions (2010), chapter 7, and Kaplan (2005), *USNO Circular 179*.

## Inspect the applied corrections

Every result carries [`AppliedCorrections`](https://docs.rs/siderust/latest/siderust/astro/apparent/struct.AppliedCorrections.html).
`requested` is the policy implied by the class, site, and refraction choice.
`applied` lists the stages that actually ran. A catalogue star without proper
motion does not report `PROPER_MOTION` as applied. A solar target does not
report solar light deflection as applied. Refraction requested for a
geocentric observer returns `ObservationError::RefractionWithoutSite`.

## Existing paths and their current fidelity

| Path | Corrections actually applied |
| --- | --- |
| [`star_horizontal`](https://docs.rs/siderust/latest/siderust/event/horizontal/fn.star_horizontal.html) | Legacy frame interpretation and IAU 2006/2000B projection. Policy bits do not select physical corrections. |
| [`project_direction_with`](https://docs.rs/siderust/latest/siderust/coordinates/transform/horizontal/fn.project_direction_with.html) | Geometric horizon projection of an existing sightline. |
| [`Astrometric::to_apparent`](https://docs.rs/siderust/latest/siderust/coordinates/observation/struct.Astrometric.html) | Aberration only. |
| Planetary orientation | Light-time geometry only. |
| Altitude and azimuth event searches | Engine-specific; refraction is omitted unless the caller models it. |

Keep those lower-level APIs when a caller needs one isolated stage. Use the
shared pipeline when the reported class and applied corrections must stay
unambiguous.

## Limitations

- Analytical VSOP87/ELP2000 states set the current default accuracy. Compare
  like models before treating a residual as an implementation error.
- Catalogue stars use the stored distance for annual parallax. Nearby stars
  without a reliable parallax inherit that catalogue limitation.
- Bennett refraction uses a standard or caller-supplied pressure and
  temperature and is defined only above −1° unrefracted altitude.
- Sources within about 5° of the Sun may need higher-order deflection terms
  that the current solar kernel does not include.
- The pipeline does not schedule observations or replace the low-level
  correction functions.
