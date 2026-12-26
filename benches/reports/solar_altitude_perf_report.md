# Solar Altitude Bench — Architecture and Performance Notes

> Documents benchmark-driven performance work for `benches/solar_altitude.rs`.

## Benchmark groups

```
public_api/solar/{30d,184d,365d}
  below_threshold/astro_night          — below_threshold(&Sun, …, −18°)
  above_threshold/horizon              — above_threshold(&Sun, …, 0°)
  altitude_ranges/astro_to_nautical    — altitude_ranges(&Sun, …, −18°, −12°)
  crossings/horizon                    — crossings(&Sun, …, 0°)

engines/solar/{30d,184d,365d}
  below_threshold/daily_predictor      — default engine (same as public_api)
  below_threshold/chebyshev_baseline   — generic Chebyshev engine
  below_threshold/scan_brent_baseline  — uniform scan + Brent (internal baseline)
  altitude_ranges/daily_batch          — default engine (same as public_api)
  altitude_ranges/chebyshev_baseline   — generic Chebyshev engine
  altitude_ranges/scan_brent_baseline  — uniform scan + Brent (internal baseline)
```

All groups require `bench-internals`. Run with:

```bash
cargo bench --features bench-internals --bench solar_altitude
cargo bench --no-run --features bench-internals
```

Plain `cargo bench --no-run` skips these benches because they require `bench-internals`.

## Engine architecture

### Default: culminations

1. A compact solar model gives each upper culmination in the window, one from the
   previous one. A lower culmination is half-way between two upper ones.
2. The precise `sun_altitude_rad` is evaluated at every culmination and at both ends of
   the window. The altitude changes in one direction in between, so two consecutive
   values on different sides of a threshold bracket exactly one crossing.
3. Where a culmination is within 1e-3 of a threshold, in units of sin(altitude), the
   turning point is located with the precise altitude (golden section).
4. A cosine through both culminations gives the first estimate of the crossing. Secant
   steps inside the bracket refine it, and bisection takes over if they do not settle.

`altitude_ranges` and other calls with several thresholds share the culminations.

Performance scales with **precise `sun_altitude_rad` evaluation count**, not window size.

### Chebyshev baseline (internal)

Chebyshev fit of `sin(altitude) − sin(threshold)` per 12-hour segment. The precise altitude
is evaluated at the turning points of the fit and at the segment ends. A segment that the
fit does not describe well is split and finally sampled at a fixed step.

### Scan+Brent baseline (internal)

Uniform scan at 2-hour steps across the full window, Brent refinement at each sign change.
Not exposed in the public API.

## Expected diagnostics (normal mid-latitude cases)

Roque de los Muchachos, 30 days, −18°:

| Metric | Value |
|--------|-------|
| `crossings` | 60 |
| `precise_evaluations` | 241 (2 per day and 3 per crossing) |
| `grazing_culminations` | 0 |

A culmination close to the threshold costs about 30 more evaluations.

## Measured performance (Roque de los Muchachos, 2026, release build)

`cargo bench --features bench-internals`, Intel Core Ultra 5 325, rustc 1.101.0. Before is
v0.15.1, which missed crossings (see the changelog).

| Benchmark | Before | After |
|-----------|-------:|------:|
| `public_api/solar/30d/below_threshold/astro_night` | 32.2 ms | 33.8 ms |
| `public_api/solar/365d/below_threshold/astro_night` | 437 ms | 391 ms |
| `public_api/solar/365d/above_threshold/horizon` | 434 ms | 394 ms |
| `public_api/solar/365d/altitude_ranges/astro_to_nautical` | 870 ms | 672 ms |
| `public_api/solar/365d/crossings/horizon` | 433 ms | 394 ms |
