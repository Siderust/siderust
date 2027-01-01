# `event::solar`, day/night & twilight periods

Sun-specific helpers for computing **time windows** where the Sun's altitude satisfies
some condition (night, day, twilight bands, etc.).

Internal code lives in `src/event/solar/`; period finding delegates to the generic
engine in `src/event/search/`.

---

## Quick start

```rust
use siderust::bodies::Sun;
use siderust::coordinates::{centers::Geodetic, frames::ECEF};
use siderust::event::altitude::{below_threshold, SearchOpts};
use siderust::event::solar::twilight;
use siderust::qtty::{Degrees, Meters};
use siderust::time::{Interval, ModifiedJulianDate};

let site = Geodetic::<ECEF>::new(
    Degrees::new(0.0),       // lon
    Degrees::new(51.4769),   // lat
    Meters::new(0.0),
)
.expect("finite coordinates");

let period = Interval::new(ModifiedJulianDate::new(60000.0), ModifiedJulianDate::new(60007.0));
let nights = below_threshold(&Sun, &site, period, twilight::ASTRONOMICAL, SearchOpts::default());
```

See `examples/06_night_events.rs`.

---

## Public API

Night, day, and twilight windows use the unified altitude period functions in
`siderust::event::altitude`. Pass `&Sun` as the subject; twilight constants live in
[`twilight`] (`night_types`).

| Function | Purpose |
|----------|---------|
| [`below_threshold`] | Periods where altitude is **below** a threshold (e.g. astronomical night at −18°). |
| [`above_threshold`] | Periods where altitude is **above** a threshold (e.g. daylight above the horizon). |
| [`altitude_ranges`] | Periods where altitude lies **between** `(min, max)` (e.g. nautical twilight −18° to −12°). |

[`SearchOpts`] has one setting, changed with `with_time_tolerance`:

- `time_tolerance` — root-refinement tolerance in days (default ~86 µs).

---

## Implementation

The Sun's altitude changes in one direction between noon and midnight. The search
evaluates `sun_altitude_rad` at each of these culminations and at the ends of the
window. Two consecutive values on different sides of the threshold bracket exactly one
crossing, which is then refined to `time_tolerance`. A compact solar model gives the
times of the culminations. Where the altitude there is close to the threshold, the
turning point itself is located with `sun_altitude_rad`.

For `altitude_ranges`, the band is computed as `above(min) ∩ complement(above(max))`.

---

## Twilight thresholds (`night_types`)

- `Twilight` enum (`Civil`, `Nautical`, `Astronomical`, `Horizon`, `ApparentHorizon`)
  — `Degrees::from(Twilight)` converts to a threshold angle.
- `twilight::*` constants (Sun **center** altitude):
  - `CIVIL = -6°`, `NAUTICAL = -12°`, `ASTRONOMICAL = -18°`
  - `HORIZON = 0°` (geometric)
  - `APPARENT_HORIZON = -0.833°` (rule-of-thumb refraction + Sun semi-diameter)

Altitude is **geometric** (no refraction). Treat `APPARENT_HORIZON` as a convenient
approximation, not a site-specific refraction model.

---

## Accuracy & edge cases

- **Numerical precision**: with the default `time_tolerance`, crossings are within 0.1 ms
  of a root of `sun_altitude_rad`.
- **Physical limits**: VSOP87 ephemeris, threshold choice (center vs limb), and
  ignored atmospheric refraction dominate real-world error.
- **Polar day/night**: empty results are normal when the Sun never crosses the
  requested threshold.
- **Grazing events**: a day or a night is found at any latitude and longitude if the
  altitude passes the threshold by more than about 1e-7 rad, even when it lasts for
  seconds.

Benchmarks (require `bench-internals`):

```bash
cargo bench --features bench-internals --bench solar_altitude
```

[`below_threshold`]: https://docs.rs/siderust/latest/siderust/event/altitude/fn.below_threshold.html
[`above_threshold`]: https://docs.rs/siderust/latest/siderust/event/altitude/fn.above_threshold.html
[`altitude_ranges`]: https://docs.rs/siderust/latest/siderust/event/altitude/fn.altitude_ranges.html
[`twilight`]: https://docs.rs/siderust/latest/siderust/event/solar/night_types/index.html
[`SearchOpts`]: https://docs.rs/siderust/latest/siderust/event/altitude/struct.SearchOpts.html
