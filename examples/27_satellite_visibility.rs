//! End-to-end ground-station visibility of a TLE-backed satellite.
//!
//! TLE → SGP4 (TEME) → Earth-fixed geometry → geometric elevation → AOS/LOS
//! windows, crossings and culminations, through the same event API used for the
//! Sun, Moon and stars.
//!
//! The example uses `NullEop` (UT1 ≡ UTC, no polar motion) so that it runs
//! without an IERS data bundle.  With `OrbitalAltitudeTarget::new` the default
//! IERS provider is used instead and missing data is reported as an error.
//!
//! Run with: `cargo run --example 27_satellite_visibility`

#![allow(clippy::print_stdout)]

use siderust::astro::eop::NullEop;
use siderust::astro::sgp4::TlePropagator;
use siderust::coordinates::centers::Geodetic;
use siderust::coordinates::frames::ECEF;
use siderust::event::altitude::{
    CrossingDirection, CulminationKind, OrbitalAltitudeTarget, SearchOpts, TryAltitudeEventsExt,
};
use siderust::formats::tle::parse_3le;
use siderust::qtty::*;
use siderust::time::{Interval, ModifiedJulianDate};

const SECONDS_PER_DAY: f64 = 86_400.0;
/// TT − UTC in 2008 (TAI − UTC = 33 s, TT − TAI = 32.184 s).
const TT_MINUS_UTC_S: f64 = 65.184;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Satellite: ISS, Vallado/SpaceTrack test elements.
    let tle = parse_3le(
        "ISS (ZARYA)",
        "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
        "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
    )?;
    let iss = OrbitalAltitudeTarget::<_, NullEop>::with_eop(TlePropagator::from_tle(&tle)?);

    // Station: Madrid, 650 m above the WGS-84 ellipsoid.
    let station = Geodetic::<ECEF>::new(
        Degrees::new(-3.7038),
        Degrees::new(40.4168),
        Meters::new(650.0),
    );

    // Search window: 24 h from the TLE epoch.  Windows are MJD on the TT axis.
    let epoch_utc_mjd = 54_729.517_825_28;
    let start = ModifiedJulianDate::new(epoch_utc_mjd + TT_MINUS_UTC_S / SECONDS_PER_DAY);
    let window = Interval::new(start, ModifiedJulianDate::new(start.raw().value() + 1.0));

    // Constant geometric elevation mask (no refraction, no terrain).
    let mask = Degrees::new(10.0);
    let opts = SearchOpts::default();

    println!(
        "{} over Madrid, elevation ≥ {mask:.1}",
        tle.name.as_deref().unwrap_or("satellite")
    );

    let passes = iss.try_above_threshold(&station, window, mask, opts)?;
    let culminations = iss.try_culminations(&station, window, opts)?;
    for (i, pass) in passes.iter().enumerate() {
        let (aos, los) = (pass.start.raw().value(), pass.end.raw().value());
        let peak = culminations
            .iter()
            .filter(|c| {
                c.kind == CulminationKind::Max
                    && c.mjd.raw().value() >= aos
                    && c.mjd.raw().value() <= los
            })
            .map(|c| c.altitude.value())
            .fold(f64::NAN, f64::max);
        println!(
            "pass {}: AOS MJD(TT) {:.6}  LOS MJD(TT) {:.6}  duration {:>5.0} s  max elevation {:>5.1}°",
            i + 1,
            aos,
            los,
            (los - aos) * SECONDS_PER_DAY,
            peak
        );
    }

    // The same boundaries as labelled crossings (AOS = Rising, LOS = Setting).
    let crossings = iss.try_crossings(&station, window, mask, opts)?;
    let aos = crossings
        .iter()
        .filter(|c| c.direction == CrossingDirection::Rising)
        .count();
    let los = crossings.len() - aos;
    println!("{aos} AOS and {los} LOS events inside the window");

    // Errors are explicit: a window with a non-finite bound is rejected rather
    // than silently producing an empty result.
    let bad = Interval::new(ModifiedJulianDate::new(f64::INFINITY), window.end);
    assert!(iss.try_above_threshold(&station, bad, mask, opts).is_err());
    Ok(())
}
