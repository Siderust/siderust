//! End-to-end ground-station visibility of a TLE-backed satellite.
//!
//! TLE → SGP4 (TEME) → Earth-fixed geometry → geometric elevation → AOS/LOS
//! windows, crossings and culminations, through the same event API used for the
//! Sun, Moon and stars.
//!
//! The example uses `NullEop` (UT1 ≡ UTC, no polar motion) so that it runs
//! without an IERS data bundle.  With `IersEop` the strict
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
use siderust::qtty::unit::{Degree, Second};
use siderust::qtty::*;
use siderust::time::{Interval, ModifiedJulianDate, MJD, TT};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Satellite: ISS, Vallado/SpaceTrack test elements.
    let tle = parse_3le(
        "ISS (ZARYA)",
        "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
        "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
    )?;
    let orbit = TlePropagator::from_tle(&tle)?;
    let estimate = orbit.motion_bounds_estimate()?;
    let iss = OrbitalAltitudeTarget::with_estimated_bounds(orbit, estimate, NullEop);

    // Station: Barcelona, 12 m above the WGS-84 ellipsoid.
    let station =
        Geodetic::<ECEF>::new(Degrees::new(2.17), Degrees::new(41.39), Meters::new(12.0)).unwrap();

    // Search window: 24 h from the TLE epoch (UTC → TT via tempoch leap tables).
    let start: ModifiedJulianDate = tle.epoch.to::<TT>().to::<MJD>();
    let window = Interval::new(start, start + Days::new(1.0));

    // Constant geometric elevation mask (no refraction, no terrain).
    let mask = Degrees::new(10.0);
    let opts = SearchOpts::default();

    println!(
        "{} over Barcelona, elevation ≥ {mask:.1}",
        tle.name.as_deref().unwrap_or("satellite")
    );

    let passes = iss.try_above_threshold(&station, window, mask, opts)?;
    let culminations = iss.try_culminations(&station, window, opts)?;
    for (i, pass) in passes.iter().enumerate() {
        let peak = culminations
            .iter()
            .filter(|c| {
                c.kind == CulminationKind::Max && c.mjd >= pass.start() && c.mjd <= pass.end()
            })
            .map(|c| c.altitude)
            .max_by(|a, b| a.partial_cmp(b).unwrap_or(core::cmp::Ordering::Equal));
        let acquisition = iss.try_look_angles_at(&station, pass.start())?;
        println!(
            "pass {}: AOS {:.6} at azimuth {:>5.1}  LOS {:.6}  duration {:>5.0}  max elevation {:>5.1}",
            i + 1,
            pass.start(),
            acquisition.azimuth.to::<Degree>(),
            pass.end(),
            pass.length().to::<Second>(),
            peak.unwrap_or(Degrees::new(f64::NAN)),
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
    let bad = Interval::new(window.start(), ModifiedJulianDate::new(f64::INFINITY));
    assert!(iss.try_above_threshold(&station, bad, mask, opts).is_err());
    Ok(())
}
