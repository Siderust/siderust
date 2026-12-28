//! Run `cargo run --locked --example 33_surface_windows`.
//! Illustrative ISS pass over an equatorial region in the first two hours
//! after the TLE epoch. NullEop assumes UT1 = UTC and zero polar motion.
#![allow(clippy::print_stdout)]

use siderust::astro::{eop::NullEop, sgp4::TlePropagator};
use siderust::coordinates::transform::{context::DefaultEphemeris, AstroContext};
use siderust::formats::tle::parse_3le;
use siderust::mission::geometry::{surface::*, CircularFov};
use siderust::qtty::{
    unit::{Radian, Second},
    Degrees, Hours, Kilometers, Seconds,
};
use siderust::time::{Interval, JulianDate, JD, TT};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let tle = parse_3le(
        "ISS (ZARYA)",
        "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
        "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
    )?;
    let orbit = TlePropagator::from_tle(&tle)?;
    let start: JulianDate = tle.epoch.to::<TT>().to::<JD>();
    let query = Interval::new(start, start + Hours::new(2.));
    let ctx = AstroContext::<DefaultEphemeris, NullEop>::default();
    let sphere = earth_sphere(Kilometers::new(6371.))?;
    // Client input in geocentric longitude and latitude. Supply each vertex
    // once, keeping the desired interior on the left of the directed edges.
    let vertices = [(-60., -40.), (60., -40.), (60., 40.), (-60., 40.)]
        .into_iter()
        .map(|(lon, lat)| surface_vertex(&sphere, Degrees::new(lon), Degrees::new(lat)))
        .collect::<Result<Vec<_>, _>>()?;
    let polygon = Polygon::try_from_vertices(&sphere, vertices, InteriorSelection::Oriented, [])?;
    let region = SurfaceRegion::try_new([polygon])?;
    let sensor = CircularFov::new(Degrees::new(23.5).to::<Radian>())?;
    let search = WindowSearch {
        step: Seconds::new(10.),
        tolerance: Seconds::new(0.01),
    };
    let passes = overflight_windows(&orbit, &region, &ctx, query, search)?;
    let coverage = coverage_windows(&orbit, &region, sensor, &ctx, query, search)?;
    // For this fixture the cap reaches the region before the ground track.
    assert_eq!(passes.len(), 1);
    assert_eq!(coverage.len(), 1);
    assert!(coverage[0].start() < passes[0].start() && coverage[0].end() > passes[0].end());
    for (label, windows) in [("overflight", passes), ("coverage", coverage)] {
        for w in windows {
            println!(
                "{label} [{:.2}, {:.2}) TT seconds from epoch",
                (w.start() - start).to::<Second>().value(),
                (w.end() - start).to::<Second>().value()
            );
        }
    }
    Ok(())
}

#[test]
fn iss_region_pass() {
    main().unwrap();
}
