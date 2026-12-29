// SPDX-License-Identifier: AGPL-3.0-only
//! Independent GeographicLib windows for spherical overflight and coverage.
//!
//! Fixtures come from `scripts/validation/surface_windows.py`. The reference
//! uses GeographicLib inverse geodesics, azimuth winding and Washburn
//! footprint angles on a 6371 km sphere. It does not call Siderust geometry
//! or search. The comparison covers Earth-fixed synthetic tracks with NullEop.
//! It does not qualify orbit propagation or measured Earth orientation.

use siderust::astro::eop::NullEop;
use siderust::coordinates::{
    cartesian::Position,
    centers::Geocentric,
    frames::ECEF,
    transform::{context::DefaultEphemeris, AstroContext},
};
use siderust::event::altitude::{GeocentricTrajectory, OrbitMotionBounds};
use siderust::mission::geometry::{surface::*, CircularFov};
use siderust::qtty::{
    unit::{Kilometer, Second},
    Degrees, Kilometers, Quantity, Radians, Seconds,
};
use siderust::time::{Interval, JulianDate};

mod reference {
    include!("reference_data/surface_windows_geographiclib.rs");
}
use reference::{PolygonDef, RefCase, CASES};

type Context = AstroContext<DefaultEphemeris, NullEop>;

/// 1 ms search tolerance plus 50 µs for Julian-day rounding.
const WINDOW_TOLERANCE_S: f64 = 0.00105;

fn origin() -> JulianDate {
    JulianDate::new(2451545.)
}

fn seconds(t: JulianDate) -> f64 {
    (t - origin()).to::<Second>().value()
}

struct Track {
    lon: f64,
    lat: f64,
    r: f64,
}

impl GeocentricTrajectory for Track {
    type Frame = ECEF;
    type Error = &'static str;

    fn position_at(
        &self,
        t: JulianDate,
    ) -> Result<Position<Geocentric, ECEF, Kilometer>, Self::Error> {
        let (s, c) = (self.lon + seconds(t)).to_radians().sin_cos();
        let (z, h) = self.lat.to_radians().sin_cos();
        Ok(Position::new(self.r * h * c, self.r * h * s, self.r * z))
    }

    fn motion_bounds(&self) -> OrbitMotionBounds {
        OrbitMotionBounds::new(
            Seconds::new(360.).to(),
            Kilometers::new(self.r),
            Kilometers::new(self.r),
            Quantity::new(self.r * 1f64.to_radians()),
        )
        .unwrap()
    }
}

fn vertices(sphere: &EarthSphere, points: &[(f64, f64)]) -> Vec<Vertex> {
    points
        .iter()
        .map(|(lon, lat)| surface_vertex(sphere, Degrees::new(*lon), Degrees::new(*lat)).unwrap())
        .collect()
}

fn polygon(sphere: &EarthSphere, def: &PolygonDef) -> Polygon {
    let holes = def
        .holes
        .iter()
        .map(|hole| vertices(sphere, hole))
        .collect::<Vec<_>>();
    Polygon::try_from_vertices(
        sphere,
        vertices(sphere, def.outer),
        InteriorSelection::Oriented,
        holes,
    )
    .unwrap()
}

fn region(case: &RefCase) -> SurfaceRegion {
    let sphere = earth_sphere(Kilometers::new(6371.)).unwrap();
    SurfaceRegion::try_new(case.polygons.iter().map(|def| polygon(&sphere, def))).unwrap()
}

fn evaluate(case: &RefCase) -> Vec<Interval<JulianDate>> {
    let track = Track {
        lon: case.lon0_deg,
        lat: case.lat_deg,
        r: case.radius_km,
    };
    let query = Interval::new(
        origin() + Seconds::new(case.query_start_s),
        origin() + Seconds::new(case.query_end_s),
    );
    let search = WindowSearch {
        step: Seconds::new(case.step_s),
        tolerance: Seconds::new(0.001),
    };
    let ctx = Context::default();
    let area = region(case);
    match case.fov_deg {
        Some(fov) => coverage_windows(
            &track,
            &area,
            CircularFov::new(Radians::new(fov.to_radians())).unwrap(),
            &ctx,
            query,
            search,
        )
        .unwrap(),
        None => overflight_windows(&track, &area, &ctx, query, search).unwrap(),
    }
}

fn assert_windows(case: &RefCase, found: &[Interval<JulianDate>]) {
    assert_eq!(
        found.len(),
        case.windows.len(),
        "{}: {found:?} vs {:?}",
        case.name,
        case.windows
    );
    for (window, (start, end)) in found.iter().zip(case.windows) {
        for (actual, expected) in [(window.start(), *start), (window.end(), *end)] {
            let delta = (seconds(actual) - expected).abs();
            assert!(
                delta <= WINDOW_TOLERANCE_S,
                "{}: {} vs {expected} (Δ={delta})",
                case.name,
                seconds(actual)
            );
        }
    }
}

#[test]
fn geographiclib_surface_windows_match_independent_reference() {
    for case in CASES {
        assert_windows(case, &evaluate(case));
    }
}

#[test]
fn coverage_contains_overflight_for_matched_reference_cases() {
    let overflight = CASES
        .iter()
        .find(|case| case.name == "equatorial_strip_overflight")
        .unwrap();
    let coverage = CASES
        .iter()
        .find(|case| case.name == "equatorial_strip_coverage_10")
        .unwrap();
    let passes = evaluate(overflight);
    let scans = evaluate(coverage);
    assert_eq!(passes.len(), 1);
    assert_eq!(scans.len(), 1);
    assert!(scans[0].start() <= passes[0].start() && scans[0].end() >= passes[0].end());
}
