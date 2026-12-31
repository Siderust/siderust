// SPDX-License-Identifier: AGPL-3.0-only
//! Analytic ECEF tracks at one degree per TT second.

use siderust::astro::eop::NullEop;
use siderust::coordinates::{
    cartesian::Position,
    centers::Geocentric,
    frames::ECEF,
    transform::{context::DefaultEphemeris, AstroContext},
};
use siderust::mission::geometry::{surface::*, CircularFov};
use siderust::qtty::{
    unit::{Kilometer, Second},
    Kilometers, Radians, Seconds,
};
use siderust::time::{Interval, ModifiedJulianDate, Time, TT};
use siderust::trajectory::{ErasedTrajectory, EventSide, GeocentricTrajectory};

type Context = AstroContext<DefaultEphemeris, NullEop>;
type Query = Interval<ModifiedJulianDate>;

fn origin() -> ModifiedJulianDate {
    ModifiedJulianDate::new(51_544.5)
}
fn seconds(t: impl Into<Time<TT>>) -> f64 {
    (t.into() - Time::from(origin())).to::<Second>().value()
}
fn query(start: f64, end: f64) -> Query {
    Interval::new(origin() + Seconds::new(start), origin() + Seconds::new(end))
}
fn search(step: f64) -> WindowSearch {
    WindowSearch::new(Seconds::new(step), Seconds::new(0.001))
}
fn cone(deg: f64) -> CircularFov {
    CircularFov::new(Radians::new(deg.to_radians())).unwrap()
}

struct Track {
    lon: f64,
    lat: f64,
    r: f64,
}
const TRACK: Track = Track {
    lon: -30.,
    lat: 0.,
    r: 7000.,
};

/// The analytic stream has no data beyond this epoch.
#[derive(Debug, PartialEq, thiserror::Error)]
#[error("end of stream")]
struct EndOfStream;

impl siderust::trajectory::Trajectory<Position<Geocentric, ECEF, Kilometer>> for Track {
    type Error = EndOfStream;
    fn evaluate(&self, t: Time<TT>) -> Result<Position<Geocentric, ECEF, Kilometer>, Self::Error> {
        if seconds(t) > 80. {
            return Err(EndOfStream);
        }
        let (s, c) = (self.lon + seconds(t)).to_radians().sin_cos();
        let (z, h) = self.lat.to_radians().sin_cos();
        Ok(Position::new(self.r * h * c, self.r * h * s, self.r * z))
    }
}

fn sphere() -> EarthSphere {
    earth_sphere(Kilometers::new(6371.)).unwrap()
}
fn vertices(points: &[(f64, f64)]) -> Vec<Vertex> {
    points
        .iter()
        .map(|(lon, lat)| {
            let (s, c) = lon.to_radians().sin_cos();
            let (z, h) = lat.to_radians().sin_cos();
            Vertex::new(6371. * h * c, 6371. * h * s, 6371. * z)
        })
        .collect()
}
fn strip(a: f64, b: f64) -> Vec<Vertex> {
    vertices(&[(a, -5.), (b, -5.), (b, 5.), (a, 5.)])
}
fn polygon(v: Vec<Vertex>) -> Polygon {
    Polygon::try_from_vertices(&sphere(), v, InteriorSelection::Oriented, []).unwrap()
}
fn region(v: Vec<Vertex>) -> SurfaceRegion {
    SurfaceRegion::try_new([polygon(v)]).unwrap()
}
fn check(w: &[Query], expected: &[(f64, f64)]) {
    assert_eq!(w.len(), expected.len(), "{w:?}");
    for (window, (a, b)) in w.iter().zip(expected) {
        for (t, want) in [(window.start(), a), (window.end(), b)] {
            // 1 ms search tolerance + 50 microseconds for JD rounding.
            assert!(
                (seconds(t) - want).abs() <= 0.00105,
                "{} vs {want}",
                seconds(t)
            );
        }
    }
}

#[test]
fn holes_islands_and_clipping() {
    let outer = vertices(&[(-20., -15.), (5., -15.), (5., 15.), (-20., 15.)]);
    let holed = Polygon::try_from_vertices(
        &sphere(),
        outer,
        InteriorSelection::Oriented,
        [strip(-10., -5.)],
    )
    .unwrap();
    let area = SurfaceRegion::try_new([holed, polygon(strip(10., 20.))]).unwrap();
    let q = query(15., 45.);
    let ctx = Context::default();
    let result = overflight_windows(&TRACK, &area, &ctx, q, search(1.)).unwrap();
    check(&result, &[(15., 20.), (25., 35.), (40., 45.)]);
    assert_eq!(result[0].start(), q.start());
    assert_eq!(result[2].end(), q.end());
    let coverage = coverage_windows(&TRACK, &area, cone(10.), &ctx, q, search(1.)).unwrap();
    assert_eq!(coverage.len(), 3);
    for (a, b) in result.iter().zip(coverage) {
        assert!(b.start() <= a.start() && b.end() >= a.end());
    }
    // A wide cap contains the entire region at mid-query.
    check(
        &coverage_windows(
            &Track { r: 12742., ..TRACK },
            &area,
            cone(90.),
            &ctx,
            q,
            search(1.),
        )
        .unwrap(),
        &[(15., 45.)],
    );
}

#[test]
fn antimeridian_and_north_pole() {
    let ctx = Context::default();
    let q = query(0., 60.);
    check(
        &overflight_windows(
            &Track { lon: 150., ..TRACK },
            &region(strip(175., -175.)),
            &ctx,
            q,
            search(2.),
        )
        .unwrap(),
        &[(25., 35.)],
    );
    let polar = region(vertices(&[(0., 80.), (120., 80.), (-120., 80.)]));
    check(
        &overflight_windows(&Track { lat: 90., ..TRACK }, &polar, &ctx, q, search(2.)).unwrap(),
        &[(0., 60.)],
    );
    assert!(
        coverage_windows(&TRACK, &polar, cone(90.), &ctx, q, search(2.))
            .unwrap()
            .is_empty()
    );
}

#[test]
fn off_track_geographiclib_contacts() {
    let area = region(vertices(&[(0., 1.), (2., 5.), (-2., 5.)]));
    let ctx = Context::default();
    let q = query(0., 60.);
    assert!(overflight_windows(&TRACK, &area, &ctx, q, search(1.))
        .unwrap()
        .is_empty());
    let windows = coverage_windows(&TRACK, &area, cone(23.5), &ctx, q, search(1.)).unwrap();
    // Independent GeographicLib fixture: tests/surface_windows_reference.rs
    check(&windows, &[(27.723060588, 32.276939412)]);
}

#[test]
fn isolated_vertex_and_short_runs() {
    let area = region(vertices(&[(0., 0.), (2., 5.), (-2., 5.)]));
    let ctx = Context::default();
    let q = query(0., 60.);
    assert!(overflight_windows(&TRACK, &area, &ctx, q, search(1.))
        .unwrap()
        .is_empty());
    let short = region(strip(0.1, 0.2));
    assert!(overflight_windows(&TRACK, &short, &ctx, q, search(1.))
        .unwrap()
        .is_empty());
    check(
        &overflight_windows(&TRACK, &short, &ctx, q, search(0.04)).unwrap(),
        &[(30.1, 30.2)],
    );
    check(
        &coverage_windows(&TRACK, &short, cone(0.01), &ctx, q, search(0.04)).unwrap(),
        &[(30.099, 30.201)],
    );
}

#[test]
fn rejected_inputs_and_late_errors() {
    let area = region(strip(-5., 5.));
    let ctx = Context::default();
    let run = |q, step| overflight_windows(&TRACK, &area, &ctx, q, search(step));
    assert!(Query::try_new(origin() + Seconds::new(2.), origin()).is_err());
    assert!(matches!(
        run(query(0., 60.), 0.),
        Err(SearchError::InvalidStep)
    ));
    assert!(run(query(30., 30.), 1.).unwrap().is_empty());
    assert!(matches!(
        run(query(0., 90.), 1.),
        Err(SearchError::Evaluation {
            source: SurfaceError::Trajectory(EndOfStream),
            ..
        })
    ));
    assert!(matches!(
        overflight_windows(
            &Track { r: 6300., ..TRACK },
            &area,
            &ctx,
            query(0., 60.),
            search(1.)
        ),
        Err(SearchError::Evaluation {
            source: SurfaceError::Projection(_),
            ..
        })
    ));
}

#[test]
fn missing_orientation_is_fatal() {
    use siderust::astro::eop::{EopError, EopProvider, EopValues};
    use siderust::time::UTC;
    #[derive(Default)]
    struct Missing;
    impl EopProvider for Missing {
        fn try_eop_at(&self, t: tempoch::JulianDate<UTC>) -> Result<EopValues, EopError> {
            Err(EopError::NoData { epoch: t })
        }
        fn eop_at(&self, _: tempoch::JulianDate<UTC>) -> EopValues {
            panic!("unexpected fallback")
        }
    }
    let ctx = AstroContext::<DefaultEphemeris, Missing>::default();
    let result = coverage_windows(
        &TRACK,
        &region(strip(-5., 5.)),
        cone(5.),
        &ctx,
        query(0., 60.),
        search(1.),
    );
    assert!(matches!(
        result,
        Err(SearchError::Evaluation {
            source: SurfaceError::Orientation(_),
            ..
        })
    ));
}

#[test]
fn horizon_caps_the_reach_of_wide_sensors() {
    // At r = 2R the horizon lies 60 degrees from nadir. On this
    // equatorial track the west meridian at 65 degrees first meets it at t=35.
    let track = Track { r: 12742., ..TRACK };
    let area = region(strip(65., 70.));
    for angle in [30., 70., 90.] {
        let w = coverage_windows(
            &track,
            &area,
            cone(angle),
            &Context::default(),
            query(0., 60.),
            search(1.),
        )
        .unwrap();
        check(&w, &[(35., 60.)]);
    }
}

#[test]
fn spherical_vertex_conventions() {
    use siderust::qtty::Degrees;
    let s = sphere();
    let v = surface_vertex(&s, Degrees::new(-270.), Degrees::new(30.)).unwrap();
    assert!(v.x().value().abs() < 1e-10);
    assert!(v.y().value() > 0.);
    assert!((v.z().value() - 3185.5).abs() < 1e-10);
    assert!(surface_vertex(&s, Degrees::new(0.), Degrees::new(91.)).is_err());
}

#[test]
fn position_discontinuities_bound_a_sub_step_window_exactly() {
    struct JumpTrack {
        enter: Time<TT>,
        exit: Time<TT>,
    }

    impl siderust::trajectory::Trajectory<Position<Geocentric, ECEF, Kilometer>> for JumpTrack {
        type Error = EndOfStream;

        fn evaluate(
            &self,
            epoch: Time<TT>,
        ) -> Result<Position<Geocentric, ECEF, Kilometer>, EndOfStream> {
            self.position_on(epoch, EventSide::Right)
        }

        fn sample_boundaries(&self) -> Vec<Time<TT>> {
            vec![self.enter, self.exit]
        }

        fn evaluate_on(
            &self,
            epoch: Time<TT>,
            side: EventSide,
        ) -> Result<Position<Geocentric, ECEF, Kilometer>, EndOfStream> {
            let active = match side {
                EventSide::Left => self.enter < epoch && epoch <= self.exit,
                EventSide::Right => self.enter <= epoch && epoch < self.exit,
            };
            Ok(if active {
                Position::new(7_000.0, 0.0, 0.0)
            } else {
                Position::new(0.0, 7_000.0, 0.0)
            })
        }
    }

    let expected = query(2.0, 3.0);
    let trajectory = ErasedTrajectory::new(JumpTrack {
        enter: expected.start().into(),
        exit: expected.end().into(),
    });
    let area = region(strip(-5.0, 5.0));
    let ctx = Context::default();
    let q = query(0.0, 10.0);
    let want = [expected];
    assert_eq!(
        overflight_windows(&&trajectory, &area, &ctx, q, search(10.0)).unwrap(),
        want
    );
    assert_eq!(
        coverage_windows(&trajectory, &area, cone(5.0), &ctx, q, search(10.0)).unwrap(),
        want
    );
    let always_active = region(strip(-5.0, 95.0));
    assert_eq!(
        overflight_windows(&trajectory, &always_active, &ctx, q, search(10.0)).unwrap(),
        [q],
    );
    assert_eq!(
        overflight_windows(&trajectory, &area, &ctx, expected, search(10.0)).unwrap(),
        want,
    );
    assert!(
        overflight_windows(&trajectory, &area, &ctx, query(0.0, 2.0), search(10.0))
            .unwrap()
            .is_empty()
    );
    assert!(
        overflight_windows(&trajectory, &area, &ctx, query(3.0, 3.0), search(10.0))
            .unwrap()
            .is_empty()
    );
}
