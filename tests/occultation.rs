//! Analytic angular tracks and observer-dependent projection.
use siderust::coordinates::{
    cartesian::Position,
    centers::{Geocentric, Geodetic},
    frames::ECEF,
};
use siderust::event::occultation::{search, Error, Event, Geometry, Kind, Options};
use siderust::qtty::{
    unit::{Meter, Second},
    Meters, Radians, Seconds, DEG, M,
};
use siderust::time::ModifiedJulianDate as Mjd;

fn time(s: f64) -> Mjd {
    Mjd::new(60000.) + Seconds::new(s)
}
fn seconds(t: Mjd) -> f64 {
    (t - time(0.)).to::<Second>().value()
}
fn options() -> Options {
    Options {
        step: Seconds::new(20.),
        tolerance: Seconds::new(0.00001),
        grazing: Radians::new(1e-12),
    }
}
fn track(t: Mjd, impact: f64, a: f64, b: f64) -> Geometry {
    Geometry {
        separation: Radians::new((seconds(t) - 10.).hypot(impact) * 0.001),
        target: Radians::new(a * 0.001),
        occulter: Radians::new(b * 0.001),
        target_range: Meters::new(2e9),
        occulter_range: Meters::new(1e9),
    }
}
fn events(lo: f64, hi: f64, impact: f64, a: f64, b: f64) -> Vec<Event> {
    search(time(lo), time(hi), options(), |t| {
        Ok(track(t, impact, a, b))
    })
    .unwrap()
}
fn near(t: Mjd, s: f64) {
    // 10 µs requested plus MJD rounding and endpoint reconstruction.
    assert!((seconds(t) - s).abs() < 0.00003, "{} vs {s}", seconds(t));
}

#[test]
fn central_transit_and_totality_between_scan_points() {
    for (a, b, kind, fraction) in [(2., 1., Kind::Annular, 0.25), (1., 2., Kind::Total, 1.)] {
        let e = events(0., 20., 0., a, b);
        assert_eq!(e.len(), 1);
        let e = &e[0];
        assert_eq!(e.kind, kind);
        assert_eq!(e.external.len(), 2);
        assert_eq!(e.internal.len(), 2);
        near(e.external[0], 7.);
        near(e.internal[0], 9.);
        near(e.closest, 10.);
        near(e.internal[1], 11.);
        near(e.external[1], 13.);
        assert!((e.obscured - fraction).abs() < 1e-12);
    }
}

#[test]
fn off_grid_tangent_near_miss_and_short_partial() {
    assert!(events(1., 18., 3.00001, 2., 1.).is_empty());
    let e = &events(1., 18., 3., 2., 1.)[0];
    assert_eq!(e.kind, Kind::Grazing);
    assert_eq!(e.external.len(), 1);
    near(e.start, 10.);
    assert_eq!(e.obscured, 0.);
    let e = &events(1., 18., 2.99999, 2., 1.)[0];
    assert_eq!(e.kind, Kind::Partial);
    let half = (9. - 2.99999_f64.powi(2)).sqrt();
    near(e.start, 10. - half);
    near(e.end, 10. + half);
    assert!(e.obscured > 0.);
    let e = &events(1., 18., 1., 2., 1.)[0];
    assert_eq!(e.internal.len(), 1);
    near(e.internal[0], 10.);
}

#[test]
fn window_edges_do_not_create_contacts() {
    let e = &events(10., 17., 0., 2., 1.)[0];
    assert_eq!((e.external.len(), e.internal.len()), (1, 1));
    near(e.external[0], 13.);
    near(e.internal[0], 11.);
    near(e.closest, 10.);
    let e = &events(9.2, 10.8, 0., 2., 1.)[0];
    assert!(e.external.is_empty() && e.internal.is_empty());
    assert_eq!(e.kind, Kind::Annular);
    let e = &events(0., 7., 0., 2., 1.)[0];
    assert_eq!(e.kind, Kind::Boundary);
    near(e.external[0], 7.);
    let e = &events(7., 13., 0., 2., 1.)[0];
    assert_eq!(e.external.len(), 2);
}

#[test]
fn varying_angular_size_moves_peak_away_from_minimum() {
    let e = search(time(9.), time(11.), options(), |t| {
        let mut g = track(t, 0., 4., 1.);
        g.occulter = Radians::new(0.001 * (1. + 0.1 * (seconds(t) - 10.)));
        Ok(g)
    })
    .unwrap();
    near(e[0].closest, 10.);
    near(e[0].peak, 11.);
    assert!((e[0].obscured - (1.1_f64 / 4.).powi(2)).abs() < 1e-10);
}

#[test]
fn point_source_and_background_order() {
    let e = &events(0., 20., 0., 0., 1.)[0];
    assert_eq!(e.kind, Kind::Total);
    assert!(e.internal.is_empty());
    assert_eq!(e.obscured, 1.);
    let behind = search(time(0.), time(20.), options(), |t| {
        Ok(Geometry {
            occulter_range: Meters::new(3e9),
            ..track(t, 0., 2., 1.)
        })
    })
    .unwrap();
    assert!(behind.is_empty());
}

#[test]
fn geodetic_observer_parallax_changes_alignment() {
    type P = Position<Geocentric, ECEF, Meter>;
    let site: P = Geodetic::<ECEF>::new(90. * DEG, 0. * DEG, 0. * M)
        .unwrap()
        .to_cartesian()
        .expect("valid geodetic coordinates");
    let run = |observer: P| {
        search(time(0.), time(20.), options(), |t| {
            Geometry::from_positions(
                &observer,
                &P::new(2e9, 0., 0.),
                Meters::new(2e6),
                &P::new(1e9, 1e6 * (seconds(t) - 10.), 0.),
                Meters::new(5e5),
            )
        })
        .unwrap()
    };
    let geo = run(P::new(0., 0., 0.));
    let topo = run(site);
    near(geo[0].closest, 10.);
    near(topo[0].closest, 10. + site.y().value() / 2e6);
    assert!((geo[0].geometry.target.value() - 0.001_f64.asin()).abs() < 1e-15);
}

#[test]
fn multiple_events_are_ordered_and_distinct() {
    let events = search(
        time(0.),
        time(40.),
        Options {
            step: Seconds::new(5.),
            ..options()
        },
        |t| {
            let mut g = track(t, 0., 2., 1.);
            g.separation =
                Radians::new(0.01 * (core::f64::consts::PI * seconds(t) / 20.).cos().abs());
            Ok(g)
        },
    )
    .unwrap();
    assert_eq!(events.len(), 2);
    near(events[0].closest, 10.);
    near(events[1].closest, 30.);
    assert!(events[0].end < events[1].start);
}

#[test]
fn invalid_inputs_and_refinement_errors_propagate() {
    let run = |o: Options| search(time(0.), time(20.), o, |t| Ok(track(t, 0., 2., 1.)));
    assert_eq!(
        run(Options {
            step: Seconds::new(0.),
            ..options()
        })
        .unwrap_err(),
        Error::Resolution
    );
    let failure = search(time(0.), time(20.), options(), |t| {
        if (1.0..19.).contains(&seconds(t)) {
            return Err(Error::Unavailable(t));
        }
        Ok(track(t, 0., 2., 1.))
    });
    assert!(matches!(failure, Err(Error::Unavailable(_))));
    assert_eq!(
        search(time(0.), time(20.), options(), |t| Ok(track(
            t, 0., -1., 1.
        )))
        .unwrap_err(),
        Error::Geometry
    );
}

#[test]
fn edge_contacts_with_an_exterior_gap_remain_separate() {
    let result = search(time(0.), time(20.), options(), |t| {
        let mut g = track(t, 0., 2., 1.);
        let s = seconds(t);
        g.separation = Radians::new(0.003 + 1e-5 * s * (20. - s));
        Ok(g)
    })
    .unwrap();
    assert_eq!(result.len(), 2);
    assert!(result.iter().all(|e| e.kind == Kind::Boundary));
}

#[test]
fn grid_aligned_grazing_contact_is_unique() {
    let events = search(
        time(0.),
        time(20.),
        Options {
            step: Seconds::new(10.),
            ..options()
        },
        |t| Ok(track(t, 3., 2., 1.)),
    )
    .unwrap();
    assert_eq!(events.len(), 1);
    assert_eq!(events[0].kind, Kind::Grazing);
    assert_eq!(events[0].external.len(), 1);
}

#[test]
fn tiny_lens_matches_local_parabolic_limit() {
    let delta = 1e-11;
    let r = 0.002;
    let s = 0.001;
    let result = search(time(0.), time(20.), options(), |t| {
        let mut g = track(t, 0., 2., 1.);
        g.separation = Radians::new(r + s - delta);
        Ok(g)
    })
    .unwrap();
    // Integrate the gap δ - x²(1/r + 1/s)/2 between the limb parabolas.
    // Relative curvature error O(δ/s) and subtraction error O(εr/δ)
    // are both below 1 ppm here.
    let expected = (4. / 3.) * (2. * r * s / (r + s)).sqrt() * delta.powf(1.5)
        / (core::f64::consts::PI * r * r);
    assert!((result[0].obscured / expected - 1.).abs() < 1e-6);
}

#[test]
fn equal_disks_one_radius_apart_have_known_lens_area() {
    let result = search(time(0.), time(20.), options(), |t| {
        let mut g = track(t, 0., 1., 1.);
        g.separation = g.target;
        Ok(g)
    })
    .unwrap();
    let fraction = 2. / 3. - 3_f64.sqrt() / (2. * core::f64::consts::PI);
    assert!((result[0].obscured - fraction).abs() < 1e-14);
}
