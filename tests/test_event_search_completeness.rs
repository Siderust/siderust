// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Periods of the event search against the altitude itself.
//!
//! These searches exposed missing crossings in 0.15.1 or 0.19.0. A period was
//! missing or lasted until the end of the window.

use rstest::rstest;
use siderust::bodies::{Moon, Sun};
use siderust::coordinates::centers::Geodetic;
use siderust::coordinates::frames::ECEF;
use siderust::coordinates::spherical::direction;
use siderust::event::altitude::{above_threshold, AltitudeProvider, SearchOpts};
use siderust::qtty::{Day, Days, Degree, Degrees, Hours, Meters};
use siderust::time::{Interval, ModifiedJulianDate};

/// At every hour the target is above the threshold only inside a period.
fn assert_periods_follow_the_altitude<T: AltitudeProvider>(
    target: &T,
    (longitude, latitude): (f64, f64),
    start: f64,
    days: u32,
    threshold: f64,
) {
    let site = Geodetic::<ECEF>::new(
        Degrees::new(longitude),
        Degrees::new(latitude),
        Meters::new(0.0),
    )
    .unwrap();
    let start = ModifiedJulianDate::new(start);
    let window = Interval::new(start, start + Days::new(f64::from(days)));
    let threshold = Degrees::new(threshold);
    let periods = above_threshold(target, &site, window, threshold, SearchOpts::default());

    for hour in 1..24 * days {
        let time = start + Hours::new(f64::from(hour)).to::<Day>();
        let altitude = target.altitude_at(&site, time).to::<Degree>();
        assert_eq!(
            periods.iter().any(|p| p.start() <= time && time <= p.end()),
            altitude >= threshold,
            "altitude {altitude} after {hour} h, periods {periods:?}"
        );
    }
}

#[rstest]
#[case::mid_latitude_north((14.3, 47.7), 51_718.0, -18.0)]
#[case::mid_latitude_south((28.9, -44.7), 55_548.9, -18.0)]
#[case::date_line((-178.9, 48.1), 41_182.8, -12.0)]
#[case::high_latitude((3.7, -72.2), 42_572.5, -6.0)]
#[case::near_the_pole((-113.9, -88.3), 49_792.4, 0.0)]
fn sun(#[case] site: (f64, f64), #[case] start: f64, #[case] threshold: f64) {
    assert_periods_follow_the_altitude(&Sun, site, start, 2, threshold);
}

#[rstest]
#[case::mid_latitude_north((53.1, 45.8), 62_690.9, -18.0)]
#[case::mid_latitude_south((-2.1, -43.6), 50_806.0, -18.0)]
#[case::date_line((177.9, 0.0), 45_605.5, -12.0)]
#[case::high_latitude((35.2, -73.7), 49_106.4, 0.0)]
#[case::near_the_pole((-113.9, -88.3), 49_792.4, 0.0)]
fn sun_one_day(#[case] site: (f64, f64), #[case] start: f64, #[case] threshold: f64) {
    assert_periods_follow_the_altitude(&Sun, site, start, 1, threshold);
}

#[rstest]
#[case((-13.5, -50.0), 47_955.0, 10.0)]
#[case((96.6, -56.7), 47_290.8, 0.0)]
#[case((-126.4, -50.7), 48_529.0, 10.0)]
#[case((42.1, -66.4), 51_520.3, 0.0)]
fn moon(#[case] site: (f64, f64), #[case] start: f64, #[case] threshold: f64) {
    assert_periods_follow_the_altitude(&Moon, site, start, 2, threshold);
}

#[rstest]
#[case((281.3, 41.1), (-39.9, -41.6), 49_970.8, 0.0)]
#[case((271.5, 2.9), (-151.8, -45.7), 46_275.2, 30.0)]
#[case((111.2, 60.9), (172.9, 25.0), 38_812.8, 0.0)]
#[case((268.3, 50.8), (-94.8, -0.2), 40_775.1, 30.0)]
fn star(
    #[case] (right_ascension, declination): (f64, f64),
    #[case] site: (f64, f64),
    #[case] start: f64,
    #[case] threshold: f64,
) {
    let star =
        direction::ICRS::new(Degrees::new(right_ascension), Degrees::new(declination)).unwrap();
    assert_periods_follow_the_altitude(&star, site, start, 3, threshold);
}
