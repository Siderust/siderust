//! GPS LNAV reference and selection tests.
#![cfg(feature = "std")]

use siderust::formats::rinex::nav::broadcast::{parse, select, Error};
use siderust::qtty::Seconds;

// RTKLIB 71db0ffa0d9735697c6adfd06fdf766d0e5ce807, test/data/rinex/
// brdc1820.10n lines 17–24. Only the RINEX 2 envelope was converted to 3.
// G02, 2010-07-01 00:00 GPST, IODE 85.
const NAV: &str = include_str!("../examples/data/g02.rnx");

#[test]
fn matches_rtklib_and_checks_igs_orbit() {
    let messages = parse(NAV).unwrap();
    let m = &messages[0];
    let week = m.toe().to_gnss_week().unwrap();
    assert_eq!(week.week().value(), 1590);
    assert_eq!(week.seconds_of_week_u().value(), 345600);
    assert_eq!(m.record().toc, m.toe());
    assert_eq!(m.iodc(), 85);
    assert_eq!(m.health(), 0);
    assert_eq!(m.fit().value(), 14400.);
    assert_eq!(m.accuracy().value(), 2.);
    assert_eq!(m.tgd().value(), -0.172294676304e-7);
    let time = m.toe() + Seconds::new(900.);
    let s = select(&messages, 2, time).unwrap().evaluate(time).unwrap();
    assert_eq!(s.epoch, time);
    let p = [
        s.position.x().value(),
        s.position.y().value(),
        s.position.z().value(),
    ];
    let v = [
        s.velocity.x().value(),
        s.velocity.y().value(),
        s.velocity.z().value(),
    ];
    // RTKLIB src/ephemeris.c eph2pos at gpst2time(1590,346500).
    // Central differences at ±0.1 s for velocity and clock drift.
    // 0.1 mm allows for solver rounding, 1 µm/s for differencing.
    let reference = [-14399063.396649461, -7514993.122818317, -21086733.796285376];
    let velocity = [474.726571245119, -2634.1242777742445, 568.9055684581399];
    for i in 0..3 {
        assert!((p[i] - reference[i]).abs() < 1e-4, "{p:?}");
        assert!((v[i] - velocity[i]).abs() < 1e-6, "{v:?}");
    }
    // RTKLIB derives F from mu and c. The ICD rounds that constant.
    assert!((s.clock.bias.value() - 0.00026909035300615885).abs() < 1e-15);
    assert!((s.clock.drift - 3.905529057709328e-12).abs() < 1e-18);
    // Same repository, test/data/sp3/igs15904.sp3, PG02 00:15.
    // A loose 5 m consistency check, allowing for broadcast prediction,
    // differing terrestrial realizations and antenna vs mass center.
    let precise = [-14399063.465, -7514993.025, -21086733.714];
    let distance = (0..3)
        .map(|i| (p[i] - precise[i]).powi(2))
        .sum::<f64>()
        .sqrt();
    assert!(distance < 5.);
}

fn replace_field(row: usize, column: usize, value: f64) -> String {
    let mut lines: Vec<_> = NAV.lines().map(String::from).collect();
    let start = if row == 0 { 23 } else { 4 } + 19 * column;
    lines[2 + row].replace_range(start..start + 19, &format!("{value:19.12E}"));
    lines.join("\n")
}

#[test]
fn latest_issue_without_fallback() {
    let mut messages = parse(NAV).unwrap();
    let t = messages[0].toe();
    assert_eq!(select(&messages, 3, t), Err(Error::Missing));
    assert_eq!(
        select(&messages, 2, t - Seconds::new(7183.)),
        Err(Error::Coverage)
    );
    assert!(select(&messages, 2, t + Seconds::new(7200.)).is_ok());
    for dt in [7200.001, 604800., -604800.] {
        assert_eq!(
            select(&messages, 2, t + Seconds::new(dt)),
            Err(Error::Coverage)
        );
    }
    let unhealthy = replace_field(6, 1, 1.);
    messages.extend(parse(&unhealthy.replace("0.338418000000D+06", "0.345600000000D+06")).unwrap());
    assert!(select(&messages, 2, t - Seconds::new(1.)).is_ok());
    assert_eq!(select(&messages, 2, t), Err(Error::Unhealthy));
    messages.reverse();
    assert_eq!(select(&messages, 2, t), Err(Error::Unhealthy));
    messages.extend(parse(&replace_field(7, 0, 345600.)).unwrap());
    assert_eq!(select(&messages, 2, t), Err(Error::Ambiguous));
}

#[test]
fn signed_week_boundary_and_distinct_clock_epoch() {
    // Sunday 2010-07-04, Toe at midnight, Toc 30 s later.
    let nav = replace_field(7, 0, -60.)
        .replace("2010 07 01 00 00 00", "2010 07 04 00 00 30")
        .replace("0.345600000000D+06", "0.000000000000D+00")
        .replace("0.159000000000D+04", "0.159100000000D+04");
    let m = &parse(&nav).unwrap()[0];
    assert_eq!(m.transmitted().to_gnss_week().unwrap().week().value(), 1590);
    assert_eq!((m.record().toc - m.toe()).value(), 30.);
    let before = m.evaluate(m.toe() - Seconds::new(1.)).unwrap();
    let after = m.evaluate(m.toe() + Seconds::new(1.)).unwrap();
    assert!((after.position.x().value() - before.position.x().value()).abs() < 8000.);
    let same = parse(&nav.replace("00 00 30", "00 00 00")).unwrap()[0]
        .evaluate(before.epoch)
        .unwrap();
    assert!(
        (before.clock.bias.value() - same.clock.bias.value() + 30. * m.record().af1).abs() < 1e-18
    );
}

#[test]
fn rejects_inconsistent_and_unsupported_records() {
    for (row, col, value) in [
        (7, 1, 0.),
        (7, 1, -1.),
        (5, 2, 566.),
        (6, 3, 84.),
        (2, 1, 1.),
        (2, 3, 0.),
        (3, 0, 604800.),
        (0, 0, f64::NAN),
    ] {
        assert!(
            matches!(
                parse(&replace_field(row, col, value)),
                Err(Error::Invalid(_))
            ),
            "{row} {col}"
        );
    }
    assert_eq!(parse(&NAV.replace("G02", "E02")), Err(Error::Unsupported));
    assert_eq!(
        parse(&NAV.replace("3.05 ", "4.00 ")),
        Err(Error::Unsupported)
    );
    assert!(parse(&NAV[..NAV.len() - 60]).is_err());
}

#[test]
fn fit_issue_and_clock_polynomial() {
    assert!(parse(&replace_field(7, 1, 5.)).is_err());
    assert!(parse(&replace_field(7, 1, 8.)).is_err());
    let extended = replace_field(7, 1, 8.).replace("0.850000000000D+02", "0.240000000000D+03");
    let messages = parse(&extended).unwrap();
    let t = messages[0].toe() + Seconds::new(10000.);
    assert!(select(&messages, 2, t).is_ok());
    let base = parse(NAV).unwrap();
    let time = base[0].toe() + Seconds::new(100.);
    let original = base[0].evaluate(time).unwrap().clock;
    let changed = parse(&replace_field(0, 2, 1e-14)).unwrap()[0]
        .evaluate(time)
        .unwrap()
        .clock;
    assert!(((changed.bias - original.bias).value() - 1e-10).abs() < 1e-18);
    assert!((changed.drift - original.drift - 2e-12).abs() < 1e-24);
    let no_delay = parse(&replace_field(6, 2, 0.)).unwrap()[0]
        .evaluate(time)
        .unwrap()
        .clock;
    assert_eq!(no_delay.bias, original.bias);
    assert_eq!(no_delay.tgd.value(), 0.);
}

#[test]
fn circular_equatorial_solution_at_week_origin() {
    // With no eccentricity or perturbations, the initial position is
    // on +X and Earth rotation subtracts from the inertial angular rate.
    let mut lines: Vec<_> = NAV.lines().map(String::from).collect();
    lines[2] = format!(
        "G02 2010 06 27 00 00 00{:19.12E}{:19.12E}{:19.12E}",
        0., 0., 0.
    );
    for (i, row) in [
        [85., 0., 0., 0.],
        [0., 0., 0., 5153.],
        [0.; 4],
        [0.; 4],
        [0., 1., 1590., 0.],
        [2., 0., 0., 85.],
        [0., 4., 0., 0.],
    ]
    .iter()
    .enumerate()
    {
        lines[i + 3] = format!(
            "    {:19.12E}{:19.12E}{:19.12E}{:19.12E}",
            row[0], row[1], row[2], row[3]
        );
    }
    let msgs = parse(&lines.join("\n")).unwrap();
    let s = msgs[0].evaluate(msgs[0].toe()).unwrap();
    let radius = 5153_f64.powi(2);
    assert_eq!(s.position.x().value(), radius);
    assert_eq!(s.velocity.x().value(), 0.);
    let speed = (3.986005e14 / radius).sqrt() - 7.2921151467e-5 * radius;
    assert!((s.velocity.y().value() - speed).abs() < 1e-10);
    assert_eq!(s.clock.bias.value(), 0.);
    assert_eq!(s.clock.drift, 0.);
}
