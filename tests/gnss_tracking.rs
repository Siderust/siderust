//! GPS continuity through the public RINEX entry point.
#![cfg(feature = "std")]

use siderust::formats::rinex::tracking::{read_gps, Policy, Reason, Signal};
use siderust::qtty::{Meters, Seconds};
use siderust::time::GpsTime;

fn policy() -> Policy {
    Policy {
        max_gap: Seconds::new(1.),
        geometry_free: Meters::new(0.04),
        melbourne_wubbena: Meters::new(0.5),
    }
}

fn header() -> String {
    format!(
        "{:60}MARKER NAME\n{:60}SYS / # / OBS TYPES\n{:60}END OF HEADER\n",
        "SITE", "G    5 C1C L1C C2W L2W L5X", ""
    )
}

fn epoch(t: u32, a: f64, b: f64, code: f64, lli: char) -> String {
    format!("> 1980 01 06 00 00 {t:02}.0000000  0  1\nG07{code:14.3}  {a:14.3}{lli}9{code:14.3}  {b:14.3}\n")
}

#[test]
fn signed_steps_and_simultaneous_slips() {
    // Independent GPS wavelengths in metres (rounded to 10 decimals).
    // Allow 1 nm for rounding them over up to five cycles.
    for (da, db) in [(1., 0.), (0., -3.), (1., 1.), (5., 4.)] {
        let data = header()
            + &epoch(0, 100., 100., 20e6, '0')
            + &epoch(1, 100. + da, 100. + db, 20e6, ' ');
        let r = read_gps(data.as_bytes(), policy()).unwrap();
        assert_eq!(r.marker, "SITE");
        assert_eq!(r.unsupported, vec![('G', "L5X".into())]);
        assert_eq!(r.samples[0].time, GpsTime::new(0.));
        assert_eq!(r.samples[0].lli, Some(0));
        assert_eq!(r.samples[2].lli, None);
        assert_eq!(r.samples[0].channel.signal, Signal::L1C);
        assert_eq!(r.samples[1].channel.signal.code(), "C2W");
        assert_eq!(r.arcs.len(), 4);
        assert_eq!(r.events.len(), 1);
        assert_eq!(r.events[0].signal, None);
        let Reason::SuspectedSlip {
            geometry_free,
            melbourne_wubbena: Some(mw),
        } = r.events[0].reason
        else {
            panic!("expected both combinations")
        };
        assert!((geometry_free.value() - (0.1902936728 * da - 0.2442102134 * db)).abs() < 1e-9);
        assert!((mw.value() - 0.8619184003 * (da - db)).abs() < 1e-9);
    }
}

#[test]
fn noisy_clean_track_and_missing_code() {
    let mut data = header();
    for t in 0..50 {
        let noise = if t % 2 == 0 { 0.01 } else { -0.01 };
        data += &epoch(t, 100. + noise, 200. - noise, 20e6 + noise * 10., ' ');
    }
    let clean = read_gps(data.as_bytes(), policy()).unwrap();
    assert!(clean.events.is_empty());
    assert_eq!(clean.arcs[0].count, 50);
    // 5:4 nearly cancels in geometry-free phase. Without code the
    // ambiguity is invisible at this threshold.
    data += &epoch(50, 105., 204., 0., ' ');
    data += &epoch(51, 106., 204., 20e6, ' ');
    let r = read_gps(data.as_bytes(), policy()).unwrap();
    assert_eq!(r.samples[100].code, None);
    assert_eq!(r.events.len(), 1);
    assert_eq!(r.events[0].time, GpsTime::new(51.));
    assert!(matches!(
        r.events[0].reason,
        Reason::SuspectedSlip {
            melbourne_wubbena: None,
            ..
        }
    ));
}

#[test]
fn lock_and_missing_phase_are_signal_local() {
    let data = header()
        + &epoch(0, 100., 200., 20e6, ' ')
        + &epoch(1, 120., 200., 20e6, '5')
        + &epoch(2, 0., 200., 20e6, ' ')
        + &epoch(3, 140., 200., 20e6, ' ');
    let r = read_gps(data.as_bytes(), policy()).unwrap();
    assert_eq!(r.events.len(), 2);
    assert_eq!(r.events[0].reason, Reason::LossOfLock);
    assert_eq!(r.events[1].reason, Reason::MissingPhase);
    assert_eq!(r.samples[2].lli, Some(5));
    assert_eq!(r.samples[4].arc, None);
    assert_eq!(r.arcs[1].count, 4);
    assert_eq!(r.samples[6].arc, Some(3));
}

#[test]
fn no_pair_alarm_across_gaps_absences_or_resets() {
    let data = header()
        + &epoch(0, 1., 2., 3., ' ')
        + &epoch(3, 12., 3., 4., ' ')
        + &epoch(4, 20., 3., 4., ' ').replace("  0  1", "  1  1")
        + "> 1980 01 06 00 00 05.0  0  0\n"
        + &epoch(6, 42., 3., 4., ' ');
    let r = read_gps(data.as_bytes(), policy()).unwrap();
    assert_eq!(r.events.len(), 6);
    assert_eq!(r.events[0].reason, Reason::Gap(Seconds::new(3.)));
    assert_eq!(r.events[2].reason, Reason::ReceiverReset);
    assert_eq!(r.events[4].reason, Reason::MissingPhase);
    assert_eq!(r.arcs.len(), 8);
}

#[test]
fn invalid_inputs_fail_closed() {
    let row = epoch(1, 1., 2., 3., ' ');
    for data in [
        row.clone() + &row,
        row.clone() + &epoch(0, 1., 2., 3., ' '),
        row.replace("01.000", "NaN"),
        row.replace("  0  1", "  6  1"),
        row.replace("G07", "G00"),
        epoch(1, 1., 2., 3., '8'),
        epoch(1, f64::NAN, 2., 3., ' '),
        row.replace("  0  1", "  0  2"),
    ] {
        assert!(
            read_gps((header() + &data).as_bytes(), policy()).is_err(),
            "{data}"
        );
    }
    for gap in [0., -1., f64::INFINITY, f64::NAN] {
        assert!(read_gps(
            header().as_bytes(),
            Policy {
                max_gap: Seconds::new(gap),
                ..policy()
            }
        )
        .is_err());
    }
}

#[test]
fn acor_reference_with_range_change_and_code_noise() {
    // First two G01 records, retaining C1C L1C C2W L2W and their status digits.
    // https://github.com/nav-solutions/data/blob/ac313e643ca24e8f06bd6c280198b28c14d467a9/OBS/V3/ACOR00ESP_R_20213550000_01D_30S_MO.rnx
    let data = concat!(
        "G    4 C1C L1C C2W L2W                                      SYS / # / OBS TYPES\n",
        "  2021    12    21     0     0    0.0000000     GPS         TIME OF FIRST OBS\n",
        "                                                            END OF HEADER\n",
        "> 2021 12 21 00 00  0.0000000  0  1\n",
        "G01  24600158.420   129274705.78406  24600162.100   100733552.49806\n",
        "> 2021 12 21 00 00 30.0000000  0  1\n",
        "G01  24579530.600   129166303.65106  24579533.940   100649083.26206\n"
    );
    // Deliberately low gate exposes both diagnostics. No slip truth assumed.
    let r = read_gps(
        data.as_bytes(),
        Policy {
            max_gap: Seconds::new(30.),
            melbourne_wubbena: Meters::new(0.1),
            ..policy()
        },
    )
    .unwrap();
    let Reason::SuspectedSlip {
        geometry_free,
        melbourne_wubbena: Some(mw),
    } = r.events[0].reason
    else {
        panic!("expected both combinations")
    };
    // Decimal (28 digits), computing absolute combinations before differencing.
    // For metre phases x,y and codes p,q use x-y and
    // (77*x-60*y)/17 - (77*p+60*q)/137. Allow 50 nm for binary rounding
    // of ~1e8 cycles amplified by wide-lane weighting.
    assert!((geometry_free.value() - 0.010123623392873).abs() < 5e-8);
    assert!((mw.value() + 0.235392201838647).abs() < 5e-8);
    assert!(read_gps(data.replace("GPS", "UTC").as_bytes(), policy()).is_err());
}

#[test]
fn single_frequency_is_sorted_and_half_cycle_is_local() {
    let data = format!(
        "{:60}SYS / # / OBS TYPES\n{:60}END OF HEADER\n",
        "G    1 L1C", ""
    ) + "> 2021 01 01 00 00 00.0 0 2\nG08       100.000 9\nG01       101.000 9\n"
        + "> 2021 01 01 00 00 01.0 0 2\nG01       102.00029\nG08       103.00049\n";
    let r = read_gps(data.as_bytes(), policy()).unwrap();
    assert_eq!(r.arcs[0].channel.prn, 1);
    assert_eq!(r.arcs[1].count, 2);
    assert_eq!(r.samples[0].code, None);
    assert_eq!(r.events.len(), 1);
    assert_eq!(r.events[0].reason, Reason::HalfCycle);
}
