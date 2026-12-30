// SPDX-License-Identifier: AGPL-3.0-only
//! Shared host and firmware smoke cases with fixed reference inputs.

use super::*;
use siderust::astro::eop::{EopError, EopValues};
use siderust::formats::tle::parse_tle;
use siderust::qtty::{Seconds, DEG, M};
use siderust::tempoch::{JulianDate as Epoch, TDB, UTC};

// Single synthetic sample. Deliberately has no Default or fallback.
struct Sample(Epoch<UTC>, Seconds);

impl EopProvider for Sample {
    fn try_eop_at(&self, utc: Epoch<UTC>) -> Result<EopValues, EopError> {
        if utc != self.0 {
            let jd_utc = utc.try_raw_with(&TimeContext::new())?.value();
            return Err(EopError::NoData {
                jd_utc,
                mjd_utc: jd_utc - 2_400_000.5,
            });
        }
        Ok(EopValues {
            dut1: self.1,
            ..Default::default()
        })
    }

    fn eop_at(&self, _: Epoch<UTC>) -> EopValues {
        panic!("unexpected infallible lookup")
    }
}

#[cfg_attr(test, test)]
pub fn supplied_offset_changes_rotation_and_missing_data_fails() {
    let tt = JulianDate::new(2460310.25);
    let utc = tt.to::<UTC>();
    let site = Geodetic::new(0. * DEG, 0. * DEG, 0. * M).unwrap();
    let star = Direction::<EquatorialMeanJ2000>::new(45. * DEG, 0. * DEG).unwrap();
    let observe = |epoch, dut1| horizon(star, &site, epoch, Sample(utc, Seconds::new(dut1)));
    let a = observe(tt, 0.).unwrap();
    let b = observe(tt, 0.4).unwrap();
    // Near the equator and away from culmination, 0.4 s of Earth
    // rotation changes altitude by about 6 arcsec (within 1%).
    let shift = (a.alt() - b.alt()).value().abs() * 3600.;
    assert!((5.94..6.06).contains(&shift), "{shift}");
    assert!(matches!(
        observe(tt + Seconds::new(1.), 0.),
        Err(ProjectionError::EarthOrientation(EopError::NoData { .. }))
    ));
}

#[cfg_attr(test, test)]
pub fn compact_range_and_exclusive_upper_limit() {
    // First lunar row in tests/fixtures/compact_reference.csv, DE440s.
    let start = Epoch::<TDB>::new(2458849.5).to_scale();
    let reference = 403_859.526_847_083_4;
    assert!((lunar_range(start).unwrap().value() - reference).abs() < 150.);
    let end = Epoch::<TDB>::new(CompactEphemeris::END_JD_TDB).to_scale();
    assert!(matches!(
        lunar_range(end),
        Err(EphemerisError::OutOfRange { .. })
    ));
}

#[cfg_attr(test, test)]
pub fn near_and_deep_space_vallado_positions() {
    let vectors = include_str!("../../../../tests/fixtures/sgp4/vallado.txt");
    for id in ["1 00005U", "1 04632U"] {
        let mut lines = vectors.lines().skip_while(|line| !line.starts_with(id));
        let tle = parse_tle(lines.next().unwrap(), lines.next().unwrap()).unwrap();
        // First non-zero offset in each case.
        let mut row = lines
            .nth(1)
            .unwrap()
            .split_whitespace()
            .map(|x| x.parse::<f64>().unwrap());
        let state = propagate(&tle, TimeContext::new(), Minutes::new(row.next().unwrap())).unwrap();
        for component in state.position().as_array() {
            assert!((component.value() - row.next().unwrap()).abs() < 1e-6);
        }
        for component in state.velocity().as_array() {
            assert!((component.value() - row.next().unwrap()).abs() < 1e-9);
        }
    }
}
