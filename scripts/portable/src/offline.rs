// SPDX-License-Identifier: AGPL-3.0-only
//! Independent no_std + alloc workloads. No clock, file or runtime data service.
use siderust::astro::{
    eop::EopProvider,
    nutation::Iau2000B,
    sgp4::{GravityModel, Sgp4Error, Sgp4Propagator, TemeState},
};
use siderust::coordinates::{
    centers::Geodetic,
    frames::{EquatorialMeanJ2000, Horizontal, ECEF},
    spherical::Direction,
    transform::{
        horizontal::batch::{at_epoch, ProjectionError},
        AstroContext,
    },
};
use siderust::ephemeris::{CompactEphemeris, Ephemeris, EphemerisError};
use siderust::formats::tle::TLE;
use siderust::qtty::{Kilometers, Minutes};
use siderust::time::{JulianDate, TimeContext};

/// Geometric sightline at TT using supplied UTC Earth orientation and IAU 2000B.
/// Missing coverage is a projection error. No refraction or parallax.
pub fn horizon(
    target: Direction<EquatorialMeanJ2000>,
    site: &Geodetic<ECEF>,
    tt: JulianDate,
    provider: impl EopProvider,
) -> Result<Direction<Horizontal>, ProjectionError> {
    let context = AstroContext::<CompactEphemeris, _>::from_eop(provider);
    let model = context.with_model::<Iau2000B>();
    let targets = [target];
    let mut projected = at_epoch(&targets, site, tt, &model);
    projected.next().expect("one result per input direction")
}

/// Geocentric geometric range from compact ELP, checked against TDB coverage.
pub fn lunar_range(tt: JulianDate) -> Result<Kilometers, EphemerisError> {
    Ok(CompactEphemeris::try_moon_geocentric(tt)?.distance())
}

/// Near-Earth or deep-space TEME state at nominal UTC minutes from TLE epoch.
pub fn propagate(tle: &TLE, time: TimeContext, offset: Minutes) -> Result<TemeState, Sgp4Error> {
    Sgp4Propagator::from_tle_with_model_and_context(tle, GravityModel::Wgs72, time)?
        .propagate_minutes(offset)
}

#[cfg(test)]
mod tests {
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

    #[test]
    fn supplied_offset_changes_rotation_and_missing_data_fails() {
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

    #[test]
    fn compact_range_and_exclusive_upper_limit() {
        // First lunar row in tests/fixtures/compact_reference.csv, DE440s.
        let start = Epoch::<TDB>::new(2458849.5).to_scale();
        let reference = 390185.6386113831_f64
            .hypot(-98340.74332938278)
            .hypot(-34449.7176766613);
        assert!((lunar_range(start).unwrap().value() - reference).abs() < 150.);
        let end = Epoch::<TDB>::new(CompactEphemeris::END_JD_TDB).to_scale();
        assert!(matches!(
            lunar_range(end),
            Err(EphemerisError::OutOfRange { .. })
        ));
    }

    #[test]
    fn near_and_deep_space_vallado_positions() {
        let vectors = include_str!("../../../tests/fixtures/sgp4/vallado.txt");
        for id in ["1 00005U", "1 04632U"] {
            let mut lines = vectors.lines().skip_while(|line| !line.starts_with(id));
            let tle = parse_tle(lines.next().unwrap(), lines.next().unwrap()).unwrap();
            // First non-zero offset in each case.
            let mut row = lines
                .nth(1)
                .unwrap()
                .split_whitespace()
                .map(|x| x.parse::<f64>().unwrap());
            let state =
                propagate(&tle, TimeContext::new(), Minutes::new(row.next().unwrap())).unwrap();
            for component in state.position().as_array() {
                assert!((component.value() - row.next().unwrap()).abs() < 1e-6);
            }
            for component in state.velocity().as_array() {
                assert!((component.value() - row.next().unwrap()).abs() < 1e-9);
            }
        }
    }
}
