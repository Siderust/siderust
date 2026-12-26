// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Regression tests for high-precision Earth-rotation usage in topocentric paths.
//!
//! Reference numbers in this file were precomputed with SOFA routines:
//! - sidereal angle: GMST06 + Nut00B equation-of-equinoxes form
//! - terrestrial to celestial chain: transpose of ERFA `c2t06a`, followed by
//!   the J2000 frame bias of `bp06`

use siderust::astro::eop::{EopProvider, EopValues, NullEop};
use siderust::coordinates::cartesian::position;
use siderust::coordinates::centers::{Geocentric, Geodetic, Topocentric};
use siderust::coordinates::frames::{self, ECEF};
use siderust::coordinates::spherical;
use siderust::coordinates::transform::context::{
    AstroContext, DefaultEphemeris, DefaultNutationModel,
};
use siderust::coordinates::transform::providers::FrameRotationProvider;
use siderust::coordinates::transform::to_topocentric_with_ctx;
use siderust::event::horizontal::equatorial_to_horizontal_true_of_date_with_ctx;
use siderust::qtty::*;
use siderust::time::JulianDate;

#[inline]
fn wrapped_arcsec_error(actual_deg: f64, expected_deg: f64) -> f64 {
    let d = (actual_deg - expected_deg).abs();
    d.min(360.0 - d) * 3600.0
}

fn tod_unit_position(
    site: Geodetic<ECEF>,
    ra_deg: f64,
    dec_deg: f64,
) -> spherical::Position<Topocentric, frames::EquatorialTrueOfDate, AstronomicalUnit> {
    affn::spherical::Position::<Topocentric, frames::EquatorialTrueOfDate, AstronomicalUnit>::new_unchecked_with_params(
        site,
        Degrees::new(dec_deg),
        Degrees::new(ra_deg),
        AstronomicalUnits::new(1.0),
    )
}

#[test]
fn horizontal_true_of_date_matches_sofa_roque_sirius_2020() {
    let jd_tt = JulianDate::try_new(Days::new(2_459_015.5)).unwrap();
    let site = Geodetic::<ECEF>::new(-17.8925 * DEG, 28.7543 * DEG, 2396.0 * M);
    let eq = tod_unit_position(site, 101.287, -16.716);
    let ctx: AstroContext = AstroContext::default();

    let horiz = equatorial_to_horizontal_true_of_date_with_ctx(&eq, site, jd_tt, &ctx);

    // SOFA reference (degrees)
    let expected_alt = -55.077_584_745_179_26;
    let expected_az = 282.286_824_123_029_6;

    let alt_err = wrapped_arcsec_error(horiz.alt().value(), expected_alt);
    let az_err = wrapped_arcsec_error(horiz.az().value(), expected_az);

    assert!(
        alt_err < 0.5,
        "altitude error {}\" exceeds tolerance",
        alt_err
    );
    assert!(az_err < 0.5, "azimuth error {}\" exceeds tolerance", az_err);
}

#[test]
fn horizontal_true_of_date_matches_sofa_greenwich_2024() {
    let jd_tt = JulianDate::try_new(Days::new(2_460_310.25)).unwrap();
    let site = Geodetic::<ECEF>::new(0.0 * DEG, 51.4769 * DEG, 0.0 * M);
    let eq = tod_unit_position(site, 210.1234, 35.6789);
    let ctx: AstroContext = AstroContext::default();

    let horiz = equatorial_to_horizontal_true_of_date_with_ctx(&eq, site, jd_tt, &ctx);

    // SOFA reference (degrees)
    let expected_alt = -1.006_037_970_004_032_3;
    let expected_az = 343.464_018_807_157_86;

    let alt_err = wrapped_arcsec_error(horiz.alt().value(), expected_alt);
    let az_err = wrapped_arcsec_error(horiz.az().value(), expected_az);

    assert!(
        alt_err < 0.5,
        "altitude error {}\" exceeds tolerance",
        alt_err
    );
    assert!(az_err < 0.5, "azimuth error {}\" exceeds tolerance", az_err);
}

/// Compare a site vector in the mean equator of J2000 with ERFA 2.0.1 (km).
///
/// Reference, with PyERFA, TT as `(jd, 0)`, UT1 as `(jd, (DUT1 - 69.184) / 86400)`
/// and the pole coordinates in radians:
/// `bp06(2451545, 0)[0] @ c2t06a(jd, 0, *ut1, xp, yp).T @ gd2gc(1, lon, lat, h) / 1000`.
/// TT - UTC is 69.184 s at both epochs. Celestial pole offsets are zero.
fn assert_site_vector<Eop: EopProvider + Default>(
    jd: f64,
    site: Geodetic<ECEF>,
    expected_km: [f64; 3],
) {
    let jd_tt = JulianDate::try_new(Days::new(jd)).unwrap();
    let origin = position::EquatorialMeanJ2000::<Kilometer, Geocentric>::new(0.0, 0.0, 0.0);
    let ctx = AstroContext::<DefaultEphemeris, Eop>::default();
    let topo: position::EquatorialMeanJ2000<Kilometer, Topocentric> =
        to_topocentric_with_ctx::<_, _, _, _, DefaultNutationModel>(&origin, site, jd_tt, &ctx);

    // The geocentre seen from the site is minus the site vector.
    let actual_km = [-topo.x().value(), -topo.y().value(), -topo.z().value()];
    let error_m = actual_km
        .into_iter()
        .zip(expected_km)
        .map(|(actual, expected)| ((actual - expected) * 1000.0).powi(2))
        .sum::<f64>()
        .sqrt();
    // 0.5 m at the Earth's surface is 16 mas of rotation. It covers the pole
    // error of the IAU 2000B nutation and the shortened CIO locator series.
    assert!(
        error_m < 0.5,
        "site vector error {error_m:.3} m at JD(TT) {jd}: {actual_km:?} km, ERFA {expected_km:?} km"
    );
}

#[test]
fn topocentric_site_vector_matches_erfa_roque() {
    assert_site_vector::<NullEop>(
        2_459_015.5,
        Geodetic::new(-17.8925 * DEG, 28.7543 * DEG, 2396.0 * M),
        [-2_333.676_983_87, -5_085.751_188_61, 3_055.743_414_41],
    );
}

/// Large made-up values, so that UT1 and both pole coordinates matter.
#[derive(Default)]
struct SyntheticEop;

impl EopProvider for SyntheticEop {
    fn eop_at(&self, _: tempoch::JulianDate<tempoch::UTC>) -> EopValues {
        EopValues {
            dut1: Seconds::new(0.4),
            xp: Arcseconds::new(0.8),
            yp: Arcseconds::new(-0.6),
            ..Default::default()
        }
    }
}

#[test]
fn topocentric_site_vector_matches_erfa_paranal_with_eop() {
    assert_site_vector::<SyntheticEop>(
        2_460_310.25,
        Geodetic::new(-70.403 * DEG, -24.625 * DEG, 2635.0 * M),
        [2_799.501_427_33, -5_080.725_942_18, -2_648.816_162_52],
    );
}

/// Earth orientation of the worked example in Vallado et al. (2006).
#[derive(Default)]
struct ValladoEop;

impl EopProvider for ValladoEop {
    fn eop_at(&self, _: tempoch::JulianDate<tempoch::UTC>) -> EopValues {
        EopValues {
            dut1: Seconds::new(-0.439_961_9),
            xp: Arcseconds::new(-0.140_682),
            yp: Arcseconds::new(0.333_309),
            ..Default::default()
        }
    }
}

#[test]
fn teme_to_ecef_matches_vallado_2006() {
    // Vallado, Crawford, Hujsak and Kelso, "Revisiting Spacetrack Report #3",
    // AIAA 2006-6753, appendix C: 2004-04-06 07:51:28.386009 UTC, TT - UTC = 64.184 s.
    let seconds = 7.0 * 3600.0 + 51.0 * 60.0 + 28.386_009 + 64.184;
    let jd_tt = JulianDate::new(2_453_101.5 + seconds / 86_400.0);
    let ctx = AstroContext::<DefaultEphemeris, ValladoEop>::default();
    let teme_km = [5_094.180_162_10, 6_127.644_659_50, 6_380.344_532_70];
    let expected_km = [-1_033.479_383_00, 7_901.295_275_40, 6_380.356_595_80];

    let rotation =
        <() as FrameRotationProvider<frames::TEME, ECEF>>::rotation::<_, _, DefaultNutationModel>(
            jd_tt, &ctx,
        );
    let error_m = rotation
        .apply_array(teme_km)
        .into_iter()
        .zip(expected_km)
        .map(|(actual, expected)| ((actual - expected) * 1000.0).powi(2))
        .sum::<f64>()
        .sqrt();
    assert!(error_m < 0.5, "satellite position error {error_m:.3} m");
}
