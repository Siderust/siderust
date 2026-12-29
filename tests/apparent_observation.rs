// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Public-API checks for the unified geometric/astrometric/apparent pipeline.

use siderust::astro::apparent::CorrectionPolicy;
use siderust::bodies::catalog::{SIRIUS, VEGA};
use siderust::catalogs::observatories::{EL_PARANAL, ROQUE_DE_LOS_MUCHACHOS};
use siderust::coordinates::observation::{
    observe_direction, observe_solar_system, observe_star, ObservationCenter, ObservationClass,
    ObservationError, ObservationRequest, RefractionConditions, SolarSystemTarget,
};
use siderust::coordinates::transform::AstroContext;
use siderust::ephemeris::MajorPlanet;
use siderust::time::JulianDate;

fn separation_arcsec(
    left: siderust::coordinates::spherical::Direction<
        siderust::coordinates::frames::EquatorialMeanJ2000,
    >,
    right: siderust::coordinates::spherical::Direction<
        siderust::coordinates::frames::EquatorialMeanJ2000,
    >,
) -> f64 {
    let a = left.to_cartesian().expect("left direction");
    let b = right.to_cartesian().expect("right direction");
    let dot = (a.x() * b.x() + a.y() * b.y() + a.z() * b.z()).clamp(-1.0, 1.0);
    dot.acos().to_degrees() * 3600.0
}

fn request<'a>(
    epoch: JulianDate,
    center: ObservationCenter,
    class: ObservationClass,
    context: &'a AstroContext,
) -> ObservationRequest<'a, AstroContext> {
    ObservationRequest {
        epoch,
        center,
        class,
        refraction: None,
        context,
    }
}

#[test]
fn stellar_apparent_place_differs_from_geometric_by_aberration_scale() {
    let ctx = AstroContext::default();
    let site = ObservationCenter::Topocentric(ROQUE_DE_LOS_MUCHACHOS.geodetic());
    let epoch = JulianDate::new(2_460_310.25);

    let geometric = observe_star(
        &VEGA,
        &request(epoch, site, ObservationClass::Geometric, &ctx),
    )
    .expect("geometric Vega");
    let apparent = observe_star(
        &VEGA,
        &request(epoch, site, ObservationClass::Apparent, &ctx),
    )
    .expect("apparent Vega");

    let delta = separation_arcsec(geometric.direction, apparent.direction);
    assert!(
        (5.0..40.0).contains(&delta),
        "expected aberration-scale shift, got {delta} arcsec"
    );
    assert_eq!(geometric.corrections.applied, CorrectionPolicy::GEOMETRIC);
    assert!(apparent
        .corrections
        .applied
        .contains(CorrectionPolicy::ABERRATION));
    assert!(apparent
        .corrections
        .applied
        .contains(CorrectionPolicy::LIGHT_DEFLECTION));
    assert!(apparent
        .corrections
        .applied
        .contains(CorrectionPolicy::PARALLAX));
    assert!(!apparent
        .corrections
        .requested
        .contains(CorrectionPolicy::LIGHT_TIME));
    assert!(apparent.horizontal.is_some());
}

#[test]
fn nearby_star_parallax_changes_the_astrometric_direction() {
    let ctx = AstroContext::default();
    let epoch = JulianDate::new(2_459_000.5);
    let geometric = observe_star(
        &SIRIUS,
        &request(
            epoch,
            ObservationCenter::Geocentric,
            ObservationClass::Geometric,
            &ctx,
        ),
    )
    .expect("geometric Sirius");
    let astrometric = observe_star(
        &SIRIUS,
        &request(
            epoch,
            ObservationCenter::Geocentric,
            ObservationClass::Astrometric,
            &ctx,
        ),
    )
    .expect("astrometric Sirius");

    let delta = separation_arcsec(geometric.direction, astrometric.direction);
    assert!(
        delta > 0.05,
        "Sirius annual parallax should exceed 0.05 arcsec, got {delta}"
    );
    assert!(astrometric.range.expect("Sirius range").value() > 1.0e5);
    assert!(astrometric
        .corrections
        .applied
        .contains(CorrectionPolicy::PARALLAX));
    assert!(!astrometric
        .corrections
        .applied
        .contains(CorrectionPolicy::ABERRATION));
}

#[test]
fn mars_light_time_changes_the_astrometric_place() {
    let ctx = AstroContext::default();
    let epoch = JulianDate::new(2_460_000.5);
    let geometric = observe_solar_system(
        SolarSystemTarget::Planet(MajorPlanet::Mars),
        &request(
            epoch,
            ObservationCenter::Geocentric,
            ObservationClass::Geometric,
            &ctx,
        ),
    )
    .expect("geometric Mars");
    let astrometric = observe_solar_system(
        SolarSystemTarget::Planet(MajorPlanet::Mars),
        &request(
            epoch,
            ObservationCenter::Geocentric,
            ObservationClass::Astrometric,
            &ctx,
        ),
    )
    .expect("astrometric Mars");

    let delta = separation_arcsec(geometric.direction, astrometric.direction);
    assert!(
        delta > 1.0,
        "Mars light-time should move the sightline by more than 1 arcsec, got {delta}"
    );
    assert!(
        astrometric
            .emission_epoch
            .expect("emission epoch")
            .raw()
            .value()
            < epoch.raw().value()
    );
    assert_eq!(astrometric.corrections.light_time_iters, 3);
    assert!(astrometric
        .corrections
        .applied
        .contains(CorrectionPolicy::LIGHT_TIME));
}

#[test]
fn two_sites_and_epochs_produce_distinct_topocentric_places() {
    let ctx = AstroContext::default();
    let first = JulianDate::new(2_460_100.25);
    let second = JulianDate::new(2_460_280.75);
    let roque = ObservationCenter::Topocentric(ROQUE_DE_LOS_MUCHACHOS.geodetic());
    let paranal = ObservationCenter::Topocentric(EL_PARANAL.geodetic());

    let moon_roque = observe_solar_system(
        SolarSystemTarget::Moon,
        &request(first, roque, ObservationClass::Apparent, &ctx),
    )
    .expect("Moon from Roque");
    let moon_paranal = observe_solar_system(
        SolarSystemTarget::Moon,
        &request(first, paranal, ObservationClass::Apparent, &ctx),
    )
    .expect("Moon from Paranal");
    let moon_later = observe_solar_system(
        SolarSystemTarget::Moon,
        &request(second, roque, ObservationClass::Apparent, &ctx),
    )
    .expect("Moon later");

    let site_delta = separation_arcsec(moon_roque.direction, moon_paranal.direction);
    let epoch_delta = separation_arcsec(moon_roque.direction, moon_later.direction);
    assert!(
        site_delta > 10.0,
        "lunar topocentric parallax should exceed 10 arcsec, got {site_delta}"
    );
    assert!(
        epoch_delta > 60.0,
        "lunar motion over months should be large, got {epoch_delta} arcsec"
    );
    assert!(moon_roque
        .corrections
        .applied
        .contains(CorrectionPolicy::PARALLAX));
}

#[test]
fn refraction_requires_a_site_and_raises_horizon_altitude() {
    let ctx = AstroContext::default();
    let epoch = JulianDate::new(2_460_310.25);
    let site = ROQUE_DE_LOS_MUCHACHOS.geodetic();
    let star = observe_star(
        &VEGA,
        &request(
            epoch,
            ObservationCenter::Topocentric(site),
            ObservationClass::Apparent,
            &ctx,
        ),
    )
    .expect("apparent Vega");
    let horizon = star.horizontal.expect("topocentric horizon");

    let unrefracted = ObservationRequest {
        epoch,
        center: ObservationCenter::Topocentric(site),
        class: ObservationClass::Apparent,
        refraction: None,
        context: &ctx,
    };
    let refracted = ObservationRequest {
        refraction: Some(RefractionConditions::STANDARD),
        ..unrefracted
    };
    let with_refraction = observe_star(&VEGA, &refracted).expect("refracted Vega");
    let refracted_horizon = with_refraction.horizontal.expect("refracted horizon");

    if horizon.alt().value() > -1.0 {
        assert!(
            refracted_horizon.alt().value() >= horizon.alt().value(),
            "refraction should not lower the apparent altitude"
        );
        assert!(with_refraction
            .corrections
            .applied
            .contains(CorrectionPolicy::REFRACTION));
    }

    let geocentric = ObservationRequest {
        epoch,
        center: ObservationCenter::Geocentric,
        class: ObservationClass::Apparent,
        refraction: Some(RefractionConditions::STANDARD),
        context: &ctx,
    };
    let err = observe_star(&VEGA, &geocentric).expect_err("geocentric refraction");
    assert!(matches!(
        err,
        ObservationError::UnsupportedCorrection {
            stage: "refraction",
            ..
        }
    ));
}

#[test]
fn direction_only_apparent_place_records_aberration_without_light_time() {
    let ctx = AstroContext::default();
    let epoch = JulianDate::new(2_460_310.25);
    let direction = VEGA.coordinate.get_position().direction();
    let geometric = observe_direction(
        direction,
        &request(
            epoch,
            ObservationCenter::Geocentric,
            ObservationClass::Geometric,
            &ctx,
        ),
    )
    .expect("geometric direction");
    let apparent = observe_direction(
        direction,
        &request(
            epoch,
            ObservationCenter::Geocentric,
            ObservationClass::Apparent,
            &ctx,
        ),
    )
    .expect("apparent direction");

    assert_eq!(
        geometric.direction.azimuth_angle(),
        direction.azimuth_angle()
    );
    assert_eq!(geometric.direction.polar_angle(), direction.polar_angle());
    assert!(separation_arcsec(geometric.direction, apparent.direction) > 5.0);
    assert!(!apparent
        .corrections
        .applied
        .contains(CorrectionPolicy::LIGHT_TIME));
    assert!(apparent
        .corrections
        .applied
        .contains(CorrectionPolicy::ABERRATION));
}

#[test]
fn vega_apparent_of_date_matches_erfa_atci13_within_one_arcsecond() {
    // Independent reference: pyerfa 2.0.1.5 `atci13` for the bundled Vega
    // catalogue direction (RA 279.2347 deg, Dec 38.7837 deg, zero proper
    // motion and parallax) at TT JD 2460310.25. CIRS was rotated to the true
    // equinox of date with the equation of the origins returned by `atci13`.
    // Tolerance: 1 arcsec, covering VSOP87 Earth-state and IAU 2006A
    // differences against ERFA's built-in Earth ephemeris.
    let ctx = AstroContext::default();
    let observation = observe_star(
        &VEGA,
        &request(
            JulianDate::new(2_460_310.25),
            ObservationCenter::Topocentric(ROQUE_DE_LOS_MUCHACHOS.geodetic()),
            ObservationClass::Apparent,
            &ctx,
        ),
    )
    .expect("apparent Vega");

    let erfa_ra = 279.427_625_539_574_5;
    let erfa_dec = 38.802_738_246_581;
    let dra = (observation.of_date.azimuth_angle().value() - erfa_ra)
        * observation.of_date.polar_angle().value().to_radians().cos();
    let ddec = observation.of_date.polar_angle().value() - erfa_dec;
    let sep_arcsec = (dra * dra + ddec * ddec).sqrt() * 3600.0;
    assert!(
        sep_arcsec < 1.0,
        "Vega apparent of-date residual {sep_arcsec} arcsec exceeds 1 arcsec"
    );
}
