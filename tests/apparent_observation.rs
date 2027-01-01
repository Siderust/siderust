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
    ObservationRequest::new(epoch, center, class, context).with_approximate_eop()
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

    let refracted = ObservationRequest::new(
        epoch,
        ObservationCenter::Topocentric(site),
        ObservationClass::Apparent,
        &ctx,
    )
    .with_approximate_eop()
    .with_refraction(RefractionConditions::STANDARD);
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

    let geocentric = ObservationRequest::new(
        epoch,
        ObservationCenter::Geocentric,
        ObservationClass::Apparent,
        &ctx,
    )
    .with_approximate_eop()
    .with_refraction(RefractionConditions::STANDARD);
    let err = observe_star(&VEGA, &geocentric).expect_err("geocentric refraction");
    assert!(matches!(err, ObservationError::RefractionWithoutSite));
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

#[test]
fn runtime_kernel_composes_with_observations_centers_and_dynamics() {
    use siderust::astro::dynamics::DynamicsContext;
    use siderust::astro::eop::NullEop;
    use siderust::coordinates::{
        cartesian::Position,
        centers::{Barycentric, Marscentric},
        frames::{EclipticMeanJ2000, ICRS},
        observation::ObserverState,
        transform::{try_to_center_with, CenterShiftError, PositionAstroExt},
    };
    use siderust::ephemeris::{EphemerisError, PlanetEphemerisError, RuntimeEphemeris};
    use siderust::formats::spice::spk::{IndexedSegmentData, SegmentData};
    use siderust::qtty::Kilometer;
    use std::sync::Arc;

    fn segment(target_id: i32, center_id: i32, position_km: f64) -> IndexedSegmentData {
        let span = 864_000.0;
        IndexedSegmentData {
            target_id,
            center_id,
            frame_id: 1,
            start_et: -span / 2.0,
            end_et: span / 2.0,
            data: SegmentData {
                data_type: 2,
                init: -span / 2.0,
                intlen: span,
                rsize: 5,
                ncoeff: 1,
                n_records: 1,
                records: vec![0.0, span / 2.0, position_km, 0.0, 0.0],
            },
        }
    }

    let runtime = RuntimeEphemeris::try_from_indexed_segments(vec![
        segment(10, 0, 1000.0),
        segment(3, 0, 10_000.0),
        segment(301, 3, 100.0),
        segment(399, 3, 0.0),
        segment(4, 0, 50_000.0),
        segment(499, 4, 100.0),
        // A system barycenter alone cannot satisfy a planet-center request.
        segment(5, 0, 60_000.0),
    ])
    .unwrap();
    let shared: Arc<dyn siderust::ephemeris::DynEphemeris + Send + Sync> = Arc::new(runtime);
    let dynamics = DynamicsContext::builder()
        .with_ephemeris(shared.clone())
        .build();
    let astro = AstroContext::from_providers(shared, NullEop);
    assert!(Arc::ptr_eq(
        astro.ephemeris(),
        dynamics.require_ephemeris().unwrap()
    ));

    let epoch = siderust::J2000;
    let request = ObservationRequest::new(
        epoch,
        ObservationCenter::Geocentric,
        ObservationClass::Geometric,
        &astro,
    );
    let mars =
        observe_solar_system(SolarSystemTarget::Planet(MajorPlanet::Mars), &request).unwrap();
    assert!((mars.range.unwrap().to::<Kilometer>().value() - 40_100.0).abs() < 1e-8);
    let mars_origin = Position::<Marscentric, EclipticMeanJ2000, Kilometer>::new(0.0, 0.0, 0.0);
    let bary: Position<Barycentric, EclipticMeanJ2000, Kilometer> =
        try_to_center_with(&mars_origin, epoch, &astro).unwrap();
    assert!((bary.distance().value() - 50_100.0).abs() < 1e-8);
    let combined = mars_origin
        .try_to_with::<Barycentric, ICRS, _>(&epoch, &astro)
        .unwrap();
    assert!((combined.distance().value() - 50_100.0).abs() < 1e-8);
    let observer = ObserverState::try_geocentric_with(epoch, astro.ephemeris()).unwrap();
    assert_eq!(observer.velocity().magnitude().value(), 0.0);
    let site = siderust::coordinates::surface::SurfaceSite::<siderust::bodies::solar_system::Earth>
        ::from_geodetic(ROQUE_DE_LOS_MUCHACHOS.geodetic()).unwrap();
    let outside = JulianDate::new(2_452_000.0);
    assert!(matches!(
        mars_origin.try_to_with::<Barycentric, ICRS, _>(&outside, &astro),
        Err(CenterShiftError::Planet(PlanetEphemerisError::Ephemeris(
            EphemerisError::OutOfRange { .. }
        )))
    ));
    assert!(matches!(
        siderust::coordinates::transform::surface_horizontal::position_to_horizontal(
            &mars_origin,
            &site,
            &outside,
            &astro,
        ),
        Err(siderust::coordinates::surface::SurfaceError::CenterShift(_))
    ));
    assert!(matches!(
        observe_solar_system(SolarSystemTarget::Planet(MajorPlanet::Jupiter), &request),
        Err(ObservationError::PlanetEphemeris(
            PlanetEphemerisError::UnsupportedPoint { .. }
        ))
    ));
    assert!(matches!(
        observe_solar_system(
            SolarSystemTarget::Sun,
            &request.at(JulianDate::new(2_452_000.0))
        ),
        Err(ObservationError::Ephemeris(
            EphemerisError::OutOfRange { .. }
        ))
    ));
}

#[test]
fn topocentric_observation_uses_the_single_checked_sample() {
    use siderust::astro::eop::{EopError, EopProvider, EopValues};
    use siderust::coordinates::transform::context::DefaultEphemeris;
    use siderust::qtty::Seconds;
    use std::cell::Cell;
    use tempoch::UTC;

    #[derive(Default)]
    struct Measured {
        strict: Cell<usize>,
        approximate: Cell<usize>,
    }

    impl EopProvider for Measured {
        fn try_eop_at(&self, _: tempoch::JulianDate<UTC>) -> Result<EopValues, EopError> {
            self.strict.set(self.strict.get() + 1);
            Ok(EopValues {
                dut1: Seconds::new(0.25),
                ..Default::default()
            })
        }

        fn eop_at(&self, _: tempoch::JulianDate<UTC>) -> EopValues {
            self.approximate.set(self.approximate.get() + 1);
            EopValues::default()
        }
    }

    let ctx = AstroContext::<DefaultEphemeris, _>::from_eop(Measured::default());
    let request = ObservationRequest::new(
        siderust::J2000,
        ObservationCenter::Topocentric(ROQUE_DE_LOS_MUCHACHOS.geodetic()),
        ObservationClass::Apparent,
        &ctx,
    );
    let strict = observe_solar_system(SolarSystemTarget::Sun, &request).unwrap();
    assert_eq!(ctx.eop().strict.get(), 1);
    assert_eq!(ctx.eop().approximate.get(), 0);

    let coarse =
        observe_solar_system(SolarSystemTarget::Sun, &request.with_approximate_eop()).unwrap();
    assert_eq!(ctx.eop().strict.get(), 1);
    assert_eq!(ctx.eop().approximate.get(), 1);
    assert_ne!(
        strict.horizontal.unwrap().az(),
        coarse.horizontal.unwrap().az()
    );
}

#[test]
fn missing_earth_orientation_is_a_recoverable_observation_error() {
    use siderust::astro::eop::{EopError, EopProvider, EopValues};
    use siderust::coordinates::transform::context::DefaultEphemeris;
    struct Missing;

    impl EopProvider for Missing {
        fn try_eop_at(
            &self,
            epoch: tempoch::JulianDate<tempoch::UTC>,
        ) -> Result<EopValues, EopError> {
            Err(EopError::Incomplete {
                epoch,
                parameter: "xp",
            })
        }
    }

    let ctx = AstroContext::<DefaultEphemeris, _>::from_eop(Missing);
    let request = ObservationRequest::new(
        siderust::J2000,
        ObservationCenter::Topocentric(ROQUE_DE_LOS_MUCHACHOS.geodetic()),
        ObservationClass::Geometric,
        &ctx,
    );
    assert!(matches!(
        observe_solar_system(SolarSystemTarget::Sun, &request),
        Err(ObservationError::EarthOrientation(EopError::Incomplete {
            parameter: "xp",
            ..
        }))
    ));
    assert!(observe_solar_system(SolarSystemTarget::Sun, &request.with_approximate_eop()).is_ok());
}

#[test]
fn strict_transforms_share_one_eop_sample_and_propagate_its_error() {
    use siderust::astro::eop::{EopError, EopProvider, EopValues, NullEop};
    use siderust::coordinates::transform::context::DefaultEphemeris;
    use siderust::coordinates::{
        cartesian::Position,
        centers::{Barycentric, Geocentric, Heliocentric},
        frames::{ECEF, ICRS, ITRF},
        transform::{
            try_frame_rotation_with, try_to_center_with, CenterShiftError, FrameRotationError,
            PositionAstroExt,
        },
    };
    use siderust::qtty::Kilometer;
    use std::cell::Cell;
    use tempoch::UTC;

    struct Measured {
        calls: Cell<usize>,
        available: bool,
    }

    impl EopProvider for Measured {
        fn try_eop_at(&self, epoch: tempoch::JulianDate<UTC>) -> Result<EopValues, EopError> {
            self.calls.set(self.calls.get() + 1);
            if self.available {
                Ok(EopValues::default())
            } else {
                Err(EopError::NoData { epoch })
            }
        }

        fn eop_at(&self, _: tempoch::JulianDate<UTC>) -> EopValues {
            panic!("strict transforms must not use the approximation API")
        }
    }

    let epoch = siderust::J2000;
    let position = Position::<Geocentric, ECEF, Kilometer>::new(7000.0, 0.0, 0.0);
    let measured = AstroContext::<DefaultEphemeris, _>::from_eop(Measured {
        calls: Cell::new(0),
        available: true,
    });
    let approximate = AstroContext::<DefaultEphemeris, _>::from_eop(NullEop);
    let expected = position.to_with::<Heliocentric, ICRS, _>(&epoch, &approximate);
    let actual = position
        .try_to_with::<Heliocentric, ICRS, _>(&epoch, &measured)
        .unwrap();
    assert_eq!(measured.eop().calls.get(), 1);
    assert!((expected - actual).magnitude().value() < 1e-8);

    measured.eop().calls.set(0);
    let _: Position<Heliocentric, ECEF, Kilometer> =
        try_to_center_with(&position, epoch, &measured).unwrap();
    assert_eq!(measured.eop().calls.get(), 1);

    let missing = AstroContext::<DefaultEphemeris, _>::from_eop(Measured {
        calls: Cell::new(0),
        available: false,
    });
    let _ = position
        .try_to_frame_with::<ITRF, _>(&epoch, &missing)
        .unwrap();
    let inertial = Position::<Geocentric, ICRS, Kilometer>::new(7000.0, 0.0, 0.0);
    let _: Position<Barycentric, ICRS, Kilometer> =
        try_to_center_with(&inertial, epoch, &missing).unwrap();
    assert_eq!(missing.eop().calls.get(), 0);

    assert!(matches!(
        try_frame_rotation_with::<ECEF, ICRS, _>(epoch, &missing),
        Err(FrameRotationError::EarthOrientation(
            EopError::NoData { .. }
        ))
    ));
    assert!(matches!(
        try_to_center_with::<_, Barycentric, _, _, _>(&position, epoch, &missing),
        Err(CenterShiftError::Rotation(
            FrameRotationError::EarthOrientation(EopError::NoData { .. })
        ))
    ));
    assert!(matches!(
        position.try_to_with::<Heliocentric, ICRS, _>(&epoch, &missing),
        Err(CenterShiftError::Rotation(
            FrameRotationError::EarthOrientation(EopError::NoData { .. })
        ))
    ));
    assert_eq!(missing.eop().calls.get(), 3);
}
