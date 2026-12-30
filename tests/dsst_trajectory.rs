// SPDX-License-Identifier: AGPL-3.0-only

//! DSST trajectory checks: two-body agreement, mean/osculating separation,
//! initialization failures and event-consumer sampling.

use siderust::apside::{
    anomaly::AnomalyOptions, conversion::Tolerance, dsst::Integration, gaussian::Grid,
    problem::KeplerProblem, state::CartesianState, zonal::Zonal,
};
use siderust::{
    astro::{
        dsst::{
            trajectory::{DsstTrajectory, DsstTrajectoryError, DsstTrajectoryPolicy},
            zonal_coefficients,
        },
        dynamics::gravity::{LowDegreeEarth, TwoBodyEarth},
        eop::NullEop,
    },
    coordinates::centers::{Geocentric, Geodetic},
    coordinates::frames::{ECEF, GCRS, ICRS},
    event::altitude::{
        GeocentricTrajectory, OrbitMotionBounds, OrbitalAltitudeTarget, SearchOpts,
        TryAltitudeEventsExt,
    },
    principia::{DynamicsState, GravityFieldProvider},
    qtty::{Days, Degrees, Kilometers, Meters, Radians, Second},
    time::{Interval, JulianDate, ModifiedJulianDate, Time, MJD, TT},
};

fn epoch() -> Time<TT> {
    JulianDate::new(2_451_545.0).into()
}

fn policy() -> DsstTrajectoryPolicy {
    let conversion = Tolerance {
        axis: Kilometers::new(1.0e-8),
        eccentricity: 1.0e-12,
        inclination: 1.0e-12,
        longitude: Radians::new(1.0e-12),
    };
    DsstTrajectoryPolicy {
        integration: Integration {
            tolerance: conversion,
            minimum: Second::new(1.0e-6),
            maximum: Second::new(600.0),
            steps: 10_000,
            rejections: 100,
        },
        conversion,
        conversion_updates: 12,
        anomaly: AnomalyOptions::default(),
    }
}

fn leo(mu: f64) -> DynamicsState<TT, Geocentric, ICRS> {
    let radius = 7_000.0_f64;
    DynamicsState::new(
        epoch(),
        siderust::affn::cartesian::Position::new(radius, 0.0, 0.0),
        siderust::affn::cartesian::Velocity::new(0.0, (mu / radius).sqrt(), 0.0),
    )
}

fn bounds(mu: f64) -> OrbitMotionBounds {
    let radius = 7_000.0_f64;
    let period_s = std::f64::consts::TAU * (radius.powi(3) / mu).sqrt();
    OrbitMotionBounds::new(
        Days::new(period_s / 86_400.0),
        Kilometers::new(6_900.0),
        Kilometers::new(7_100.0),
        siderust::qtty::KmPerSeconds::new(8.0),
    )
    .unwrap()
}

#[test]
fn two_body_osculating_matches_kepler_after_one_hour() {
    let field = TwoBodyEarth;
    let mu = field.mu();
    let state = leo(mu.value());
    let trajectory =
        DsstTrajectory::from_osculating(&[], &state, mu, policy(), bounds(mu.value())).unwrap();
    let later = epoch() + Second::new(3_600.0);
    let dsst = trajectory.osculating_at(later).unwrap();
    let kepler = KeplerProblem::<Geocentric, ICRS>::new(mu)
        .propagate(
            &CartesianState::new(state.position, state.velocity),
            Second::new(3_600.0),
        )
        .unwrap();
    let dx = dsst.position.x().value() - kepler.position.x().value();
    let dy = dsst.position.y().value() - kepler.position.y().value();
    let dz = dsst.position.z().value() - kepler.position.z().value();
    let residual_km = (dx * dx + dy * dy + dz * dz).sqrt();
    assert!(
        residual_km < 1.0e-5,
        "two-body residual {residual_km} km exceeds 1e-5 km"
    );
}

#[test]
fn j2_mean_and_osculating_cartesian_states_differ() {
    let field = LowDegreeEarth;
    let coefficients = zonal_coefficients(&field, 2).unwrap();
    let zonal = Zonal::model(
        field.mu(),
        field.reference_radius(),
        &coefficients,
        Grid {
            nodes: 32,
            harmonics: 8,
        },
    )
    .unwrap();
    let models: [&dyn siderust::apside::perturbation::Model<_>; 1] = [&zonal];
    let state = leo(field.mu().value());
    let trajectory = DsstTrajectory::from_osculating(
        &models,
        &state,
        field.mu(),
        policy(),
        bounds(field.mu().value()),
    )
    .unwrap();
    let mean = trajectory.mean_at(epoch()).unwrap();
    let mean_elements = mean.checked(mean.context(), &()).unwrap();
    let mean_cartesian = mean_elements
        .to_true_longitude(AnomalyOptions::default())
        .unwrap()
        .to_cartesian()
        .unwrap();
    let osculating = trajectory.osculating_at(epoch()).unwrap();
    let dx = osculating.position.x().value() - mean_cartesian.position.x().value();
    let dy = osculating.position.y().value() - mean_cartesian.position.y().value();
    let dz = osculating.position.z().value() - mean_cartesian.position.z().value();
    assert!((dx * dx + dy * dy + dz * dz).sqrt() > 1.0e-4);
}

#[test]
fn retrograde_osculating_state_is_rejected() {
    let field = TwoBodyEarth;
    let mu = field.mu();
    let radius = 7_000.0_f64;
    let state = DynamicsState::<TT, Geocentric, ICRS>::new(
        epoch(),
        siderust::affn::cartesian::Position::new(radius, 0.0, 0.0),
        siderust::affn::cartesian::Velocity::new(0.0, -(mu.value() / radius).sqrt(), 0.0),
    );
    let error = match DsstTrajectory::from_osculating(&[], &state, mu, policy(), bounds(mu.value()))
    {
        Ok(_) => panic!("retrograde state should fail"),
        Err(error) => error,
    };
    assert!(matches!(error, DsstTrajectoryError::Elements(_)));
}

#[test]
fn gcrs_initialization_matches_icrs_copy() {
    let field = TwoBodyEarth;
    let mu = field.mu();
    let icrs = leo(mu.value());
    let gcrs = DynamicsState::<TT, Geocentric, GCRS>::new(
        icrs.epoch,
        siderust::affn::cartesian::Position::new(
            icrs.position.x().value(),
            icrs.position.y().value(),
            icrs.position.z().value(),
        ),
        siderust::affn::cartesian::Velocity::new(
            icrs.velocity.x().value(),
            icrs.velocity.y().value(),
            icrs.velocity.z().value(),
        ),
    );
    let from_icrs =
        DsstTrajectory::from_osculating(&[], &icrs, mu, policy(), bounds(mu.value())).unwrap();
    let from_gcrs =
        DsstTrajectory::from_osculating_gcrs(&[], &gcrs, mu, policy(), bounds(mu.value())).unwrap();
    let a = from_icrs.osculating_at(epoch()).unwrap();
    let b = from_gcrs.osculating_at(epoch()).unwrap();
    assert!((a.position.x().value() - b.position.x().value()).abs() < 1.0e-12);
}

#[test]
fn event_consumer_samples_osculating_position() {
    let field = TwoBodyEarth;
    let mu = field.mu();
    let state = leo(mu.value());
    let trajectory =
        DsstTrajectory::from_osculating(&[], &state, mu, policy(), bounds(mu.value())).unwrap();
    let jd: JulianDate = epoch().to::<siderust::JD>();
    let sampled = trajectory.position_at(jd).unwrap();
    let osculating = trajectory.osculating_at(epoch()).unwrap();
    assert!((sampled.x().value() - osculating.position.x().value()).abs() < 1.0e-12);

    let target = OrbitalAltitudeTarget::<_, NullEop>::with_eop(trajectory);
    let station =
        Geodetic::<ECEF>::new(Degrees::new(0.0), Degrees::new(0.0), Meters::new(0.0)).unwrap();
    let start: ModifiedJulianDate = epoch().to::<MJD>();
    let window = Interval::new(start, start + Days::new(0.2));
    target
        .try_above_threshold(&station, window, Degrees::new(0.0), SearchOpts::default())
        .unwrap();
}
