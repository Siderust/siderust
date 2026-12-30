// SPDX-License-Identifier: AGPL-3.0-only

//! Maneuver trajectory contracts: capability checks, left/right impulse
//! states, mass reports, partial failure and event windows split at burns.

use siderust::{
    affn::{
        cartesian::{Direction, Position},
        frames::ICRS,
    },
    astro::dynamics::GM_EARTH,
    coordinates::centers::Geocentric,
    event::altitude::GeocentricTrajectory,
    mission::maneuver::{
        continuous_windows, propagate_schedule, EventSide, FiniteCommand, ImpulseCommand,
        ManeuverClass, ManeuverSchedule, PropagatorKind, RunStatus, SamplingPolicy,
    },
    principia::{
        mass::{Exhaust, Mass, MassiveState},
        state::Velocity,
        DynamicsState, IntegratorTolerances,
    },
    qtty::{Kilograms, Kilometers, Second},
    tempoch::{Time, TT},
};

fn policy() -> SamplingPolicy {
    SamplingPolicy {
        cadence: Second::new(30.0),
        reset_side: EventSide::Right,
        finite_step: Second::new(1.0),
        tolerances: IntegratorTolerances::uniform(1e-12, 1e-9, 1e-12),
        max_steps: 100_000,
    }
}

fn circular(epoch: Time<TT>, mass: f64, dry: Option<f64>) -> MassiveState<TT, Geocentric, ICRS> {
    let radius = 7_000.0;
    let speed = (GM_EARTH.value() / radius).sqrt();
    MassiveState {
        motion: DynamicsState::new(
            epoch,
            Position::<Geocentric, ICRS, _>::new(radius, 0.0, 0.0),
            Velocity::new(0.0, speed, 0.0),
        ),
        mass: Mass::new(Kilograms::new(mass), dry.map(Kilograms::new)).unwrap(),
    }
}

fn empty_schedule() -> ManeuverSchedule<ICRS> {
    ManeuverSchedule::new(
        Vec::new(),
        Vec::new(),
        siderust::apside::sequence::Policy::Reject,
    )
    .unwrap()
}

#[test]
fn capability_checks_reject_unsupported_propagators() {
    assert!(PropagatorKind::Kepler
        .require(ManeuverClass::Impulse)
        .is_ok());
    assert!(PropagatorKind::Kepler
        .require(ManeuverClass::Finite)
        .is_err());
    assert!(PropagatorKind::Numerical
        .require(ManeuverClass::Finite)
        .is_ok());
    assert!(PropagatorKind::Dsst
        .require(ManeuverClass::Impulse)
        .is_err());
    assert!(PropagatorKind::Sgp4
        .require(ManeuverClass::Impulse)
        .is_err());
}

#[test]
fn kepler_impulse_reaches_the_vis_viva_apoapsis() {
    let start = Time::<TT>::new(0.0);
    let burn = start;
    let radius = 7_000.0;
    let speed = (GM_EARTH.value() / radius).sqrt();
    let delta = 0.2;
    let schedule = ManeuverSchedule::new(
        vec![ImpulseCommand {
            id: 1,
            priority: 0,
            epoch: burn,
            delta: Velocity::<ICRS>::new(0.0, delta, 0.0),
            engine: None,
        }],
        Vec::new(),
        siderust::apside::sequence::Policy::Reject,
    )
    .unwrap();
    let post_speed = speed + delta;
    let energy = 0.5 * post_speed * post_speed - GM_EARTH.value() / radius;
    let semi_major = -GM_EARTH.value() / (2.0 * energy);
    let apoapsis = 2.0 * semi_major - radius;
    let half_period = core::f64::consts::PI * (semi_major.powi(3) / GM_EARTH.value()).sqrt();
    let end = Time::<TT>::new(half_period);

    let trajectory = propagate_schedule(
        circular(start, 500.0, Some(400.0)),
        end,
        &schedule,
        PropagatorKind::Kepler,
        policy(),
        GM_EARTH,
    )
    .unwrap();

    assert_eq!(trajectory.status(), &RunStatus::Complete);
    let left = trajectory.state_at(burn, EventSide::Left).unwrap();
    let right = trajectory.state_at(burn, EventSide::Right).unwrap();
    assert!((left.motion.position.x().value() - right.motion.position.x().value()).abs() < 1e-12);
    assert!(
        (right.motion.velocity.y().value() - left.motion.velocity.y().value() - delta).abs()
            < 1e-12
    );
    let apo = trajectory.state_at(end, EventSide::Right).unwrap();
    let measured = apo.motion.position_norm();
    // Declared before evaluation: 1e-3 km against the vis-viva apoapsis.
    assert!(
        (measured - apoapsis).abs() < 1e-3,
        "apoapsis residual {} km",
        (measured - apoapsis).abs()
    );
    assert_eq!(trajectory.reports().len(), 1);
    assert!((trajectory.reports()[0].receipt.scalar_delta_v.value() - delta).abs() < 1e-12);
}

#[test]
fn numerical_and_kepler_impulses_agree_within_declared_tolerance() {
    let start = Time::<TT>::new(0.0);
    let burn = Time::<TT>::new(300.0);
    let end = Time::<TT>::new(900.0);
    let schedule = ManeuverSchedule::new(
        vec![ImpulseCommand {
            id: 7,
            priority: 0,
            epoch: burn,
            delta: Velocity::<ICRS>::new(0.0, 0.05, 0.0),
            engine: None,
        }],
        Vec::new(),
        siderust::apside::sequence::Policy::Reject,
    )
    .unwrap();
    let kepler = propagate_schedule(
        circular(start, 500.0, None),
        end,
        &schedule,
        PropagatorKind::Kepler,
        policy(),
        GM_EARTH,
    )
    .unwrap();
    let numerical = propagate_schedule(
        circular(start, 500.0, None),
        end,
        &schedule,
        PropagatorKind::Numerical,
        policy(),
        GM_EARTH,
    )
    .unwrap();
    let left = kepler.state_at(end, EventSide::Right).unwrap();
    let right = numerical.state_at(end, EventSide::Right).unwrap();
    let dx = left.motion.position.x().value() - right.motion.position.x().value();
    let dy = left.motion.position.y().value() - right.motion.position.y().value();
    let dz = left.motion.position.z().value() - right.motion.position.z().value();
    let residual = (dx * dx + dy * dy + dz * dz).sqrt();
    // Declared before evaluation: 1e-3 km after 900 s of two-body flight.
    assert!(residual < 1e-3, "Kepler/numerical residual {residual} km");
}

#[test]
fn finite_burns_are_rejected_outside_numerical_propagation() {
    let start = Time::<TT>::new(0.0);
    let exhaust = Exhaust::new(
        Second::new(300.0),
        siderust::qtty::MetersPerSecondSquared::new(9.80665),
    )
    .unwrap();
    let schedule = ManeuverSchedule::new(
        Vec::new(),
        vec![FiniteCommand {
            id: 2,
            start: Time::<TT>::new(10.0),
            stop: Time::<TT>::new(20.0),
            thrust: siderust::principia::finite_thrust::Thrust::new(10.0),
            direction: Direction::<ICRS>::new(0.0, 1.0, 0.0).unwrap(),
            exhaust,
        }],
        siderust::apside::sequence::Policy::Reject,
    )
    .unwrap();
    for propagator in [
        PropagatorKind::Kepler,
        PropagatorKind::Dsst,
        PropagatorKind::Sgp4,
    ] {
        match propagate_schedule(
            circular(start, 500.0, Some(400.0)),
            Time::<TT>::new(30.0),
            &schedule,
            propagator,
            policy(),
            GM_EARTH,
        ) {
            Err(siderust::mission::maneuver::ManeuverError::Unsupported { .. }) => {}
            Err(error) => panic!("unexpected error: {error}"),
            Ok(_) => panic!("unsupported propagator accepted a finite burn"),
        }
    }
}

#[test]
fn finite_burn_mass_matches_the_constant_flow_rocket_equation() {
    let start = Time::<TT>::new(0.0);
    let exhaust = Exhaust::new(
        Second::new(300.0),
        siderust::qtty::MetersPerSecondSquared::new(9.80665),
    )
    .unwrap();
    let thrust = 20.0;
    let duration = 10.0;
    let schedule = ManeuverSchedule::new(
        Vec::new(),
        vec![FiniteCommand {
            id: 3,
            start: Time::<TT>::new(5.0),
            stop: Time::<TT>::new(5.0 + duration),
            thrust: siderust::principia::finite_thrust::Thrust::new(thrust),
            direction: Direction::<ICRS>::new(0.0, 1.0, 0.0).unwrap(),
            exhaust,
        }],
        siderust::apside::sequence::Policy::Reject,
    )
    .unwrap();
    let trajectory = propagate_schedule(
        circular(start, 500.0, Some(400.0)),
        Time::<TT>::new(20.0),
        &schedule,
        PropagatorKind::Numerical,
        policy(),
        GM_EARTH,
    )
    .unwrap();
    assert_eq!(trajectory.status(), &RunStatus::Complete);
    let expected_flow = thrust / exhaust.speed().value();
    let expected_mass = 500.0 - expected_flow * duration;
    let measured = trajectory
        .state_at(Time::<TT>::new(15.0), EventSide::Right)
        .unwrap()
        .mass
        .total()
        .value();
    // Declared before evaluation: 1e-9 kg for constant thrust and Isp.
    assert!(
        (measured - expected_mass).abs() < 1e-9,
        "mass residual {} kg",
        (measured - expected_mass).abs()
    );
}

#[test]
fn dry_mass_impulse_keeps_the_committed_coast() {
    let start = Time::<TT>::new(0.0);
    let burn = Time::<TT>::new(120.0);
    let exhaust = Exhaust::new(
        Second::new(300.0),
        siderust::qtty::MetersPerSecondSquared::new(9.80665),
    )
    .unwrap();
    let schedule = ManeuverSchedule::new(
        vec![ImpulseCommand {
            id: 9,
            priority: 0,
            epoch: burn,
            delta: Velocity::<ICRS>::new(0.0, 0.1, 0.0),
            engine: Some(exhaust),
        }],
        Vec::new(),
        siderust::apside::sequence::Policy::Reject,
    )
    .unwrap();
    let trajectory = propagate_schedule(
        circular(start, 400.0, Some(400.0)),
        Time::<TT>::new(240.0),
        &schedule,
        PropagatorKind::Kepler,
        policy(),
        GM_EARTH,
    )
    .unwrap();
    assert_eq!(
        trajectory.status(),
        &RunStatus::Partial {
            failed_id: Some(9),
            reason: "impulse reset failed",
        }
    );
    assert_eq!(trajectory.end(), burn);
    assert!(trajectory.reports().is_empty());
}

#[test]
fn event_windows_split_before_at_and_after_an_impulse() {
    let start = Time::<TT>::new(0.0);
    let burn = Time::<TT>::new(600.0);
    let end = Time::<TT>::new(1_200.0);
    let schedule = ManeuverSchedule::new(
        vec![ImpulseCommand {
            id: 4,
            priority: 0,
            epoch: burn,
            delta: Velocity::<ICRS>::new(0.0, 0.15, 0.0),
            engine: None,
        }],
        Vec::new(),
        siderust::apside::sequence::Policy::Reject,
    )
    .unwrap();
    let trajectory = propagate_schedule(
        circular(start, 500.0, None),
        end,
        &schedule,
        PropagatorKind::Kepler,
        policy(),
        GM_EARTH,
    )
    .unwrap();
    let windows = continuous_windows(
        &trajectory,
        start.to::<siderust::JD>(),
        end.to::<siderust::JD>(),
    )
    .unwrap();
    assert_eq!(windows.len(), 2);

    let segments = trajectory.continuous_segments();
    assert_eq!(segments.len(), 2);
    let before = segments[0]
        .position_at(Time::<TT>::new(300.0).to::<siderust::JD>())
        .unwrap();
    let at_left = segments[0].position_at(burn.to::<siderust::JD>()).unwrap();
    let at_right = segments[1].position_at(burn.to::<siderust::JD>()).unwrap();
    let after = segments[1]
        .position_at(Time::<TT>::new(900.0).to::<siderust::JD>())
        .unwrap();
    assert!(before.distance().value() > 6_900.0);
    assert!((at_left.x().value() - at_right.x().value()).abs() < 1e-9);
    assert!(after.distance().value() > at_right.distance().value());

    // A radius threshold crossed only after the burn is invisible on the
    // incoming arc and reachable on the outgoing arc.
    let threshold = Kilometers::new(7_050.0);
    let incoming_max = trajectory
        .samples()
        .iter()
        .filter(|sample| {
            sample.epoch <= burn && sample.side == EventSide::Left || sample.epoch < burn
        })
        .map(|sample| sample.state.motion.position_norm())
        .fold(0.0, f64::max);
    let outgoing = trajectory
        .state_at(end, EventSide::Right)
        .unwrap()
        .motion
        .position_norm();
    assert!(incoming_max < threshold.value());
    assert!(outgoing > threshold.value());
}

#[test]
fn empty_schedule_still_samples_the_coast() {
    let trajectory = propagate_schedule(
        circular(Time::<TT>::new(0.0), 500.0, None),
        Time::<TT>::new(90.0),
        &empty_schedule(),
        PropagatorKind::Kepler,
        policy(),
        GM_EARTH,
    )
    .unwrap();
    assert_eq!(trajectory.status(), &RunStatus::Complete);
    assert!(trajectory.samples().len() >= 3);
}
