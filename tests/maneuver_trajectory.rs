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
    mission::maneuver::{
        propagate_schedule, FiniteCommand, ImpulseCommand, ManeuverClass, ManeuverError,
        ManeuverSchedule, PropagatorKind, RunStatus, SamplingPolicy, StopCause,
    },
    principia::{
        mass::{Exhaust, Mass, MassiveState},
        state::Velocity,
        DynamicsState, IntegratorTolerances,
    },
    qtty::{Kilograms, Kilometers, Second},
    tempoch::{Time, TT},
    time::Interval,
    trajectory::{
        EventSide, FiniteTrajectory, GeocentricTrajectory, PiecewiseTrajectory, StateTrajectory,
    },
    MJD,
};

fn policy() -> SamplingPolicy {
    SamplingPolicy::new(
        Second::new(30.0),
        Second::new(1.0),
        IntegratorTolerances::uniform(1e-12, 1e-9, 1e-12),
        100_000,
        EventSide::Right,
    )
    .unwrap()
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
        vec![ImpulseCommand::new(
            1,
            burn,
            Velocity::<ICRS>::new(0.0, delta, 0.0),
        )],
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

    assert!(trajectory.status().is_complete());
    let left = trajectory.state_on(burn, EventSide::Left).unwrap();
    let right = trajectory.state_on(burn, EventSide::Right).unwrap();
    assert!((left.position.x().value() - right.position.x().value()).abs() < 1e-12);
    assert!((right.velocity.y().value() - left.velocity.y().value() - delta).abs() < 1e-12);
    let apo = trajectory.state_on(end, EventSide::Right).unwrap();
    let measured = apo.position_norm();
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
        vec![ImpulseCommand::new(
            7,
            burn,
            Velocity::<ICRS>::new(0.0, 0.05, 0.0),
        )],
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
    let left = kepler.state_on(end, EventSide::Right).unwrap();
    let right = numerical.state_on(end, EventSide::Right).unwrap();
    let dx = left.position.x().value() - right.position.x().value();
    let dy = left.position.y().value() - right.position.y().value();
    let dz = left.position.z().value() - right.position.z().value();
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
        vec![FiniteCommand::new(
            2,
            Time::<TT>::new(10.0),
            Time::<TT>::new(20.0),
            siderust::principia::finite_thrust::Thrust::new(10.0),
            Direction::<ICRS>::new(0.0, 1.0, 0.0).unwrap(),
            exhaust,
        )],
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
            Err(ManeuverError::Unsupported { .. }) => {}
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
        vec![FiniteCommand::new(
            3,
            Time::<TT>::new(5.0),
            Time::<TT>::new(5.0 + duration),
            siderust::principia::finite_thrust::Thrust::new(thrust),
            Direction::<ICRS>::new(0.0, 1.0, 0.0).unwrap(),
            exhaust,
        )],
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
    assert!(trajectory.status().is_complete());
    let expected_flow = thrust / exhaust.speed().value();
    let expected_mass = 500.0 - expected_flow * duration;
    let measured = trajectory
        .massive_state_on(Time::<TT>::new(15.0), EventSide::Right)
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
        vec![
            ImpulseCommand::new(9, burn, Velocity::<ICRS>::new(0.0, 0.1, 0.0)).with_engine(exhaust),
        ],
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
    assert!(matches!(
        trajectory.status(),
        RunStatus::Partial {
            failed_id: Some(9),
            cause: StopCause::Failed(ManeuverError::Impulse(_)),
        }
    ));
    assert_eq!(trajectory.validity().end(), burn);
    assert!(trajectory.reports().is_empty());
}

#[test]
fn event_windows_split_before_at_and_after_an_impulse() {
    let start = Time::<TT>::new(0.0);
    let burn = Time::<TT>::new(600.0);
    let end = Time::<TT>::new(1_200.0);
    let schedule = ManeuverSchedule::new(
        vec![ImpulseCommand::new(
            4,
            burn,
            Velocity::<ICRS>::new(0.0, 0.15, 0.0),
        )],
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
    let segments = trajectory.segments();
    assert_eq!(segments.len(), 2);
    let query = Interval::new(start.to::<MJD>(), end.to::<MJD>());
    let windows: Vec<_> = segments
        .iter()
        .filter_map(|segment| segment.clip(query))
        .collect();
    assert_eq!(windows.len(), 2);
    assert_eq!(windows[0].start(), query.start());
    assert_eq!(windows[1].end(), query.end());

    let before = segments[0].position_at(Time::<TT>::new(300.0)).unwrap();
    let at_left = segments[0].position_at(burn).unwrap();
    let at_right = segments[1].position_at(burn).unwrap();
    let after = segments[1].position_at(Time::<TT>::new(900.0)).unwrap();
    // Neither arc can be sampled across the impulse.
    assert!(segments[0].position_at(Time::<TT>::new(900.0)).is_err());
    assert!(segments[1].position_at(Time::<TT>::new(300.0)).is_err());
    // The velocity jump belongs to the arc, not to the caller's choice.
    let jump = segments[1].state_at(burn).unwrap().velocity.y().value()
        - segments[0].state_at(burn).unwrap().velocity.y().value();
    assert!((jump - 0.15).abs() < 1e-12);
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
    let outgoing = trajectory.state_at(end).unwrap().position_norm();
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
    assert!(trajectory.status().is_complete());
    assert!(trajectory.samples().len() >= 3);
}
