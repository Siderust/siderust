// SPDX-License-Identifier: AGPL-3.0-only

//! Public attitude trajectories: prescribed versus dynamic samples,
//! orientation-only versus rotational content, switching sides, sensor
//! coverage, communication links and force direction.

use siderust::{
    affn::{
        cartesian::{Direction, Position},
        frames::ICRS,
        transform::BasisChange,
        DeriveReferenceFrame, Rotation3,
    },
    apside::{
        alignment::{Law, Pair as TrackingAxes},
        impulsive::Trigger,
        sequence::Policy,
        switching::{Mode, Program, Switch},
    },
    astro::dynamics::GM_EARTH,
    coordinates::centers::Geocentric,
    mission::{
        attitude::{
            communication_coverage, content_of, diagnose, force_direction, propagate_coupled,
            propagate_prescribed_orbit, propagate_rigid_body, require_rotational,
            rotational_invariants, sensor_coverage, two_body_loads, AttitudeContent, AttitudeError,
            AttitudeHandle, AttitudeKind, AttitudeSample, AttitudeTrajectory, IntegrationPolicy,
            PrescribedTrajectory, SwitchingTrajectory,
        },
        geometry::CircularFov,
        maneuver::{
            propagate_schedule, ImpulseCommand, ManeuverSchedule, PropagatorKind, SamplingPolicy,
        },
    },
    principia::{
        attitude::{Provider, Rate, State},
        coupled::Vehicle,
        force::Force,
        mass::{Mass, MassiveState},
        models::TwoBody,
        pointing::{align, Alignment, Fixed, Pair},
        rigid::{Inertia, Moment},
        state::Velocity,
        surface::{Torque, Wrench},
        DynamicsState, IntegratorTolerances,
    },
    qtty::{Kilograms, Radians, Seconds},
    tempoch::{Time, TT},
    trajectory::{
        EventSide, FiniteTrajectory, KeplerTrajectory, PiecewiseTrajectory, StateTrajectory,
        Validity,
    },
};

#[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
struct Bus;

type Motion = DynamicsState<TT, Geocentric, ICRS>;

fn epoch(seconds: f64) -> Time<TT> {
    Time::<TT>::new(seconds)
}

fn identity() -> BasisChange<Bus, ICRS> {
    BasisChange::new(
        Rotation3::try_from_matrix([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]).unwrap(),
    )
}

fn quarter_turn() -> BasisChange<Bus, ICRS> {
    BasisChange::new(
        Rotation3::try_from_matrix([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]]).unwrap(),
    )
}

fn leo(at: Time<TT>) -> Motion {
    Motion::new(
        at,
        Position::new(7_000.0, 0.0, 0.0),
        siderust::principia::state::Velocity::new(0.0, 7.5, 0.0),
    )
}

fn policy() -> IntegrationPolicy {
    IntegrationPolicy::new(Seconds::new(0.05), 10_000).unwrap()
}

fn inertia() -> Inertia<Bus> {
    Inertia::principal([Moment::new(10.0), Moment::new(20.0), Moment::new(30.0)]).unwrap()
}

fn rest_state(at: Time<TT>, map: BasisChange<Bus, ICRS>) -> State<Bus, ICRS, TT> {
    State::new(
        at,
        map,
        Some(Rate::<Bus>::new(0.0, 0.0, 0.0)),
        Some(siderust::principia::attitude::AngularAcceleration::new(
            0.0, 0.0, 0.0,
        )),
    )
    .unwrap()
}

fn spinning_state(at: Time<TT>) -> State<Bus, ICRS, TT> {
    State::new(at, identity(), Some(Rate::<Bus>::new(0.1, 0.0, 0.0)), None).unwrap()
}

#[test]
fn prescribed_and_dynamic_samples_keep_distinct_content() {
    let start = epoch(0.0);
    let validity = Validity::new(start, epoch(10.0)).unwrap();
    let fixed = Fixed::<Bus, ICRS>(identity());
    let prescribed = PrescribedTrajectory::new(&fixed, validity);
    let sample = prescribed.attitude_at(start, EventSide::Right).unwrap();
    assert_eq!(sample.kind(), AttitudeKind::Prescribed);
    assert_eq!(sample.content(), AttitudeContent::Rotational);
    assert!(require_rotational(sample.state()).is_ok());

    let orientation_only = align(
        start,
        Pair(
            Direction::<Bus>::new(1.0, 0.0, 0.0).unwrap(),
            Direction::<Bus>::new(0.0, 1.0, 0.0).unwrap(),
        ),
        Pair(
            Direction::<ICRS>::new(1.0, 0.0, 0.0).unwrap(),
            Direction::<ICRS>::new(0.0, 1.0, 0.0).unwrap(),
        ),
        Alignment::Projected,
    )
    .unwrap();
    assert_eq!(
        content_of(&orientation_only),
        AttitudeContent::OrientationOnly
    );
    assert!(require_rotational(&orientation_only).is_err());

    let diagnostics = diagnose(&sample).unwrap();
    let norm: f64 = diagnostics
        .quaternion
        .components()
        .iter()
        .map(|q| q * q)
        .sum();
    assert!((norm.sqrt() - 1.0).abs() < 1e-12);
    assert!(prescribed
        .attitude_at(epoch(11.0), EventSide::Right)
        .is_err());
}

#[test]
fn switching_requires_an_event_side_at_the_jump() {
    let switch_epoch = epoch(5.0);
    let initial = Mode::Hold(identity());
    let incoming = leo(switch_epoch);
    let switches = [Switch {
        incoming,
        trigger: Trigger::Date(switch_epoch),
        priority: 0,
        target: Mode::Hold(quarter_turn()),
        turn: None,
    }];
    let program = Program::new(&initial, (), &switches, Policy::Reject).unwrap();
    let trajectory = leo(switch_epoch);
    let switched = SwitchingTrajectory::new(
        &program,
        &trajectory,
        Validity::new(switch_epoch, switch_epoch).unwrap(),
        EventSide::Right,
    );
    let left = switched.attitude_at(switch_epoch, EventSide::Left).unwrap();
    let right = switched
        .attitude_at(switch_epoch, EventSide::Right)
        .unwrap();
    let left_x = left
        .state()
        .basis()
        .apply_direction(Direction::<Bus>::new(1.0, 0.0, 0.0).unwrap());
    let right_x = right
        .state()
        .basis()
        .apply_direction(Direction::<Bus>::new(1.0, 0.0, 0.0).unwrap());
    assert!((left_x.as_array()[0] - 1.0).abs() < 1e-12);
    assert!((right_x.as_array()[1] - 1.0).abs() < 1e-12);
}

#[test]
fn track_mode_uses_matching_sides_of_an_orbital_impulse() {
    let at = epoch(5.0);
    let schedule = ManeuverSchedule::new(
        vec![ImpulseCommand::new(
            1,
            at,
            Velocity::<ICRS>::new(0.0, 0.0, 1.0),
        )],
        Vec::new(),
        Policy::Reject,
    )
    .unwrap();
    let policy = SamplingPolicy::new(
        Seconds::new(5.0),
        Seconds::new(1.0),
        IntegratorTolerances::uniform(1e-12, 1e-9, 1e-12),
        100,
        EventSide::Right,
    )
    .unwrap();
    let orbit = propagate_schedule(
        MassiveState {
            motion: leo(epoch(0.0)),
            mass: Mass::new(Kilograms::new(100.0), None).unwrap(),
        },
        epoch(10.0),
        &schedule,
        PropagatorKind::Kepler,
        policy,
        GM_EARTH,
    )
    .unwrap();
    let body_x = Direction::<Bus>::new(1.0, 0.0, 0.0).unwrap();
    let body_y = Direction::<Bus>::new(0.0, 1.0, 0.0).unwrap();
    let initial = Mode::Track(Law::Velocity, TrackingAxes(body_x, body_y));
    let incoming = orbit.state_on(at, EventSide::Left).unwrap();
    let outgoing = orbit.state_on(at, EventSide::Right).unwrap();
    let switches = [Switch {
        incoming,
        trigger: Trigger::Date(at),
        priority: 0,
        target: Mode::Track(Law::Velocity, TrackingAxes(body_x, body_y)),
        turn: None,
    }];
    let program = Program::new(&initial, (), &switches, Policy::Reject).unwrap();
    let switched = SwitchingTrajectory::new(&program, &orbit, orbit.validity(), EventSide::Right);
    let arcs = switched.segments();
    assert_eq!(arcs.len(), 2);
    let incoming_sample: AttitudeSample<Bus, ICRS, TT> =
        siderust::trajectory::Trajectory::evaluate(&arcs[0], at).unwrap();
    let outgoing_sample: AttitudeSample<Bus, ICRS, TT> =
        siderust::trajectory::Trajectory::evaluate(&arcs[1], at).unwrap();
    assert_eq!(incoming_sample.side(), EventSide::Left);
    assert_eq!(outgoing_sample.side(), EventSide::Right);
    let fov = CircularFov::new(Radians::new(0.05)).unwrap();
    for (side, expected) in [(EventSide::Left, incoming), (EventSide::Right, outgoing)] {
        let sample = switched.attitude_at(at, side).unwrap();
        let coverage = sensor_coverage(fov, body_x, at, &sample).unwrap();
        let direction =
            Direction::<ICRS>::from_array(expected.velocity.as_array().map(|v| v.value())).unwrap();
        assert!(coverage.contains(direction).unwrap());
    }
}

#[test]
fn prescribed_orbit_splits_steps_at_attitude_switches() {
    let motion = leo(epoch(0.0));
    let switch = epoch(0.6);
    let finish = epoch(2.0);
    let reference = KeplerTrajectory::new(motion, GM_EARTH).unwrap();
    let initial = Mode::Hold(identity());
    let switches = [Switch {
        incoming: reference.state_at(switch).unwrap(),
        trigger: Trigger::Date(switch),
        priority: 0,
        target: Mode::Hold(quarter_turn()),
        turn: None,
    }];
    let program = Program::new(&initial, (), &switches, Policy::Reject).unwrap();
    let law = SwitchingTrajectory::new(
        &program,
        reference,
        Validity::new(motion.epoch, finish).unwrap(),
        EventSide::Right,
    );
    let law: std::sync::Arc<dyn AttitudeTrajectory<Bus, ICRS, TT>> = std::sync::Arc::new(law);
    let propagated = propagate_prescribed_orbit(
        &motion,
        finish,
        Mass::new(Kilograms::new(100.0), None).unwrap(),
        AttitudeHandle::new(law),
        IntegrationPolicy::new(Seconds::new(1.0), 3).unwrap(),
        |_, _| {
            Ok(siderust::principia::coupled::Loads {
                acceleration: siderust::principia::state::Acceleration::new(0.0, 0.0, 0.0),
                body: Wrench {
                    force: Force::new(100.0, 0.0, 0.0),
                    torque: Torque::new(0.0, 0.0, 0.0),
                },
            })
        },
    )
    .unwrap();
    assert_eq!(propagated.boundaries(), [switch]);
    assert_eq!(propagated.segments().len(), 2);
    assert_eq!(propagated.attitude_boundaries(), [switch]);
    use siderust::trajectory::Trajectory;
    let attitude: &dyn Trajectory<AttitudeSample<Bus, ICRS, TT>, Error = AttitudeError> =
        &propagated;
    assert_eq!(attitude.sample_boundaries(), [switch]);
    assert_eq!(
        attitude
            .evaluate_on(switch, EventSide::Left)
            .unwrap()
            .side(),
        EventSide::Left
    );
    let sample: siderust::mission::attitude::CoupledSample<Bus> =
        propagated.evaluate(switch).unwrap();
    assert_eq!(sample.attitude().side(), EventSide::Right);
    assert_eq!(sample.motion().epoch, switch);
    let axis = Direction::<Bus>::new(1.0, 0.0, 0.0).unwrap();
    let left = propagated.attitude_at(switch, EventSide::Left).unwrap();
    let right = propagated.attitude_at(switch, EventSide::Right).unwrap();
    assert!(left.state().basis().apply_direction(axis).as_array()[0] > 0.999);
    assert!(right.state().basis().apply_direction(axis).as_array()[1] > 0.999);

    // 100 N on 100 kg gives 0.001 km/s² in successive x and y holds.
    let final_state = propagated.state_at(finish).unwrap();
    assert!((final_state.velocity.x().value() - 0.0006).abs() < 1.0e-12);
    assert!((final_state.velocity.y().value() - 7.5014).abs() < 1.0e-12);
}

#[test]
fn sensor_link_and_force_follow_the_shared_provider() {
    let at = epoch(0.0);
    let identity_law = Fixed::<Bus, ICRS>(identity());
    let turned_law = Fixed::<Bus, ICRS>(quarter_turn());
    let fov = CircularFov::new(Radians::new(0.2)).unwrap();
    let mounting = Direction::<Bus>::new(1.0, 0.0, 0.0).unwrap();

    let identity_cone = sensor_coverage(fov, mounting, at, &identity_law).unwrap();
    let shared: Box<dyn Provider<Bus, ICRS, TT>> = Box::new(turned_law);
    let turned_cone = sensor_coverage(fov, mounting, at, shared.as_ref()).unwrap();
    let inertial_x = Direction::<ICRS>::new(1.0, 0.0, 0.0).unwrap();
    let inertial_y = Direction::<ICRS>::new(0.0, 1.0, 0.0).unwrap();
    assert!(identity_cone.contains(inertial_x).unwrap());
    assert!(!identity_cone.contains(inertial_y).unwrap());
    assert!(turned_cone.contains(inertial_y).unwrap());
    assert!(!turned_cone.contains(inertial_x).unwrap());

    let spacecraft = Position::<Geocentric, ICRS, _>::new(7_000.0, 0.0, 0.0);
    let target = Position::<Geocentric, ICRS, _>::new(8_000.0, 0.0, 0.0);
    let identity_link =
        communication_coverage(fov, mounting, at, &identity_law, spacecraft, target).unwrap();
    let turned_link =
        communication_coverage(fov, mounting, at, shared.as_ref(), spacecraft, target).unwrap();
    assert!(identity_link.covered);
    assert!(!turned_link.covered);

    let body_force = Force::<Bus>::new(2.0, 0.0, 0.0);
    let identity_state = identity_law.sample(at).unwrap();
    let turned_state = shared.sample(at).unwrap();
    let identity_dir = force_direction(&identity_state, body_force).unwrap();
    let turned_dir = force_direction(&turned_state, body_force).unwrap();
    assert!((identity_dir.as_array()[0] - 1.0).abs() < 1e-12);
    assert!((turned_dir.as_array()[1] - 1.0).abs() < 1e-12);
}

#[test]
fn torque_free_principal_spin_conserves_invariants() {
    let start = spinning_state(epoch(0.0));
    let initial = rotational_invariants(&start, &inertia()).unwrap();
    let trajectory = propagate_rigid_body(&start, epoch(1.0), inertia(), policy(), |_| {
        Ok(Torque::<Bus>::new(0.0, 0.0, 0.0))
    })
    .unwrap();
    let sample = trajectory
        .attitude_at(epoch(1.0), EventSide::Right)
        .unwrap();
    assert_eq!(sample.kind(), AttitudeKind::Dynamic);
    assert_eq!(sample.content(), AttitudeContent::Rotational);
    let rate = sample.state().rate().unwrap().as_array().map(|c| c.value());
    assert!((rate[0] - 0.1).abs() < 1e-9);
    assert!(rate[1].abs() < 1e-9);
    assert!(rate[2].abs() < 1e-9);
    let final_invariants = rotational_invariants(sample.state(), &inertia()).unwrap();
    assert!(
        (final_invariants.kinetic_energy - initial.kinetic_energy)
            .value()
            .abs()
            < 1e-9
    );
    for (left, right) in initial
        .angular_momentum
        .as_array()
        .iter()
        .zip(final_invariants.angular_momentum.as_array())
    {
        assert!((left.value() - right.value()).abs() < 1e-9);
    }
    let interior = trajectory
        .attitude_at(epoch(0.37), EventSide::Left)
        .unwrap();
    assert_eq!(interior.state().epoch(), epoch(0.37));
}

#[test]
fn orientation_only_state_cannot_start_rigid_propagation() {
    let orientation_only = State::<Bus, ICRS, TT>::new(epoch(0.0), identity(), None, None).unwrap();
    let error = propagate_rigid_body(&orientation_only, epoch(1.0), inertia(), policy(), |_| {
        Ok(Torque::<Bus>::new(0.0, 0.0, 0.0))
    });
    assert!(error.is_err());
}

#[test]
fn coupled_and_prescribed_orbits_share_two_body_loads() {
    let start = epoch(0.0);
    let motion = leo(start);
    let attitude = rest_state(start, identity());
    let mass = Mass::new(Kilograms::new(500.0), None).unwrap();
    let vehicle = Vehicle {
        mass,
        inertia: inertia(),
    };
    let gravity = TwoBody::new(GM_EARTH);
    let coupled = propagate_coupled(
        &motion,
        &attitude,
        epoch(1.0),
        vehicle,
        policy(),
        |state, _| two_body_loads(&gravity, state, Wrench::<Bus>::zero()),
    )
    .unwrap();
    let law = Fixed::<Bus, ICRS>(identity());
    let prescribed = propagate_prescribed_orbit(
        &motion,
        epoch(1.0),
        mass,
        PrescribedTrajectory::new(&law, Validity::new(motion.epoch, epoch(1.0)).unwrap()),
        policy(),
        |state, _| two_body_loads(&gravity, state, Wrench::<Bus>::zero()),
    )
    .unwrap();
    let coupled_sample = coupled.sample_at(epoch(1.0), EventSide::Right).unwrap();
    let prescribed_sample = prescribed.sample_at(epoch(1.0), EventSide::Right).unwrap();
    assert_eq!(coupled_sample.attitude().kind(), AttitudeKind::Dynamic);
    assert_eq!(
        prescribed_sample.attitude().kind(),
        AttitudeKind::Prescribed
    );
    let coupled_position = coupled_sample.motion().position;
    let prescribed_position = prescribed_sample.motion().position;
    let residual = ((coupled_position.x().value() - prescribed_position.x().value()).powi(2)
        + (coupled_position.y().value() - prescribed_position.y().value()).powi(2)
        + (coupled_position.z().value() - prescribed_position.z().value()).powi(2))
    .sqrt();
    assert!(residual < 1e-9);
    assert!(coupled.sample_at(epoch(0.4), EventSide::Left).is_ok());
}

#[test]
fn rejects_stale_outgoing_attitude_at_the_final_epoch() {
    struct StaleAtEnd(Validity<TT>);

    impl Provider<Bus, ICRS, TT> for StaleAtEnd {
        fn sample(
            &self,
            at: Time<TT>,
        ) -> Result<State<Bus, ICRS, TT>, siderust::principia::PrincipiaError> {
            Ok(rest_state(at, identity()))
        }
    }

    impl FiniteTrajectory for StaleAtEnd {
        fn validity(&self) -> Validity<TT> {
            self.0
        }
    }

    impl siderust::trajectory::Trajectory<AttitudeSample<Bus, ICRS, TT>> for StaleAtEnd {
        type Error = AttitudeError;
        fn evaluate(&self, at: Time<TT>) -> Result<AttitudeSample<Bus, ICRS, TT>, Self::Error> {
            self.evaluate_on(at, EventSide::Right)
        }

        fn sample_boundaries(&self) -> Vec<Time<TT>> {
            vec![self.0.end()]
        }

        fn evaluate_on(
            &self,
            at: Time<TT>,
            side: EventSide,
        ) -> Result<AttitudeSample<Bus, ICRS, TT>, AttitudeError> {
            let actual_epoch = if at == self.0.end() && side == EventSide::Right {
                at - Seconds::new(0.25)
            } else {
                at
            };
            AttitudeSample::new(AttitudeKind::Prescribed, side, &self.sample(actual_epoch)?)
        }
    }

    let motion = leo(epoch(0.0));
    let end = epoch(2.0);
    let law = StaleAtEnd(Validity::new(motion.epoch, end).unwrap());
    let result = propagate_prescribed_orbit(
        &motion,
        end,
        Mass::new(Kilograms::new(100.0), None).unwrap(),
        AttitudeHandle::new(&law),
        policy(),
        |state, _| {
            two_body_loads(
                &TwoBody::new(GM_EARTH),
                state,
                Wrench {
                    force: Force::new(0.0, 0.0, 0.0),
                    torque: Torque::new(0.0, 0.0, 0.0),
                },
            )
        },
    );
    assert!(
        matches!(result, Err(AttitudeError::EpochMismatch { offset }) if offset == Seconds::new(-0.25))
    );
}
