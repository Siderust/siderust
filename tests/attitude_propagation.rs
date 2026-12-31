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
            rotational_invariants, sensor_coverage, two_body_loads, AttitudeContent, AttitudeKind,
            AttitudeTrajectory, IntegrationPolicy, PrescribedTrajectory, SwitchingTrajectory,
        },
        geometry::CircularFov,
    },
    principia::{
        attitude::{Provider, Rate, State},
        coupled::Vehicle,
        force::Force,
        mass::Mass,
        models::TwoBody,
        pointing::{align, Alignment, Fixed, Pair},
        rigid::{Inertia, Moment},
        surface::{Torque, Wrench},
        DynamicsState,
    },
    qtty::{Kilograms, Radians, Seconds},
    tempoch::{Time, TT},
    trajectory::{EventSide, Validity},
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
fn sensor_link_and_force_follow_the_shared_provider() {
    let at = epoch(0.0);
    let identity_law = Fixed::<Bus, ICRS>(identity());
    let turned_law = Fixed::<Bus, ICRS>(quarter_turn());
    let fov = CircularFov::new(Radians::new(0.2)).unwrap();
    let mounting = Direction::<Bus>::new(1.0, 0.0, 0.0).unwrap();

    let identity_cone = sensor_coverage(fov, mounting, at, &identity_law).unwrap();
    let turned_cone = sensor_coverage(fov, mounting, at, &turned_law).unwrap();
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
        communication_coverage(fov, mounting, at, &turned_law, spacecraft, target).unwrap();
    assert!(identity_link.covered);
    assert!(!turned_link.covered);

    let body_force = Force::<Bus>::new(2.0, 0.0, 0.0);
    let identity_state = identity_law.sample(at).unwrap();
    let turned_state = turned_law.sample(at).unwrap();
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
    let prescribed = propagate_prescribed_orbit(
        &motion,
        epoch(1.0),
        mass,
        Fixed::<Bus, ICRS>(identity()),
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
