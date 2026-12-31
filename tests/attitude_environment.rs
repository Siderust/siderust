// SPDX-License-Identifier: AGPL-3.0-only

//! Attitude-dependent environment loads from explicit providers.

use siderust::{
    affn::{
        cartesian::{Direction, Position, Vector},
        frames::ICRS,
        transform::BasisChange,
        DeriveReferenceFrame, Rotation3,
    },
    astro::dynamics::{
        density::ConstantDensity,
        forces::{NoEclipse, AU_IN_KM, OMEGA_EARTH_RAD_S, P0},
        gravity::GravityFieldProvider,
        gravity::TwoBodyEarth,
        AltitudeModel, AtmosphereRotation, DynamicsError, ProviderKind,
    },
    astro::eop::NullEop,
    coordinates::centers::Geocentric,
    ephemeris::Vsop87Ephemeris,
    mission::environment::{
        atmosphere_density, dipole_field, drag_incident, drag_wrench, gravity_acceleration,
        gravity_gradient_torque, magnetic_torque, propulsion, radiation_incident, radiation_wrench,
        EarthRotation, EarthTiltedDipole, EnvironmentError, EnvironmentInputs, GravityFrame,
        MagneticFieldProvider,
    },
    principia::{
        attitude::State,
        disturbance::Dipole,
        environment::Projected,
        finite_thrust::Segment,
        mass::{Exhaust, Mass},
        models::AccelerationModel,
        pointing::Fixed,
        rigid::Inertia,
        surface::{Arm, Surface, Visibility},
        thrusters::Mount,
        DynamicsState,
    },
    qtty::{
        unit::{Kilogram, Kilometer, Meter},
        DragCoefficient, KilogramsPerCubicMeter, Kilometers, MetersPerSecondSquared, Pascals,
        Quantity, Seconds, SquareMeters, SrpCoefficient,
    },
    tempoch::{Time, TT},
    trajectory::GeocentricTrajectory,
};

#[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
struct Bus;

type Motion = DynamicsState<TT, Geocentric, ICRS>;

fn epoch() -> Time<TT> {
    Time::<TT>::new(0.0)
}

fn leo() -> Motion {
    Motion::new(
        epoch(),
        Position::new(7_000.0, 0.0, 0.0),
        siderust::principia::state::Velocity::new(0.0, 7.5, 0.0),
    )
}

struct FixedPosition(Position<Geocentric, ICRS, Kilometer>);

impl GeocentricTrajectory for FixedPosition {
    type Frame = ICRS;
    type Error = core::convert::Infallible;

    fn position_at(
        &self,
        _: Time<TT>,
    ) -> Result<Position<Geocentric, ICRS, Kilometer>, Self::Error> {
        Ok(self.0)
    }
}

fn identity() -> Fixed<Bus, ICRS> {
    Fixed(BasisChange::new(
        Rotation3::try_from_matrix([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]).unwrap(),
    ))
}

fn quarter_turn() -> Fixed<Bus, ICRS> {
    Fixed(BasisChange::new(
        Rotation3::try_from_matrix([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]]).unwrap(),
    ))
}

fn inputs<'a>(
    atmosphere: &'a ConstantDensity,
    gravity: &'a TwoBodyEarth,
    magnetic: &'a EarthTiltedDipole<'a>,
    ephemeris: &'a Vsop87Ephemeris,
) -> EnvironmentInputs<'a> {
    EnvironmentInputs::new(
        AltitudeModel::Spherical {
            radius: Kilometers::new(6_378.137),
        },
        AtmosphereRotation::Corotating {
            omega: OMEGA_EARTH_RAD_S,
        },
        GravityFrame::InertialZonal,
        EarthRotation::DeltaT,
        P0,
        Kilometers::new(AU_IN_KM),
    )
    .with_atmosphere(atmosphere)
    .with_gravity(gravity)
    .with_magnetic(magnetic)
    .with_ephemeris(ephemeris)
}

fn panel(normal: Direction<Bus>, arm_y: f64) -> (Surface<Bus>, Visibility) {
    (
        Surface::new(
            SquareMeters::new(2.0),
            Some(normal),
            Arm::new(Vector::new(0.0, arm_y, 0.0)).unwrap(),
        )
        .unwrap(),
        Visibility::Visible,
    )
}

#[test]
fn missing_atmosphere_is_rejected() {
    let state = leo();
    let inputs = EnvironmentInputs::new(
        AltitudeModel::Wgs84Identity,
        AtmosphereRotation::Inertial,
        GravityFrame::InertialZonal,
        EarthRotation::DeltaT,
        P0,
        Kilometers::new(AU_IN_KM),
    );
    let err = atmosphere_density(&state, &inputs).unwrap_err();
    assert!(matches!(
        err,
        EnvironmentError::Dynamics(DynamicsError::MissingProvider(ProviderKind::Atmosphere))
    ));
    let err = drag_wrench(
        &state,
        &identity(),
        epoch(),
        &inputs,
        DragCoefficient::new(2.2),
        &[],
    )
    .unwrap_err();
    assert!(matches!(
        err,
        EnvironmentError::Dynamics(DynamicsError::MissingProvider(ProviderKind::Atmosphere))
    ));
}

#[test]
#[cfg(feature = "dsst")]
fn dsst_reconstruction_and_extracted_state_give_same_pointwise_drag_load() {
    use siderust::apside::{conversion::Tolerance, dsst::Integration};
    use siderust::astro::dsst::{DsstTrajectory, DsstTrajectoryPolicy};
    use siderust::qtty::Radians;
    use siderust::trajectory::StateTrajectory;

    let tolerance = Tolerance {
        axis: Kilometers::new(1.0e-8),
        eccentricity: 1.0e-12,
        inclination: 1.0e-12,
        longitude: Radians::new(1.0e-12),
    };
    let policy = DsstTrajectoryPolicy::new(
        Integration {
            tolerance,
            minimum: Seconds::new(1.0e-6),
            maximum: Seconds::new(60.0),
            steps: 100,
            rejections: 10,
        },
        tolerance,
        12,
    );
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = TwoBodyEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let inputs = inputs(&atmosphere, &gravity, &magnetic, &ephemeris);
    let trajectory = DsstTrajectory::from_osculating(&[], &leo(), gravity.mu(), policy).unwrap();
    let at = epoch() + Seconds::new(30.0);
    let state = trajectory.state_at(at).unwrap();
    let attitude = identity();
    let cd = DragCoefficient::new(2.2);
    let facets = [panel(Direction::new(0.0, 1.0, 0.0).unwrap(), 1.0)];
    let from_trajectory = drag_wrench(&trajectory, &attitude, at, &inputs, cd, &facets).unwrap();
    let from_state = drag_wrench(&state, &attitude, at, &inputs, cd, &facets).unwrap();
    assert_eq!(
        from_trajectory.force.as_array(),
        from_state.force.as_array()
    );
    assert_eq!(
        from_trajectory.torque.as_array(),
        from_state.torque.as_array()
    );
    assert!(from_trajectory.force.y().value() < 0.0);
}

#[test]
fn drag_force_opposes_relative_wind() {
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = TwoBodyEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let inputs = inputs(&atmosphere, &gravity, &magnetic, &ephemeris);
    let incident = drag_incident(&leo(), &inputs, DragCoefficient::new(2.2))
        .unwrap()
        .unwrap();
    let projected = Projected {
        area: SquareMeters::new(2.0),
        mass: Mass::new(Quantity::<Kilogram>::new(500.0), None).unwrap(),
    };
    let environment =
        siderust::mission::environment::DragEnvironment::new(&inputs, DragCoefficient::new(2.2));
    let acceleration = projected.acceleration(&leo(), &environment).unwrap();
    assert!(acceleration.y().value() < 0.0);
    assert!(incident.toward_source().as_array()[1] > 0.0);
}

#[test]
fn drag_wrench_depends_on_attitude() {
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = TwoBodyEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let inputs = inputs(&atmosphere, &gravity, &magnetic, &ephemeris);
    let facets = [panel(Direction::new(0.0, 1.0, 0.0).unwrap(), 1.0)];
    let aligned = drag_wrench(
        &leo(),
        &identity(),
        epoch(),
        &inputs,
        DragCoefficient::new(2.2),
        &facets,
    )
    .unwrap();
    let turned = drag_wrench(
        &leo(),
        &quarter_turn(),
        epoch(),
        &inputs,
        DragCoefficient::new(2.2),
        &facets,
    )
    .unwrap();
    assert!(aligned.force.magnitude().value() > 0.0);
    assert!(turned.force.magnitude().value() < aligned.force.magnitude().value());
}

#[test]
fn radiation_uses_explicit_eclipse_and_ephemeris() {
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = TwoBodyEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let inputs = inputs(&atmosphere, &gravity, &magnetic, &ephemeris);
    let incident =
        radiation_incident::<NoEclipse>(&leo(), &inputs, SrpCoefficient::new(1.3)).unwrap();
    assert!(incident.toward_source().as_array()[0].abs() > 0.0);
    let cannonball = [(
        Surface::<Bus>::new(
            SquareMeters::new(2.0),
            None,
            Arm::new(Vector::new(0.0, 0.0, 0.0)).unwrap(),
        )
        .unwrap(),
        Visibility::Visible,
    )];
    let wrench = radiation_wrench::<Bus, NoEclipse>(
        &leo(),
        &identity(),
        epoch(),
        &inputs,
        SrpCoefficient::new(1.3),
        &cannonball,
    )
    .unwrap();
    assert!(wrench.force.magnitude().value() > 0.0);
    let empty = EnvironmentInputs::new(
        AltitudeModel::Wgs84Identity,
        AtmosphereRotation::Inertial,
        GravityFrame::InertialZonal,
        EarthRotation::DeltaT,
        P0,
        Kilometers::new(AU_IN_KM),
    );
    assert!(matches!(
        radiation_incident::<NoEclipse>(&leo(), &empty, SrpCoefficient::new(1.3)),
        Err(EnvironmentError::Dynamics(DynamicsError::MissingProvider(
            ProviderKind::Ephemeris
        )))
    ));
}

#[test]
fn radiation_wrench_is_zero_on_the_back_face() {
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = TwoBodyEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let inputs = inputs(&atmosphere, &gravity, &magnetic, &ephemeris);
    let sunward =
        radiation_incident::<NoEclipse>(&leo(), &inputs, SrpCoefficient::new(1.3)).unwrap();
    let toward = sunward.toward_source();
    let facets = [panel(
        Direction::new(
            toward.as_array()[0],
            toward.as_array()[1],
            toward.as_array()[2],
        )
        .unwrap(),
        0.0,
    )];
    let position = FixedPosition(leo().position);
    let lit = radiation_wrench::<Bus, NoEclipse>(
        &position,
        &identity(),
        epoch(),
        &inputs,
        SrpCoefficient::new(1.3),
        &facets,
    )
    .unwrap();
    let dark = radiation_wrench::<Bus, NoEclipse>(
        &position,
        &identity(),
        epoch(),
        &inputs,
        SrpCoefficient::new(1.3),
        &[panel(
            Direction::new(
                -toward.as_array()[0],
                -toward.as_array()[1],
                -toward.as_array()[2],
            )
            .unwrap(),
            0.0,
        )],
    )
    .unwrap();
    assert!(lit.force.magnitude().value() > 0.0);
    assert_eq!(dark.force.magnitude().value(), 0.0);
}

#[test]
fn gravity_gradient_vanishes_on_a_principal_radial_axis() {
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = TwoBodyEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let inputs = inputs(&atmosphere, &gravity, &magnetic, &ephemeris);
    let moment = |value| {
        Quantity::<siderust::qtty::Prod<Kilogram, siderust::qtty::Prod<Meter, Meter>>>::new(value)
    };
    let inertia = Inertia::<Bus>::principal([moment(10.0), moment(20.0), moment(30.0)]).unwrap();
    let aligned = gravity_gradient_torque(&leo(), &identity(), epoch(), &inputs, &inertia).unwrap();
    assert!(aligned.magnitude().value() < 1.0e-12);

    let skewed = Motion::new(
        epoch(),
        Position::new(7_000.0 / 2.0_f64.sqrt(), 7_000.0 / 2.0_f64.sqrt(), 0.0),
        siderust::principia::state::Velocity::new(-7.5 / 2.0_f64.sqrt(), 7.5 / 2.0_f64.sqrt(), 0.0),
    );
    let torque = gravity_gradient_torque(&skewed, &identity(), epoch(), &inputs, &inertia).unwrap();
    assert!(torque.magnitude().value() > 0.0);
}

#[test]
fn two_body_gravity_matches_central_inverse_square() {
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = TwoBodyEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let inputs = inputs(&atmosphere, &gravity, &magnetic, &ephemeris);
    let acceleration = gravity_acceleration(&leo(), &inputs, 0, 0).unwrap();
    let expected = -gravity.mu().value() / 7_000.0_f64.powi(2);
    assert!((acceleration.x().value() - expected).abs() < 1.0e-12);
}

#[test]
fn dipole_field_is_earth_like_in_leo() {
    let field = dipole_field(
        epoch(),
        Position::new(7_000.0, 0.0, 0.0),
        EarthRotation::DeltaT,
        None,
    )
    .unwrap();
    let magnitude =
        (field.x().value().powi(2) + field.y().value().powi(2) + field.z().value().powi(2)).sqrt();
    assert!((1.0e-5..6.0e-5).contains(&magnitude));
}

#[test]
fn magnetic_torque_follows_m_cross_b() {
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = TwoBodyEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let inputs = inputs(&atmosphere, &gravity, &magnetic, &ephemeris);
    let dipole = Dipole::<Bus>::new(Quantity::new(1.0), Quantity::new(0.0), Quantity::new(0.0));
    let torque = magnetic_torque(
        &FixedPosition(leo().position),
        &identity(),
        epoch(),
        &inputs,
        dipole,
    )
    .unwrap();
    let field = magnetic.field(epoch(), leo().position).unwrap();
    let expected_z = dipole.x().value() * field.y().value();
    assert!((torque.z().value() - expected_z).abs() < 1.0e-12);
}

#[test]
fn magnetic_provider_is_required() {
    let inputs = EnvironmentInputs::new(
        AltitudeModel::Wgs84Identity,
        AtmosphereRotation::Inertial,
        GravityFrame::InertialZonal,
        EarthRotation::DeltaT,
        P0,
        Kilometers::new(AU_IN_KM),
    );
    let dipole = Dipole::<Bus>::new(Quantity::new(0.0), Quantity::new(0.0), Quantity::new(1.0));
    assert!(matches!(
        magnetic_torque(&leo(), &identity(), epoch(), &inputs, dipole),
        Err(EnvironmentError::Dynamics(DynamicsError::MissingProvider(
            ProviderKind::MagneticField
        )))
    ));
}

#[test]
fn propulsion_torque_uses_the_mount_arm() {
    let epoch = epoch();
    let mount = Mount {
        point: Arm::new(Vector::new(0.0, 1.0, 0.0)).unwrap(),
        axis: Direction::new(1.0, 0.0, 0.0).unwrap(),
        exhaust: Exhaust::new(Seconds::new(220.0), MetersPerSecondSquared::new(9.80665)).unwrap(),
        segment: Segment::new(
            Time::<TT>::new(-10.0),
            Time::<TT>::new(10.0),
            siderust::qtty::Newtons::new(2.0),
            siderust::qtty::Newtons::new(2.0),
        )
        .unwrap(),
    };
    let result = propulsion(&identity(), epoch, &[mount]).unwrap();
    assert!((result.translation.force.x().value() - 2.0).abs() < 1.0e-12);
    assert!((result.torque.z().value() + 2.0).abs() < 1.0e-12);
}

#[test]
fn propagated_attitude_sample_is_accepted() {
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = TwoBodyEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let inputs = inputs(&atmosphere, &gravity, &magnetic, &ephemeris);
    let sample = State::new(
        epoch(),
        BasisChange::<Bus, ICRS>::new(
            Rotation3::try_from_matrix([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]).unwrap(),
        ),
        None,
        None,
    )
    .unwrap();
    let facets = [panel(Direction::new(0.0, 1.0, 0.0).unwrap(), 0.0)];
    let wrench = drag_wrench(
        &leo(),
        &sample,
        epoch(),
        &inputs,
        DragCoefficient::new(2.2),
        &facets,
    )
    .unwrap();
    assert!(wrench.force.magnitude().value() > 0.0);
}

#[test]
fn tesseral_gravity_requires_earth_fixed_rotation() {
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = siderust::astro::dynamics::gravity::LowDegreeEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let zonal = inputs(&atmosphere, &TwoBodyEarth, &magnetic, &ephemeris).with_gravity(&gravity);
    assert!(gravity_acceleration(&leo(), &zonal, 4, 0).is_ok());
    assert!(matches!(
        gravity_acceleration(&leo(), &zonal, 4, 4),
        Err(EnvironmentError::TesseralWithoutRotation { order: 4 })
    ));
    let rotating = EnvironmentInputs::new(
        AltitudeModel::Wgs84Identity,
        AtmosphereRotation::Inertial,
        GravityFrame::EarthRotationAngle,
        EarthRotation::EarthOrientation,
        P0,
        Kilometers::new(AU_IN_KM),
    )
    .with_gravity(&gravity);
    assert!(matches!(
        gravity_acceleration(&leo(), &rotating, 4, 4),
        Err(EnvironmentError::Dynamics(DynamicsError::MissingProvider(
            ProviderKind::EarthOrientation
        )))
    ));
    assert!(gravity_acceleration(&leo(), &rotating.with_eop(&NullEop), 4, 4).is_ok());
}

#[test]
fn hidden_defaults_are_absent() {
    let inputs = EnvironmentInputs::new(
        AltitudeModel::Wgs84Identity,
        AtmosphereRotation::Inertial,
        GravityFrame::InertialZonal,
        EarthRotation::DeltaT,
        Pascals::new(4.560e-6),
        Kilometers::new(AU_IN_KM),
    );
    let missing = |error: EnvironmentError| match error {
        EnvironmentError::Dynamics(DynamicsError::MissingProvider(kind)) => kind,
        other => panic!("unexpected error: {other}"),
    };
    assert_eq!(
        missing(atmosphere_density(&leo(), &inputs).unwrap_err()),
        ProviderKind::Atmosphere
    );
    assert_eq!(
        missing(
            radiation_incident::<NoEclipse>(&leo(), &inputs, SrpCoefficient::new(1.3)).unwrap_err()
        ),
        ProviderKind::Ephemeris
    );
    assert_eq!(
        missing(gravity_acceleration(&leo(), &inputs, 0, 0).unwrap_err()),
        ProviderKind::Gravity
    );
    let dipole = Dipole::<Bus>::new(Quantity::new(0.0), Quantity::new(0.0), Quantity::new(1.0));
    assert_eq!(
        missing(magnetic_torque(&leo(), &identity(), epoch(), &inputs, dipole).unwrap_err()),
        ProviderKind::MagneticField
    );
}
