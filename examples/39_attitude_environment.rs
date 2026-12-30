// SPDX-License-Identifier: AGPL-3.0-only

//! Evaluate attitude-dependent drag, radiation, gravity-gradient, magnetic
//! and propulsion loads from explicit environment providers.
//! The example uses a circular LEO state in ICRS axes at J2000 TT, a constant
//! density, the two-body Earth field, the 2020 tilted dipole and VSOP87.
#![allow(clippy::print_stdout)]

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
        gravity::TwoBodyEarth,
    },
    coordinates::centers::Geocentric,
    ephemeris::Vsop87Ephemeris,
    mission::environment::{
        drag_wrench, gravity_gradient_torque, magnetic_torque, propulsion, radiation_wrench,
        AltitudeModel, AtmosphereRotation, EarthRotation, EarthTiltedDipole, EnvironmentInputs,
        GravityFrame, TrajectoryKind,
    },
    principia::{
        disturbance::Dipole,
        finite_thrust::Segment,
        mass::Exhaust,
        pointing::Fixed,
        rigid::Inertia,
        surface::{Arm, Surface, Visibility},
        thrusters::Mount,
        DynamicsState,
    },
    qtty::{
        unit::{Kilogram, Meter},
        DragCoefficient, KilogramsPerCubicMeter, Kilometers, MetersPerSecondSquared, Newtons,
        Quantity, Seconds, SquareMeters, SrpCoefficient,
    },
    tempoch::{Time, TT},
};

#[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
struct Bus;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let epoch = Time::<TT>::new(0.0);
    let state = DynamicsState::new(
        epoch,
        Position::<Geocentric, ICRS, _>::new(7_000.0, 0.0, 0.0),
        siderust::principia::state::Velocity::new(0.0, 7.5, 0.0),
    );
    let attitude = Fixed::<Bus, ICRS>(BasisChange::new(Rotation3::try_from_matrix([
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
    ])?));
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let gravity = TwoBodyEarth;
    let magnetic = EarthTiltedDipole::delta_t();
    let ephemeris = Vsop87Ephemeris;
    let inputs = EnvironmentInputs::new(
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
    .with_atmosphere(&atmosphere)
    .with_gravity(&gravity)
    .with_magnetic(&magnetic)
    .with_ephemeris(&ephemeris);

    let facet = [(
        Surface::<Bus>::new(
            SquareMeters::new(2.0),
            None,
            Arm::new(Vector::new(0.0, 0.5, 0.0))?,
        )?,
        Visibility::Visible,
    )];
    let drag = drag_wrench(
        TrajectoryKind::InstantaneousCartesian,
        &state,
        &attitude,
        &inputs,
        DragCoefficient::new(2.2),
        &facet,
    )?;
    let radiation = radiation_wrench::<Bus, NoEclipse>(
        TrajectoryKind::InstantaneousCartesian,
        &state,
        &attitude,
        &inputs,
        SrpCoefficient::new(1.3),
        &facet,
    )?;
    let moment = |value| {
        Quantity::<siderust::qtty::Prod<Kilogram, siderust::qtty::Prod<Meter, Meter>>>::new(value)
    };
    let inertia = Inertia::<Bus>::principal([moment(12.0), moment(18.0), moment(20.0)])?;
    let skewed = DynamicsState::new(
        epoch,
        Position::<Geocentric, ICRS, _>::new(
            7_000.0 / 2.0_f64.sqrt(),
            7_000.0 / 2.0_f64.sqrt(),
            0.0,
        ),
        siderust::principia::state::Velocity::new(-7.5 / 2.0_f64.sqrt(), 7.5 / 2.0_f64.sqrt(), 0.0),
    );
    let gravity_torque = gravity_gradient_torque(
        TrajectoryKind::InstantaneousCartesian,
        &skewed,
        &attitude,
        &inputs,
        &inertia,
    )?;
    let magnetic_torque = magnetic_torque(
        TrajectoryKind::InstantaneousCartesian,
        &state,
        &attitude,
        &inputs,
        Dipole::<Bus>::new(Quantity::new(0.2), Quantity::new(0.0), Quantity::new(0.1)),
    )?;
    let burn = propulsion(
        TrajectoryKind::InstantaneousCartesian,
        epoch,
        &attitude,
        &[Mount {
            point: Arm::new(Vector::new(0.0, 0.4, 0.0))?,
            axis: Direction::new(1.0, 0.0, 0.0)?,
            exhaust: Exhaust::new(Seconds::new(220.0), MetersPerSecondSquared::new(9.80665))?,
            segment: Segment::new(
                Time::<TT>::new(-1.0),
                Time::<TT>::new(1.0),
                Newtons::new(1.0),
                Newtons::new(1.0),
            )?,
        }],
    )?;

    println!(
        "Drag force (N): {:?}",
        drag.force.as_array().map(|c| c.value())
    );
    println!(
        "SRP force (N): {:?}",
        radiation.force.as_array().map(|c| c.value())
    );
    println!(
        "Gravity-gradient torque (N m): {:?}",
        gravity_torque.as_array().map(|c| c.value())
    );
    println!(
        "Magnetic torque (N m): {:?}",
        magnetic_torque.as_array().map(|c| c.value())
    );
    println!(
        "Propulsion torque (N m): {:?}",
        burn.torque.as_array().map(|c| c.value())
    );
    Ok(())
}
