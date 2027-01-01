// SPDX-License-Identifier: AGPL-3.0-only

//! Propagate a prescribed attitude and a short coupled orbit-attitude arc,
//! then evaluate sensor coverage, a communication link and force direction.
//! The example uses a circular LEO state in ICRS axes at J2000 TT, a fixed
//! identity attitude and two-body Earth gravity. It needs no external data.
#![allow(clippy::print_stdout)]

use siderust::{
    affn::{
        cartesian::{Direction, Position},
        frames::ICRS,
        transform::BasisChange,
        DeriveReferenceFrame, Rotation3,
    },
    astro::dynamics::GM_EARTH,
    coordinates::centers::Geocentric,
    mission::{
        attitude::{
            communication_coverage, diagnose, force_direction, propagate_coupled,
            propagate_rigid_body, sensor_coverage, two_body_loads, AttitudeTrajectory,
            IntegrationPolicy, PrescribedTrajectory,
        },
        geometry::CircularFov,
    },
    principia::{
        attitude::{Provider, Rate, State},
        coupled::Vehicle,
        force::Force,
        mass::Mass,
        models::TwoBody,
        pointing::Fixed,
        rigid::{Inertia, Moment},
        surface::{Torque, Wrench},
        DynamicsState,
    },
    qtty::{Kilograms, Radians, Seconds},
    tempoch::{Time, TT},
    trajectory::{EventSide, StateTrajectory, Validity},
};

#[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
struct Bus;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let start = Time::<TT>::new(0.0);
    let identity = BasisChange::<Bus, ICRS>::new(Rotation3::try_from_matrix([
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
    ])?);
    let law = Fixed(identity);
    let validity = Validity::new(start, Time::<TT>::new(1.0))?;
    let prescribed = PrescribedTrajectory::new(&law, validity);
    let sample = prescribed.attitude_at(start, EventSide::Right)?;
    let diagnostics = diagnose(&sample)?;
    println!(
        "Prescribed {:?} sample, quaternion {:?}",
        diagnostics.content,
        diagnostics.quaternion.components()
    );

    let fov = CircularFov::new(Radians::new(0.2))?;
    let mounting = Direction::<Bus>::new(1.0, 0.0, 0.0)?;
    let cone = sensor_coverage(fov, mounting, start, &prescribed)?;
    let spacecraft = Position::<Geocentric, ICRS, _>::new(7_000.0, 0.0, 0.0);
    let target = Position::<Geocentric, ICRS, _>::new(8_000.0, 0.0, 0.0);
    let link = communication_coverage(fov, mounting, start, &prescribed, spacecraft, target)?;
    println!(
        "Sensor boresight {:?}; communication covered: {}",
        cone.boresight().as_array(),
        link.covered
    );

    let force = force_direction(&law.sample(start)?, Force::<Bus>::new(1.0, 0.0, 0.0))?;
    println!("Body +X force in ICRS axes: {:?}", force.as_array());

    let spinning = State::<Bus, ICRS, TT>::new(
        start,
        identity,
        Some(Rate::<Bus>::new(0.05, 0.0, 0.0)),
        None,
    )?;
    let rigid = propagate_rigid_body(
        &spinning,
        Time::<TT>::new(0.2),
        Inertia::principal([Moment::new(10.0), Moment::new(20.0), Moment::new(30.0)])?,
        IntegrationPolicy::new(Seconds::new(0.05), 100)?,
        |_| Ok(Torque::<Bus>::new(0.0, 0.0, 0.0)),
    )?;
    let rigid_sample = rigid.attitude_at(Time::<TT>::new(0.2), EventSide::Right)?;
    println!(
        "Rigid-body {:?} rate: {:?}",
        rigid_sample.kind(),
        rigid_sample
            .state()
            .rate()
            .map(|rate| rate.as_array().map(|component| component.value()))
    );

    let motion = DynamicsState::new(
        start,
        spacecraft,
        siderust::principia::state::Velocity::new(0.0, 7.5, 0.0),
    );
    let rest =
        State::<Bus, ICRS, TT>::new(start, identity, Some(Rate::<Bus>::new(0.0, 0.0, 0.0)), None)?;
    let gravity = TwoBody::new(GM_EARTH);
    let coupled = propagate_coupled(
        &motion,
        &rest,
        Time::<TT>::new(0.2),
        Vehicle {
            mass: Mass::new(Kilograms::new(500.0), None)?,
            inertia: Inertia::principal([Moment::new(10.0), Moment::new(20.0), Moment::new(30.0)])?,
        },
        IntegrationPolicy::new(Seconds::new(0.05), 100)?,
        |state, _| two_body_loads(&gravity, state, Wrench::<Bus>::zero()),
    )?;
    // The coupled product is both an orbital and an attitude trajectory.
    let end = Time::<TT>::new(0.2);
    let coupled_motion = coupled.state_at(end)?;
    let coupled_attitude = coupled.attitude_at(end, EventSide::Right)?;
    println!(
        "Coupled {:?} position y = {:.6} km",
        coupled_attitude.kind(),
        coupled_motion.position.y().value()
    );
    Ok(())
}
