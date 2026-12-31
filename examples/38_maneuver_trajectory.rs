// SPDX-License-Identifier: AGPL-3.0-only

//! Apply a 0.2 km/s transverse impulse on a circular LEO and report the
//! left/right states. The example uses ICRS axes, TT epochs, GM_EARTH and
//! analytical Kepler coasts. It needs no external data.
#![allow(clippy::print_stdout)]

use siderust::{
    affn::{cartesian::Position, frames::ICRS},
    astro::dynamics::GM_EARTH,
    coordinates::centers::Geocentric,
    mission::maneuver::{
        propagate_schedule, ImpulseCommand, ManeuverSchedule, PropagatorKind, SamplingPolicy,
    },
    principia::{
        mass::{Mass, MassiveState},
        state::Velocity,
        DynamicsState, IntegratorTolerances,
    },
    qtty::{Kilograms, Second},
    tempoch::{Time, TT},
    trajectory::{EventSide, FiniteTrajectory, PiecewiseTrajectory, StateTrajectory},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let start = Time::<TT>::new(0.0);
    let burn = Time::<TT>::new(600.0);
    let radius = 7_000.0;
    let speed = (GM_EARTH.value() / radius).sqrt();
    let initial = MassiveState {
        motion: DynamicsState::new(
            start,
            Position::<Geocentric, ICRS, _>::new(radius, 0.0, 0.0),
            Velocity::new(0.0, speed, 0.0),
        ),
        mass: Mass::new(Kilograms::new(500.0), Some(Kilograms::new(400.0)))?,
    };
    let schedule = ManeuverSchedule::new(
        vec![ImpulseCommand::new(
            1,
            burn,
            Velocity::<ICRS>::new(0.0, 0.2, 0.0),
        )],
        Vec::new(),
        siderust::apside::sequence::Policy::Reject,
    )?;
    let trajectory = propagate_schedule(
        initial,
        Time::<TT>::new(1_200.0),
        &schedule,
        PropagatorKind::Kepler,
        SamplingPolicy::new(
            Second::new(60.0),
            Second::new(1.0),
            IntegratorTolerances::uniform(1e-12, 1e-9, 1e-12),
            100_000,
            EventSide::Right,
        )?,
        GM_EARTH,
    )?;
    let left = trajectory.state_on(burn, EventSide::Left)?;
    let right = trajectory.state_on(burn, EventSide::Right)?;
    println!(
        "Incoming speed = {:.6} km/s",
        left.velocity.magnitude().value()
    );
    println!(
        "Outgoing speed = {:.6} km/s",
        right.velocity.magnitude().value()
    );
    // The impulse splits the span into two arcs. Searches run on one at a time.
    for arc in trajectory.segments() {
        let extent = arc.validity();
        println!(
            "Continuous arc of {:.0}",
            (extent.end() - extent.start()).to::<siderust::qtty::unit::Second>()
        );
    }
    println!(
        "Reported delta-v = {:.3} km/s",
        trajectory.reports()[0].receipt.scalar_delta_v.value()
    );
    Ok(())
}
