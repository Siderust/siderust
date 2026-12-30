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
        propagate_schedule, EventSide, ImpulseCommand, ManeuverSchedule, PropagatorKind,
        SamplingPolicy,
    },
    principia::{
        mass::{Mass, MassiveState},
        state::Velocity,
        DynamicsState, IntegratorTolerances,
    },
    qtty::{Kilograms, Second},
    tempoch::{Time, TT},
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
        vec![ImpulseCommand {
            id: 1,
            priority: 0,
            epoch: burn,
            delta: Velocity::<ICRS>::new(0.0, 0.2, 0.0),
            engine: None,
        }],
        Vec::new(),
        siderust::apside::sequence::Policy::Reject,
    )?;
    let trajectory = propagate_schedule(
        initial,
        Time::<TT>::new(1_200.0),
        &schedule,
        PropagatorKind::Kepler,
        SamplingPolicy {
            cadence: Second::new(60.0),
            reset_side: EventSide::Right,
            finite_step: Second::new(1.0),
            tolerances: IntegratorTolerances::uniform(1e-12, 1e-9, 1e-12),
            max_steps: 100_000,
        },
        GM_EARTH,
    )?;
    let left = trajectory.state_at(burn, EventSide::Left)?;
    let right = trajectory.state_at(burn, EventSide::Right)?;
    println!(
        "Incoming speed = {:.6} km/s",
        left.motion.velocity.magnitude().value()
    );
    println!(
        "Outgoing speed = {:.6} km/s",
        right.motion.velocity.magnitude().value()
    );
    println!(
        "Reported delta-v = {:.3} km/s",
        trajectory.reports()[0].receipt.scalar_delta_v.value()
    );
    Ok(())
}
