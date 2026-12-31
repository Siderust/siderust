// SPDX-License-Identifier: AGPL-3.0-only

//! Use trajectories from different propagators with the same consumers.
//!
//! SGP4, a Kepler ellipse, a numerical integration and a maneuver plan
//! implement the contracts in `siderust::trajectory`. One generic function
//! computes ground-station passes for all of them, a `dyn` collection mixes
//! them, and pointing accepts the state of any. What a provider cannot
//! support is missing from its type, not reported at run time.
//!
//! The example uses `NullEop` (UT1 ≡ UTC, no polar motion) deliberately.
//!
//! Run with: `cargo run --example 44_trajectory_composition`

#![allow(clippy::print_stdout)]

use siderust::affn::cartesian::Direction;
use siderust::affn::DeriveReferenceFrame;
use siderust::apside::sequence::Policy;
use siderust::astro::dynamics::forces::TwoBody;
use siderust::astro::dynamics::propagation::{Dop853Propagator, PropagatorConfig};
use siderust::astro::dynamics::{DynamicsContext, GM_EARTH};
use siderust::astro::eop::NullEop;
use siderust::astro::sgp4::Sgp4Propagator;
use siderust::coordinates::centers::Geodetic;
use siderust::coordinates::frames::{ECEF, GCRS, ICRS, TEME};
use siderust::coordinates::transform::context::DefaultEphemeris;
use siderust::coordinates::transform::providers::FrameRotationProvider;
use siderust::event::altitude::{OrbitalAltitudeTarget, SearchOpts};
use siderust::formats::tle::parse_3le;
use siderust::mission::maneuver::{propagate_impulses_with, ImpulseCommand, ManeuverSchedule};
use siderust::mission::pointing::{point, Target, YawReference};
use siderust::mission::prelude::*;
use siderust::principia::mass::{Mass, MassiveState};
use siderust::principia::pointing::Pair;
use siderust::principia::state::Velocity;
use siderust::principia::Dop853;
use siderust::qtty::{Days, Degrees, Kilograms, Meters, Second};

#[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
struct Bus;

type Error = Box<dyn std::error::Error>;

/// Passes above 10° for a target with its search policy already selected.
fn count_passes<T, F: siderust::affn::ReferenceFrame>(
    target: OrbitalAltitudeTarget<T, NullEop, F>,
    window: Interval<ModifiedJulianDate>,
) -> Result<usize, Error>
where
    T: GeocentricTrajectory<F>,
    (): FrameRotationProvider<F, ECEF>,
{
    let station =
        Geodetic::<ECEF>::new(Degrees::new(2.17), Degrees::new(41.39), Meters::new(12.0))?;
    let passes =
        target.try_above_threshold(&station, window, Degrees::new(10.0), SearchOpts::default())?;
    let selected = target.try_look_windows(
        &station,
        window,
        sinum::events::SearchOptions::new(Second::new(30.0), Second::new(0.1)),
        |look| {
            look.elevation >= Degrees::new(10.0).to::<siderust::qtty::Radian>()
                && look.range <= Meters::new(1_500_000.0)
        },
    )?;
    println!("  {} sampled windows within 1500 km", selected.len());
    Ok(passes.len())
}

fn main() -> Result<(), Error> {
    let context = AstroContext::<DefaultEphemeris, NullEop>::from_eop(NullEop);
    let tle = parse_3le(
        "ISS (ZARYA)",
        "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
        "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
    )?;
    let sgp4 = Sgp4Propagator::from_tle(&tle)?;
    let epoch: Time<TT> = tle.epoch.to::<TT>();
    let window = Interval::new(epoch.to::<MJD>(), epoch.to::<MJD>() + Days::new(0.5));

    // Initial state for the other propagators: the SGP4 state, moved
    // explicitly from TEME to GCRS and ICRS axes.
    let gcrs = InFrame::<GCRS, _, _, _>::new(&sgp4, &context).state_at(epoch)?;
    let icrs = InFrame::<ICRS, _, _, _>::new(&sgp4, &context).state_at(epoch)?;

    let kepler = KeplerTrajectory::new(gcrs, GM_EARTH)?;

    let config = PropagatorConfig::default();
    let propagator = Dop853Propagator::new(
        Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
        TwoBody::new(GM_EARTH),
        config.clone(),
        DynamicsContext::empty(),
    );
    let numerical = propagator.trajectory(gcrs, Second::new(43_200.0), Second::new(300.0))?;

    let burn = epoch + Second::new(3_600.0);
    let schedule = ManeuverSchedule::new(
        vec![ImpulseCommand::new(
            1,
            burn,
            Velocity::<ICRS>::new(0.0, 0.0, 0.05),
        )],
        Vec::new(),
        Policy::Reject,
    )?;
    let coast = siderust::apside::problem::KeplerProblem::new(GM_EARTH);
    let maneuver = propagate_impulses_with(
        MassiveState {
            motion: icrs,
            mass: Mass::new(Kilograms::new(500.0), None)?,
        },
        epoch + Second::new(43_200.0),
        &schedule,
        &coast,
        Second::new(60.0),
        EventSide::Right,
    )?;

    // 1. One consumer with explicit search policies. The numerical and
    // maneuver trajectories have no guaranteed envelope. The impulse
    // changes velocity and leaves position continuous for visibility.
    let estimate = sgp4.motion_bounds_estimate()?;
    let sgp4_target = OrbitalAltitudeTarget::with_estimated_bounds(&sgp4, estimate, NullEop);
    let kepler_target = OrbitalAltitudeTarget::with_eop(kepler, NullEop);
    let cadence = Second::new(30.0);
    let maneuver_target = OrbitalAltitudeTarget::heuristic(&maneuver, NullEop, cadence)?;
    let numerical_target = OrbitalAltitudeTarget::heuristic(&numerical, NullEop, cadence)?;
    println!("Passes over Barcelona in 12 h, elevation above 10 degrees:");
    println!("  SGP4      {}", count_passes(sgp4_target, window)?);
    println!("  Kepler    {}", count_passes(kepler_target, window)?);
    println!("  maneuver  {}", count_passes(maneuver_target, window)?);
    println!("  numerical {}", count_passes(numerical_target, window)?);

    // 2. Different providers in one collection, in one frame.
    type Fleet<'a> = Vec<(
        &'a str,
        Box<dyn StateTrajectory<GCRS, Error = TrajectoryError> + 'a>,
    )>;
    let fleet: Fleet<'_> = vec![
        (
            "SGP4",
            Box::new(ErasedTrajectory::new(InFrame::new(&sgp4, &context))),
        ),
        ("Kepler", Box::new(ErasedTrajectory::new(kepler))),
        ("numerical", Box::new(ErasedTrajectory::new(&numerical))),
    ];
    let later = epoch + Second::new(1_800.0);
    println!("Speed 30 min after the TLE epoch:");
    for (name, orbit) in &fleet {
        println!(
            "  {name:<9} {:.4} km/s",
            orbit.state_at(later)?.velocity_norm()
        );
    }

    // 3. The state of any provider in inertial axes drives pointing.
    let boresight = Direction::<Bus>::new(0.0, 0.0, 1.0)?;
    let request = PointingRequest::new(
        Pair(boresight, Direction::<Bus>::new(1.0, 0.0, 0.0)?),
        Target::<ICRS>::EarthCenter,
        YawReference::OrbitTransverse,
        &context,
    );
    let attitude = point(&maneuver.state_at(later)?, &request)?;
    println!(
        "Nadir in ICRS during the maneuver plan: {:.3?}",
        attitude.basis().apply_direction(boresight).as_array()
    );

    // 4. The impulse is a boundary with two one-sided states. Each segment is
    // continuous, and sampling across the burn fails.
    let jump = maneuver.state_on(burn, EventSide::Right)?.velocity.z()
        - maneuver.state_on(burn, EventSide::Left)?.velocity.z();
    let segments = maneuver.segments();
    println!(
        "Impulse of {jump:.3} splits the plan into {} segments",
        segments.len()
    );
    assert!(segments[0].position_at(burn + Second::new(1.0)).is_err());

    // 5. The native frame is part of the type.
    let teme: siderust::coordinates::cartesian::Position<_, TEME, _> = sgp4.position_at(epoch)?;
    println!("SGP4 native position (TEME): {:.1}", teme.distance());
    Ok(())
}
