// SPDX-License-Identifier: AGPL-3.0-only

//! Point a spacecraft at Earth centre and at the Sun.
//! The example uses an illustrative circular LEO state, ICRS axes, a TT epoch
//! and zero Earth-orientation corrections. It evaluates instantaneous laws
//! and uses no external data.
#![allow(clippy::print_stdout)]

use siderust::{
    affn::{
        cartesian::{Direction, Position},
        frames::ICRS,
        DeriveReferenceFrame,
    },
    astro::eop::NullEop,
    coordinates::centers::Geocentric,
    coordinates::transform::context::{AstroContext, DefaultEphemeris},
    mission::pointing::{point, PointingRequest, Target, YawReference},
    principia::{pointing::Pair, state::Velocity, DynamicsState},
    tempoch::{Time, TT},
};

#[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
struct SpacecraftBody;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let epoch = Time::<TT>::new(0.0);
    let state = DynamicsState::new(
        epoch,
        Position::<Geocentric, ICRS, _>::new(7_000.0, 0.0, 0.0),
        Velocity::new(0.0, 7.5, 0.0),
    );
    let axes = Pair(
        Direction::<SpacecraftBody>::new(0.0, 0.0, 1.0)?,
        Direction::<SpacecraftBody>::new(1.0, 0.0, 0.0)?,
    );
    let ctx = AstroContext::<DefaultEphemeris, NullEop>::from_eop(NullEop);

    let nadir = point(
        &state,
        epoch,
        &PointingRequest::new(
            Pair(axes.0, axes.1),
            Target::<ICRS>::EarthCenter,
            YawReference::OrbitTransverse,
            &ctx,
        ),
    )?;
    let sun = point(
        &state,
        epoch,
        &PointingRequest::new(
            Pair(axes.0, axes.1),
            Target::<ICRS>::Sun,
            YawReference::OrbitNormal,
            &ctx,
        ),
    )?;

    println!(
        "Earth-centre body +Z in ICRS: {:?}",
        nadir.basis().apply_direction(axes.0).as_array()
    );
    println!(
        "Sun-pointing body +Z in ICRS: {:?}",
        sun.basis().apply_direction(axes.0).as_array()
    );
    Ok(())
}
