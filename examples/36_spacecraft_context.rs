// SPDX-License-Identifier: AGPL-3.0-only

//! Point a circular sensor and resolve an impulse using a shared attitude.
//! The example uses an illustrative Earth-centered Cartesian state, ICRS
//! axes and an exact TT epoch. It evaluates a single event and uses no
//! external data.
#![allow(clippy::print_stdout)]

use siderust::{
    affn::{
        cartesian::{Direction, Position},
        frames::ICRS,
        transform::BasisChange,
        DeriveReferenceFrame, Rotation3,
    },
    astro::dynamics::SpacecraftProperties,
    coordinates::centers::Geocentric,
    mission::{
        geometry::CircularFov,
        spacecraft::{
            impulsive::{Body, Impulse, Mode, Trigger, Velocity},
            SpacecraftContext,
        },
    },
    principia::{pointing::Fixed, DynamicsState},
    qtty::{Kilograms, Radians},
    tempoch::{Time, TT},
};

#[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
struct SpacecraftBody;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let epoch = Time::<TT>::new(7200.);
    let rotation = Rotation3::try_from_matrix([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])?;
    let attitude = Fixed(BasisChange::<SpacecraftBody, ICRS>::new(rotation));
    let properties = |_| Ok(SpacecraftProperties::demo_leo());
    let context = SpacecraftContext::new()
        .with_attitude(&attitude)
        .with_properties(&properties);

    // The instrument's +Z axis is mounted along spacecraft body +X.
    // The attitude puts that axis along inertial +Y.
    let camera = CircularFov::new(Radians::new(0.1))?;
    let cone = camera.point_with_attitude(Direction::new(1., 0., 0.)?, epoch, &context)?;
    println!(
        "Camera boresight in ICRS axes: {:?}",
        cone.boresight().as_array()
    );

    let motion = DynamicsState::new(
        epoch,
        Position::<Geocentric, ICRS, _>::new(7000., 0., 0.),
        Velocity::new(0., 7.5, 0.),
    );
    let before = context.initial_maneuver_state(motion, Some(Kilograms::new(400.)))?;
    // Request 0.05 km/s along body +X. Passing no exhaust model selects
    // the constant-mass kinematic impulse.
    let mut burn = Impulse::new(
        Trigger::Date(epoch),
        Body(Velocity::new(0.05, 0., 0.), &context),
        None,
    );
    let after = burn.fire(&before, Mode::ForwardReset)?;
    println!(
        "Post-impulse ICRS velocity (km/s): {:?}",
        after
            .motion
            .velocity
            .as_array()
            .map(|component| component.value())
    );
    Ok(())
}
