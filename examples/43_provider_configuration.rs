// SPDX-License-Identifier: AGPL-3.0-only

//! Configure scientific providers once and reuse them.
//!
//! One `DynamicsContext` holds the ephemeris, the atmosphere, the gravity
//! field and the Earth orientation. The same context drives a numerical
//! propagation and the attitude-dependent loads evaluated along its result,
//! and the same Earth-orientation provider serves the ground-station view.
//! A provider that was not configured is reported by name.
//!
//! The default ephemeris is offline VSOP87/ELP2000. This example also uses
//! an exponential atmosphere, a degree-4 gravity field and explicit zero
//! Earth-orientation corrections (`NullEop`).
//!
//! Run with `cargo run --example 43_provider_configuration`.
//! Add `-- /path/to/de440.bsp` to use an existing ICRF-realized BSP with
//! coverage over JD 2461048.5 TT and the next 90 minutes. The included
//! `tests/fixtures/lunar_de440/excerpt.bsp` covers this demonstration.

#![allow(clippy::print_stdout)]

use std::sync::Arc;

use siderust::affn::cartesian::Vector;
use siderust::affn::transform::BasisChange;
use siderust::affn::{DeriveReferenceFrame, Rotation3};
use siderust::astro::dynamics::forces::{
    CompositeModel, Conical, DragForce, ExponentialAtmosphere, Geopotential, ThirdBody, AU_IN_KM,
    P0,
};
use siderust::astro::dynamics::gravity::LowDegreeEarth;
use siderust::astro::dynamics::propagation::{Dop853Propagator, PropagatorConfig};
use siderust::astro::dynamics::state::{Position, Velocity};
use siderust::astro::dynamics::{
    AltitudeModel, AtmosphereRotation, DynamicsContext, DynamicsError, OrbitState, ProviderKind,
    SharedEphemeris, OMEGA_EARTH_RAD_S,
};
use siderust::astro::eop::{EopProvider, NullEop};
use siderust::coordinates::centers::Geodetic;
use siderust::coordinates::frames::{ECEF, GCRS, ICRS};
use siderust::coordinates::observation::{
    observe_solar_system, ObservationCenter, ObservationClass, ObservationRequest,
    SolarSystemTarget,
};
use siderust::ephemeris::{RuntimeEphemeris, Vsop87Ephemeris};
use siderust::event::altitude::OrbitalAltitudeTarget;
use siderust::mission::environment::{
    drag_wrench, radiation_wrench, EarthRotation, EnvironmentInputs, GravityFrame,
};
use siderust::prelude::*;
use siderust::principia::pointing::Fixed;
use siderust::principia::surface::{Arm, Surface, Visibility};
use siderust::principia::Dop853;
use siderust::qtty::{
    AreaToMass, Degrees, DragCoefficient, Kilometers, Meters, Second, SquareMeters, SrpCoefficient,
};
use siderust::trajectory::InFrame;

#[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
struct Bus;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // 1. Configure every provider once.
    let eop: Arc<dyn EopProvider + Send + Sync> = Arc::new(NullEop);
    let ephemeris: SharedEphemeris = match std::env::args_os().nth(1) {
        Some(path) => Arc::new(RuntimeEphemeris::from_bsp(path)?),
        None => Arc::new(Vsop87Ephemeris),
    };
    let transforms = AstroContext::from_providers(ephemeris.clone(), eop.clone());
    let context = DynamicsContext::builder()
        .with_ephemeris(ephemeris)
        .with_atmosphere(Arc::new(ExponentialAtmosphere::LEO_500KM))
        .with_gravity(Arc::new(LowDegreeEarth))
        .with_eop(eop.clone())
        .build();

    // 2. Propagate with it. Clones share the providers.
    let cd = DragCoefficient::new(2.2);
    let forces = || {
        CompositeModel::<DynamicsContext, _, _, GCRS>::empty()
            .push(Box::new(Geopotential::new(4, 4)))
            .push(Box::new(DragForce::new(cd, AreaToMass::new(0.004))))
            .push(Box::new(ThirdBody::sun_and_moon()))
    };
    let config = PropagatorConfig::default();
    let propagator = Dop853Propagator::new(
        Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
        forces(),
        config.clone(),
        context.clone(),
    );
    let epoch: Time<TT> = JulianDate::new(2_461_048.5).into();
    let state = OrbitState::new(
        epoch,
        Position::new(6_778.0, 0.0, 0.0),
        Velocity::new(0.0, 4.8, 6.0),
    );
    let orbit = propagator.trajectory(state, Second::new(5_400.0), Second::new(300.0))?;

    // 3. Evaluate surface loads along the same orbit with the same providers.
    // The loads use ICRS axes, so the change of frame is explicit.
    let inputs = EnvironmentInputs::new(
        AltitudeModel::Spherical {
            radius: Kilometers::new(6_378.137),
        },
        AtmosphereRotation::Corotating {
            omega: OMEGA_EARTH_RAD_S,
        },
        GravityFrame::EarthRotationAngle,
        EarthRotation::EarthOrientation,
        P0,
        Kilometers::new(AU_IN_KM),
    )
    .with_context(&context);
    let icrs = InFrame::<ICRS, _, _, _>::new(&orbit, &transforms);
    let attitude = Fixed::<Bus, ICRS>(BasisChange::new(Rotation3::try_from_matrix([
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
    ])?));
    let sphere = [(
        Surface::<Bus>::new(
            SquareMeters::new(2.0),
            None,
            Arm::new(Vector::new(0.0, 0.0, 0.0))?,
        )?,
        Visibility::Visible,
    )];
    for minutes in [0.0, 30.0, 60.0, 90.0] {
        let at = epoch + Second::new(60.0 * minutes);
        let drag = drag_wrench(&icrs, &attitude, at, &inputs, cd, &sphere)?;
        let sun = radiation_wrench::<Bus, Conical>(
            &icrs,
            &attitude,
            at,
            &inputs,
            SrpCoefficient::new(1.3),
            &sphere,
        )?;
        println!(
            "t = {minutes:>4} min: |r| = {:.1} km, drag {:.2e}, radiation {:.2e}",
            orbit.state_at(at)?.position_norm(),
            drag.force.magnitude(),
            sun.force.magnitude(),
        );
    }

    // 4. View it from the ground with the same Earth orientation.
    let target = OrbitalAltitudeTarget::heuristic(&orbit, eop, Second::new(30.0))?;
    let station = Geodetic::<ECEF>::new(Degrees::new(2.17), Degrees::new(41.39), Meters::new(12.))?;
    let look = target.try_look_angles_at(&station, epoch.to::<MJD>())?;
    println!(
        "From Barcelona at t = 0: elevation {:.1}, range {:.0}",
        look.elevation.to::<siderust::qtty::unit::Degree>(),
        look.range.to::<siderust::qtty::unit::Kilometer>(),
    );

    // 5. Observe the Sun with the same ephemeris used by the forces and loads.
    let observation = observe_solar_system(
        SolarSystemTarget::Sun,
        &ObservationRequest::new(
            epoch.to::<JD>(),
            ObservationCenter::Topocentric(station),
            ObservationClass::Geometric,
            &transforms,
        ),
    )?;
    if let Some(horizon) = observation.horizontal {
        println!("Solar altitude from Barcelona: {:.1}", horizon.alt());
    }

    // 6. A missing provider is an error that names it, never a zero force.
    let incomplete = DynamicsContext::builder()
        .with_gravity(Arc::new(LowDegreeEarth))
        .build();
    let unconfigured = Dop853Propagator::new(
        Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
        forces(),
        config,
        incomplete,
    );
    match unconfigured.propagate(state, Second::new(60.0)) {
        Err(error @ DynamicsError::MissingProvider(ProviderKind::Atmosphere)) => {
            println!("Without an atmosphere: {error}");
        }
        Err(error) => return Err(error.into()),
        Ok(_) => return Err("drag was evaluated without an atmosphere".into()),
    }
    Ok(())
}
