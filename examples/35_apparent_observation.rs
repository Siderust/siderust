// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Compare geometric, astrometric, and apparent observations.
//!
//! Run with: `cargo run --example 35_apparent_observation`
#![allow(clippy::print_stdout)]

use siderust::bodies::catalog::VEGA;
use siderust::catalogs::observatories::ROQUE_DE_LOS_MUCHACHOS;
use siderust::coordinates::observation::{
    observe_solar_system, observe_star, ObservationCenter, ObservationClass, ObservationRequest,
    SolarSystemTarget,
};
use siderust::coordinates::transform::AstroContext;
use siderust::ephemeris::MajorPlanet;
use siderust::time::JulianDate;

fn print_observation(label: &str, observation: &siderust::coordinates::observation::Observation) {
    println!("{label}");
    println!(
        "  class={:?}  RA={:.6}  Dec={:.6}",
        observation.class,
        observation.direction.azimuth_angle(),
        observation.direction.polar_angle()
    );
    if let Some(horizon) = observation.horizontal {
        println!("  Alt={:.6}  Az={:.6}", horizon.alt(), horizon.az());
    }
    println!(
        "  requested={:?}  applied={:?}  light-time iters={}",
        observation.corrections.requested,
        observation.corrections.applied,
        observation.corrections.light_time_iters
    );
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let ctx: AstroContext = AstroContext::default();
    let epoch = JulianDate::new(2_460_310.25);
    let site = ObservationCenter::Topocentric(ROQUE_DE_LOS_MUCHACHOS.geodetic());

    println!("Observer: {}", ROQUE_DE_LOS_MUCHACHOS.name);
    println!("Epoch (TT): {epoch:.6}\n");

    for class in [
        ObservationClass::Geometric,
        ObservationClass::Astrometric,
        ObservationClass::Apparent,
    ] {
        let request = ObservationRequest {
            epoch,
            center: site,
            class,
            refraction: None,
            context: &ctx,
        };
        print_observation(&format!("Vega {class:?}"), &observe_star(&VEGA, &request)?);
        print_observation(
            &format!("Mars {class:?}"),
            &observe_solar_system(SolarSystemTarget::Planet(MajorPlanet::Mars), &request)?,
        );
        println!();
    }

    println!(
        "Geometric places use reception-epoch geometry. Astrometric places add \
         stellar space motion and parallax, or Solar-System light-time. Apparent \
         places then apply gravitational deflection and aberration. Frame \
         rotations and optional refraction are reported separately from those \
         physical classes."
    );
    Ok(())
}
