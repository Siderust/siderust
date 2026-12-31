// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Translate explicit Siderust providers into DSST model inputs.
//!
//! Run with: `cargo run --locked --features dsst --example 41_dsst_context`
//!
//! The example uses the bundled EGM2008 low-degree field, VSOP87/ELP2000
//! ephemerides, a constant density, and an explicit zero-correction EOP
//! provider. It prints the recovered J2, the tesseral term count, the Sun
//! distance and a LEO density sample. No trajectory is propagated.

#![allow(clippy::print_stdout)]

use siderust::{
    astro::{
        dsst::{
            air_sample, gravity_identity, solar_sample, sun_source, tesseral_spin, tesseral_terms,
            zonal_coefficients, Illumination,
        },
        dynamics::{
            density::ConstantDensity, forces::OMEGA_EARTH_RAD_S, gravity::LowDegreeEarth,
            AltitudeModel, AtmosphereRotation, OrbitState,
        },
        eop::NullEop,
    },
    coordinates::centers::Geocentric,
    coordinates::frames::ICRS,
    ephemeris::Vsop87Ephemeris,
    qtty::{density::KilogramsPerCubicMeter, Kilometers},
    time::JulianDate,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let epoch = JulianDate::new(2_451_545.0).into();
    let field = LowDegreeEarth;
    let identity = gravity_identity(&field, "EGM2008/low-degree-4")?;
    let zonal = zonal_coefficients(&field, identity.max_degree)?;
    let terms = tesseral_terms(
        &field,
        identity.max_degree as u32,
        identity.max_order as u32,
    )?;
    let spin = tesseral_spin(
        epoch,
        &NullEop,
        siderust::qtty::angular_rate::AngularRate::new(7.292_115_146_706_979e-5),
        siderust::qtty::angular_rate::AngularRate::new(1.0e-6),
    )?;
    let sun = sun_source(&Vsop87Ephemeris, epoch)?;
    let illumination = solar_sample::<siderust::astro::dynamics::forces::NoEclipse>(
        &Vsop87Ephemeris,
        epoch,
        Illumination::FullSun,
    )?;
    let state = OrbitState::<Geocentric, ICRS>::new(
        epoch,
        siderust::affn::cartesian::Position::new(7000.0, 0.0, 0.0),
        siderust::affn::cartesian::Velocity::new(0.0, 7.5, 0.0),
    );
    let air = air_sample(
        &ConstantDensity {
            rho: KilogramsPerCubicMeter::new(4.0e-13),
        },
        &state,
        AltitudeModel::Spherical {
            radius: Kilometers::new(6378.137),
        },
        AtmosphereRotation::Corotating {
            omega: OMEGA_EARTH_RAD_S,
        },
    )?;

    println!("gravity revision: {}", identity.revision);
    println!("J2: {:.8e}", zonal[0]);
    println!("tesseral terms: {}", terms.len());
    println!("ERA phase (rad): {:.6}", spin.phase.value());
    println!("Sun distance (km): {:.1}", sun.position.distance().value());
    println!("frozen exposure: {:.3}", illumination.exposure);
    println!("density (kg/m^3): {:.3e}", air.density.value());
    Ok(())
}
