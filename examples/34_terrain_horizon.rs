// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Compare a star's geometric horizon coordinates with a synthetic WGS84
//! terrain profile. Run with `cargo run --features terrain --example 34_terrain_horizon`.

#![allow(clippy::print_stdout)]

use siderust::astro::eop::NullEop;
use siderust::bodies::solar_system::Earth;
use siderust::coordinates::{
    frames::EquatorialTrueOfDate,
    spherical::Direction,
    surface::SurfaceSite,
    transform::{context::DefaultEphemeris, horizontal::project_direction_with, AstroContext},
};
use siderust::mission::geometry::{terrain::HorizonSampling, TerrainMask};
use siderust::qtty::{Degree, Radians, DEG, M};
use std::convert::Infallible;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // The instrument is 2 m above an equatorial plain of ellipsoidal height 100 m.
    let site = SurfaceSite::<Earth>::new(0. * DEG, 0. * DEG, 102. * M)?;
    let grid = HorizonSampling {
        azimuth_step: Radians::from(2. * DEG),
        radial_step: 100. * M,
        max_distance: 5000. * M,
        max_samples: 10_000,
    };
    let mask = TerrainMask::from_elevations(&site, grid, |point| {
        // A 200 m ridge runs north-south roughly 1 km east of the site.
        let ridge = (0.008..=0.012).contains(&point.lon().value());
        Ok::<_, Infallible>(if ridge { 300. * M } else { 100. * M })
    })?;

    // Illustrative true-of-date sightline at J2000 TT. Explicitly assume
    // UT1 = UTC and zero pole offsets for this offline example.
    let ctx = AstroContext::<DefaultEphemeris, NullEop>::default();
    let star = Direction::<EquatorialTrueOfDate>::new(5. * DEG, 0. * DEG)?;
    let sky = project_direction_with(&star, &site.to_geodetic()?, siderust::J2000, &ctx);
    let az = Radians::from(sky.az());
    let alt = Radians::from(sky.alt());
    println!(
        "Azimuth {:.2}°, altitude {:.2}°, terrain {:.2}°, clears terrain: {}",
        sky.az().value(),
        sky.alt().value(),
        mask.elevation_at(az).to::<Degree>().value(),
        mask.clears(az, alt)
    );
    Ok(())
}
