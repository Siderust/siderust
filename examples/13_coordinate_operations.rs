// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Coordinate Operations Example
//!
//! Demonstrates what you can do with spherical/cartesian coordinate types:
//! angular separation (Vincenty formula), cross-validation against the
//! cartesian dot product, Euclidean 3D distance, and how type safety prevents
//! accidentally mixing incompatible coordinate systems.
//!
//! Run with: `cargo run --example 13_coordinate_operations`
#![allow(clippy::print_stdout)]

use siderust::coordinates::spherical;
use siderust::qtty::*;

fn main() {
    println!("=== Siderust Coordinate Operations Example ===\n");

    // =========================================================================
    // 1. Angular Separation, Spherical Directions
    // =========================================================================
    println!("1. ANGULAR SEPARATION (SPHERICAL DIRECTIONS)");
    println!("---------------------------------------------");

    // Two well-known stars using EquatorialMeanJ2000 directions.
    // Constructor: new(ra, dec), azimuth first, matching IAU naming.
    let polaris = spherical::direction::EquatorialMeanJ2000::new(
        Degrees::new(37.9546), // Right Ascension
        Degrees::new(89.2641), // Declination
    )
    .unwrap();
    let sirius = spherical::direction::EquatorialMeanJ2000::new(
        Degrees::new(101.2872), // Right Ascension
        Degrees::new(-16.7161), // Declination
    )
    .unwrap();

    let sep = polaris.angular_separation(&sirius).to::<Degree>();
    println!(
        "Polaris  (RA={:.4}, Dec={:.4})",
        polaris.ra(),
        polaris.dec()
    );
    println!("Sirius   (RA={:.4}, Dec={:.4})", sirius.ra(), sirius.dec());
    println!("  Angular separation = {:.4}\n", sep);

    // Nearby pair, separation should be about 0.66°
    let star_a =
        spherical::direction::EquatorialMeanJ2000::new(Degrees::new(10.0), Degrees::new(30.0))
            .unwrap();
    let star_b =
        spherical::direction::EquatorialMeanJ2000::new(Degrees::new(10.5), Degrees::new(30.5))
            .unwrap();
    let close_sep = star_a.angular_separation(&star_b).to::<Degree>();
    println!("Nearby pair (0.5° apart in both RA and Dec):");
    println!("  Angular separation = {:.4}\n", close_sep);

    // Self-separation must be exactly 0
    let self_sep = polaris.angular_separation(&polaris).to::<Degree>();
    println!(
        "Self-separation of Polaris = {:.6}  (must be 0)\n",
        self_sep
    );

    // =========================================================================
    // 2. Cross-Validation: Spherical Vincenty vs. Cartesian Dot Product
    // =========================================================================
    println!("2. CROSS-VALIDATION: SPHERICAL vs. CARTESIAN");
    println!("---------------------------------------------");

    // Convert spherical directions to Cartesian unit vectors
    let polaris_cart = polaris.to_cartesian().unwrap();
    let sirius_cart = sirius.to_cartesian().unwrap();

    // angular_separation returns a typed angle in radians
    let angle_rad = polaris_cart.angular_separation(&sirius_cart);
    let angle_deg = angle_rad.to::<Degree>();

    println!(
        "Polaris cartesian: ({:.4}, {:.4}, {:.4})",
        polaris_cart.x(),
        polaris_cart.y(),
        polaris_cart.z()
    );
    println!(
        "Sirius  cartesian: ({:.4}, {:.4}, {:.4})",
        sirius_cart.x(),
        sirius_cart.y(),
        sirius_cart.z()
    );
    println!(
        "  angular_separation (Cartesian)         = {:.6} = {:.4}",
        angle_rad, angle_deg
    );
    println!("  angular_separation (Vincenty) = {:.4}", sep);
    println!(
        "  Difference                   = {:.2e}  (near machine epsilon)\n",
        (angle_deg - sep).abs()
    );

    // =========================================================================
    // 3. Dot Product and Perpendicularity
    // =========================================================================
    println!("3. DOT PRODUCT");
    println!("--------------");

    // North celestial pole and a point on the equator are perpendicular
    let north_pole =
        spherical::direction::EquatorialMeanJ2000::new(Degrees::new(0.0), Degrees::new(90.0))
            .unwrap()
            .to_cartesian()
            .unwrap();
    let equatorial =
        spherical::direction::EquatorialMeanJ2000::new(Degrees::new(0.0), Degrees::new(0.0))
            .unwrap()
            .to_cartesian()
            .unwrap();

    println!(
        "dot(North Pole, Equatorial point)   = {:.6}  (must be  0)",
        north_pole.dot(&equatorial)
    );

    // Anti-Polaris: opposite direction on the sky
    let anti_polaris =
        spherical::direction::EquatorialMeanJ2000::new(polaris.ra() + 180.0 * DEG, -polaris.dec())
            .unwrap()
            .to_cartesian()
            .unwrap();
    println!(
        "dot(Polaris, anti-Polaris)          = {:.6}  (must be -1)\n",
        polaris_cart.dot(&anti_polaris)
    );

    // =========================================================================
    // 4. Euclidean Distance Between Spherical Positions
    // =========================================================================
    println!("4. EUCLIDEAN DISTANCE BETWEEN SPHERICAL POSITIONS");
    println!("--------------------------------------------------");

    // Approximate heliocentric ecliptic positions (lon, lat, distance)
    let earth = spherical::position::EclipticMeanJ2000::<AstronomicalUnit>::new(
        Degrees::new(100.0), // ecliptic longitude
        Degrees::new(0.0),   // ecliptic latitude
        1.0,                 // 1 AU
    )
    .unwrap();
    let mars = spherical::position::EclipticMeanJ2000::<AstronomicalUnit>::new(
        Degrees::new(200.0), // ecliptic longitude (~100° further)
        Degrees::new(2.0),   // ecliptic latitude
        1.524,               // ~1.524 AU
    )
    .unwrap();

    // Position is Copy, so we can pass by value freely.
    let eu_dist = earth.try_distance_to(&mars).unwrap();
    let ang_sep_pos = earth
        .direction()
        .angular_separation(&mars.direction())
        .to::<Degree>();

    println!("Earth (lon=100°, lat=0°, r=1.000 AU)");
    println!("Mars  (lon=200°, lat=2°, r=1.524 AU)");
    println!("  Euclidean 3D distance  = {:.4}", eu_dist);
    println!("  Angular separation     = {:.4}\n", ang_sep_pos);

    // =========================================================================
    // 5. Same Operations from Cartesian Positions
    // =========================================================================
    println!("5. CARTESIAN POSITION OPERATIONS");
    println!("---------------------------------");

    let earth_cart = earth.to_cartesian().unwrap();
    let mars_cart = mars.to_cartesian().unwrap();

    let eu_dist_cart = earth_cart.try_distance_to(&mars_cart).unwrap();
    println!("Earth cartesian: {earth_cart}");
    println!("Mars  cartesian: {mars_cart}");
    println!(
        "  Euclidean distance = {:.4}  (matches spherical)",
        eu_dist_cart
    );

    // Vector difference gives displacement vector
    let diff = mars_cart - earth_cart;
    println!("  Mars − Earth vector: {}", diff);
    println!("  |Mars − Earth|      = {:.4}\n", diff.magnitude());

    // =========================================================================
    // 6. Ecliptic Directions, Same API, Different Frame
    // =========================================================================
    println!("6. ECLIPTIC AND EQUATORIAL DIRECTIONS");
    println!("--------------------------------------");

    // EclipticMeanJ2000 uses lon/lat convention
    let vernal_equinox = spherical::direction::EclipticMeanJ2000::new(
        Degrees::new(0.0), // ecliptic longitude
        Degrees::new(0.0), // ecliptic latitude
    )
    .unwrap();
    let summer_solstice = spherical::direction::EclipticMeanJ2000::new(
        Degrees::new(90.0), // 90° along ecliptic
        Degrees::new(0.0),
    )
    .unwrap();

    let equinox_to_solstice = vernal_equinox
        .angular_separation(&summer_solstice)
        .to::<Degree>();
    println!(
        "Vernal Equinox  → Summer Solstice angular sep = {:.4}  (must be 90°)",
        equinox_to_solstice
    );

    let ecliptic_north = spherical::direction::EclipticMeanJ2000::new(
        Degrees::new(0.0),
        Degrees::new(90.0), // ecliptic north pole
    )
    .unwrap();
    let ecliptic_to_equinox = ecliptic_north
        .angular_separation(&vernal_equinox)
        .to::<Degree>();
    println!(
        "Ecliptic North Pole → Vernal Equinox ang. sep = {:.4}  (must be 90°)\n",
        ecliptic_to_equinox
    );

    println!("  Type safety note: EclipticMeanJ2000 and EquatorialMeanJ2000");
    println!("  directions are distinct types, the compiler prevents mixing them.");
    println!("  angular_separation only compiles for directions in the same frame.\n");

    println!("=== Example Complete ===");
}
