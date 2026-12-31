// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Serde roundtrip tests for coordinate types.
//!
//! These tests verify that all coordinate types can be serialized to JSON
//! and deserialized back without data loss.

#![cfg(feature = "serde")]

use siderust::coordinates::{cartesian, centers, frames, frames::ECEF, spherical};
use siderust::qtty::{self, *};

// =============================================================================
// Cartesian Direction Tests
// =============================================================================

#[test]
fn test_cartesian_direction_roundtrip() {
    let dir = cartesian::Direction::<frames::ICRS>::new(1.0, 2.0, 2.0).unwrap();

    let json = serde_json::to_string(&dir).expect("serialize direction");
    let recovered: cartesian::Direction<frames::ICRS> =
        serde_json::from_str(&json).expect("deserialize direction");

    assert!((dir.x() - recovered.x()).abs() < 1e-12);
    assert!((dir.y() - recovered.y()).abs() < 1e-12);
    assert!((dir.z() - recovered.z()).abs() < 1e-12);
}

// =============================================================================
// Cartesian Position Tests
// =============================================================================

#[test]
fn test_cartesian_position_geocentric_roundtrip() {
    let pos = cartesian::Position::<centers::Geocentric, frames::ICRS, AstronomicalUnit>::new(
        1.0, 0.5, -0.25,
    );

    let json = serde_json::to_string(&pos).expect("serialize position");
    let recovered: cartesian::Position<centers::Geocentric, frames::ICRS, AstronomicalUnit> =
        serde_json::from_str(&json).expect("deserialize position");

    assert!((pos.x().value() - recovered.x().value()).abs() < 1e-12);
    assert!((pos.y().value() - recovered.y().value()).abs() < 1e-12);
    assert!((pos.z().value() - recovered.z().value()).abs() < 1e-12);
}

#[test]
fn test_cartesian_position_heliocentric_roundtrip() {
    let pos =
        cartesian::Position::<centers::Heliocentric, frames::EclipticMeanJ2000, Kilometer>::new(
            1.496e8, 0.0, 0.0,
        );

    let json = serde_json::to_string(&pos).expect("serialize position");
    let recovered: cartesian::Position<
        centers::Heliocentric,
        frames::EclipticMeanJ2000,
        Kilometer,
    > = serde_json::from_str(&json).expect("deserialize position");

    assert!((pos.x().value() - recovered.x().value()).abs() < 1e-6);
}

// =============================================================================
// Cartesian Vector/Displacement Tests
// =============================================================================

#[test]
fn test_cartesian_displacement_roundtrip() {
    let disp = cartesian::Displacement::<frames::ICRS, Meter>::new(100.0, 200.0, 300.0);

    let json = serde_json::to_string(&disp).expect("serialize displacement");
    let recovered: cartesian::Displacement<frames::ICRS, Meter> =
        serde_json::from_str(&json).expect("deserialize displacement");

    assert!((disp.x().value() - recovered.x().value()).abs() < 1e-12);
    assert!((disp.y().value() - recovered.y().value()).abs() < 1e-12);
    assert!((disp.z().value() - recovered.z().value()).abs() < 1e-12);
}

#[test]
fn test_cartesian_velocity_roundtrip() {
    type KmPerSec = Per<Kilometer, qtty::unit::Second>;
    let vel = cartesian::Velocity::<frames::ICRS, KmPerSec>::new(10.0, 20.0, 30.0);

    let json = serde_json::to_string(&vel).expect("serialize velocity");
    let recovered: cartesian::Velocity<frames::ICRS, KmPerSec> =
        serde_json::from_str(&json).expect("deserialize velocity");

    assert!((vel.x().value() - recovered.x().value()).abs() < 1e-12);
    assert!((vel.y().value() - recovered.y().value()).abs() < 1e-12);
    assert!((vel.z().value() - recovered.z().value()).abs() < 1e-12);
}

// =============================================================================
// Spherical Direction Tests
// =============================================================================

#[test]
fn test_spherical_direction_icrs_roundtrip() {
    let dir = spherical::Direction::<frames::ICRS>::new(120.0 * DEG, 45.0 * DEG).unwrap();

    let json = serde_json::to_string(&dir).expect("serialize spherical direction");
    let recovered: spherical::Direction<frames::ICRS> =
        serde_json::from_str(&json).expect("deserialize spherical direction");

    assert!((dir.ra().value() - recovered.ra().value()).abs() < 1e-12);
    assert!((dir.dec().value() - recovered.dec().value()).abs() < 1e-12);
}

#[test]
fn test_spherical_direction_ecliptic_roundtrip() {
    let dir =
        spherical::Direction::<frames::EclipticMeanJ2000>::new(45.0 * DEG, 7.0 * DEG).unwrap();

    let json = serde_json::to_string(&dir).expect("serialize spherical direction");
    let recovered: spherical::Direction<frames::EclipticMeanJ2000> =
        serde_json::from_str(&json).expect("deserialize spherical direction");

    assert!((dir.polar_angle().value() - recovered.polar_angle().value()).abs() < 1e-12);
    assert!((dir.azimuth_angle().value() - recovered.azimuth_angle().value()).abs() < 1e-12);
}

// =============================================================================
// Spherical Position Tests
// =============================================================================

#[test]
fn test_spherical_position_heliocentric_roundtrip() {
    let pos = spherical::Position::<
        centers::Heliocentric,
        frames::EclipticMeanJ2000,
        AstronomicalUnit,
    >::from_canonical(
        7.0 * DEG,   // latitude
        120.0 * DEG, // longitude
        1.5 * AU,    // distance
    )
    .unwrap();

    let json = serde_json::to_string(&pos).expect("serialize spherical position");
    let recovered: spherical::Position<
        centers::Heliocentric,
        frames::EclipticMeanJ2000,
        AstronomicalUnit,
    > = serde_json::from_str(&json).expect("deserialize spherical position");

    assert!((pos.polar_angle().value() - recovered.polar_angle().value()).abs() < 1e-12);
    assert!((pos.azimuth_angle().value() - recovered.azimuth_angle().value()).abs() < 1e-12);
    assert!((pos.radial_distance().value() - recovered.radial_distance().value()).abs() < 1e-12);
}

// =============================================================================
// Center Types Tests
// =============================================================================

#[test]
fn test_observer_site_roundtrip() {
    let site = centers::Geodetic::<ECEF>::new(
        -17.8947 * DEG, // longitude (La Palma)
        28.7636 * DEG,  // latitude
        2396.0 * M,     // height
    )
    .unwrap();

    let json = serde_json::to_string(&site).expect("serialize observer site");
    let recovered: centers::Geodetic<ECEF> =
        serde_json::from_str(&json).expect("deserialize observer site");

    assert!((site.longitude().value() - recovered.longitude().value()).abs() < 1e-12);
    assert!((site.latitude().value() - recovered.latitude().value()).abs() < 1e-12);
    assert!(
        (site.ellipsoidal_height().value() - recovered.ellipsoidal_height().value()).abs() < 1e-12
    );
}

#[test]
fn test_orbit_reference_center_roundtrip() {
    let center = centers::OrbitReferenceCenter::Heliocentric;

    let json = serde_json::to_string(&center).expect("serialize orbit reference center");
    let recovered: centers::OrbitReferenceCenter =
        serde_json::from_str(&json).expect("deserialize orbit reference center");

    assert_eq!(center, recovered);
}

// =============================================================================
// Frame Types Tests
// =============================================================================

#[test]
fn test_frame_types_roundtrip() {
    // Test that frame marker types serialize as unit structs
    let icrs = frames::ICRS;
    let ecliptic = frames::EclipticMeanJ2000;
    let horizontal = frames::Horizontal;

    let json_icrs = serde_json::to_string(&icrs).expect("serialize ICRS");
    let json_ecliptic = serde_json::to_string(&ecliptic).expect("serialize EclipticMeanJ2000");
    let json_horizontal = serde_json::to_string(&horizontal).expect("serialize Horizontal");

    assert_eq!(json_icrs, "null"); // unit structs serialize as null
    assert_eq!(json_ecliptic, "null");
    assert_eq!(json_horizontal, "null");

    let _: frames::ICRS = serde_json::from_str(&json_icrs).expect("deserialize ICRS");
    let _: frames::EclipticMeanJ2000 =
        serde_json::from_str(&json_ecliptic).expect("deserialize EclipticMeanJ2000");
    let _: frames::Horizontal =
        serde_json::from_str(&json_horizontal).expect("deserialize Horizontal");
}

// =============================================================================
// Time Types Tests
// =============================================================================

#[test]
fn test_julian_date_roundtrip() {
    use siderust::time::JulianDate;

    let jd = JulianDate::try_new(Days::new(2451545.0)).unwrap(); // J2000

    let json = serde_json::to_string(&jd).expect("serialize julian date");
    let recovered: JulianDate = serde_json::from_str(&json).expect("deserialize julian date");

    assert!((jd.raw().value() - recovered.raw().value()).abs() < 1e-12);
}

#[test]
fn test_modified_julian_date_roundtrip() {
    use siderust::time::ModifiedJulianDate;

    let mjd = ModifiedJulianDate::new(51544.5); // J2000 in MJD

    let json = serde_json::to_string(&mjd).expect("serialize modified julian date");
    let recovered: ModifiedJulianDate =
        serde_json::from_str(&json).expect("deserialize modified julian date");

    assert!((mjd.raw().value() - recovered.raw().value()).abs() < 1e-12);
}

#[test]
fn published_0_19_coordinate_payloads_roundtrip() {
    // Produced by the default features of the published siderust 0.19.0 crate.
    // The Rust types supply the units, frames and time scales to the reader.
    let published = serde_json::json!({
        "frame": null,
        "geocentric": { "xyz": [1.0, 0.5, -0.25] },
        "jd": 2451545.0,
        "mjd": 51544.5,
        "reference_center": "Heliocentric",
        "site": { "height": 2396.0, "lat_deg": 28.75, "lon_deg": -17.5 },
        "spherical": { "distance": 1.5, "lat": 7.0, "lon": 120.0 },
        "topocentric": {
            "alt": 30.0, "az": 45.0, "distance": 1000.0,
            "center_params": { "height": 2396.0, "lat_deg": 28.75, "lon_deg": -17.5 }
        }
    });
    #[derive(serde::Serialize, serde::Deserialize)]
    struct Payload {
        frame: frames::ICRS,
        geocentric: cartesian::Position<centers::Geocentric, frames::ICRS, AstronomicalUnit>,
        jd: siderust::time::JulianDate,
        mjd: siderust::time::ModifiedJulianDate,
        reference_center: centers::OrbitReferenceCenter,
        site: centers::Geodetic<ECEF>,
        spherical:
            spherical::Position<centers::Heliocentric, frames::EclipticMeanJ2000, AstronomicalUnit>,
        topocentric: spherical::Position<centers::Topocentric, frames::Horizontal, Meter>,
    }

    let recovered: Payload = serde_json::from_value(published.clone()).unwrap();
    assert_eq!(serde_json::to_value(recovered).unwrap(), published);
}
