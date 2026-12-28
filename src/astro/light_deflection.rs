// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Gravitational Light Deflection
//!
//! Applies the general-relativistic deflection of light by Solar-System
//! bodies (primarily the Sun, with optional planetary terms) to apparent
//! source directions.
//!
//! ## Scientific scope
//!
//! When light from a distant source passes near a massive body its path is
//! curved by the gravitational field, shifting the **apparent** direction
//! away from the deflector. The maximum solar deflection at the limb is the
//! classic Einstein value of **1.75″**; at 1 AU and 90° elongation the
//! deflection is still ≈ 4.07 mas, well above modern astrometric noise
//! floors. Jupiter and Saturn contribute up to ≈ 17 mas and ≈ 6 mas
//! respectively at small impact parameters and matter for sub-mas astrometry.
//!
//! ## Technical scope
//!
//! The deflection is computed using the IERS Conventions (2010) §7.1.1
//! vector formulation,
//!
//! ```text
//! δs = (2 G M / c² |q|) × [ (s · q̂) q̂ − (q̂ · s) s ] / (1 + q̂ · s),
//! ```
//!
//! where `s` is the unit direction toward the source and `q` the
//! observer-to-deflector vector in the BCRS. Schwarzschild radii for the
//! Sun, Jupiter and Saturn are precomputed from the IAU 2015 nominal mass
//! parameters. Convenience functions cover Sun-only deflection
//! ([`solar_deflection`]), single-body deflection ([`body_deflection`]) and
//! the full planetary chain ([`full_planetary_deflection`]).
//!
//! ## References
//!
//! * IAU 2000 Resolution B1.6
//! * IERS Conventions (2010), §7.1.1
//! * SOFA routines `iauLdsun`, `iauLd`
//! * Klioner, S. A. (2003), AJ 125, 1580

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};
use affn::cartesian::Displacement;
use affn::frames::ReferenceFrame;

use crate::coordinates::cartesian::direction;
use crate::qtty::{Arcsecond, Arcseconds, AstronomicalUnit, AstronomicalUnits, Radians};

/// Schwarzschild radius of the Sun in AU: 2 G M☉ / c².
///
/// Value: 1.97412574336e-8 AU (≈ 2953.25 m).
///
/// ## References
/// * IAU 2015 Resolution B3 (nominal solar mass parameter)
/// * IERS Conventions (2010), Table 1.1
const SOLAR_SCHWARZSCHILD_AU: f64 = 1.974_125_743_36e-8;

/// Schwarzschild radius of Jupiter in AU: 2 G M♃ / c².
///
/// Computed from `M♃ / M☉ = 1/1047.348644` (IAU 2015 nominal Jovian mass
/// parameter `GM♃ = 1.2668653e17 m³/s²`).
///
/// ## References
/// * IAU 2015 Resolution B3
/// * IERS Conventions (2010), Table 1.1
const JUPITER_SCHWARZSCHILD_AU: f64 = SOLAR_SCHWARZSCHILD_AU / 1_047.348_644;

/// Schwarzschild radius of Saturn in AU: 2 G M♄ / c².
///
/// Computed from `M♄ / M☉ = 1/3497.9018`.
///
/// ## References
/// * IAU 2015 Resolution B3
const SATURN_SCHWARZSCHILD_AU: f64 = SOLAR_SCHWARZSCHILD_AU / 3_497.901_8;

/// Apply solar gravitational light deflection to a source direction.
///
/// Given the unit direction vector of a source and the Sun-observer geometry,
/// this computes the apparent direction after accounting for the Sun's
/// gravitational field bending light rays.
///
/// ## Parameters
///
/// * `star`: Unit direction toward the source in frame `F` (BCRS/equatorial).
/// * `earth_sun_au`: Displacement from the Sun to the Earth/observer in AU (same frame `F`).
///
/// ## Returns
///
/// The deflected unit direction in frame `F`.
///
/// ## Notes
///
/// - Sources within ~5° of the Sun may need higher-order corrections not
///   included here.
/// - The deflection is computed in the BCRS; for GCRS applications the
///   difference is negligible (< 1 μas).
///
/// ## References
/// * SOFA routine `iauLdsun`
/// * IERS Conventions (2010), eq. 7.4
pub fn solar_deflection<F: ReferenceFrame>(
    star: direction::Direction<F>,
    earth_sun_au: Displacement<F, AstronomicalUnit>,
) -> direction::Direction<F> {
    body_deflection(
        star,
        earth_sun_au,
        AstronomicalUnits::new(SOLAR_SCHWARZSCHILD_AU),
    )
}

/// Apply the gravitational light deflection of an arbitrary deflecting body.
///
/// This is the body-agnostic form of [`solar_deflection`]: it accepts an
/// explicit Schwarzschild radius (in AU) so callers can model deflection by
/// Jupiter, Saturn, or any other body whose mass parameter is known.
///
/// Use the convenience wrapper [`jupiter_deflection`] or [`saturn_deflection`]
/// when the deflecting body is one of the well-known planetary deflectors
/// (≥ 1 mas at the limb).
///
/// ## Parameters
///
/// * `star`: Unit direction toward the source in frame `F` (BCRS/equatorial).
/// * `body_to_observer_au`: Displacement from the deflecting body to the
///   observer in AU (same frame `F`). Magnitude `|q|` enters the formula linearly.
/// * `schwarzschild_au`: `2 G M / c²` for the deflecting body, in AU.
///
/// ## References
/// * SOFA routine `iauLd`
/// * IERS Conventions (2010), eq. 7.4
/// * Klioner, S. A. (2003), AJ 125, 1580
pub fn body_deflection<F: ReferenceFrame>(
    star: direction::Direction<F>,
    body_to_observer_au: Displacement<F, AstronomicalUnit>,
    schwarzschild_au: AstronomicalUnits,
) -> direction::Direction<F> {
    let qx = body_to_observer_au.x().value();
    let qy = body_to_observer_au.y().value();
    let qz = body_to_observer_au.z().value();
    let q_mag = (qx * qx + qy * qy + qz * qz).sqrt();
    if q_mag < 1e-10 || schwarzschild_au.value() <= 0.0 {
        return star;
    }
    let q_hat = [qx / q_mag, qy / q_mag, qz / q_mag];
    let sx = star.x();
    let sy = star.y();
    let sz = star.z();
    let s_dot_q = sx * q_hat[0] + sy * q_hat[1] + sz * q_hat[2];
    let denom = 1.0 + s_dot_q;
    if denom.abs() < 1e-15 {
        return star;
    }
    let factor = schwarzschild_au.value() / q_mag;
    let f = factor / denom;
    let dx = sx + f * (q_hat[0] - s_dot_q * sx);
    let dy = sy + f * (q_hat[1] - s_dot_q * sy);
    let dz = sz + f * (q_hat[2] - s_dot_q * sz);
    direction::Direction::<F>::new(dx, dy, dz).expect("finite deflected direction")
}

/// Apply the Jovian gravitational light deflection.
///
/// The maximum deflection at Jupiter's limb is about **0.017″**. For a
/// source 5° away from Jupiter at conjunction, the residual deflection is
/// ~0.4 mas — large enough to matter for sub-mas astrometry.
///
/// `jupiter_to_observer_au` is the BCRS displacement from Jupiter to the observer.
/// Compute it as `r_observer − r_jupiter` from your ephemeris at the same
/// epoch as `star`.
///
/// ## References
/// * SOFA routine `iauLdsun` (this is the same algorithm with a different
///   Schwarzschild radius).
#[inline]
pub fn jupiter_deflection<F: ReferenceFrame>(
    star: direction::Direction<F>,
    jupiter_to_observer_au: Displacement<F, AstronomicalUnit>,
) -> direction::Direction<F> {
    body_deflection(
        star,
        jupiter_to_observer_au,
        AstronomicalUnits::new(JUPITER_SCHWARZSCHILD_AU),
    )
}

/// Apply the Saturnian gravitational light deflection.
///
/// The maximum deflection at Saturn's limb is about **0.006″**. This is
/// only relevant for sub-mas astrometry of sources within a few degrees of
/// Saturn.
///
/// `saturn_to_observer_au` is the BCRS displacement from Saturn to the observer.
#[inline]
pub fn saturn_deflection<F: ReferenceFrame>(
    star: direction::Direction<F>,
    saturn_to_observer_au: Displacement<F, AstronomicalUnit>,
) -> direction::Direction<F> {
    body_deflection(
        star,
        saturn_to_observer_au,
        AstronomicalUnits::new(SATURN_SCHWARZSCHILD_AU),
    )
}

/// Apply the Sun, Jupiter, and Saturn gravitational light deflection in
/// sequence.
///
/// This is the recommended call for sub-milliarcsecond astrometry: the
/// solar contribution dominates, but Jupiter and Saturn each contribute up
/// to ~17 mas / ~6 mas at their respective limbs. The Moon and Earth
/// contribute < 30 µas at their limbs and are not included here.
///
/// ## Arguments
///
/// * `star`: catalog (geometric) direction toward the source in frame `F`.
/// * `earth_sun_au`: Sun → observer displacement in AU.
/// * `earth_jupiter_au`: Jupiter → observer displacement in AU.
/// * `earth_saturn_au`: Saturn → observer displacement in AU.
///
/// ## Notes
///
/// The three deflectors are applied independently (their cross-terms are
/// negligible). The order of application affects the result only at the
/// `1e−14` rad level.
pub fn full_planetary_deflection<F: ReferenceFrame>(
    star: direction::Direction<F>,
    earth_sun_au: Displacement<F, AstronomicalUnit>,
    earth_jupiter_au: Displacement<F, AstronomicalUnit>,
    earth_saturn_au: Displacement<F, AstronomicalUnit>,
) -> direction::Direction<F> {
    let s = solar_deflection(star, earth_sun_au);
    let s = jupiter_deflection(s, earth_jupiter_au);
    saturn_deflection(s, earth_saturn_au)
}

/// Compute the magnitude of solar deflection for a source at a given
/// angular distance from the Sun.
///
/// ## Parameters
///
/// * `sun_angle`: Angular distance of the source from the Sun.
/// * `sun_distance`: Observer-Sun distance (typically ~1 AU).
///
/// ## Returns
///
/// The deflection angle in arcseconds ([`crate::qtty::Arcseconds`]).
///
/// ## Notes
///
/// Uses the weak-field first-order expression:
///
/// `Δθ = (2GM☉ / c²R) × cot(θ/2)`
///
/// where `R` is the Sun-observer distance and `θ` is the Sun-source elongation.
/// At `R = 1 AU` and `θ = 90°`, `Δθ ≈ 0.00407″` (4.07 mas).
#[inline]
pub fn solar_deflection_magnitude(
    sun_angle: Radians,
    sun_distance: AstronomicalUnits,
) -> Arcseconds {
    if sun_angle <= Radians::new(0.0) || sun_distance <= AstronomicalUnits::new(0.0) {
        return Arcseconds::new(0.0); // directly at the Sun, meaningless
    }

    // Δθ = (2GM/c²R) × cot(θ/2)
    let half = sun_angle * 0.5;
    let cot_half = half.cos() / half.sin().abs().max(1e-10);
    let scale_rad = AstronomicalUnits::new(SOLAR_SCHWARZSCHILD_AU) / sun_distance;
    Radians::new((scale_rad * cot_half).value()).to::<Arcsecond>()
}

/// Remove solar deflection from an apparent direction to get the geometric
/// (catalog) direction.
///
/// This is the inverse of [`solar_deflection`]: given the apparent (observed)
/// direction, compute the un-deflected direction.
///
/// For small deflections (which is always the case for the Sun at > a few
/// degrees), one iteration suffices. For sources very near the limb,
/// a second iteration can be applied.
///
/// ## Parameters
///
/// * `apparent`: Apparent unit direction in frame `F` (BCRS/equatorial).
/// * `earth_sun_au`: Displacement from the Sun to the Earth/observer in AU (same frame `F`).
///
/// ## Returns
///
/// The un-deflected unit direction in frame `F`.
pub fn solar_deflection_inverse<F: ReferenceFrame>(
    apparent: direction::Direction<F>,
    earth_sun_au: Displacement<F, AstronomicalUnit>,
) -> direction::Direction<F> {
    // Single iteration: apply negative deflection
    // For small angles: geometric ≈ apparent − δ(apparent)
    let deflected = solar_deflection(apparent, earth_sun_au);

    let gx = 2.0 * apparent.x() - deflected.x();
    let gy = 2.0 * apparent.y() - deflected.y();
    let gz = 2.0 * apparent.z() - deflected.z();

    // Re-normalize
    direction::Direction::<F>::new(gx, gy, gz).expect("finite geometric direction")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordinates::frames::EquatorialMeanJ2000 as EMJ2000;
    use crate::qtty::{Radian, Radians};

    #[test]
    fn deflection_at_ninety_deg_is_milliarcseconds() {
        // At 90° elongation and 1 AU: Δθ = (2GM/c²R) ≈ 0.00407″
        let angle = Radians::new(core::f64::consts::FRAC_PI_2);
        let defl = solar_deflection_magnitude(angle, AstronomicalUnits::new(1.0));
        let expected = Radians::new(SOLAR_SCHWARZSCHILD_AU)
            .to::<Arcsecond>()
            .value();
        assert!(
            (defl.value() - expected).abs() < 1e-9,
            "deflection at 90° = {}″, expected {}″",
            defl.value(),
            expected
        );
    }

    #[test]
    fn deflection_at_limb_is_about_1_75_arcsec() {
        // Solar angular radius at 1 AU is ~959.63 arcsec.
        let angle = Arcseconds::new(959.63).to::<Radian>();
        let defl = solar_deflection_magnitude(angle, AstronomicalUnits::new(1.0));
        assert!(
            (defl.value() - 1.75).abs() < 0.03,
            "limb deflection = {}″, expected ~1.75″",
            defl.value()
        );
    }

    #[test]
    fn deflection_decreases_with_distance() {
        let angle = Radians::new(0.5); // ~29°
        let d1 = solar_deflection_magnitude(angle, AstronomicalUnits::new(1.0));
        let d2 = solar_deflection_magnitude(angle, AstronomicalUnits::new(2.0));
        assert!(
            d1.value() > d2.value(),
            "deflection should decrease with Sun distance"
        );
        assert!(
            (d1.value() / d2.value() - 2.0).abs() < 0.01,
            "should scale as 1/R"
        );
    }

    #[test]
    fn vector_deflection_direction() {
        // Source at (1, 0, 0), Sun along (0, 0, -1) direction from observer
        // observer at 1 AU from Sun
        let star = direction::EquatorialMeanJ2000::new(1.0, 0.0, 0.0).unwrap();
        let earth_sun_au = Displacement::<EMJ2000, AstronomicalUnit>::new(
            AstronomicalUnits::new(0.0),
            AstronomicalUnits::new(0.0),
            AstronomicalUnits::new(-1.0),
        );

        let deflected = solar_deflection(star, earth_sun_au);

        // At 90° elongation and 1 AU, deflection is ~2GM/(c²R) ≈ 1.97e-8 rad.
        let angular_diff = (deflected.x() - star.x()).powi(2)
            + (deflected.y() - star.y()).powi(2)
            + (deflected.z() - star.z()).powi(2);
        let angular_diff = angular_diff.sqrt();
        let expected = SOLAR_SCHWARZSCHILD_AU;
        assert!(
            (angular_diff - expected).abs() < expected * 1e-3,
            "deflection magnitude = {} rad, expected {} rad",
            angular_diff,
            expected
        );
    }

    #[test]
    fn scalar_magnitude_matches_vector_case_at_ninety_deg() {
        let star = direction::EquatorialMeanJ2000::new(1.0, 0.0, 0.0).unwrap();
        let earth_sun_au = Displacement::<EMJ2000, AstronomicalUnit>::new(
            AstronomicalUnits::new(0.0),
            AstronomicalUnits::new(0.0),
            AstronomicalUnits::new(-1.0),
        );

        let deflected = solar_deflection(star, earth_sun_au);
        let chord = ((deflected.x() - star.x()).powi(2)
            + (deflected.y() - star.y()).powi(2)
            + (deflected.z() - star.z()).powi(2))
        .sqrt();
        let vec_deflection_arcsec = Radians::new(2.0 * (0.5 * chord).asin())
            .to::<Arcsecond>()
            .value();

        let scalar_deflection = solar_deflection_magnitude(
            Radians::new(core::f64::consts::FRAC_PI_2),
            AstronomicalUnits::new(1.0),
        )
        .value();

        assert!(
            (vec_deflection_arcsec - scalar_deflection).abs() < 1e-9,
            "vector={} arcsec, scalar={} arcsec",
            vec_deflection_arcsec,
            scalar_deflection
        );
    }

    #[test]
    fn no_deflection_when_at_sun() {
        let star = direction::EquatorialMeanJ2000::new(1.0, 0.0, 0.0).unwrap();
        let earth_sun_au = Displacement::<EMJ2000, AstronomicalUnit>::new(
            AstronomicalUnits::new(0.0),
            AstronomicalUnits::new(0.0),
            AstronomicalUnits::new(0.0),
        );
        let result = solar_deflection(star, earth_sun_au);
        assert_eq!(result.x(), star.x());
        assert_eq!(result.y(), star.y());
        assert_eq!(result.z(), star.z());
    }

    #[test]
    fn deflection_roundtrip() {
        // Apply deflection, then inverse, should recover original direction
        let star = direction::EquatorialMeanJ2000::new(0.6, 0.7, 0.3742).unwrap();
        let earth_sun_au = Displacement::<EMJ2000, AstronomicalUnit>::new(
            AstronomicalUnits::new(0.5),
            AstronomicalUnits::new(-0.3),
            AstronomicalUnits::new(0.8),
        );

        let deflected = solar_deflection(star, earth_sun_au);
        let recovered = solar_deflection_inverse(deflected, earth_sun_au);

        assert!(
            (recovered.x() - star.x()).abs() < 1e-10,
            "roundtrip mismatch x: {} vs {}",
            recovered.x(),
            star.x()
        );
        assert!(
            (recovered.y() - star.y()).abs() < 1e-10,
            "roundtrip mismatch y: {} vs {}",
            recovered.y(),
            star.y()
        );
        assert!(
            (recovered.z() - star.z()).abs() < 1e-10,
            "roundtrip mismatch z: {} vs {}",
            recovered.z(),
            star.z()
        );
    }
}
