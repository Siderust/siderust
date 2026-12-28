// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Ecliptic of Date Coordinate Transformations
//!
//! This module provides traits for converting between equatorial and ecliptic
//! coordinates using the ecliptic of date.
//!
//! ## Convention (SOFA `iauEcm06` parity)
//!
//! Following SOFA convention, this module uses IAU 2006 precession
//! and **mean** obliquity of date to rotate from the equatorial plane to
//! the ecliptic plane.  The ecliptic plane itself does not undergo nutation
//! (nutation only affects the CIP / equatorial pole), so "ecliptic of date"
//! as defined by SOFA is a purely precessional quantity.
//!
//! Ecliptic longitude is measured from the **mean equinox** of date.
//! For expert use with longitude from the **true equinox**, see
//! [`crate::astro::precession::gcrs_to_true_ecliptic_of_date_matrix`].
//!
//! ## Time Requirements
//!
//! EclipticMeanJ2000-of-date transformations require **TT** (Terrestrial Time) for:
//! - Precession calculations (IAU 2006 Fukushima-Williams)
//! - Mean obliquity evaluation
//!
//! ## Frame Compatibility
//!
//! These transformations connect:
//! - [`EquatorialMeanOfDate`] ↔ [`EclipticTrueOfDate`]
//! - [`ICRS`]/[`GCRS`] ↔ [`EclipticTrueOfDate`] (via precession matrix)
//!
//! Note: For J2000 ecliptic coordinates, use the time-independent [`crate::coordinates::frames::EclipticMeanJ2000`]
//! frame with [`crate::coordinates::transform::TransformFrame`].
//!
//! ## Usage
//!
//! ```rust
//! use siderust::coordinates::cartesian::Direction;
//! use siderust::coordinates::frames::{EquatorialMeanOfDate, EclipticTrueOfDate};
//! use siderust::coordinates::spherical;
//! use siderust::coordinates::transform::ecliptic_of_date::ToEclipticTrueOfDate;
//! use siderust::time::JulianDate;
//! use siderust::qtty::*;
//!
//! let jd_tt = siderust::JulianDate::new(2_451_545.0);
//! let equatorial = spherical::Direction::<EquatorialMeanOfDate>::new(45.0 * DEG, 30.0 * DEG).unwrap()
//!     .to_cartesian().expect("valid Cartesian projection");
//!
//! let ecliptic: Direction<EclipticTrueOfDate> = equatorial.to_ecliptic_of_date(&jd_tt);
//! ```

use crate::astro::precession;
use crate::coordinates::cartesian::Direction;
use crate::coordinates::frames::{EclipticTrueOfDate, EquatorialMeanOfDate, GCRS, ICRS};
use crate::qtty::{Degrees, Radians};
#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar, Transcendental};
use crate::time::JulianDate;
use core::f64::consts::TAU;

// =============================================================================
// ToEclipticTrueOfDate Trait
// =============================================================================

/// Convert coordinates to the ecliptic of date (SOFA `iauEcm06` convention).
///
/// This trait transforms directions to the ecliptic plane of date using
/// the IAU 2006 mean obliquity.  Ecliptic longitude is measured from
/// the mean equinox of date.
pub trait ToEclipticTrueOfDate {
    /// Convert this direction to ecliptic-of-date coordinates.
    ///
    /// # Arguments
    ///
    /// - `jd_tt`: Julian Date on the TT timescale (for precession/obliquity).
    ///
    /// # Returns
    ///
    /// A [`Direction<EclipticTrueOfDate>`] with:
    /// - EclipticMeanJ2000 longitude normalized to `[0°, 360°)`
    /// - EclipticMeanJ2000 latitude in `[-90°, +90°]`
    fn to_ecliptic_of_date(&self, jd_tt: &JulianDate) -> Direction<EclipticTrueOfDate>;
}

impl ToEclipticTrueOfDate for Direction<EquatorialMeanOfDate> {
    #[inline]
    fn to_ecliptic_of_date(&self, jd_tt: &JulianDate) -> Direction<EclipticTrueOfDate> {
        // Extract RA/Dec
        let spherical = self.to_spherical();
        let ra = Radians::from(spherical.azimuth_angle());
        let dec = Radians::from(spherical.polar_angle());

        // Convert to Cartesian
        let (sin_dec, cos_dec) = dec.sin_cos();
        let (sin_ra, cos_ra) = ra.sin_cos();
        let v_eq = [cos_dec * cos_ra, cos_dec * sin_ra, sin_dec];

        // Apply mean-of-date to ecliptic-of-date rotation (mean obliquity, SOFA convention)
        let rot = precession::mean_equatorial_to_ecliptic_of_date_matrix(*jd_tt);
        let v_ecl = rot.apply_array(v_eq);

        // Convert back to spherical
        let lon = v_ecl[1].atan2(v_ecl[0]).rem_euclid(TAU);
        let lat = v_ecl[2].clamp(-1.0, 1.0).asin();

        let spherical_ecl = affn::spherical::Direction::<EclipticTrueOfDate>::try_new(
            Degrees::new(lat.to_degrees()),
            Degrees::new(lon.to_degrees()),
        )
        .expect("finite spherical angles");
        spherical_ecl
            .to_cartesian()
            .expect("finite nonzero direction")
    }
}

impl ToEclipticTrueOfDate for Direction<ICRS> {
    #[inline]
    fn to_ecliptic_of_date(&self, jd_tt: &JulianDate) -> Direction<EclipticTrueOfDate> {
        // Extract RA/Dec
        let spherical = self.to_spherical();
        let ra = Radians::from(spherical.azimuth_angle());
        let dec = Radians::from(spherical.polar_angle());

        // Convert to Cartesian
        let (sin_dec, cos_dec) = dec.sin_cos();
        let (sin_ra, cos_ra) = ra.sin_cos();
        let v_eq = [cos_dec * cos_ra, cos_dec * sin_ra, sin_dec];

        // Apply ICRS/GCRS to ecliptic-of-date rotation (mean obliquity, SOFA convention)
        let rot = precession::gcrs_to_ecliptic_of_date_matrix(*jd_tt);
        let v_ecl = rot.apply_array(v_eq);

        // Convert back to spherical
        let lon = v_ecl[1].atan2(v_ecl[0]).rem_euclid(TAU);
        let lat = v_ecl[2].clamp(-1.0, 1.0).asin();

        let spherical_ecl = affn::spherical::Direction::<EclipticTrueOfDate>::try_new(
            Degrees::new(lat.to_degrees()),
            Degrees::new(lon.to_degrees()),
        )
        .expect("finite spherical angles");
        spherical_ecl
            .to_cartesian()
            .expect("finite nonzero direction")
    }
}

impl ToEclipticTrueOfDate for Direction<GCRS> {
    #[inline]
    fn to_ecliptic_of_date(&self, jd_tt: &JulianDate) -> Direction<EclipticTrueOfDate> {
        // Extract RA/Dec
        let spherical = self.to_spherical();
        let ra = Radians::from(spherical.azimuth_angle());
        let dec = Radians::from(spherical.polar_angle());

        // Convert to Cartesian
        let (sin_dec, cos_dec) = dec.sin_cos();
        let (sin_ra, cos_ra) = ra.sin_cos();
        let v_eq = [cos_dec * cos_ra, cos_dec * sin_ra, sin_dec];

        // Apply GCRS to ecliptic-of-date rotation (mean obliquity, SOFA convention)
        let rot = precession::gcrs_to_ecliptic_of_date_matrix(*jd_tt);
        let v_ecl = rot.apply_array(v_eq);

        // Convert back to spherical
        let lon = v_ecl[1].atan2(v_ecl[0]).rem_euclid(TAU);
        let lat = v_ecl[2].clamp(-1.0, 1.0).asin();

        let spherical_ecl = affn::spherical::Direction::<EclipticTrueOfDate>::try_new(
            Degrees::new(lat.to_degrees()),
            Degrees::new(lon.to_degrees()),
        )
        .expect("finite spherical angles");
        spherical_ecl
            .to_cartesian()
            .expect("finite nonzero direction")
    }
}

// =============================================================================
// FromEclipticTrueOfDate Trait
// =============================================================================

/// Convert coordinates from ecliptic-of-date frame using IAU 2006 precession.
///
/// This trait transforms directions from the mean ecliptic plane of date
/// back to equatorial frames.
pub trait FromEclipticTrueOfDate {
    /// Convert this ecliptic-of-date direction to equatorial mean-of-date coordinates.
    ///
    /// # Arguments
    ///
    /// - `jd_tt`: Julian Date on the TT timescale (for precession/obliquity).
    ///
    /// # Returns
    ///
    /// A [`Direction<EquatorialMeanOfDate>`] with:
    /// - Right ascension normalized to `[0°, 360°)`
    /// - Declination in `[-90°, +90°]`
    fn to_equatorial_mean_of_date(&self, jd_tt: &JulianDate) -> Direction<EquatorialMeanOfDate>;

    /// Convert this ecliptic-of-date direction to ICRS/GCRS coordinates.
    ///
    /// # Arguments
    ///
    /// - `jd_tt`: Julian Date on the TT timescale (for precession).
    ///
    /// # Returns
    ///
    /// A [`Direction<ICRS>`] with:
    /// - Right ascension normalized to `[0°, 360°)`
    /// - Declination in `[-90°, +90°]`
    fn to_icrs(&self, jd_tt: &JulianDate) -> Direction<ICRS>;
}

impl FromEclipticTrueOfDate for Direction<EclipticTrueOfDate> {
    #[inline]
    fn to_equatorial_mean_of_date(&self, jd_tt: &JulianDate) -> Direction<EquatorialMeanOfDate> {
        // Extract lon/lat
        let spherical = self.to_spherical();
        let lon = Radians::from(spherical.azimuth_angle());
        let lat = Radians::from(spherical.polar_angle());

        // Convert to Cartesian
        let (sin_lat, cos_lat) = lat.sin_cos();
        let (sin_lon, cos_lon) = lon.sin_cos();
        let v_ecl = [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat];

        // Apply ecliptic-of-date to mean-of-date rotation (SOFA convention)
        let rot = precession::ecliptic_of_date_to_mean_equatorial_matrix(*jd_tt);
        let v_eq = rot.apply_array(v_ecl);

        // Convert back to spherical
        let ra = v_eq[1].atan2(v_eq[0]).rem_euclid(TAU);
        let dec = v_eq[2].clamp(-1.0, 1.0).asin();

        let spherical_equ = affn::spherical::Direction::<EquatorialMeanOfDate>::try_new(
            Degrees::new(dec.to_degrees()),
            Degrees::new(ra.to_degrees()),
        )
        .expect("finite spherical angles");
        spherical_equ
            .to_cartesian()
            .expect("finite nonzero direction")
    }

    #[inline]
    fn to_icrs(&self, jd_tt: &JulianDate) -> Direction<ICRS> {
        // Extract lon/lat
        let spherical = self.to_spherical();
        let lon = Radians::from(spherical.azimuth_angle());
        let lat = Radians::from(spherical.polar_angle());

        // Convert to Cartesian
        let (sin_lat, cos_lat) = lat.sin_cos();
        let (sin_lon, cos_lon) = lon.sin_cos();
        let v_ecl = [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat];

        // Apply ecliptic-of-date to GCRS/ICRS rotation (SOFA convention)
        let rot = precession::ecliptic_of_date_to_gcrs_matrix(*jd_tt);
        let v_eq = rot.apply_array(v_ecl);

        // Convert back to spherical
        let ra = v_eq[1].atan2(v_eq[0]).rem_euclid(TAU);
        let dec = v_eq[2].clamp(-1.0, 1.0).asin();

        let spherical_equ = affn::spherical::Direction::<ICRS>::try_new(
            Degrees::new(dec.to_degrees()),
            Degrees::new(ra.to_degrees()),
        )
        .expect("finite spherical angles");
        spherical_equ
            .to_cartesian()
            .expect("finite nonzero direction")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qtty::*;

    #[test]
    fn roundtrip_mean_of_date_is_stable() {
        let jd_tt = crate::time::JulianDate::new(2_451_545.0);

        let ra = 1.0 * RAD;
        let dec = 0.5 * RAD;

        let spherical_equ = affn::spherical::Direction::<EquatorialMeanOfDate>::try_new(
            Degrees::new(dec.value().to_degrees()),
            Degrees::new(ra.value().to_degrees()),
        )
        .expect("finite spherical angles");
        let equatorial = spherical_equ
            .to_cartesian()
            .expect("valid Cartesian projection");
        let ecliptic = equatorial.to_ecliptic_of_date(&jd_tt);
        let back = ecliptic.to_equatorial_mean_of_date(&jd_tt);

        let orig_sph = equatorial.to_spherical();
        let back_sph = back.to_spherical();

        let dra = (Radians::from(back_sph.azimuth_angle()).value()
            - Radians::from(orig_sph.azimuth_angle()).value())
        .abs();
        let dra = dra.min(TAU - dra);
        let ddec = (Radians::from(back_sph.polar_angle()).value()
            - Radians::from(orig_sph.polar_angle()).value())
        .abs();

        assert!(dra < 1e-12, "RA roundtrip error too large: {dra}");
        assert!(ddec < 1e-12, "Dec roundtrip error too large: {ddec}");
    }

    #[test]
    fn roundtrip_icrs_is_stable() {
        let jd_tt = crate::time::JulianDate::new(2_451_545.0);

        let ra = 1.0 * RAD;
        let dec = 0.5 * RAD;

        let spherical_icrs = affn::spherical::Direction::<ICRS>::try_new(
            Degrees::new(dec.value().to_degrees()),
            Degrees::new(ra.value().to_degrees()),
        )
        .expect("finite spherical angles");
        let icrs = spherical_icrs
            .to_cartesian()
            .expect("valid Cartesian projection");
        let ecliptic = icrs.to_ecliptic_of_date(&jd_tt);
        let back = ecliptic.to_icrs(&jd_tt);

        let orig_sph = icrs.to_spherical();
        let back_sph = back.to_spherical();

        let dra = (Radians::from(back_sph.azimuth_angle()).value()
            - Radians::from(orig_sph.azimuth_angle()).value())
        .abs();
        let dra = dra.min(TAU - dra);
        let ddec = (Radians::from(back_sph.polar_angle()).value()
            - Radians::from(orig_sph.polar_angle()).value())
        .abs();

        assert!(dra < 1e-12, "RA roundtrip error too large: {dra}");
        assert!(ddec < 1e-12, "Dec roundtrip error too large: {ddec}");
    }

    #[test]
    fn ecliptic_of_date_has_correct_obliquity() {
        // At J2000, the mean obliquity should be approximately 23.439279444444445°
        let jd_tt = crate::J2000;

        // A point on the equatorial equator (RA = 0°, Dec = 0°) should be on the ecliptic
        let spherical_equ =
            affn::spherical::Direction::<EquatorialMeanOfDate>::try_new(0.0 * DEG, 0.0 * DEG)
                .expect("finite spherical angles");
        let equatorial = spherical_equ
            .to_cartesian()
            .expect("valid Cartesian projection");
        let ecliptic = equatorial.to_ecliptic_of_date(&jd_tt);

        let sph = ecliptic.to_spherical();
        // Should be at ecliptic longitude ~0°, latitude ~0°
        assert!(
            Radians::from(sph.polar_angle()).abs() < 1e-10 * RAD,
            "Expected ecliptic latitude near 0"
        );

        // A point at the north celestial pole (Dec = 90°) should be at the ecliptic pole
        let spherical_north =
            affn::spherical::Direction::<EquatorialMeanOfDate>::try_new(90.0 * DEG, 0.0 * DEG)
                .expect("finite spherical angles");
        let north_pole = spherical_north
            .to_cartesian()
            .expect("valid Cartesian projection");
        let ecl_north = north_pole.to_ecliptic_of_date(&jd_tt);

        let sph_north = ecl_north.to_spherical();
        // Should be at ecliptic north pole (lat = 90° - obliquity)
        let obliquity_rad = 23.439279444444445_f64.to_radians();
        let expected_lat = core::f64::consts::FRAC_PI_2 - obliquity_rad;

        assert!(
            (Radians::from(sph_north.polar_angle()).value() - expected_lat).abs() < 1e-6,
            "EclipticMeanJ2000 latitude mismatch at north pole"
        );
    }
}
