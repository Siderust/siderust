// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Instantaneous radial footprints on a geocentric sphere.
//!
//! The footprint is the closed cap of visible surface points inside the cone.
//! Its center is the radial subsatellite point. Radial and surface-normal
//! nadir coincide on a sphere. Ellipsoidal geodetic nadir and off-axis cones
//! require separate projections because their boundaries need not be circles.
//! This geometric model excludes terrain, refraction and light time.
//!
//! For spacecraft radius `r`, sphere radius `R` and cone half-angle `a`,
//! the limb is at `asin(R/r)` from nadir. Inside the limb the sine rule in
//! the center–spacecraft–rim triangle gives the near intersection at central
//! angle `asin((r/R) sin a) − a`. At and beyond tangency the visible cap
//! ends at `acos(R/r)`. See [Washburn, Earth Coverage by Satellites in
//! Circular Orbit](https://faculty.nps.edu/awashburn/Files/Notes/EARTHCOV.pdf).
//! Only the instantaneous position is required here.

use super::PointedCone;
use crate::coordinates::centers::Geocentric;
#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Transcendental};
use affn::{cartesian::Position, ReferenceFrame};
use qtty::{angular::Radians, length::LengthUnit, Quantity};

/// Why a circular cap could not be projected.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum FootprintError {
    /// The reference sphere requires a finite, strictly positive radius.
    #[error("invalid reference sphere radius")]
    InvalidRadius,
    /// The spacecraft must have a finite radius strictly above the surface.
    #[error("expected a finite position outside the reference sphere")]
    InvalidPosition,
    /// Even the nearest edge of the cone misses the visible disk.
    #[error("sensor cone misses the sphere")]
    NoIntersection,
    /// The cone meets the disk but is off nadir.
    #[error("circular cap projection requires radial nadir")]
    OffNadir,
    /// A positive angle or length cannot be represented in the supplied units.
    #[error("footprint outside numerical range")]
    OutOfRange,
}

/// A circular cap on a sphere, in the spacecraft frame and length unit.
#[derive(Debug, Clone, Copy)]
pub struct SphericalFootprint<F: ReferenceFrame, U: LengthUnit> {
    center: Position<Geocentric, F, U>,
    sphere_radius: Quantity<U>,
    angular_radius: Radians,
    horizon_clipped: bool,
}

impl<F: ReferenceFrame, U: LengthUnit> SphericalFootprint<F, U> {
    /// Radial subsatellite point on the selected sphere in frame `F`.
    pub fn center(&self) -> &Position<Geocentric, F, U> {
        &self.center
    }

    /// Radius of the reference sphere in `U`.
    pub fn sphere_radius(&self) -> Quantity<U> {
        self.sphere_radius
    }

    /// Angle at Earth's center from the subsatellite point to the rim.
    pub fn angular_radius(&self) -> Radians {
        self.angular_radius
    }

    /// Great-circle distance along the sphere from cap center to rim in `U`.
    pub fn surface_radius(&self) -> Quantity<U> {
        self.sphere_radius * self.angular_radius.value()
    }

    /// True when the cone extends strictly beyond the apparent limb.
    pub fn horizon_clipped(&self) -> bool {
        self.horizon_clipped
    }
}

impl<F: ReferenceFrame> PointedCone<F> {
    /// Project this cone onto a sphere centered on Earth at the observation instant.
    ///
    /// Supply the position used for [radial nadir](super::CircularFov::radial_nadir)
    /// in the same frame and at the same epoch. For a ground footprint, transform
    /// once to Earth-fixed axes using the selected Earth orientation context,
    /// as in the [trajectory example](super::sensor). No rotation is implicit.
    /// The cone half-angle must be positive as required by [`super::CircularFov`].
    ///
    /// # Errors
    /// Returns [`FootprintError`] for invalid radii, non-exterior spacecraft,
    /// a missed disk, unsupported off-nadir pointing or numerical range failure.
    /// Axes within 16 machine epsilons in radians of nadir are treated as aligned
    /// to allow for vector normalization. At the limb, rounding can affect the
    /// clipping flag and the near-tangent radius is sensitive to aperture errors.
    ///
    /// ```compile_fail,E0308
    /// use siderust::coordinates::{centers::Geocentric, frames::{ECEF, TEME}};
    /// use siderust::affn::cartesian::Position;
    /// use siderust::mission::geometry::PointedCone;
    /// use siderust::qtty::{Kilometer, Kilometers};
    /// fn mixed(cone: PointedCone<ECEF>, p: Position<Geocentric, TEME, Kilometer>) {
    ///     cone.spherical_footprint(&p, Kilometers::new(6371.0)).unwrap();
    /// }
    /// ```
    pub fn spherical_footprint<U: LengthUnit>(
        &self,
        position: &Position<Geocentric, F, U>,
        sphere_radius: Quantity<U>,
    ) -> Result<SphericalFootprint<F, U>, FootprintError> {
        let radius = sphere_radius.value();
        if !radius.is_finite() || radius <= 0.0 {
            return Err(FootprintError::InvalidRadius);
        }
        let r = position.distance().value();
        if !r.is_finite() || r <= radius {
            return Err(FootprintError::InvalidPosition);
        }
        let nadir = self
            .aperture()
            .radial_nadir(position)
            .map_err(|_| FootprintError::InvalidPosition)?
            .boresight();
        let k = radius / r;
        if k == 0.0 {
            return Err(FootprintError::OutOfRange);
        }
        let height = (r - radius) / r;
        let tangent = (height * (1.0 + k)).sqrt();
        let limb = k.atan2(tangent);
        let a = self.aperture().half_angle().value();
        let offset = self.separation(nadir).value();
        if offset > a + limb {
            return Err(FootprintError::NoIntersection);
        }
        if offset > 16.0 * f64::EPSILON {
            return Err(FootprintError::OffNadir);
        }
        let angle = if a >= limb {
            tangent.atan2(k)
        } else {
            // With b = asin(sin(a)/k), tan((b-a)/2) =
            // (sin(b)-sin(a))/(cos(b)+cos(a)). Factor out the relative
            // height to retain small footprints near the surface.
            let sin_b = a.sin() / k;
            // Factor cos²(b) as sin(limb+a) sin(limb-a) / k².
            // Near tangency sin(b) can already have rounded to one.
            let cos_a = a.cos();
            let cos_b = ((cos_a + tangent * sin_b) * ((limb - a).sin() / k)).sqrt();
            2.0 * (height * sin_b).atan2(cos_a + cos_b)
        };
        let arc = radius * angle;
        if !arc.is_finite() || arc <= 0.0 {
            return Err(FootprintError::OutOfRange);
        }
        Ok(SphericalFootprint {
            center: (-nadir)
                .position(sphere_radius)
                .map_err(|_| FootprintError::OutOfRange)?,
            sphere_radius,
            angular_radius: Radians::new(angle),
            horizon_clipped: a > limb,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordinates::frames::ECEF;
    use crate::mission::geometry::{CircularFov, SensorError};
    use affn::cartesian::Direction;
    use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6};
    use qtty::length::{Kilometer, Kilometers, Meter};

    type Site = Position<Geocentric, ECEF, Kilometer>;

    fn project(p: &Site, angle: f64, radius: f64) -> SphericalFootprint<ECEF, Kilometer> {
        CircularFov::new(Radians::new(angle))
            .unwrap()
            .radial_nadir(p)
            .unwrap()
            .spherical_footprint(p, Kilometers::new(radius))
            .unwrap()
    }

    #[test]
    fn known_rim_recovered_at_different_altitudes() {
        // Construct a visible rim point on a 3-4-5 triangle and aim the
        // marginal ray directly at it. Independent of the inverse sine rule.
        for r in [7.0_f64, 10.0, 40.0] {
            let aperture = 3.0_f64.atan2(r - 4.0);
            let cap = project(&Site::new(r, 0., 0.), aperture, 5.);
            let theta = 3.0_f64.atan2(4.0);
            // Allow rounding through the forward and inverse trigonometry.
            assert!((cap.angular_radius().value() - theta).abs() < 1e-14);
            assert!((cap.surface_radius().value() - 5.0 * theta).abs() < 5e-14);
            assert!(!cap.horizon_clipped());
        }
    }

    #[test]
    fn tangent_and_wider_cones_stop_at_the_horizon() {
        let p = Site::new(10., 0., 0.);
        // At twice the sphere radius the tangent triangle is 30-60-90.
        for a in [FRAC_PI_6, FRAC_PI_6 + 1e-8, FRAC_PI_2] {
            let cap = project(&p, a, 5.);
            assert!((cap.angular_radius().value() - FRAC_PI_3).abs() < 1e-15);
            assert_eq!(cap.horizon_clipped(), a > FRAC_PI_6);
        }
        let inside = project(&p, FRAC_PI_6 - 1e-8, 5.);
        assert!(!inside.horizon_clipped());
        assert!(inside.angular_radius().value() < FRAC_PI_3);
    }

    #[test]
    fn grazing_ray_just_above_the_surface_stays_inside_the_limb() {
        let p = Site::new(1.0 + f64::EPSILON, 0., 0.);
        let horizon = project(&p, FRAC_PI_2, 1.);
        let inside = project(&p, FRAC_PI_2 - 2.2e-8, 1.);
        assert!(!inside.horizon_clipped());
        assert!(inside.angular_radius() < horizon.angular_radius());
    }

    #[test]
    fn zero_aperture_rejected_and_small_angle_limit_resolved() {
        assert_eq!(
            CircularFov::new(Radians::new(0.)),
            Err(SensorError::InvalidHalfAngle)
        );
        // At 1 m altitude the small-angle arc is height times aperture.
        // Relative O(a²) curvature terms are below 1e-14 at this aperture.
        let p = Site::new(6371.001, 0., 0.);
        let cap = project(&p, 1e-8, 6371.);
        let expected = (p.x().value() - 6371.) * 1e-8;
        assert!((cap.surface_radius().value() / expected - 1.).abs() < 1e-14);
    }

    #[test]
    fn rotation_and_unit_change_preserve_the_same_cap() {
        let p = Site::new(4200., 0., 5600.);
        let cap = project(&p, 0.2, 6371.);
        let axial = project(&Site::new(7000., 0., 0.), 0.2, 6371.);
        assert_eq!(cap.angular_radius(), axial.angular_radius());
        assert_eq!(cap.sphere_radius(), Kilometers::new(6371.));
        assert!((cap.center().x().value() - 0.6 * 6371.).abs() < 2e-12);
        assert!((cap.center().z().value() - 0.8 * 6371.).abs() < 2e-12);
        let cone = CircularFov::new(Radians::new(0.2))
            .unwrap()
            .radial_nadir(&p)
            .unwrap();
        let meters = cone
            .spherical_footprint(&p.to_unit::<Meter>(), cap.sphere_radius().to::<Meter>())
            .unwrap();
        assert!(
            (meters.surface_radius().to::<Kilometer>().value() - cap.surface_radius().value())
                .abs()
                < 1e-12
        );
    }

    #[test]
    fn invalid_geometry_misses_and_off_axis_intersections_are_distinct() {
        let p = Site::new(10., 0., 0.);
        let fov = CircularFov::new(Radians::new(0.1)).unwrap();
        let cone = fov.radial_nadir(&p).unwrap();
        let radius = Kilometers::new(5.);
        assert_eq!(
            cone.spherical_footprint(&p, Kilometers::new(f64::from_bits(1)))
                .unwrap_err(),
            FootprintError::OutOfRange
        );
        for r in [0., -1., f64::NAN, f64::INFINITY] {
            assert_eq!(
                cone.spherical_footprint(&p, Kilometers::new(r))
                    .unwrap_err(),
                FootprintError::InvalidRadius
            );
        }
        for r in [0., 4., 5., f64::INFINITY, f64::NAN] {
            assert_eq!(
                cone.spherical_footprint(&Site::new(r, 0., 0.), radius)
                    .unwrap_err(),
                FootprintError::InvalidPosition
            );
        }
        for (offset, error) in [
            (0.01_f64, FootprintError::OffNadir),
            (FRAC_PI_2, FootprintError::NoIntersection),
        ] {
            let pointed = fov
                .point(
                    Direction::new(-offset.cos(), offset.sin(), 0.)
                        .expect("finite nonzero direction"),
                )
                .unwrap();
            assert_eq!(pointed.spherical_footprint(&p, radius).unwrap_err(), error);
        }
    }
}
