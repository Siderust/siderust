// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Circular sensor geometry at one instant.
//!
//! The boresight is the instrument's +Z axis expressed in the caller's frame.
//! Roll about that axis has no effect on a circular field of view. A spacecraft
//! attitude provider can rotate a mounting axis into the inertial frame at the
//! observation epoch through [`CircularFov::point_with_attitude`].
//! For rectangular sensors the two transverse axes also matter.
//!
//! Containment tests only angular separation. An accepted ray can miss Earth,
//! or a target can be occulted. No surface intersection, terrain, refraction,
//! light time or propagation is implicit. Use [`PointedCone::spherical_footprint`]
//! for a radial projection onto an explicit geocentric sphere.
//!
//! # From a trajectory to Earth-fixed nadir
//!
//! Sample the trajectory and rotate the position at the **same TT epoch**.
//! This example explicitly selects [`NullEop`](crate::astro::eop::NullEop)
//! (UT1 = UTC and zero polar motion) for illustration. With measured Earth
//! orientation, propagate coverage errors from `try_eop_at_tt`.
//!
//! ```
//! use siderust::astro::{eop::NullEop, sgp4::TlePropagator};
//! use siderust::coordinates::frames::ECEF;
//! use siderust::coordinates::transform::{AstroContext, PositionAstroExt, context::DefaultEphemeris};
//! use siderust::formats::tle::parse_3le;
//! use siderust::mission::geometry::CircularFov;
//! use siderust::qtty::{Kilometers, Radians};
//! use siderust::time::{JulianDate, TT, JD};
//! use siderust::trajectory::GeocentricTrajectory;
//!
//! let tle = parse_3le(
//!     "ISS (ZARYA)",
//!     "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
//!     "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
//! ).unwrap();
//! let orbit = TlePropagator::from_tle(&tle).unwrap();
//! let tt: JulianDate = tle.epoch.to::<TT>().to::<JD>();
//! let ctx = AstroContext::<DefaultEphemeris, NullEop>::default();
//! ctx.try_eop_at_tt(tt).unwrap();
//! let position = orbit.position_at(tt.into()).unwrap().to_frame_with::<ECEF, _>(&tt, &ctx);
//! let cone = CircularFov::new(Radians::new(0.2)).unwrap().radial_nadir(&position).unwrap();
//! let outward = position.direction().unwrap();
//! assert!(cone.contains(-outward).unwrap());
//! assert!(!cone.contains(outward).unwrap());
//! // Use that same Earth-fixed sample and an illustrative spherical Earth.
//! let footprint = cone.spherical_footprint(&position, Kilometers::new(6371.0)).unwrap();
//! assert!(footprint.surface_radius().value() > 0.0);
//! assert!(!footprint.horizon_clipped());
//! ```

use super::Fov;
use crate::coordinates::centers::Geocentric;
use crate::mission::attitude::AttitudeHandle;
#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Transcendental};
use affn::cartesian::{Direction, Position, XYZ};
use affn::ReferenceFrame;
use core::f64::consts::FRAC_PI_2;
use principia::{
    attitude::{evaluate, Provider},
    frames::InertialFrame,
    PrincipiaError,
};
use qtty::{angular::Radians, length::LengthUnit};
use tempoch::{ContinuousScale, Time};

/// Invalid sensor configuration or geometry.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum SensorError {
    /// The forward cone must have positive aperture and at most hemispherical coverage.
    #[error("sensor half-angle must be finite and in (0, π/2] radians")]
    InvalidHalfAngle,
    /// Rectangular containment requires two transverse axes.
    #[error("a circular field of view is required")]
    NonCircular,
    /// No radial direction can be recovered from this position.
    #[error("geocentric position has no finite, normalizable radius")]
    InvalidPosition,
    /// A boresight or sight line is malformed.
    #[error("sensor direction must be a finite unit vector")]
    InvalidDirection,
}

/// Failure to point a circular sensor using a spacecraft attitude.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SensorPointingError {
    /// The mounting direction or pointed geometry is invalid.
    #[error(transparent)]
    Geometry(#[from] SensorError),
    /// The provider failed or returned a sample for another epoch.
    #[error("sensor attitude unavailable: {0}")]
    Attitude(#[from] PrincipiaError),
}

/// A validated circular aperture independent of attitude and reference frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CircularFov {
    half_angle: Radians,
}

impl CircularFov {
    /// Angle from the boresight to the inclusive rim, in radians.
    ///
    /// # Errors
    /// Returns [`SensorError::InvalidHalfAngle`] outside `(0, π/2]`, including NaN.
    pub fn new(half_angle: Radians) -> Result<Self, SensorError> {
        if !(half_angle.value() > 0.0 && half_angle.value() <= FRAC_PI_2) {
            return Err(SensorError::InvalidHalfAngle);
        }
        Ok(Self { half_angle })
    }

    /// Angular radius in radians.
    pub fn half_angle(self) -> Radians {
        self.half_angle
    }

    /// Point +Z along an explicit axis, including off-nadir orientations.
    ///
    /// # Errors
    /// Returns [`SensorError::InvalidDirection`] for a malformed unit vector.
    pub fn point<F: ReferenceFrame>(
        self,
        axis: Direction<F>,
    ) -> Result<PointedCone<F>, SensorError> {
        check_direction(&axis)?;
        Ok(PointedCone { fov: self, axis })
    }

    /// Rotate the instrument +Z mounting axis from body axes into the
    /// inertial frame at the requested continuous epoch.
    ///
    /// The returned cone and any sight lines tested against it must use the
    /// same axes and instant. The rotation acts on free directions independently
    /// of the spacecraft position. Supply the epoch on the provider's scale.
    ///
    /// # Errors
    /// Rejects invalid directions, provider failures and attitude samples
    /// whose actual epoch differs from the requested one.
    pub fn point_with_attitude<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
        self,
        mounting_axis: Direction<B>,
        epoch: Time<S>,
        provider: &(impl Provider<B, F, S> + ?Sized),
    ) -> Result<PointedCone<F>, SensorPointingError> {
        check_direction(&mounting_axis)?;
        let attitude = evaluate(&AttitudeHandle::new(provider), epoch)?;
        Ok(self.point(attitude.basis().apply_direction(mounting_axis))?)
    }

    /// Point toward Earth's center along `−r / |r|` in the position's frame.
    /// This is radial nadir, distinct from the ellipsoid normal. No Earth
    /// radius is assumed and the orbital altitude is not checked.
    ///
    /// # Errors
    /// Returns [`SensorError::InvalidPosition`] at the origin or if the
    /// radius cannot be normalized in the supplied length unit.
    pub fn radial_nadir<F: ReferenceFrame, U: LengthUnit>(
        self,
        position: &Position<Geocentric, F, U>,
    ) -> Result<PointedCone<F>, SensorError> {
        let outward = position
            .direction()
            .map_err(|_| SensorError::InvalidPosition)?;
        self.point(-outward)
            .map_err(|_| SensorError::InvalidPosition)
    }
}

impl TryFrom<Fov> for CircularFov {
    type Error = SensorError;

    fn try_from(fov: Fov) -> Result<Self, Self::Error> {
        match fov {
            Fov::Conical { half_angle } => Self::new(half_angle),
            Fov::Rectangular { .. } => Err(SensorError::NonCircular),
        }
    }
}

impl From<CircularFov> for Fov {
    fn from(fov: CircularFov) -> Self {
        Self::Conical {
            half_angle: fov.half_angle,
        }
    }
}

// Direction also admits unchecked construction. Allow normalization roundoff
// in the three products and two sums, but reject malformed inputs.
fn check_direction<F: ReferenceFrame>(d: &Direction<F>) -> Result<(), SensorError> {
    if (d.dot(d) - 1.0).abs() <= 16.0 * f64::EPSILON {
        Ok(())
    } else {
        Err(SensorError::InvalidDirection)
    }
}

/// A circular aperture and its boresight at a single instant in frame `F`.
/// Supply sight lines from the sensor to the target at that same instant.
#[derive(Debug, Clone, Copy)]
pub struct PointedCone<F: ReferenceFrame> {
    fov: CircularFov,
    axis: Direction<F>,
}

impl<F: ReferenceFrame> PointedCone<F> {
    /// Circular aperture about the boresight.
    pub fn aperture(&self) -> CircularFov {
        self.fov
    }

    /// Instrument +Z expressed in frame `F`.
    pub fn boresight(&self) -> Direction<F> {
        self.axis
    }

    /// Test the closed cone in frame `F`. The comparison applies no angular
    /// padding. At the rim the result depends on floating-point rounding.
    ///
    /// # Errors
    /// Returns [`SensorError::InvalidDirection`] for a malformed sight line.
    ///
    /// ```compile_fail,E0308
    /// use siderust::coordinates::{cartesian::Direction, frames::{ECEF, TEME}};
    /// use siderust::mission::geometry::PointedCone;
    /// fn mixed(cone: &PointedCone<ECEF>, ray: Direction<TEME>) {
    ///     cone.contains(ray).unwrap();
    /// }
    /// ```
    pub fn contains(&self, ray: Direction<F>) -> Result<bool, SensorError> {
        check_direction(&ray)?;
        Ok(Fov::from(self.fov).contains_boresight(self.separation(ray)))
    }

    pub(super) fn separation(&self, ray: Direction<F>) -> Radians {
        // atan2 retains small separations even when the dot product rounds to 1.
        let a = XYZ::from_array(self.axis.as_array());
        let b = XYZ::from_array(ray.as_array());
        let cross = a.cross(&b);
        let sine = cross.x().hypot(cross.y()).hypot(cross.z());
        Radians::new(sine.atan2(self.axis.dot(&ray)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordinates::frames::ECEF;
    use qtty::length::{Kilometer, Kilometers, Meter};

    type Ray = Direction<ECEF>;

    #[test]
    fn only_forward_circular_apertures_are_accepted() {
        for angle in [0.0, -0.1, FRAC_PI_2 + 1e-10, f64::INFINITY, f64::NAN] {
            let raw = Fov::Conical {
                half_angle: Radians::new(angle),
            };
            assert_eq!(
                CircularFov::try_from(raw),
                Err(SensorError::InvalidHalfAngle)
            );
        }
        let rectangle = Fov::Rectangular {
            across_track: Radians::new(0.1),
            along_track: Radians::new(0.2),
        };
        assert_eq!(
            CircularFov::try_from(rectangle),
            Err(SensorError::NonCircular)
        );
        let hemisphere = CircularFov::new(Radians::new(FRAC_PI_2)).unwrap();
        assert_eq!(CircularFov::try_from(Fov::from(hemisphere)), Ok(hemisphere));
        let cone = hemisphere
            .point(Ray::new(0., 0., 1.).expect("finite nonzero direction"))
            .unwrap();
        assert!(cone
            .contains(Ray::new(1., 0., 0.).expect("finite nonzero direction"))
            .unwrap());
        assert!(!cone
            .contains(Ray::new(1., 0., -1e-8).expect("finite nonzero direction"))
            .unwrap());
    }

    #[test]
    fn radial_nadir_is_opposite_the_radius_in_any_length_unit() {
        let p = Position::<Geocentric, ECEF, Kilometer>::new(
            Kilometers::new(4200.),
            Kilometers::new(0.),
            Kilometers::new(5600.),
        );
        let fov = CircularFov::new(Radians::new(0.01)).unwrap();
        for cone in [
            fov.radial_nadir(&p).unwrap(),
            fov.radial_nadir(&p.to_unit::<Meter>()).unwrap(),
        ] {
            let axis = cone.boresight();
            assert!((axis.x() + 0.6).abs() < 1e-15);
            assert_eq!(axis.y(), 0.);
            assert!((axis.z() + 0.8).abs() < 1e-15);
            assert!(cone.contains(axis).unwrap());
            assert!(!cone.contains(-axis).unwrap());
        }
    }

    #[test]
    fn explicit_axis_resolves_narrow_cones_and_is_roll_invariant() {
        let cone = CircularFov::new(Radians::new(1e-10))
            .unwrap()
            .point(Ray::new(1., 0., 0.).expect("finite nonzero direction"))
            .unwrap();
        for offset in [5e-11, 2e-10] {
            for ray in [Ray::new(1., offset, 0.), Ray::new(1., 0., -offset)] {
                assert_eq!(cone.contains(ray.unwrap()), Ok(offset < 1e-10));
            }
        }
    }

    #[test]
    fn rejects_invalid_radius_boresight_and_sight_line() {
        let fov = CircularFov::new(Radians::new(0.1)).unwrap();
        let cone = fov
            .point(Ray::new(0., 1., 0.).expect("finite nonzero direction"))
            .unwrap();
        for x in [0., f64::INFINITY, f64::NAN] {
            let p = Position::<Geocentric, ECEF, Kilometer>::new(
                Kilometers::new(x),
                Kilometers::new(0.),
                Kilometers::new(0.),
            );
            assert_eq!(
                fov.radial_nadir(&p).unwrap_err(),
                SensorError::InvalidPosition
            );
        }
        for x in [0., f64::INFINITY, f64::NAN] {
            assert!(Ray::new(x, 0., 0.).is_err());
        }
        let distant = Position::<Geocentric, ECEF, Kilometer>::new(f64::MAX, 0., 0.);
        assert_eq!(fov.radial_nadir(&distant).unwrap().boresight().x(), -1.0);
        let normalized = Ray::new(0., 2., 0.).unwrap();
        assert!(cone.contains(normalized).unwrap());
    }
}
