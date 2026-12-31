// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Sample a digital elevation model along geodesics to build a [`TerrainMask`].
//!
//! Use [`TerrainMask::from_elevations`] with the `terrain` feature. The site
//! defines both the reference surface and the instrument height. Heights are
//! measured along the surface normal, in metres above the ellipsoid (WGS84)
//! or above an explicitly selected sphere. Convert orthometric DEM heights
//! using the appropriate geoid model before returning them. Longitudes are
//! east-positive. The provider owns tile access, interpolation and void detection.
//!
//! [Direct geodesics](https://geographiclib.sourceforge.io/html/python/geodesics.html)
//! locate samples by initial bearing and surface distance. Each bearing
//! retains the highest geometric elevation of a straight chord from the
//! instrument to the elevated terrain, relative to the observer's tangent
//! plane. There is no atmospheric refraction or zero-elevation floor.
//! On an ellipsoid the profile is indexed by initial geodesic bearing,
//! which can differ slightly from the chord's local azimuth.
//!
//! The result is a sampled horizon. Obstacles closer than the first step,
//! between samples or beyond the range can be missed. Refine both steps
//! and extend the range to check convergence for the particular site.
//! The angular error from coordinate rounding grows roughly as the body
//! radius times machine precision divided by the sightline length. The
//! analytical sphere and WGS84 equator tests here use a 1e-11 radian
//! tolerance for kilometre-scale chords. DEM errors are additional.

use super::TerrainMask;
use crate::bodies::solar_system::Earth;
use crate::coordinates::surface::{
    LatitudeConvention, ReferenceSurface, SurfaceError, SurfaceSite, EARTH_WGS84_SURFACE,
};
use crate::coordinates::transform::HorizontalObservation;
use crate::qtty::{Degree, Degrees, Meter, Meters, Radians};
use core::f64::consts::{FRAC_PI_2, TAU};
use geographiclib_rs::{DirectGeodesic, Geodesic};

/// Resolution and work limit for a complete 360° terrain profile.
#[derive(Clone, Copy, Debug)]
pub struct HorizonSampling {
    /// Maximum spacing clockwise from north, in (0, 2π] radians.
    /// Use at least three equally spaced bearings, rounding the count up.
    pub azimuth_step: Radians,
    /// First sample distance and spacing along the reference surface.
    /// Must exceed 32 machine epsilons times the equatorial radius
    /// so distinct locations are resolvable in Cartesian coordinates.
    pub radial_step: Meters,
    /// Positive range at least one step long, always sampled at the endpoint.
    pub max_distance: Meters,
    /// Maximum total number of DEM queries allowed before starting.
    pub max_samples: u32,
}

/// Failure to obtain a complete terrain horizon. No partial mask is returned.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum HorizonError<E> {
    /// Non-finite or inconsistent spacing or range.
    #[error("invalid terrain sampling steps or distance")]
    InvalidSampling,
    /// The requested angular and radial counts exceed the caller's budget.
    #[error("terrain sample budget exceeded")]
    BudgetExceeded,
    /// The geodesic requires a sphere or WGS84 geodetic coordinates.
    #[error("expected a sphere or geodetic WGS84 site")]
    UnsupportedSurface,
    /// The elevation provider reported a void, coverage limit or other error.
    #[error("terrain unavailable at bearing {azimuth:?}, distance {distance:?}: {error}")]
    Provider {
        /// Initial bearing from the site.
        azimuth: Radians,
        /// Distance along the reference surface.
        distance: Meters,
        /// Original provider failure.
        error: E,
    },
    /// Invalid coordinates, height or unresolved line of sight.
    #[error(transparent)]
    Geometry(#[from] SurfaceError),
    /// Storage for the requested profile could not be reserved.
    #[error("cannot allocate terrain profile")]
    Allocation,
}

impl HorizonSampling {
    fn counts<E>(&self, surface: &ReferenceSurface) -> Result<(u32, u32), HorizonError<E>> {
        let step = self.azimuth_step.value();
        let dr = self.radial_step.value();
        let limit = self.max_distance.value();
        if !(step > 0.
            && step <= TAU
            && dr > 32. * f64::EPSILON * surface.equatorial_radius().value()
            && dr <= limit
            && limit.is_finite()
            && limit < FRAC_PI_2 * surface.polar_radius().value())
        {
            return Err(HorizonError::InvalidSampling);
        }
        let bearings = (TAU / step).ceil().max(3.);
        let radii = (limit / dr).ceil();
        if bearings * radii > f64::from(self.max_samples) {
            return Err(HorizonError::BudgetExceeded);
        }
        Ok((bearings as u32, radii as u32))
    }
}

impl TerrainMask {
    /// Build a mask at a ground site from absolute terrain heights.
    ///
    /// `elevation` receives a zero-height site on the observer's reference
    /// surface. Return the terrain height there in the same vertical datum
    /// or an error for missing data. The instrument height must already
    /// include its height above ground. See the [model and sampling limits](crate::mission::geometry::terrain).
    ///
    /// Sample from north clockwise, nearest to farthest, with a possibly
    /// shorter last radial interval. The resulting mask linearly interpolates
    /// between bearings, including across north. For a local profile the
    /// maximum range must be less than π/2 times the polar radius.
    ///
    /// # Errors
    /// Returns [`HorizonError`] for unsupported sites, invalid sampling,
    /// insufficient budget, allocation failure, invalid geometry or the first
    /// provider failure. No missing sample is treated as clear sky.
    pub fn from_elevations<E>(
        observer: &SurfaceSite<Earth>,
        sampling: HorizonSampling,
        mut elevation: impl FnMut(&SurfaceSite<Earth>) -> Result<Meters, E>,
    ) -> Result<Self, HorizonError<E>> {
        let surface = *observer.surface();
        let convention = observer.latitude_convention();
        if !matches!(surface, ReferenceSurface::Sphere { .. })
            && (surface != EARTH_WGS84_SURFACE || convention != LatitudeConvention::Planetographic)
        {
            return Err(HorizonError::UnsupportedSurface);
        }
        let (bearings, radii) = sampling.counts(&surface)?;
        let mut profile = Vec::new();
        profile
            .try_reserve_exact(bearings as usize)
            .map_err(|_| HorizonError::Allocation)?;
        let geodesic = Geodesic::new(surface.equatorial_radius().value(), surface.flattening());
        let origin = observer.observer_position::<Meter>()?;
        for i in 0..bearings {
            let azimuth = Radians::new(TAU * f64::from(i) / f64::from(bearings));
            let mut highest = -FRAC_PI_2;
            for j in 1..=radii {
                let distance = if j == radii {
                    sampling.max_distance
                } else {
                    sampling.radial_step * f64::from(j)
                };
                let (lat, lon): (f64, f64) = geodesic.direct(
                    observer.lat().value(),
                    observer.lon().value(),
                    azimuth.to::<Degree>().value(),
                    distance.value(),
                );
                let point = |height| {
                    SurfaceSite::<Earth>::with_surface(
                        Degrees::new(lon),
                        Degrees::new(lat),
                        height,
                        surface,
                        convention,
                    )
                };
                let height = elevation(&point(Meters::new(0.))?).map_err(|error| {
                    HorizonError::Provider {
                        azimuth,
                        distance,
                        error,
                    }
                })?;
                let delta = point(height)?.observer_position::<Meter>()? - origin;
                let sightline =
                    HorizontalObservation::from_fixed_relative(observer, *delta.as_array())?;
                highest = highest.max(Radians::from(sightline.alt()).value());
            }
            profile.push((azimuth, Radians::new(highest)));
        }
        Ok(Self::new(profile))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qtty::{DEG, M};
    use approx::assert_abs_diff_eq;

    const R: f64 = 6_371_000.;
    const GRID: HorizonSampling = HorizonSampling {
        azimuth_step: Radians::new(FRAC_PI_2),
        radial_step: Meters::new(1000.),
        max_distance: Meters::new(2500.),
        max_samples: 12,
    };

    fn sphere(height: f64) -> SurfaceSite<Earth> {
        SurfaceSite::with_surface(
            0. * DEG,
            0. * DEG,
            height * M,
            ReferenceSurface::sphere(R * M).unwrap(),
            LatitudeConvention::Planetocentric,
        )
        .unwrap()
    }

    #[test]
    fn level_sphere_dips_by_half_the_central_angle() {
        let mask =
            TerrainMask::from_elevations(&sphere(0.), GRID, |_| Ok::<_, ()>(0. * M)).unwrap();
        // Equal radii form an isosceles triangle. The nearest point wins.
        // Allow several nanometres of Cartesian rounding over a 1 km chord.
        for bearing in [0., FRAC_PI_2, 4., TAU] {
            assert_abs_diff_eq!(
                mask.elevation_at(Radians::new(bearing)).value(),
                -500. / R,
                epsilon = 1e-11
            );
        }
    }

    #[test]
    fn isolated_ridge_at_range_endpoint_and_interpolation_across_north() {
        let mut calls = 0;
        let mask = TerrainMask::from_elevations(&sphere(10.), GRID, |p| {
            calls += 1;
            assert_eq!(p.height(), 0. * M);
            let north = Radians::from(p.lat()).value() * R;
            Ok::<_, ()>(if north > 2400. { 210. * M } else { 0. * M })
        })
        .unwrap();
        assert_eq!(calls, 12);
        let theta = 2500. / R;
        let ridge = ((R + 210.) * theta.cos() - (R + 10.)).atan2((R + 210.) * theta.sin());
        let west = mask.elevation_at(Radians::new(-FRAC_PI_2)).value();
        assert!(west < 0.);
        assert_abs_diff_eq!(
            mask.elevation_at(Radians::new(TAU)).value(),
            ridge,
            epsilon = 1e-11
        );
        assert_abs_diff_eq!(
            mask.elevation_at(Radians::new(-FRAC_PI_2 / 2.)).value(),
            (ridge + west) / 2.,
            epsilon = 1e-11
        );
        assert!(!mask.clears(Radians::new(0.), Radians::new(0.05)));
        assert!(mask.clears(Radians::new(FRAC_PI_2), Radians::new(0.05)));
    }

    #[test]
    fn raised_observer_sees_tangent_point_between_range_limits() {
        // A right triangle at tangency gives cos(dip) = R / (R + h).
        // Put the tangent point exactly on the second radial sample.
        let dip = 2000. / R;
        let observer = sphere(R / dip.cos() - R);
        let mask = TerrainMask::from_elevations(&observer, GRID, |_| Ok::<_, ()>(0. * M)).unwrap();
        assert_abs_diff_eq!(
            mask.elevation_at(Radians::new(0.)).value(),
            -dip,
            epsilon = 1e-11
        );
    }

    #[test]
    fn rejects_geocentric_latitude_on_ellipsoid_before_querying() {
        let observer = SurfaceSite::<Earth>::with_surface(
            20. * DEG,
            45. * DEG,
            1. * M,
            EARTH_WGS84_SURFACE,
            LatitudeConvention::Planetocentric,
        )
        .unwrap();
        let result =
            TerrainMask::from_elevations::<()>(&observer, GRID, |_| panic!("unexpected query"));
        assert!(matches!(result, Err(HorizonError::UnsupportedSurface)));
    }

    #[test]
    fn wgs84_equatorial_east_ray_crosses_dateline() {
        let site = SurfaceSite::<Earth>::new(179.999 * DEG, 0. * DEG, 0. * M).unwrap();
        let mut crossed = false;
        let mask = TerrainMask::from_elevations(&site, GRID, |p| {
            crossed |= p.lon().value() < -179.;
            Ok::<_, ()>(0. * M)
        })
        .unwrap();
        assert!(crossed);
        // The WGS84 equator is a circle of semi-major radius a.
        assert_abs_diff_eq!(
            mask.elevation_at(Radians::new(FRAC_PI_2)).value(),
            -500. / 6_378_137.,
            epsilon = 1e-11
        );
    }

    #[test]
    fn missing_tile_preserves_query_and_invalid_heights_fail() {
        let site = sphere(1.);
        let error = TerrainMask::from_elevations(&site, GRID, |p| {
            if p.lon().value() > 0.01 {
                Err("void")
            } else {
                Ok(0. * M)
            }
        })
        .unwrap_err();
        assert!(
            matches!(error, HorizonError::Provider {azimuth, distance, error: "void"}
            if azimuth == GRID.azimuth_step && distance == 2000. * M)
        );
        for h in [f64::NAN, f64::INFINITY, -R] {
            assert!(matches!(
                TerrainMask::from_elevations(&site, GRID, |_| Ok::<_, ()>(h * M)),
                Err(HorizonError::Geometry(_))
            ));
        }
    }

    #[test]
    fn invalid_or_excessive_grids_fail_before_sampling() {
        let site = sphere(1.);
        let never = |_: &SurfaceSite<Earth>| -> Result<Meters, ()> { panic!("unexpected query") };
        for grid in [
            HorizonSampling {
                azimuth_step: Radians::new(0.),
                ..GRID
            },
            HorizonSampling {
                radial_step: -1. * M,
                ..GRID
            },
            HorizonSampling {
                max_distance: 500. * M,
                ..GRID
            },
            HorizonSampling {
                max_distance: f64::NAN * M,
                ..GRID
            },
            HorizonSampling {
                max_distance: R * 2. * M,
                ..GRID
            },
        ] {
            assert!(matches!(
                TerrainMask::from_elevations(&site, grid, never),
                Err(HorizonError::InvalidSampling)
            ));
        }
        let small = HorizonSampling {
            max_samples: 11,
            ..GRID
        };
        assert!(matches!(
            TerrainMask::from_elevations(&site, small, never),
            Err(HorizonError::BudgetExceeded)
        ));
    }
}
