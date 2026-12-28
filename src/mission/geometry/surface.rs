// SPDX-License-Identifier: AGPL-3.0-only

//! Earth-fixed surface windows for any [GeocentricTrajectory].
//!
//! The region owns the reference sphere. Its oriented rings use minor great-circle
//! arcs between vertices, including across the antimeridian. Holes exclude their
//! open interiors. See [affn's region conventions](affn_regions::spherical::region).
//! The same sphere determines nadir and the sensor horizon. No terrain, WGS84
//! ellipsoid, off-axis pointing, refraction or light-time correction is applied.
//!
//! # Search contract
//!
//! Supply a continuous trajectory and consistent Earth orientation over the
//! entire TT interval, **including** the upper endpoint used for bracketing.
//! Both endpoints are sampled, possibly out of order during refinement.
//! Results are ordered disjoint half-open tempoch intervals clipped to the
//! query. Boundary contact counts as active (affn allows 16 machine epsilons
//! in radians). Sustained contact counts, isolated instants have no duration.
//!
//! This is a best-effort [fixed-step scan](sinum::events). To resolve all
//! runs, every active run and inactive gap after clipping must be wider than
//! the largest actual sample spacing. Sub-step runs can disappear, gaps can
//! merge runs and nearby isolated contacts can look continuous. Motion bounds
//! alone cannot exclude grazing contacts. For a single switch per bracket
//! with reliable classifications, each refined edge is on the active side
//! within the requested tolerance in TT offset seconds. Use less than half
//! the shortest active duration to avoid collapsing a window. This bound
//! excludes model, epoch representation and geometric classification errors.
//! The search does not certify completeness.

use super::{CircularFov, FootprintError};
use crate::astro::eop::{EopError, EopProvider};
use crate::coordinates::{
    centers::Geocentric,
    frames::ECEF,
    transform::{
        context::DefaultEphemeris, providers::FrameRotationProvider, AstroContext, PositionAstroExt,
    },
};
use crate::event::altitude::GeocentricTrajectory;
use crate::qtty::{unit::Second, Day, Kilometers, Seconds};
use crate::time::{Interval, JulianDate};
pub use affn_regions::spherical::region::{GeodesicRegionError, InteriorSelection};
use affn_regions::{
    frames::ECEF as Fixed,
    qtty::{unit::Kilometer, Quantity},
    spherical::{
        region::{GeodesicMultiPolygon, GeodesicPolygon, SphericalCap},
        Sphere,
    },
    Position,
};
use alloc::vec::Vec;
pub use sinum::events::SearchError;
use sinum::events::{find_windows, ActiveSign, SearchOptions};

// affn 0.13 introduced regions and uses a newer qtty than the trajectory API.
// Share the center marker and bridge only ECEF kilometres and radians here.
impl affn_regions::ReferenceCenter for Geocentric {
    type Params = ();
    fn center_name() -> &'static str {
        "Geocentric"
    }
}

/// Earth-centered sphere in ECEF kilometres.
pub type EarthSphere = Sphere<Geocentric, Fixed, Kilometer>;
/// Cartesian ECEF vertex in kilometres on the chosen sphere.
pub type Vertex = Position<Geocentric, Fixed, Kilometer>;
/// One geodesic outer ring with optional holes.
pub type Polygon = GeodesicPolygon<Geocentric, Fixed, Kilometer>;
/// One or more geodesic polygons on a common Earth sphere.
pub type SurfaceRegion = GeodesicMultiPolygon<Geocentric, Fixed, Kilometer>;

/// Independent sampling and refinement settings. Both durations must be
/// positive and finite. The underlying [sinum::events::SearchOptions] budgets apply.
#[derive(Clone, Copy, Debug)]
pub struct WindowSearch {
    /// Nominal sample spacing.
    pub step: Seconds,
    /// Maximum final transition bracket width.
    pub tolerance: Seconds,
}

/// Failure at an evaluated TT offset.
#[derive(Debug, thiserror::Error)]
pub enum SurfaceError<E> {
    /// The trajectory provider rejected the epoch.
    #[error("trajectory evaluation failed: {0}")]
    Trajectory(E),
    /// The selected Earth orientation data cannot cover this epoch.
    #[error(transparent)]
    Orientation(#[from] EopError),
    /// The satellite must be finite and outside the reference sphere.
    #[error(transparent)]
    Projection(#[from] FootprintError),
    /// Invalid or numerically ambiguous spherical geometry.
    #[error(transparent)]
    Geometry(#[from] GeodesicRegionError),
}

/// Search failures carry offsets in seconds from the query start.
pub type WindowResult<E> = Result<Vec<Interval<JulianDate>>, SearchError<f64, SurfaceError<E>>>;

/// Predict when the radial subsatellite point belongs to the closed region.
///
/// See the [search contract](crate::mission::geometry::surface) for limits and endpoint semantics.
/// # Errors
/// Invalid query or options, budget exhaustion, numerical stagnation or
/// any [SurfaceError] abort the search without returning partial windows.
pub fn overflight_windows<T: GeocentricTrajectory, E: EopProvider>(
    trajectory: &T,
    region: &SurfaceRegion,
    ctx: &AstroContext<DefaultEphemeris, E>,
    query: Interval<JulianDate>,
    search: WindowSearch,
) -> WindowResult<T::Error>
where
    (): FrameRotationProvider<T::Frame, ECEF>,
{
    windows(trajectory, region, None, ctx, query, search)
}

/// Predict intersection of a circular radial-nadir footprint with the closed
/// region, including containment and partial overlap beyond the ground track.
/// The [footprint](super::SphericalFootprint) stops at the visible limb.
/// See the [search contract](crate::mission::geometry::surface) for limits and endpoint semantics.
/// # Errors
/// Same failures as [overflight_windows], including projection range errors.
pub fn coverage_windows<T: GeocentricTrajectory, E: EopProvider>(
    trajectory: &T,
    region: &SurfaceRegion,
    radial_nadir: CircularFov,
    ctx: &AstroContext<DefaultEphemeris, E>,
    query: Interval<JulianDate>,
    search: WindowSearch,
) -> WindowResult<T::Error>
where
    (): FrameRotationProvider<T::Frame, ECEF>,
{
    windows(trajectory, region, Some(radial_nadir), ctx, query, search)
}

fn windows<T: GeocentricTrajectory, E: EopProvider>(
    trajectory: &T,
    region: &SurfaceRegion,
    sensor: Option<CircularFov>,
    ctx: &AstroContext<DefaultEphemeris, E>,
    query: Interval<JulianDate>,
    search: WindowSearch,
) -> WindowResult<T::Error>
where
    (): FrameRotationProvider<T::Frame, ECEF>,
{
    let sphere = region.sphere();
    let radius = Kilometers::new(sphere.radius().value());
    if !query.start.raw().value().is_finite() || !query.end.raw().value().is_finite() {
        return Err(SearchError::InvalidDomain);
    }
    let duration = (query.end - query.start).to::<Second>().value();
    let epoch = |s: f64| {
        if s == duration {
            query.end
        } else {
            query.start + Seconds::new(s).to::<Day>()
        }
    };
    let found = find_windows(
        0.0..=duration,
        ActiveSign::NonNegative,
        SearchOptions::new(search.step.value(), search.tolerance.value()),
        |s| {
            let tt = epoch(s);
            ctx.try_eop_at_tt(tt)?;
            let p = trajectory
                .position_at(tt)
                .map_err(SurfaceError::Trajectory)?
                .to_frame_with::<ECEF, _>(&tt, ctx);
            let r = p.distance();
            if !r.value().is_finite() || r <= radius {
                return Err(FootprintError::InvalidPosition.into());
            }
            let angle = if let Some(fov) = sensor {
                fov.radial_nadir(&p)
                    .map_err(|_| FootprintError::InvalidPosition)?
                    .spherical_footprint(&p, radius)?
                    .angular_radius()
                    .value()
            } else {
                0.0
            };
            // A zero-radius cap is exactly the closed point predicate.
            let fixed = Vertex::new(p.x().value(), p.y().value(), p.z().value());
            let center = sphere
                .project_radially(&fixed)
                .map_err(|_| FootprintError::OutOfRange)?;
            let cap = SphericalCap::try_new(sphere, &center, Quantity::new(angle))?;
            Ok(if region.intersects_cap(&cap)? {
                1.0
            } else {
                -1.0
            })
        },
    )?;
    Ok(found
        .into_iter()
        .filter_map(|w| {
            let (start, end) = (epoch(w.start), epoch(w.end));
            (start < end).then(|| Interval::new(start, end))
        })
        .collect())
}

/// Construct a geocentric sphere from a finite positive radius in kilometres.
/// Returns a numerical error for invalid radii.
pub fn earth_sphere(radius: Kilometers) -> Result<EarthSphere, affn_regions::NumericalError> {
    EarthSphere::try_new((), Quantity::new(radius.value()))
}

/// Place an east-positive longitude and geocentric latitude on the sphere.
/// Longitude wraps modulo 360°. No geodetic conversion is performed.
///
/// # Errors
/// Rejects non-finite angles, latitudes outside ±90° and numerical failures.
pub fn surface_vertex(
    sphere: &EarthSphere,
    longitude: crate::qtty::Degrees,
    latitude: crate::qtty::Degrees,
) -> Result<Vertex, affn_regions::NumericalError> {
    if !(-90.0..=90.0).contains(&latitude.value()) {
        return Err(affn_regions::NumericalError::InvalidCoordinates);
    }
    affn_regions::spherical::Direction::try_new(
        Quantity::new(latitude.value()),
        Quantity::new(longitude.value()),
    )?
    .position(sphere.radius())?
    .to_cartesian()
}
