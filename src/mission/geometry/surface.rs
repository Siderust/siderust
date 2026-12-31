// SPDX-License-Identifier: AGPL-3.0-only

//! Earth-fixed surface windows for any [`GeocentricTrajectory`].
//!
//! The region owns the reference sphere. Its oriented rings use minor great-circle
//! arcs between vertices, including across the antimeridian. Holes exclude their
//! open interiors. See [affn's region conventions](affn::spherical::region).
//! The same sphere determines nadir and the sensor horizon. No terrain, WGS84
//! ellipsoid, off-axis pointing, refraction or light-time correction is applied.
//! Independent GeographicLib window checks for synthetic Earth-fixed tracks
//! are described with the crate validation notes.
//!
//! # Search contract
//!
//! Position discontinuities reported by the provider split the search. Each
//! arc uses the outgoing position at its start and incoming position at its
//! end. Velocity jumps with continuous positions need no split. Use
//! consistent Earth orientation throughout the TT interval, including its
//! upper endpoint used for bracketing.
//! Both endpoints are sampled, possibly out of order during refinement.
//! Results are ordered disjoint half-open tempoch intervals clipped to the
//! query, on the same MJD (TT) axis as the altitude and azimuth events, so
//! they intersect directly with visibility windows. Boundary contact counts as active (affn allows 16 machine epsilons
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
use crate::astro::eop::{EopError, FixedEop};
use crate::coordinates::{
    centers::Geocentric,
    frames::ECEF,
    transform::{
        providers::FrameRotationProvider, AstroContext, PositionAstroExt, TransformContext,
    },
};
use crate::qtty::{
    unit::{Kilometer, Second},
    Kilometers, Radians, Seconds,
};
use crate::time::{Interval, ModifiedJulianDate, Time, JD, MJD, TT};
use crate::trajectory::{is_finite, EventSide, GeocentricTrajectory};
pub use affn::spherical::region::{GeodesicRegionError, InteriorSelection};
use affn::{
    spherical::{
        region::{GeodesicMultiPolygon, GeodesicPolygon, SphericalCap},
        Sphere,
    },
    Position,
};
use alloc::vec::Vec;
pub use sinum::events::SearchError;
use sinum::events::{find_windows, ActiveSign, SearchOptions};

/// Earth-centered sphere in ECEF kilometres.
pub type EarthSphere = Sphere<Geocentric, ECEF, Kilometer>;
/// Cartesian ECEF vertex in kilometres on the chosen sphere.
pub type Vertex = Position<Geocentric, ECEF, Kilometer>;
/// One geodesic outer ring with optional holes.
pub type Polygon = GeodesicPolygon<Geocentric, ECEF, Kilometer>;
/// One or more geodesic polygons on a common Earth sphere.
pub type SurfaceRegion = GeodesicMultiPolygon<Geocentric, ECEF, Kilometer>;

/// Sampling and refinement settings of a surface-window search.
///
/// Both durations must be positive and finite. The search checks them and
/// reports [`SearchError::InvalidStep`] or
/// [`SearchError::InvalidBoundaryTolerance`]. The underlying
/// [`sinum::events::SearchOptions`] budgets apply.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WindowSearch {
    step: Seconds,
    tolerance: Seconds,
}

impl WindowSearch {
    /// Select the nominal sample spacing and the maximum width of a refined
    /// transition bracket.
    #[must_use]
    pub const fn new(step: Seconds, tolerance: Seconds) -> Self {
        Self { step, tolerance }
    }

    /// Nominal sample spacing.
    #[must_use]
    pub const fn step(&self) -> Seconds {
        self.step
    }

    /// Maximum final transition bracket width.
    #[must_use]
    pub const fn tolerance(&self) -> Seconds {
        self.tolerance
    }
}

/// Failure at an evaluated TT offset.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SurfaceError<E> {
    /// The trajectory provider rejected the epoch.
    #[error("trajectory evaluation failed: {0}")]
    Trajectory(#[source] E),
    /// The trajectory reported a non-finite, repeated, or unsorted cut.
    #[error("trajectory position discontinuities must be finite and strictly ordered")]
    InvalidDiscontinuities,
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
pub type WindowResult<E> =
    Result<Vec<Interval<ModifiedJulianDate>>, SearchError<Seconds, SurfaceError<E>>>;

/// Predict when the radial subsatellite point belongs to the closed region.
///
/// See the [search contract](crate::mission::geometry::surface) for limits and endpoint semantics.
/// # Errors
/// Invalid query or options, budget exhaustion, numerical stagnation or
/// any [SurfaceError] abort the search without returning partial windows.
pub fn overflight_windows<
    F: affn::ReferenceFrame,
    T: GeocentricTrajectory<F> + ?Sized,
    Ctx: TransformContext,
>(
    trajectory: &T,
    region: &SurfaceRegion,
    ctx: &Ctx,
    query: Interval<ModifiedJulianDate>,
    search: WindowSearch,
) -> WindowResult<T::Error>
where
    (): FrameRotationProvider<F, ECEF>,
{
    windows(trajectory, region, None, ctx, query, search)
}

/// Predict intersection of a circular radial-nadir footprint with the closed
/// region, including containment and partial overlap beyond the ground track.
/// The [footprint](super::SphericalFootprint) stops at the visible limb.
/// See the [search contract](crate::mission::geometry::surface) for limits and endpoint semantics.
/// # Errors
/// Same failures as [overflight_windows], including projection range errors.
pub fn coverage_windows<
    F: affn::ReferenceFrame,
    T: GeocentricTrajectory<F> + ?Sized,
    Ctx: TransformContext,
>(
    trajectory: &T,
    region: &SurfaceRegion,
    radial_nadir: CircularFov,
    ctx: &Ctx,
    query: Interval<ModifiedJulianDate>,
    search: WindowSearch,
) -> WindowResult<T::Error>
where
    (): FrameRotationProvider<F, ECEF>,
{
    windows(trajectory, region, Some(radial_nadir), ctx, query, search)
}

fn windows<F: affn::ReferenceFrame, T: GeocentricTrajectory<F> + ?Sized, Ctx: TransformContext>(
    trajectory: &T,
    region: &SurfaceRegion,
    sensor: Option<CircularFov>,
    ctx: &Ctx,
    query: Interval<ModifiedJulianDate>,
    search: WindowSearch,
) -> WindowResult<T::Error>
where
    (): FrameRotationProvider<F, ECEF>,
{
    let sphere = region.sphere();
    let radius = sphere.radius();
    if !query.start().raw().value().is_finite() || !query.end().raw().value().is_finite() {
        return Err(SearchError::InvalidDomain);
    }
    let start = Time::<TT>::from(query.start());
    let end = Time::<TT>::from(query.end());
    let breaks = trajectory.position_discontinuities();
    if breaks.iter().any(|epoch| !is_finite(*epoch))
        || breaks.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return Err(SearchError::Evaluation {
            at: Seconds::new(0.0),
            source: SurfaceError::InvalidDiscontinuities,
        });
    }

    let offset = |epoch: Time<TT>| (epoch - start).to::<Second>();
    let cuts = breaks
        .into_iter()
        .filter(|epoch| start < *epoch && *epoch < end)
        .chain(core::iter::once(end));

    let mut left = start;
    let mut result: Vec<Interval<ModifiedJulianDate>> = Vec::new();
    let mut options = SearchOptions::new(search.step, search.tolerance);
    for right in cuts {
        let lo = offset(left);
        let hi = offset(right);
        if left < right && lo >= hi {
            return Err(SearchError::ScanStalled(lo));
        }
        let epoch = |s: Seconds| {
            if s == lo {
                left
            } else if s == hi {
                right
            } else {
                start + s
            }
        };
        if options.max_evaluations == 0 {
            return Err(SearchError::EvaluationLimit(lo));
        }
        let found = find_windows(lo..=hi, ActiveSign::NonNegative, options, |s| {
            options.max_evaluations -= 1;
            let tt = epoch(s);
            let jd = tt.to::<JD>();
            let sample = ctx.astro_context().try_eop_at_tt(jd)?;
            let orientation_context = AstroContext::from_providers((), FixedEop(sample));
            let transform = orientation_context.with_model::<Ctx::Nut>();
            let side = if s == lo {
                EventSide::Right
            } else {
                EventSide::Left
            };
            let p = trajectory
                .position_on(tt, side)
                .map_err(SurfaceError::Trajectory)?
                .to_frame_with::<ECEF, _>(&jd, &transform);
            // A zero-radius cap is exactly the closed point predicate.
            let (center, angle) = if let Some(fov) = sensor {
                let footprint = fov
                    .radial_nadir(&p)
                    .map_err(|_| FootprintError::InvalidPosition)?
                    .spherical_footprint(&p, radius)?;
                (*footprint.center(), footprint.angular_radius())
            } else {
                let r = p.distance();
                if !r.value().is_finite() || r <= radius {
                    return Err(FootprintError::InvalidPosition.into());
                }
                (
                    sphere
                        .project_radially(&p)
                        .map_err(|_| FootprintError::OutOfRange)?,
                    Radians::new(0.0),
                )
            };
            let cap = SphericalCap::try_new(sphere, &center, angle)?;
            Ok(if region.intersects_cap(&cap)? {
                1.0
            } else {
                -1.0
            })
        })?;

        let mjd = |s| match epoch(s) {
            epoch if epoch == start => query.start(),
            epoch if epoch == end => query.end(),
            epoch => epoch.to::<MJD>(),
        };
        for window in found {
            let (start, end) = (mjd(window.start), mjd(window.end));
            if start >= end {
                continue;
            }
            if let Some(previous) = result.last_mut().filter(|previous| previous.end() == start) {
                *previous = Interval::new(previous.start(), end);
            } else {
                result.push(Interval::new(start, end));
            }
        }
        left = right;
    }
    Ok(result)
}

/// Construct a geocentric sphere from a finite positive radius in kilometres.
/// Returns a numerical error for invalid radii.
pub fn earth_sphere(radius: Kilometers) -> Result<EarthSphere, affn::NumericalError> {
    EarthSphere::try_new((), radius)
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
) -> Result<Vertex, affn::NumericalError> {
    if !(-90.0..=90.0).contains(&latitude.value()) {
        return Err(affn::NumericalError::InvalidCoordinates);
    }
    affn::spherical::Direction::try_new(latitude, longitude)?
        .position(sphere.radius())?
        .to_cartesian()
}
