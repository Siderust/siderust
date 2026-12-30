// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Prescribed target pointing and yaw steering for an Earth-orbiting spacecraft.
//!
//! ## Scientific scope
//!
//! A pointing law maps a geocentric Cartesian state at one TT epoch onto a
//! body-to-inertial attitude. The primary body axis follows a selected target
//! and the secondary body axis follows a selected yaw reference after
//! projection perpendicular to the primary. Two-vector alignment reuses
//! Principia [`align`]. Earth-center pointing with orbit-transverse yaw reuses
//! Apside [`Law::Center`], which is radial nadir toward Earth's centre.
//!
//! Radial nadir and surface-normal nadir coincide on a sphere and differ on
//! an oblate ellipsoid. Surface-normal nadir uses the local vertical of the
//! supplied [`ReferenceSurface`] at the spacecraft geodetic coordinates.
//! Terrestrial targets are [`SurfaceSite`] positions on Earth. Celestial
//! targets are Solar-System centres or caller-supplied inertial directions.
//!
//! Geometric directions use reception-epoch geometry. Apparent Solar-System
//! directions apply light-time and stellar aberration; non-solar targets also
//! apply solar gravitational deflection. Nearby Earth targets remain
//! geometric. Atmospheric refraction is omitted because the observer is the
//! spacecraft.
//!
//! Occultation uses a caller-supplied sphere centred at the geocentre. The
//! default radius is the WGS84 equatorial radius, which is conservative
//! relative to the polar radius. Terrain, atmosphere and finite target disks
//! are outside this test.
//!
//! Angular rates are unavailable: the laws evaluate instantaneous geometry
//! and do not differentiate the trajectory.
//!
//! ## References
//!
//! - Wertz, J. R. (1978). *Spacecraft Attitude Determination and Control*.
//! - Vallado, D. A. (2013). *Fundamentals of Astrodynamics and Applications*,
//!   4th ed. §3.3–3.4.
//! - IERS Conventions (2010), chapters 5 and 7.
//! - Bowring, B. R. (1985). The geodetic line and the geodetic coordinates.
//!   *Survey Review* 28, 276–281.

use affn::{
    cartesian::{Direction, Displacement, Position, Velocity},
    frames::ReferenceFrame,
};
use apside::alignment::{point as align_orbit, Law};
use principia::{
    attitude::{Provider, State},
    frames::{InertialFrame, OrbitalFrame, RTN},
    pointing::{align, Alignment, Pair},
    DynamicsState, PrincipiaError,
};
use tempoch::{Time, TT};

use crate::astro::aberration::apply_aberration_to_direction_with_velocity;
use crate::astro::dynamics::forces::AU_IN_KM;
use crate::astro::eop::EopError;
use crate::astro::light_deflection::solar_deflection;
use crate::bodies::solar_system::Earth;
use crate::coordinates::cartesian::direction;
use crate::coordinates::centers::{Barycentric, Geocentric};
use crate::coordinates::frames::{EclipticMeanJ2000, EquatorialMeanJ2000, ECEF};
use crate::coordinates::observation::SolarSystemTarget;
use crate::coordinates::surface::{
    local_enu_basis, LatitudeConvention, ReferenceSurface, SurfaceError, SurfaceSite,
    EARTH_WGS84_SURFACE,
};
use crate::coordinates::transform::providers::FrameRotationProvider;
use crate::coordinates::transform::{
    DirectionAstroExt, PositionAstroExt, TransformContext, TransformFrame, VectorAstroExt,
};
use crate::ephemeris::{Ephemeris, EphemerisError, PlanetEphemerisError};
use crate::mission::geometry::line_of_sight_obstructed;
use crate::qtty::{
    velocity::AU_PER_DAY_C, AstronomicalUnit, AstronomicalUnits, Days, Degrees, Kilometer, Meter,
    Meters,
};
use crate::time::{JulianDate, JD};

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Transcendental};

/// WGS84 equatorial radius used as the default occulting sphere.
pub const DEFAULT_OCCULTING_RADIUS: Meters = Meters::new(6_378_137.0);

const LIGHT_TIME_ITERS: u8 = 3;
const KM_S_TO_AU_PER_DAY: f64 = 86_400.0 / AU_IN_KM;

/// Inertial frames that can receive Earth-fixed and ecliptic rotations.
pub trait PointingFrame: InertialFrame {}

impl<F: InertialFrame> PointingFrame for F {}

/// Frame-rotation providers required by pointing transforms.
pub trait PointingRotations<F: ReferenceFrame>:
    FrameRotationProvider<F, ECEF>
    + FrameRotationProvider<ECEF, F>
    + FrameRotationProvider<F, EclipticMeanJ2000>
    + FrameRotationProvider<EclipticMeanJ2000, F>
    + FrameRotationProvider<F, EquatorialMeanJ2000>
    + FrameRotationProvider<EquatorialMeanJ2000, F>
{
}

impl<T, F> PointingRotations<F> for T
where
    F: ReferenceFrame,
    T: FrameRotationProvider<F, ECEF>
        + FrameRotationProvider<ECEF, F>
        + FrameRotationProvider<F, EclipticMeanJ2000>
        + FrameRotationProvider<EclipticMeanJ2000, F>
        + FrameRotationProvider<F, EquatorialMeanJ2000>
        + FrameRotationProvider<EquatorialMeanJ2000, F>,
{
}

/// Recoverable pointing failures.
#[derive(Debug, thiserror::Error)]
pub enum PointingError {
    /// The trajectory sample epoch differs from the requested epoch.
    #[error("trajectory epoch does not match the pointing epoch")]
    EpochMismatch,
    /// Two independent pointing axes could not be formed.
    #[error("degenerate pointing geometry: {reason}")]
    Degenerate {
        /// Short explanation of the failed construction.
        reason: &'static str,
    },
    /// The line of sight intersects the occulting sphere.
    #[error("target is occulted by the occulting sphere")]
    Occulted,
    /// The requested observation class is not defined for this target.
    #[error("unsupported pointing class: {reason}")]
    UnsupportedClass {
        /// Why the class cannot be applied.
        reason: &'static str,
    },
    /// The occulting radius is not a finite positive length.
    #[error("occulting radius must be finite and positive")]
    InvalidOccultingRadius,
    /// Surface conversion or local-vertical construction failed.
    #[error("surface geometry failed")]
    Surface,
    /// The selected ephemeris could not supply a required state.
    #[error(transparent)]
    Ephemeris(#[from] EphemerisError),
    /// A planetary state is unavailable from the selected backend.
    #[error(transparent)]
    PlanetEphemeris(#[from] PlanetEphemerisError),
    /// Earth-orientation coverage is missing at the pointing epoch.
    #[error(transparent)]
    Eop(#[from] EopError),
    /// Alignment, orbital-frame or trajectory validation failed.
    #[error(transparent)]
    Principia(#[from] PrincipiaError),
}

/// Physical class of a celestial target direction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DirectionClass {
    /// Reception-epoch geometry without light-time, aberration or deflection.
    Geometric,
    /// Light-time, aberration and, where applicable, solar deflection.
    Apparent,
}

/// Whether an obstructed line of sight is accepted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VisibilityPolicy {
    /// Fail when the occulting sphere intersects the line of sight.
    RequireUnobstructed,
    /// Return the geometric or apparent direction even if obstructed.
    AllowObstructed,
}

/// Target followed by the primary body axis.
#[derive(Debug, Clone, Copy)]
pub enum Target<'a, F: ReferenceFrame> {
    /// Sun centre.
    Sun,
    /// Earth centre. Distinct from [`Self::SurfaceNormalNadir`] on an ellipsoid.
    EarthCenter,
    /// Opposite the local reference-surface normal at the spacecraft.
    SurfaceNormalNadir,
    /// Earth surface site.
    Terrestrial(&'a SurfaceSite<Earth>),
    /// Solar-System centre evaluated with the supplied ephemeris.
    SolarSystem(SolarSystemTarget),
    /// Caller-supplied inertial direction, already in the requested class.
    Inertial(Direction<F>),
}

/// Reference used to fix roll about the primary axis.
#[derive(Debug, Clone, Copy)]
pub enum YawReference<F: ReferenceFrame> {
    /// Orbit transverse axis from the shared RTN frame.
    OrbitTransverse,
    /// Instantaneous inertial velocity.
    Velocity,
    /// Positive orbit normal `r × v`.
    OrbitNormal,
    /// Sun direction in the same class as the request.
    Sun,
    /// Earth-centre direction.
    EarthCenter,
    /// Caller-supplied inertial direction.
    Inertial(Direction<F>),
}

/// Instantaneous pointing request at one TT epoch.
pub struct PointingRequest<'a, B, F, Ctx>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
{
    /// Body axes: primary then secondary.
    pub axes: Pair<B>,
    /// Target of the primary axis.
    pub target: Target<'a, F>,
    /// Yaw reference of the secondary axis.
    pub yaw: YawReference<F>,
    /// Geometric or apparent celestial directions.
    pub class: DirectionClass,
    /// Occultation policy for Sun, celestial and terrestrial targets.
    pub visibility: VisibilityPolicy,
    /// Exact or projected secondary alignment.
    pub alignment: Alignment,
    /// Reference surface for terrestrial sites and surface-normal nadir.
    pub surface: ReferenceSurface,
    /// Occulting-sphere radius.
    pub occulting_radius: Meters,
    /// Ephemeris, Earth orientation and nutation context.
    pub context: &'a Ctx,
}

impl<'a, B, F, Ctx> PointingRequest<'a, B, F, Ctx>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
{
    /// Build a request with WGS84 surface, geometric directions, projected
    /// alignment, unobstructed visibility and the default occulting radius.
    pub fn new(
        axes: Pair<B>,
        target: Target<'a, F>,
        yaw: YawReference<F>,
        context: &'a Ctx,
    ) -> Self {
        Self {
            axes,
            target,
            yaw,
            class: DirectionClass::Geometric,
            visibility: VisibilityPolicy::RequireUnobstructed,
            alignment: Alignment::Projected,
            surface: EARTH_WGS84_SURFACE,
            occulting_radius: DEFAULT_OCCULTING_RADIUS,
            context,
        }
    }
}

/// Trajectory that can supply a geocentric state at a TT epoch.
pub trait GeocentricTrajectory<F: ReferenceFrame> {
    /// Sample the geocentric state at `epoch`.
    ///
    /// # Errors
    /// Returns [`PointingError`] when the trajectory has no sample at `epoch`.
    fn state_at(&self, epoch: Time<TT>) -> Result<DynamicsState<TT, Geocentric, F>, PointingError>;
}

impl<F: ReferenceFrame> GeocentricTrajectory<F> for DynamicsState<TT, Geocentric, F> {
    fn state_at(&self, epoch: Time<TT>) -> Result<Self, PointingError> {
        if self.epoch != epoch {
            return Err(PointingError::EpochMismatch);
        }
        Ok(*self)
    }
}

/// Prescribed pointing law that implements Principia's attitude provider.
pub struct TargetPointing<'a, B, F, Ctx, Traj>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
{
    trajectory: &'a Traj,
    request: PointingRequest<'a, B, F, Ctx>,
}

impl<'a, B, F, Ctx, Traj> TargetPointing<'a, B, F, Ctx, Traj>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
{
    /// Bind a trajectory and an instantaneous pointing request.
    pub const fn new(trajectory: &'a Traj, request: PointingRequest<'a, B, F, Ctx>) -> Self {
        Self {
            trajectory,
            request,
        }
    }
}

/// Evaluate a pointing law at the trajectory epoch.
///
/// Earth-centre pointing with orbit-transverse yaw and projected alignment
/// delegates to Apside [`Law::Center`]. That path does not apply the
/// occultation policy, because the target is Earth itself.
///
/// # Errors
/// Returns [`PointingError`] for a mismatched epoch, missing context,
/// degenerate axes, occultation under [`VisibilityPolicy::RequireUnobstructed`],
/// or an unsupported apparent class on a nearby Earth target.
pub fn point<B, F, Ctx>(
    state: &DynamicsState<TT, Geocentric, F>,
    epoch: Time<TT>,
    request: &PointingRequest<'_, B, F, Ctx>,
) -> Result<State<B, F, TT>, PointingError>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
    Ctx::Eph: Ephemeris,
{
    if state.epoch != epoch || !state.is_finite() {
        return Err(PointingError::EpochMismatch);
    }
    if matches!(request.target, Target::EarthCenter)
        && matches!(request.yaw, YawReference::OrbitTransverse)
        && matches!(request.alignment, Alignment::Projected)
    {
        require_geometric(request.class, "Earth-centre pointing is geometric")?;
        return align_orbit(
            state,
            epoch,
            Pair(request.axes.0, request.axes.1),
            Law::Center,
        )
        .map_err(Into::into);
    }

    let jd = epoch.to::<JD>();
    request.context.astro_context().try_eop_at_tt(jd)?;
    validate_radius(request.occulting_radius)?;

    let primary = target_direction(state, jd, request, request.target)?;
    let secondary = yaw_direction(state, jd, request)?;
    align(
        epoch,
        Pair(request.axes.0, request.axes.1),
        Pair(primary, secondary),
        request.alignment,
    )
    .map_err(Into::into)
}

impl<B, F, Ctx, Traj> Provider<B, F, TT> for TargetPointing<'_, B, F, Ctx, Traj>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
    Ctx::Eph: Ephemeris,
    Traj: GeocentricTrajectory<F>,
{
    fn sample(&self, epoch: Time<TT>) -> Result<State<B, F, TT>, PrincipiaError> {
        let state = self
            .trajectory
            .state_at(epoch)
            .map_err(pointing_to_principia)?;
        point(&state, epoch, &self.request).map_err(pointing_to_principia)
    }
}

impl From<SurfaceError> for PointingError {
    fn from(_: SurfaceError) -> Self {
        Self::Surface
    }
}

fn pointing_to_principia(error: PointingError) -> PrincipiaError {
    match error {
        PointingError::Principia(inner) => inner,
        PointingError::Degenerate { reason } => PrincipiaError::DegenerateGeometry { reason },
        PointingError::EpochMismatch => PrincipiaError::InvalidParameter {
            reason: "trajectory epoch does not match the pointing epoch",
        },
        PointingError::Occulted => PrincipiaError::InvalidParameter {
            reason: "target is occulted by the occulting sphere",
        },
        PointingError::UnsupportedClass { reason } => PrincipiaError::InvalidParameter { reason },
        PointingError::InvalidOccultingRadius => PrincipiaError::InvalidParameter {
            reason: "occulting radius must be finite and positive",
        },
        PointingError::Surface => PrincipiaError::InvalidParameter {
            reason: "surface geometry is unavailable",
        },
        PointingError::Ephemeris(_) | PointingError::PlanetEphemeris(_) => {
            PrincipiaError::ContextDataUnavailable {
                what: "pointing ephemeris",
            }
        }
        PointingError::Eop(_) => PrincipiaError::ContextDataUnavailable {
            what: "Earth orientation",
        },
    }
}

fn validate_radius(radius: Meters) -> Result<(), PointingError> {
    if radius.value().is_finite() && radius.value() > 0.0 {
        Ok(())
    } else {
        Err(PointingError::InvalidOccultingRadius)
    }
}

fn target_direction<B, F, Ctx>(
    state: &DynamicsState<TT, Geocentric, F>,
    jd: JulianDate,
    request: &PointingRequest<'_, B, F, Ctx>,
    target: Target<'_, F>,
) -> Result<Direction<F>, PointingError>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
    Ctx::Eph: Ephemeris,
{
    match target {
        Target::EarthCenter => {
            require_geometric(request.class, "Earth-centre pointing is geometric")?;
            negate(
                state
                    .position
                    .direction()
                    .map_err(|_| PointingError::Degenerate {
                        reason: "spacecraft position has no radial direction",
                    })?,
            )
        }
        Target::SurfaceNormalNadir => {
            require_geometric(request.class, "surface-normal nadir is geometric")?;
            surface_normal_nadir(state, jd, request)
        }
        Target::Terrestrial(site) => {
            require_geometric(request.class, "terrestrial pointing is geometric")?;
            let target_pos = terrestrial_position(site, jd, request)?;
            let direction = los_km(&state.position, &target_pos)?;
            check_terrestrial_visibility(state, site, jd, request)?;
            Ok(direction)
        }
        Target::Sun => celestial_solar_system(state, jd, request, SolarSystemTarget::Sun),
        Target::SolarSystem(body) => celestial_solar_system(state, jd, request, body),
        Target::Inertial(direction) => {
            require_geometric(
                request.class,
                "a supplied inertial direction is used as given",
            )?;
            Ok(direction)
        }
    }
}

fn yaw_direction<B, F, Ctx>(
    state: &DynamicsState<TT, Geocentric, F>,
    jd: JulianDate,
    request: &PointingRequest<'_, B, F, Ctx>,
) -> Result<Direction<F>, PointingError>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
    Ctx::Eph: Ephemeris,
{
    match request.yaw {
        YawReference::OrbitTransverse => rtn_axis(state, false),
        YawReference::Velocity => Direction::new(
            state.velocity.x().value(),
            state.velocity.y().value(),
            state.velocity.z().value(),
        )
        .map_err(|_| PointingError::Degenerate {
            reason: "velocity has no direction",
        }),
        YawReference::OrbitNormal => rtn_axis(state, true),
        YawReference::Sun => celestial_solar_system(state, jd, request, SolarSystemTarget::Sun),
        YawReference::EarthCenter => {
            negate(
                state
                    .position
                    .direction()
                    .map_err(|_| PointingError::Degenerate {
                        reason: "spacecraft position has no radial direction",
                    })?,
            )
        }
        YawReference::Inertial(direction) => Ok(direction),
    }
}

fn rtn_axis<F: PointingFrame>(
    state: &DynamicsState<TT, Geocentric, F>,
    normal: bool,
) -> Result<Direction<F>, PointingError> {
    let map = RTN::to_parent(state)?;
    let unit = if normal {
        Direction::new(0.0, 0.0, 1.0)
    } else {
        Direction::new(0.0, 1.0, 0.0)
    }
    .expect("unit orbital axis");
    Ok(map.apply_direction(unit))
}

fn surface_normal_nadir<B, F, Ctx>(
    state: &DynamicsState<TT, Geocentric, F>,
    jd: JulianDate,
    request: &PointingRequest<'_, B, F, Ctx>,
) -> Result<Direction<F>, PointingError>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
{
    let ecef = state
        .position
        .to_unit::<Meter>()
        .to_frame_with::<ECEF, _>(&jd, request.context);
    let (lon, lat) = geodetic_lon_lat(&ecef, request.surface)?;
    let up = local_enu_basis(
        &request.surface,
        lon,
        lat,
        LatitudeConvention::Planetographic,
    )?
    .up;
    let up_ecef = Direction::<ECEF>::from_array(up).map_err(|_| PointingError::Degenerate {
        reason: "surface normal cannot be normalized",
    })?;
    negate(up_ecef.to_frame_with::<F, _>(&jd, request.context))
}

fn terrestrial_position<B, F, Ctx>(
    site: &SurfaceSite<Earth>,
    jd: JulianDate,
    request: &PointingRequest<'_, B, F, Ctx>,
) -> Result<Position<Geocentric, F, Kilometer>, PointingError>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
{
    if site.surface() != &request.surface {
        return Err(PointingError::Degenerate {
            reason: "terrestrial site surface must match the pointing surface",
        });
    }
    let ecef = site.observer_position::<Meter>()?;
    Ok(ecef
        .to_frame_with::<F, _>(&jd, request.context)
        .to_unit::<Kilometer>())
}

fn celestial_solar_system<B, F, Ctx>(
    state: &DynamicsState<TT, Geocentric, F>,
    jd: JulianDate,
    request: &PointingRequest<'_, B, F, Ctx>,
    target: SolarSystemTarget,
) -> Result<Direction<F>, PointingError>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
    Ctx::Eph: Ephemeris,
{
    let observer = spacecraft_barycentric(state, jd, request.context)?;
    let observer_eq = observer.to_frame_with::<EquatorialMeanJ2000, _>(&jd, request.context);
    let reception = solar_system_barycentric::<Ctx::Eph>(target, jd)?;
    let target_eq = match request.class {
        DirectionClass::Geometric => reception,
        DirectionClass::Apparent => {
            light_time_target::<Ctx::Eph>(target, jd, &observer_eq, reception)?
        }
    };
    let target_f = target_eq.to_frame_with::<F, _>(&jd, request.context);
    let mut direction = los_au(&observer, &target_f)?;
    if matches!(request.class, DirectionClass::Apparent) {
        if !matches!(target, SolarSystemTarget::Sun) {
            let sun_eq = solar_system_barycentric::<Ctx::Eph>(SolarSystemTarget::Sun, jd)?;
            let sun_f = sun_eq.to_frame_with::<F, _>(&jd, request.context);
            direction = solar_deflection(direction, observer_minus_sun(&observer, &sun_f));
        }
        direction = apply_spacecraft_aberration(state, jd, request.context, direction)?;
    }
    let target_geo = geocentric_from_barycentric(&target_f, jd, request.context)?;
    check_visibility(state, &target_geo, request)?;
    Ok(direction)
}

fn apply_spacecraft_aberration<F, Ctx>(
    state: &DynamicsState<TT, Geocentric, F>,
    jd: JulianDate,
    context: &Ctx,
    direction: Direction<F>,
) -> Result<Direction<F>, PointingError>
where
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
    Ctx::Eph: Ephemeris,
{
    let earth_vel = Ctx::Eph::try_earth_barycentric_velocity(jd)?
        .to_frame_with::<EquatorialMeanJ2000, _>(&jd, context);
    let sc_vel = spacecraft_velocity_au_day(state, jd, context)?;
    let velocity = Velocity::<EquatorialMeanJ2000, crate::ephemeris::AuPerDay>::new(
        earth_vel.x().value() + sc_vel[0],
        earth_vel.y().value() + sc_vel[1],
        earth_vel.z().value() + sc_vel[2],
    );
    let mean = direction.to_frame_with::<EquatorialMeanJ2000, _>(&jd, context);
    let cartesian = direction::EquatorialMeanJ2000::from_array(mean.as_array()).map_err(|_| {
        PointingError::Degenerate {
            reason: "aberration input is not a direction",
        }
    })?;
    let apparent = apply_aberration_to_direction_with_velocity(cartesian, &velocity);
    Direction::<EquatorialMeanJ2000>::from_array(apparent.as_array())
        .map_err(|_| PointingError::Degenerate {
            reason: "aberrated direction cannot be normalized",
        })
        .map(|dir| dir.to_frame_with::<F, _>(&jd, context))
}

fn spacecraft_velocity_au_day<F, Ctx>(
    state: &DynamicsState<TT, Geocentric, F>,
    jd: JulianDate,
    context: &Ctx,
) -> Result<[f64; 3], PointingError>
where
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
{
    let equatorial = state
        .velocity
        .to_frame_with::<EquatorialMeanJ2000, _>(&jd, context);
    Ok([
        equatorial.x().value() * KM_S_TO_AU_PER_DAY,
        equatorial.y().value() * KM_S_TO_AU_PER_DAY,
        equatorial.z().value() * KM_S_TO_AU_PER_DAY,
    ])
}

fn spacecraft_barycentric<F, Ctx>(
    state: &DynamicsState<TT, Geocentric, F>,
    jd: JulianDate,
    context: &Ctx,
) -> Result<Position<Barycentric, F, AstronomicalUnit>, PointingError>
where
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
    Ctx::Eph: Ephemeris,
{
    let earth = Ctx::Eph::try_earth_barycentric(jd)?.to_frame_with::<F, _>(&jd, context);
    let sc = state.position.to_unit::<AstronomicalUnit>();
    Ok(Position::new(
        earth.x().value() + sc.x().value(),
        earth.y().value() + sc.y().value(),
        earth.z().value() + sc.z().value(),
    ))
}

fn geocentric_from_barycentric<F, Ctx>(
    target: &Position<Barycentric, F, AstronomicalUnit>,
    jd: JulianDate,
    context: &Ctx,
) -> Result<Position<Geocentric, F, Kilometer>, PointingError>
where
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
    Ctx::Eph: Ephemeris,
{
    let earth = Ctx::Eph::try_earth_barycentric(jd)?.to_frame_with::<F, _>(&jd, context);
    Ok(Position::<Geocentric, F, Kilometer>::new(
        (target.x().value() - earth.x().value()) * AU_IN_KM,
        (target.y().value() - earth.y().value()) * AU_IN_KM,
        (target.z().value() - earth.z().value()) * AU_IN_KM,
    ))
}

fn solar_system_barycentric<E: Ephemeris>(
    target: SolarSystemTarget,
    jd: JulianDate,
) -> Result<Position<Barycentric, EquatorialMeanJ2000, AstronomicalUnit>, PointingError> {
    let ecl = match target {
        SolarSystemTarget::Sun => E::try_sun_barycentric(jd)?,
        SolarSystemTarget::Moon => {
            let earth = E::try_earth_barycentric(jd)?;
            let moon = E::try_moon_geocentric(jd)?;
            Position::<Barycentric, EclipticMeanJ2000, AstronomicalUnit>::new(
                earth.x() + moon.x().to::<AstronomicalUnit>(),
                earth.y() + moon.y().to::<AstronomicalUnit>(),
                earth.z() + moon.z().to::<AstronomicalUnit>(),
            )
        }
        SolarSystemTarget::Planet(planet) => E::try_planet_barycentric(planet, jd)?,
    };
    Ok(TransformFrame::to_frame(&ecl))
}

fn light_time_target<E: Ephemeris>(
    target: SolarSystemTarget,
    reception: JulianDate,
    observer: &Position<Barycentric, EquatorialMeanJ2000, AstronomicalUnit>,
    mut state: Position<Barycentric, EquatorialMeanJ2000, AstronomicalUnit>,
) -> Result<Position<Barycentric, EquatorialMeanJ2000, AstronomicalUnit>, PointingError> {
    for _ in 0..LIGHT_TIME_ITERS {
        let range = equatorial_range(observer, &state)?;
        let tau_days = range.value() / AU_PER_DAY_C.value();
        let emission = JulianDate::new((reception.raw() - Days::new(tau_days)).value());
        state = solar_system_barycentric::<E>(target, emission)?;
    }
    Ok(state)
}

fn equatorial_range(
    observer: &Position<Barycentric, EquatorialMeanJ2000, AstronomicalUnit>,
    target: &Position<Barycentric, EquatorialMeanJ2000, AstronomicalUnit>,
) -> Result<AstronomicalUnits, PointingError> {
    let dx = target.x().value() - observer.x().value();
    let dy = target.y().value() - observer.y().value();
    let dz = target.z().value() - observer.z().value();
    let range = (dx * dx + dy * dy + dz * dz).sqrt();
    if range.is_finite() && range > 0.0 {
        Ok(AstronomicalUnits::new(range))
    } else {
        Err(PointingError::Degenerate {
            reason: "observer and target coincide",
        })
    }
}

fn check_terrestrial_visibility<B, F, Ctx>(
    state: &DynamicsState<TT, Geocentric, F>,
    site: &SurfaceSite<Earth>,
    jd: JulianDate,
    request: &PointingRequest<'_, B, F, Ctx>,
) -> Result<(), PointingError>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
    Ctx: TransformContext,
{
    if matches!(request.visibility, VisibilityPolicy::AllowObstructed) {
        return Ok(());
    }
    let site_ecef = site.observer_position::<Meter>()?;
    let sc_ecef = state
        .position
        .to_unit::<Meter>()
        .to_frame_with::<ECEF, _>(&jd, request.context);
    let up = site.enu_basis()?.up;
    let los = [
        sc_ecef.x().value() - site_ecef.x().value(),
        sc_ecef.y().value() - site_ecef.y().value(),
        sc_ecef.z().value() - site_ecef.z().value(),
    ];
    let elevation = los[0] * up[0] + los[1] * up[1] + los[2] * up[2];
    if elevation > 0.0 {
        Ok(())
    } else {
        Err(PointingError::Occulted)
    }
}

fn check_visibility<B, F, Ctx>(
    state: &DynamicsState<TT, Geocentric, F>,
    target: &Position<Geocentric, F, Kilometer>,
    request: &PointingRequest<'_, B, F, Ctx>,
) -> Result<(), PointingError>
where
    B: ReferenceFrame,
    F: PointingFrame,
    (): PointingRotations<F>,
{
    if matches!(request.visibility, VisibilityPolicy::AllowObstructed) {
        return Ok(());
    }
    let observer = state.position.to_unit::<Meter>();
    let target_m = target.to_unit::<Meter>();
    if line_of_sight_obstructed(&observer, &target_m, request.occulting_radius) {
        Err(PointingError::Occulted)
    } else {
        Ok(())
    }
}

fn geodetic_lon_lat(
    position: &Position<Geocentric, ECEF, Meter>,
    surface: ReferenceSurface,
) -> Result<(Degrees, Degrees), PointingError> {
    surface.validate()?;
    let x = position.x().value();
    let y = position.y().value();
    let z = position.z().value();
    if ![x, y, z].into_iter().all(f64::is_finite) {
        return Err(PointingError::Degenerate {
            reason: "spacecraft ECEF position is not finite",
        });
    }
    let p = (x * x + y * y).sqrt();
    let lon = if p == 0.0 { 0.0 } else { y.atan2(x) };
    let lat = match surface {
        ReferenceSurface::Sphere { radius } => {
            let r = (p * p + z * z).sqrt();
            if r <= radius.value() {
                return Err(PointingError::Degenerate {
                    reason: "spacecraft is not above the reference sphere",
                });
            }
            z.atan2(p)
        }
        ReferenceSurface::Ellipsoid { a, f } => bowring_latitude(p, z, a.value(), f)?,
    };
    Ok((
        Degrees::new(lon.to_degrees()),
        Degrees::new(lat.to_degrees()),
    ))
}

fn bowring_latitude(p: f64, z: f64, a: f64, f: f64) -> Result<f64, PointingError> {
    let b = a * (1.0 - f);
    let e2 = 2.0 * f - f * f;
    let ep2 = (a * a - b * b) / (b * b);
    let mut beta = (z * a).atan2(p * b);
    for _ in 0..3 {
        let sb3 = beta.sin().powi(3);
        let cb3 = beta.cos().powi(3);
        let phi = (z + ep2 * b * sb3).atan2(p - e2 * a * cb3);
        beta = ((1.0 - f) * phi.sin()).atan2(phi.cos());
    }
    let sb3 = beta.sin().powi(3);
    let cb3 = beta.cos().powi(3);
    let phi = (z + ep2 * b * sb3).atan2(p - e2 * a * cb3);
    let n_roc = a / (1.0 - e2 * phi.sin() * phi.sin()).sqrt();
    let height = if phi.cos().abs() > 1e-10 {
        p / phi.cos() - n_roc
    } else {
        z.abs() / phi.sin().abs() - n_roc * (1.0 - e2)
    };
    if !height.is_finite() || height <= 0.0 {
        return Err(PointingError::Degenerate {
            reason: "spacecraft is not above the reference ellipsoid",
        });
    }
    Ok(phi)
}

fn require_geometric(class: DirectionClass, reason: &'static str) -> Result<(), PointingError> {
    if matches!(class, DirectionClass::Geometric) {
        Ok(())
    } else {
        Err(PointingError::UnsupportedClass { reason })
    }
}

fn negate<F: ReferenceFrame>(direction: Direction<F>) -> Result<Direction<F>, PointingError> {
    Direction::from_array(direction.as_array().map(|component| -component)).map_err(|_| {
        PointingError::Degenerate {
            reason: "direction cannot be reversed",
        }
    })
}

fn los_km<F: ReferenceFrame>(
    observer: &Position<Geocentric, F, Kilometer>,
    target: &Position<Geocentric, F, Kilometer>,
) -> Result<Direction<F>, PointingError> {
    Direction::new(
        target.x().value() - observer.x().value(),
        target.y().value() - observer.y().value(),
        target.z().value() - observer.z().value(),
    )
    .map_err(|_| PointingError::Degenerate {
        reason: "observer and target coincide",
    })
}

fn los_au<F: ReferenceFrame>(
    observer: &Position<Barycentric, F, AstronomicalUnit>,
    target: &Position<Barycentric, F, AstronomicalUnit>,
) -> Result<Direction<F>, PointingError> {
    Direction::new(
        target.x().value() - observer.x().value(),
        target.y().value() - observer.y().value(),
        target.z().value() - observer.z().value(),
    )
    .map_err(|_| PointingError::Degenerate {
        reason: "observer and target coincide",
    })
}

fn observer_minus_sun<F: ReferenceFrame>(
    observer: &Position<Barycentric, F, AstronomicalUnit>,
    sun: &Position<Barycentric, F, AstronomicalUnit>,
) -> Displacement<F, AstronomicalUnit> {
    Displacement::new(
        observer.x().value() - sun.x().value(),
        observer.y().value() - sun.y().value(),
        observer.z().value() - sun.z().value(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astro::eop::NullEop;
    use crate::coordinates::frames::{ICRF, ICRS};
    use crate::coordinates::transform::context::{AstroContext, DefaultEphemeris};
    use affn::DeriveReferenceFrame;

    #[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
    struct Body;

    fn axes() -> Pair<Body> {
        Pair(
            Direction::new(0.0, 0.0, 1.0).unwrap(),
            Direction::new(1.0, 0.0, 0.0).unwrap(),
        )
    }

    fn leo(epoch: Time<TT>) -> DynamicsState<TT, Geocentric, ICRS> {
        DynamicsState::new(
            epoch,
            Position::new(7_000.0, 0.0, 0.0),
            principia::state::Velocity::new(0.0, 7.5, 0.0),
        )
    }

    fn context() -> AstroContext<DefaultEphemeris, NullEop> {
        AstroContext::from_eop(NullEop)
    }

    fn primary(attitude: &State<Body, ICRS, TT>) -> Direction<ICRS> {
        attitude
            .basis()
            .apply_direction(Direction::<Body>::new(0.0, 0.0, 1.0).unwrap())
    }

    #[test]
    fn earth_center_reuses_radial_law() {
        let epoch = Time::<TT>::new(0.0);
        let state = leo(epoch);
        let ctx = context();
        let request = PointingRequest::new(
            axes(),
            Target::<ICRS>::EarthCenter,
            YawReference::OrbitTransverse,
            &ctx,
        );
        let attitude = point(&state, epoch, &request).unwrap();
        let mapped = primary(&attitude);
        assert!((mapped.x() + 1.0).abs() < 1e-12);
        assert!(mapped.y().abs() < 1e-12);
        assert!(mapped.z().abs() < 1e-12);
        let shared = align_orbit(&state, epoch, axes(), Law::Center).unwrap();
        assert_eq!(
            attitude.basis().apply_direction(axes().0).as_array(),
            shared.basis().apply_direction(axes().0).as_array()
        );
    }

    #[test]
    fn surface_normal_differs_from_radial_off_equator() {
        let epoch = Time::<TT>::new(0.0);
        let ctx = context();
        let jd = epoch.to::<JD>();
        let site = SurfaceSite::<Earth>::with_surface(
            Degrees::new(20.0),
            Degrees::new(45.0),
            Meters::new(400_000.0),
            EARTH_WGS84_SURFACE,
            LatitudeConvention::Planetographic,
        )
        .unwrap();
        let ecef = site.observer_position::<Kilometer>().unwrap();
        let icrs = ecef.to_frame_with::<ICRS, _>(&jd, &ctx);
        let state = DynamicsState::new(
            epoch,
            icrs,
            principia::state::Velocity::<ICRS>::new(0.0, 7.5, 1.0),
        );
        let radial = point(
            &state,
            epoch,
            &PointingRequest::new(
                axes(),
                Target::<ICRS>::EarthCenter,
                YawReference::OrbitTransverse,
                &ctx,
            ),
        )
        .unwrap();
        let normal = point(
            &state,
            epoch,
            &PointingRequest::new(
                axes(),
                Target::<ICRS>::SurfaceNormalNadir,
                YawReference::OrbitTransverse,
                &ctx,
            ),
        )
        .unwrap();
        let separation = primary(&radial).dot(&primary(&normal)).acos();
        assert!(separation > 1e-4);
    }

    #[test]
    fn icrs_and_icrf_pointing_agree_after_frame_bias() {
        let epoch = Time::<TT>::new(0.0);
        let ctx = context();
        let jd = epoch.to::<JD>();
        let icrs = leo(epoch);
        let icrf = DynamicsState::new(
            epoch,
            icrs.position.to_frame_with::<ICRF, _>(&jd, &ctx),
            icrs.velocity.to_frame_with::<ICRF, _>(&jd, &ctx),
        );
        let icrs_att = point(
            &icrs,
            epoch,
            &PointingRequest::new(
                axes(),
                Target::<ICRS>::EarthCenter,
                YawReference::OrbitTransverse,
                &ctx,
            ),
        )
        .unwrap();
        let icrf_att = point(
            &icrf,
            epoch,
            &PointingRequest::new(
                axes(),
                Target::<ICRF>::EarthCenter,
                YawReference::OrbitTransverse,
                &ctx,
            ),
        )
        .unwrap();
        let icrs_axis = primary(&icrs_att);
        let icrf_axis = icrf_att
            .basis()
            .apply_direction(Direction::<Body>::new(0.0, 0.0, 1.0).unwrap())
            .to_frame_with::<ICRS, _>(&jd, &ctx);
        assert!((icrs_axis.dot(&icrf_axis) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn occulted_sun_is_rejected() {
        let epoch = Time::<TT>::new(0.0);
        let ctx = context();
        let jd = epoch.to::<JD>();
        let sun_geo = {
            let sun = DefaultEphemeris::sun_barycentric(jd);
            let earth = DefaultEphemeris::earth_barycentric(jd);
            Position::<Geocentric, EclipticMeanJ2000, Kilometer>::new(
                (sun.x() - earth.x()).to::<Kilometer>(),
                (sun.y() - earth.y()).to::<Kilometer>(),
                (sun.z() - earth.z()).to::<Kilometer>(),
            )
            .to_frame_with::<ICRS, _>(&jd, &ctx)
        };
        let sun_dir = sun_geo.direction().unwrap();
        let state = DynamicsState::new(
            epoch,
            Position::<Geocentric, ICRS, Kilometer>::new(
                -7_000.0 * sun_dir.x(),
                -7_000.0 * sun_dir.y(),
                -7_000.0 * sun_dir.z(),
            ),
            principia::state::Velocity::<ICRS>::new(sun_dir.y() * 7.5, -sun_dir.x() * 7.5, 0.1),
        );
        let request =
            PointingRequest::new(axes(), Target::<ICRS>::Sun, YawReference::OrbitNormal, &ctx);
        assert!(matches!(
            point(&state, epoch, &request),
            Err(PointingError::Occulted)
        ));
    }

    #[test]
    fn provider_feeds_shared_attitude() {
        let epoch = Time::<TT>::new(0.0);
        let state = leo(epoch);
        let ctx = context();
        let request = PointingRequest::new(
            axes(),
            Target::<ICRS>::EarthCenter,
            YawReference::OrbitTransverse,
            &ctx,
        );
        let law = TargetPointing::new(&state, request);
        let sample = Provider::<Body, ICRS, TT>::sample(&law, epoch).unwrap();
        assert_eq!(sample.epoch(), epoch);
        assert!(sample.rate().is_none());
    }

    #[test]
    fn terrestrial_target_points_toward_site() {
        let epoch = Time::<TT>::new(0.0);
        let ctx = context();
        let jd = epoch.to::<JD>();
        let site =
            SurfaceSite::<Earth>::new(Degrees::new(0.0), Degrees::new(0.0), Meters::new(0.0))
                .unwrap();
        let site_ecef = site.observer_position::<Kilometer>().unwrap();
        let site_icrs = site_ecef.to_frame_with::<ICRS, _>(&jd, &ctx);
        let radial = site_icrs.direction().unwrap();
        let state = DynamicsState::new(
            epoch,
            Position::new(
                site_icrs.x().value() + 400.0 * radial.x(),
                site_icrs.y().value() + 400.0 * radial.y(),
                site_icrs.z().value() + 400.0 * radial.z(),
            ),
            principia::state::Velocity::<ICRS>::new(0.0, 7.5, 0.2),
        );
        let request = PointingRequest::new(
            axes(),
            Target::Terrestrial(&site),
            YawReference::OrbitNormal,
            &ctx,
        );
        let attitude = point(&state, epoch, &request).unwrap();
        let expected = los_km(&state.position, &site_icrs).unwrap();
        assert!((primary(&attitude).dot(&expected) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn parallel_body_axes_are_rejected() {
        let epoch = Time::<TT>::new(0.0);
        let state = leo(epoch);
        let ctx = context();
        let bad = Pair(
            Direction::<Body>::new(0.0, 0.0, 1.0).unwrap(),
            Direction::<Body>::new(0.0, 0.0, 1.0).unwrap(),
        );
        let request = PointingRequest::new(
            bad,
            Target::<ICRS>::SurfaceNormalNadir,
            YawReference::OrbitTransverse,
            &ctx,
        );
        assert!(point(&state, epoch, &request).is_err());
    }

    #[test]
    fn sun_pointing_maps_primary_toward_the_sun() {
        let epoch = Time::<TT>::new(0.0);
        let state = leo(epoch);
        let ctx = context();
        let request =
            PointingRequest::new(axes(), Target::<ICRS>::Sun, YawReference::OrbitNormal, &ctx);
        let attitude = point(&state, epoch, &request).unwrap();
        let observer = spacecraft_barycentric(&state, epoch.to::<JD>(), &ctx).unwrap();
        let sun =
            solar_system_barycentric::<DefaultEphemeris>(SolarSystemTarget::Sun, epoch.to::<JD>())
                .unwrap()
                .to_frame_with::<ICRS, _>(&epoch.to::<JD>(), &ctx);
        let expected = los_au(&observer, &sun).unwrap();
        assert!((primary(&attitude).dot(&expected) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn apparent_sun_differs_from_geometric_sun() {
        let epoch = Time::<TT>::new(0.0);
        let state = leo(epoch);
        let ctx = context();
        let geometric = point(
            &state,
            epoch,
            &PointingRequest::new(axes(), Target::<ICRS>::Sun, YawReference::OrbitNormal, &ctx),
        )
        .unwrap();
        let mut apparent_request =
            PointingRequest::new(axes(), Target::<ICRS>::Sun, YawReference::OrbitNormal, &ctx);
        apparent_request.class = DirectionClass::Apparent;
        let apparent = point(&state, epoch, &apparent_request).unwrap();
        let separation = primary(&geometric).dot(&primary(&apparent)).acos();
        assert!(separation > 1e-8);
    }

    #[test]
    fn apparent_class_is_rejected_for_earth_center() {
        let epoch = Time::<TT>::new(0.0);
        let state = leo(epoch);
        let ctx = context();
        let mut request = PointingRequest::new(
            axes(),
            Target::<ICRS>::EarthCenter,
            YawReference::Velocity,
            &ctx,
        );
        request.class = DirectionClass::Apparent;
        assert!(matches!(
            point(&state, epoch, &request),
            Err(PointingError::UnsupportedClass { .. })
        ));

        let mut radial = PointingRequest::new(
            axes(),
            Target::<ICRS>::EarthCenter,
            YawReference::OrbitTransverse,
            &ctx,
        );
        radial.class = DirectionClass::Apparent;
        assert!(matches!(
            point(&state, epoch, &radial),
            Err(PointingError::UnsupportedClass { .. })
        ));
    }
}
