// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Typed geometric, astrometric, and apparent observation pipeline.
//!
//! ## Scientific scope
//!
//! One reception-epoch request produces a sightline whose physical meaning is
//! explicit:
//!
//! - [`ObservationClass::Geometric`] uses reception-epoch geometry. Stars keep
//!   the catalogue J2000 direction. Solar-System targets use the instantaneous
//!   observer-relative vector, including topocentric parallax when a site is
//!   supplied.
//! - [`ObservationClass::Astrometric`] adds catalogue space motion and annual
//!   parallax for stars, and light-time retarded geometry for Solar-System
//!   targets. Aberration and gravitational deflection are omitted.
//! - [`ObservationClass::Apparent`] adds gravitational deflection and Lorentz
//!   aberration to the astrometric sightline.
//!
//! Frame bias, precession, nutation, and Earth rotation only change axes.
//! They are applied after the physical corrections and do not change the
//! observation class. Optional refraction is an observed-place correction on
//! the topocentric horizon altitude.
//!
//! The composition order is proper motion, parallax or light-time,
//! gravitational deflection, aberration, Earth-orientation rotations, then
//! refraction. That order follows IERS Conventions (2010), chapter 7, and
//! SOFA apparent-place practice.
//!
//! ## Technical scope
//!
//! Callers supply the reception epoch, observer center, observation class,
//! optional refraction conditions, and an [`AstroContext`](crate::coordinates::transform::AstroContext).
//! Missing sites, unsupported stages, and unavailable ephemeris states return
//! [`ObservationError`]. Requested and applied stages are reported through
//! [`AppliedCorrections`].
//!
//! Existing low-level correction functions remain the numerical kernels.
//! Legacy helpers such as [`crate::event::horizontal::star_horizontal`] keep
//! their historical contracts.
//!
//! ## References
//!
//! - IERS Conventions (2010), chapters 5 and 7.
//! - IAU SOFA, *Standards of Fundamental Astronomy*.
//! - Kaplan, G. H. (2005). *USNO Circular 179*.
//! - Bennett, G. G. (1982). "The calculation of astronomical refraction in
//!   marine navigation". *Journal of Navigation* 35, 255.

use crate::astro::aberration::apply_aberration_to_direction_with_velocity;
use crate::astro::apparent::{AppliedCorrections, CorrectionPolicy};
use crate::astro::eop::{EopError, EopValues, FixedEop};
use crate::astro::light_deflection::{jupiter_deflection, saturn_deflection, solar_deflection};
use crate::astro::proper_motion::ProperMotionError;
use crate::bodies::stars::Star;
use crate::coordinates::cartesian::{direction, Displacement, Position};
use crate::coordinates::centers::{Barycentric, Geocentric, Geodetic};
use crate::coordinates::frames::{
    EclipticMeanJ2000, EquatorialMeanJ2000, EquatorialTrueOfDate, Horizontal, ECEF,
};
use crate::coordinates::observation::ObserverState;
use crate::coordinates::spherical;
use crate::coordinates::transform::centers::to_topocentric_with;
use crate::coordinates::transform::horizontal::project_direction_with;
use crate::coordinates::transform::AstroContext;
use crate::coordinates::transform::{SphericalDirectionAstroExt, TransformContext, TransformFrame};
use crate::ephemeris::{
    BorrowedEphemeris, DynEphemeris, EphemerisError, MajorPlanet, PlanetEphemerisError,
};
use crate::qtty::{
    velocity::AU_PER_DAY_C, Arcminutes, AstronomicalUnit, AstronomicalUnits, Days, Degree, Degrees,
    Hectopascals, Kelvins, Radian,
};
use crate::time::JulianDate;

const LIGHT_TIME_ITERS: u8 = 3;

/// Observer origin used to form the line of sight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ObservationCenter {
    /// Earth centre. Horizontal coordinates and refraction are unavailable.
    Geocentric,
    /// WGS84 surface site. Enables topocentric parallax, diurnal aberration,
    /// and horizon projection.
    Topocentric(Geodetic<ECEF>),
}

/// Requested physical observation class.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ObservationClass {
    /// Reception-epoch geometry without space-motion, light-time, aberration,
    /// or deflection.
    Geometric,
    /// Catalogue or light-time astrometric place without aberration or
    /// deflection.
    Astrometric,
    /// Apparent place after deflection and aberration.
    Apparent,
}

/// Solar-System target evaluated by the shared pipeline.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SolarSystemTarget {
    /// Sun centre.
    Sun,
    /// Moon centre.
    Moon,
    /// Major-planet centre supported by the selected ephemeris.
    Planet(MajorPlanet),
}

/// Surface atmosphere used by the optional refraction stage.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RefractionConditions {
    /// Surface pressure.
    pub pressure: Hectopascals,
    /// Surface air temperature.
    pub temperature: Kelvins,
}

impl RefractionConditions {
    /// Standard refraction atmosphere: 1010 hPa and 283.15 K.
    pub const STANDARD: Self = Self {
        pressure: Hectopascals::new(1010.0),
        temperature: Kelvins::new(283.15),
    };
}

/// One observation request at a TT reception epoch.
///
/// The observer, physical class and provider context are mandatory because
/// none of them has a defensible default. Refraction is off unless requested.
///
/// ```
/// use siderust::coordinates::observation::{
///     observe_solar_system, ObservationCenter, ObservationClass, ObservationRequest,
///     SolarSystemTarget,
/// };
/// use siderust::coordinates::transform::AstroContext;
///
/// let ctx = AstroContext::new();
/// let request = ObservationRequest::new(
///     siderust::J2000,
///     ObservationCenter::Geocentric,
///     ObservationClass::Apparent,
///     &ctx,
/// );
/// let sun = observe_solar_system(SolarSystemTarget::Sun, &request).unwrap();
/// assert!(sun.range.unwrap().value() > 0.98);
/// ```
#[derive(Debug)]
pub struct ObservationRequest<'a, Ctx> {
    epoch: JulianDate,
    center: ObservationCenter,
    class: ObservationClass,
    refraction: Option<RefractionConditions>,
    approximate_eop: bool,
    context: &'a Ctx,
}

impl<Ctx> Clone for ObservationRequest<'_, Ctx> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<Ctx> Copy for ObservationRequest<'_, Ctx> {}

impl<'a, Ctx> ObservationRequest<'a, Ctx> {
    /// Observe at `epoch` from `center`. `context` supplies the ephemeris,
    /// Earth orientation and nutation used throughout the evaluation.
    #[must_use]
    pub const fn new(
        epoch: JulianDate,
        center: ObservationCenter,
        class: ObservationClass,
        context: &'a Ctx,
    ) -> Self {
        Self {
            epoch,
            center,
            class,
            refraction: None,
            approximate_eop: false,
            context,
        }
    }

    /// Apply Bennett refraction. Requires [`ObservationCenter::Topocentric`].
    #[must_use]
    pub const fn with_refraction(mut self, conditions: RefractionConditions) -> Self {
        self.refraction = Some(conditions);
        self
    }

    /// Use the provider's infallible approximation policy for topocentric
    /// Earth orientation. The default requires one complete sample.
    #[must_use]
    pub const fn with_approximate_eop(mut self) -> Self {
        self.approximate_eop = true;
        self
    }

    fn with_context<'b, C>(&self, context: &'b C) -> ObservationRequest<'b, C> {
        ObservationRequest {
            epoch: self.epoch,
            center: self.center,
            class: self.class,
            refraction: self.refraction,
            approximate_eop: self.approximate_eop,
            context,
        }
    }

    /// The same observation at another reception epoch.
    #[must_use]
    pub const fn at(mut self, epoch: JulianDate) -> Self {
        self.epoch = epoch;
        self
    }

    /// TT reception epoch.
    #[must_use]
    pub const fn epoch(&self) -> JulianDate {
        self.epoch
    }

    /// Observer origin.
    #[must_use]
    pub const fn center(&self) -> ObservationCenter {
        self.center
    }

    /// Requested physical class.
    #[must_use]
    pub const fn class(&self) -> ObservationClass {
        self.class
    }

    /// Requested refraction, if any.
    #[must_use]
    pub const fn refraction(&self) -> Option<RefractionConditions> {
        self.refraction
    }

    /// Provider context.
    #[must_use]
    pub const fn context(&self) -> &'a Ctx {
        self.context
    }
}

impl<Ctx: TransformContext> ObservationRequest<'_, Ctx> {
    fn prepare_context(
        &self,
    ) -> Result<AstroContext<BorrowedEphemeris<'_, Ctx::Eph>, FixedEop>, ObservationError> {
        if !self.epoch.raw().value().is_finite() {
            return Err(ObservationError::InvalidEpoch);
        }
        let astro = self.context.astro_context();
        let eop = match self.center {
            ObservationCenter::Geocentric => EopValues::default(),
            ObservationCenter::Topocentric(_) if self.approximate_eop => {
                astro.eop_at_tt(self.epoch)
            }
            ObservationCenter::Topocentric(_) => astro.try_eop_at_tt(self.epoch)?,
        };
        Ok(AstroContext::from_providers(
            BorrowedEphemeris(astro.ephemeris()),
            FixedEop(eop),
        ))
    }
}

/// Observation result with inspectable correction metadata.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct Observation {
    /// Requested class.
    pub class: ObservationClass,
    /// TT reception epoch.
    pub reception_epoch: JulianDate,
    /// Emission epoch when light-time was applied.
    pub emission_epoch: Option<JulianDate>,
    /// Mean-J2000 equatorial sightline after the requested physical corrections.
    pub direction: spherical::Direction<EquatorialMeanJ2000>,
    /// Same sightline in the true equator and equinox of date.
    pub of_date: spherical::Direction<EquatorialTrueOfDate>,
    /// Topocentric horizon direction, including refraction when requested.
    pub horizontal: Option<spherical::Direction<Horizontal>>,
    /// Observer-target range when the target has a finite distance.
    pub range: Option<AstronomicalUnits>,
    /// Requested and actually applied correction stages.
    pub corrections: AppliedCorrections,
}

/// Recoverable observation-pipeline failures.
#[derive(Debug)]
#[non_exhaustive]
pub enum ObservationError {
    /// The reception TT epoch is non-finite.
    InvalidEpoch,
    /// Refraction was requested without a topocentric site.
    RefractionWithoutSite,
    /// Catalogue propagation failed.
    ProperMotion(ProperMotionError),
    /// The selected ephemeris could not supply a required state.
    Ephemeris(EphemerisError),
    /// A planetary state is unavailable from the selected backend.
    PlanetEphemeris(PlanetEphemerisError),
    /// The observation requires Earth orientation at its reception epoch.
    EarthOrientation(EopError),
    /// The geodetic observer cannot be projected onto WGS84.
    InvalidSite,
    /// The observer-target vector is degenerate.
    DegenerateLineOfSight,
    /// Bennett refraction is outside its documented altitude domain.
    RefractionOutOfDomain {
        /// Unrefracted altitude that was rejected.
        altitude: Degrees,
    },
}

impl core::fmt::Display for ObservationError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::InvalidEpoch => f.write_str("non-finite reception epoch"),
            Self::RefractionWithoutSite => {
                f.write_str("atmospheric refraction requires a topocentric site")
            }
            Self::ProperMotion(err) => write!(f, "proper-motion propagation failed: {err}"),
            Self::Ephemeris(err) => write!(f, "ephemeris evaluation failed: {err}"),
            Self::PlanetEphemeris(err) => write!(f, "planetary ephemeris evaluation failed: {err}"),
            Self::EarthOrientation(err) => write!(f, "Earth orientation unavailable: {err}"),
            Self::InvalidSite => f.write_str("invalid geodetic observer"),
            Self::DegenerateLineOfSight => {
                f.write_str("observer and target coincide; the line of sight is undefined")
            }
            Self::RefractionOutOfDomain { altitude } => write!(
                f,
                "Bennett refraction is defined for unrefracted altitudes above -1 deg, got {altitude}"
            ),
        }
    }
}

impl core::error::Error for ObservationError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::ProperMotion(err) => Some(err),
            Self::Ephemeris(err) => Some(err),
            Self::PlanetEphemeris(err) => Some(err),
            Self::EarthOrientation(err) => Some(err),
            Self::InvalidSite
            | Self::InvalidEpoch
            | Self::RefractionWithoutSite
            | Self::DegenerateLineOfSight
            | Self::RefractionOutOfDomain { .. } => None,
        }
    }
}

impl From<ProperMotionError> for ObservationError {
    fn from(value: ProperMotionError) -> Self {
        Self::ProperMotion(value)
    }
}

impl From<EphemerisError> for ObservationError {
    fn from(value: EphemerisError) -> Self {
        Self::Ephemeris(value)
    }
}

impl From<PlanetEphemerisError> for ObservationError {
    fn from(value: PlanetEphemerisError) -> Self {
        Self::PlanetEphemeris(value)
    }
}

impl From<EopError> for ObservationError {
    fn from(value: EopError) -> Self {
        Self::EarthOrientation(value)
    }
}

type BaryEq = Position<Barycentric, EquatorialMeanJ2000, AstronomicalUnit>;
type GeoEq = Position<Geocentric, EquatorialMeanJ2000, AstronomicalUnit>;

/// Observe a catalogue star.
///
/// Geometric results use the stored J2000 catalogue direction. Astrometric
/// and apparent results propagate the catalogue place to the reception epoch
/// and apply annual parallax from the observer's barycentric position.
///
/// # Errors
///
/// Returns [`ObservationError`] when catalogue propagation fails, the line of
/// sight is degenerate, refraction is requested without a site or outside its
/// altitude domain, or a required context evaluation fails.
pub fn observe_star<Ctx>(
    star: &Star<'_>,
    request: &ObservationRequest<'_, Ctx>,
) -> Result<Observation, ObservationError>
where
    Ctx: TransformContext,
    Ctx::Eph: DynEphemeris,
{
    let prepared = request.prepare_context()?;
    let model = prepared.with_model::<Ctx::Nut>();
    let request = &request.with_context(&model);
    let mut corrections = AppliedCorrections::from_request(stellar_policy(request));
    let (direction, range) = match request.class {
        ObservationClass::Geometric => {
            let catalog = star.coordinate.get_position();
            let direction = spherical::Direction::<EquatorialMeanJ2000>::new(
                catalog.azimuth_angle(),
                catalog.polar_angle(),
            )
            .map_err(|_| ObservationError::DegenerateLineOfSight)?;
            (direction, None)
        }
        ObservationClass::Astrometric | ObservationClass::Apparent => {
            let observer = observer_barycentric(request)?;
            let propagated = star.position_at(request.epoch)?;
            if star.coordinate.proper_motion.is_some() {
                corrections.record(CorrectionPolicy::PROPER_MOTION);
            }
            let star_eq = spherical_star_to_barycentric(&propagated)?;
            let los = line_of_sight(&observer, &star_eq)?;
            corrections.record(CorrectionPolicy::PARALLAX);
            (los.direction, Some(los.range))
        }
    };

    finish_direction(
        direction,
        range,
        None,
        corrections,
        request,
        TargetKind::Star,
    )
}

/// Observe a fixed mean-J2000 direction at infinite distance.
///
/// Proper motion, parallax, and light-time are unsupported for a direction-only
/// target. Apparent results apply gravitational deflection and aberration.
///
/// # Errors
///
/// Returns [`ObservationError`] when refraction is requested without a site or
/// outside its altitude domain, or when a required context evaluation fails.
pub fn observe_direction<Ctx>(
    direction: spherical::Direction<EquatorialMeanJ2000>,
    request: &ObservationRequest<'_, Ctx>,
) -> Result<Observation, ObservationError>
where
    Ctx: TransformContext,
    Ctx::Eph: DynEphemeris,
{
    let prepared = request.prepare_context()?;
    let model = prepared.with_model::<Ctx::Nut>();
    let request = &request.with_context(&model);
    let corrections = AppliedCorrections::from_request(direction_policy(request));
    finish_direction(
        direction,
        None,
        None,
        corrections,
        request,
        TargetKind::Direction,
    )
}

/// Observe a Solar-System target through the shared pipeline.
///
/// Geometric results use reception-epoch states. Astrometric and apparent
/// results iterate light-time against the reception observer. Apparent results
/// then apply deflection and aberration.
///
/// # Errors
///
/// Returns [`ObservationError`] when the selected ephemeris cannot supply a
/// required state, the line of sight is degenerate, refraction is unsupported,
/// or a context evaluation fails.
pub fn observe_solar_system<Ctx>(
    target: SolarSystemTarget,
    request: &ObservationRequest<'_, Ctx>,
) -> Result<Observation, ObservationError>
where
    Ctx: TransformContext,
    Ctx::Eph: DynEphemeris,
{
    let prepared = request.prepare_context()?;
    let model = prepared.with_model::<Ctx::Nut>();
    let request = &request.with_context(&model);
    let mut corrections = AppliedCorrections::from_request(solar_system_policy(request));
    let observer = observer_barycentric(request)?;
    if matches!(request.center, ObservationCenter::Topocentric(_)) {
        corrections.record(CorrectionPolicy::PARALLAX);
    }

    let reception_target = solar_system_barycentric(
        request.context.astro_context().ephemeris(),
        target,
        request.epoch,
    )?;
    let (target_state, emission_epoch) = match request.class {
        ObservationClass::Geometric => (reception_target, None),
        ObservationClass::Astrometric | ObservationClass::Apparent => {
            let (retarded, emission, iters) = light_time_target(
                request.context.astro_context().ephemeris(),
                target,
                request.epoch,
                &observer,
                reception_target,
            )?;
            corrections.record(CorrectionPolicy::LIGHT_TIME);
            corrections.light_time_iters = iters;
            (retarded, Some(emission))
        }
    };

    let los = line_of_sight(&observer, &target_state)?;
    finish_direction(
        los.direction,
        Some(los.range),
        emission_epoch,
        corrections,
        request,
        TargetKind::SolarSystem(target),
    )
}

#[derive(Clone, Copy)]
enum TargetKind {
    Star,
    Direction,
    SolarSystem(SolarSystemTarget),
}

struct LineOfSight {
    direction: spherical::Direction<EquatorialMeanJ2000>,
    range: AstronomicalUnits,
}

fn stellar_policy<Ctx>(request: &ObservationRequest<'_, Ctx>) -> CorrectionPolicy {
    let mut policy = match request.class {
        ObservationClass::Geometric => CorrectionPolicy::GEOMETRIC,
        ObservationClass::Astrometric => {
            CorrectionPolicy::PROPER_MOTION | CorrectionPolicy::PARALLAX
        }
        ObservationClass::Apparent => {
            CorrectionPolicy::PROPER_MOTION
                | CorrectionPolicy::PARALLAX
                | CorrectionPolicy::LIGHT_DEFLECTION
                | CorrectionPolicy::ABERRATION
        }
    };
    if request.refraction.is_some() {
        policy |= CorrectionPolicy::REFRACTION;
    }
    policy
}

fn direction_policy<Ctx>(request: &ObservationRequest<'_, Ctx>) -> CorrectionPolicy {
    let mut policy = match request.class {
        ObservationClass::Geometric | ObservationClass::Astrometric => CorrectionPolicy::GEOMETRIC,
        ObservationClass::Apparent => {
            CorrectionPolicy::LIGHT_DEFLECTION | CorrectionPolicy::ABERRATION
        }
    };
    if request.refraction.is_some() {
        policy |= CorrectionPolicy::REFRACTION;
    }
    policy
}

fn solar_system_policy<Ctx>(request: &ObservationRequest<'_, Ctx>) -> CorrectionPolicy {
    let mut policy = match request.class {
        ObservationClass::Geometric => CorrectionPolicy::GEOMETRIC,
        ObservationClass::Astrometric => CorrectionPolicy::LIGHT_TIME,
        ObservationClass::Apparent => {
            CorrectionPolicy::LIGHT_TIME
                | CorrectionPolicy::LIGHT_DEFLECTION
                | CorrectionPolicy::ABERRATION
        }
    };
    if matches!(request.center, ObservationCenter::Topocentric(_)) {
        policy |= CorrectionPolicy::PARALLAX;
    }
    if request.refraction.is_some() {
        policy |= CorrectionPolicy::REFRACTION;
    }
    policy
}

fn finish_direction<Ctx>(
    mut direction: spherical::Direction<EquatorialMeanJ2000>,
    range: Option<AstronomicalUnits>,
    emission_epoch: Option<JulianDate>,
    mut corrections: AppliedCorrections,
    request: &ObservationRequest<'_, Ctx>,
    target: TargetKind,
) -> Result<Observation, ObservationError>
where
    Ctx: TransformContext,
    Ctx::Eph: DynEphemeris,
{
    if request.class == ObservationClass::Apparent {
        direction = apply_deflection(direction, request, target)?;
        if !matches!(target, TargetKind::SolarSystem(SolarSystemTarget::Sun)) {
            corrections.record(CorrectionPolicy::LIGHT_DEFLECTION);
        }
        direction = apply_aberration(direction, request)?;
        corrections.record(CorrectionPolicy::ABERRATION);
    }

    let of_date =
        direction.to_frame_with::<EquatorialTrueOfDate, _>(&request.epoch, request.context);
    let mut horizontal = match request.center {
        ObservationCenter::Geocentric => None,
        ObservationCenter::Topocentric(site) => Some(project_direction_with(
            &of_date,
            &site,
            request.epoch,
            request.context,
        )),
    };

    if let Some(conditions) = request.refraction {
        let Some(horizon) = horizontal else {
            return Err(ObservationError::RefractionWithoutSite);
        };
        horizontal = Some(apply_refraction(horizon, conditions)?);
        corrections.record(CorrectionPolicy::REFRACTION);
    }

    Ok(Observation {
        class: request.class,
        reception_epoch: request.epoch,
        emission_epoch,
        direction,
        of_date,
        horizontal,
        range,
        corrections,
    })
}

fn observer_barycentric<Ctx>(
    request: &ObservationRequest<'_, Ctx>,
) -> Result<BaryEq, ObservationError>
where
    Ctx: TransformContext,
    Ctx::Eph: DynEphemeris,
{
    let earth_ecl = request
        .context
        .astro_context()
        .ephemeris()
        .try_earth_barycentric(request.epoch)?;
    let earth_eq: BaryEq = earth_ecl.to_frame();
    match request.center {
        ObservationCenter::Geocentric => Ok(earth_eq),
        ObservationCenter::Topocentric(site) => {
            let site_geo = site_geocentric_equatorial(site, request)?;
            Ok(BaryEq::new(
                earth_eq.x() + site_geo.x(),
                earth_eq.y() + site_geo.y(),
                earth_eq.z() + site_geo.z(),
            ))
        }
    }
}

fn site_geocentric_equatorial<Ctx>(
    site: Geodetic<ECEF>,
    request: &ObservationRequest<'_, Ctx>,
) -> Result<GeoEq, ObservationError>
where
    Ctx: TransformContext,
    Ctx::Eph: DynEphemeris,
{
    let origin = GeoEq::new(
        AstronomicalUnits::new(0.0),
        AstronomicalUnits::new(0.0),
        AstronomicalUnits::new(0.0),
    );
    let topo = to_topocentric_with(&origin, site, request.epoch, request.context);
    Ok(GeoEq::new(-topo.x(), -topo.y(), -topo.z()))
}

fn spherical_star_to_barycentric(
    position: &spherical::Position<Geocentric, EquatorialMeanJ2000, AstronomicalUnit>,
) -> Result<BaryEq, ObservationError> {
    let cartesian = position
        .to_cartesian()
        .map_err(|_| ObservationError::DegenerateLineOfSight)?;
    Ok(BaryEq::new(cartesian.x(), cartesian.y(), cartesian.z()))
}

fn solar_system_barycentric(
    ephemeris: &impl DynEphemeris,
    target: SolarSystemTarget,
    jd: JulianDate,
) -> Result<BaryEq, ObservationError> {
    let ecl = match target {
        SolarSystemTarget::Sun => ephemeris.try_sun_barycentric(jd)?,
        SolarSystemTarget::Moon => {
            let earth = ephemeris.try_earth_barycentric(jd)?;
            let moon = ephemeris.try_moon_geocentric(jd)?;
            Position::<Barycentric, EclipticMeanJ2000, AstronomicalUnit>::new(
                earth.x() + moon.x().to::<AstronomicalUnit>(),
                earth.y() + moon.y().to::<AstronomicalUnit>(),
                earth.z() + moon.z().to::<AstronomicalUnit>(),
            )
        }
        SolarSystemTarget::Planet(planet) => ephemeris.try_planet_barycentric(planet, jd)?,
    };
    Ok(ecl.to_frame())
}

fn light_time_target(
    ephemeris: &impl DynEphemeris,
    target: SolarSystemTarget,
    reception: JulianDate,
    observer: &BaryEq,
    mut state: BaryEq,
) -> Result<(BaryEq, JulianDate, u8), ObservationError> {
    let mut emission = reception;
    for _ in 0..LIGHT_TIME_ITERS {
        let range = line_of_sight(observer, &state)?.range;
        let tau_days = range.value() / AU_PER_DAY_C.value();
        emission = JulianDate::new((reception.raw() - Days::new(tau_days)).value());
        state = solar_system_barycentric(ephemeris, target, emission)?;
    }
    Ok((state, emission, LIGHT_TIME_ITERS))
}

fn line_of_sight(observer: &BaryEq, target: &BaryEq) -> Result<LineOfSight, ObservationError> {
    let displacement = Displacement::<EquatorialMeanJ2000, AstronomicalUnit>::new(
        target.x() - observer.x(),
        target.y() - observer.y(),
        target.z() - observer.z(),
    );
    let range = displacement.magnitude();
    if range.value() <= 0.0 {
        return Err(ObservationError::DegenerateLineOfSight);
    }
    let cartesian = direction::Direction::<EquatorialMeanJ2000>::new(
        displacement.x().value() / range.value(),
        displacement.y().value() / range.value(),
        displacement.z().value() / range.value(),
    )
    .map_err(|_| ObservationError::DegenerateLineOfSight)?;
    Ok(LineOfSight {
        direction: cartesian.to_spherical(),
        range,
    })
}

fn apply_deflection<Ctx>(
    direction: spherical::Direction<EquatorialMeanJ2000>,
    request: &ObservationRequest<'_, Ctx>,
    target: TargetKind,
) -> Result<spherical::Direction<EquatorialMeanJ2000>, ObservationError>
where
    Ctx: TransformContext,
    Ctx::Eph: DynEphemeris,
{
    if matches!(target, TargetKind::SolarSystem(SolarSystemTarget::Sun)) {
        return Ok(direction);
    }

    let observer = observer_barycentric(request)?;
    let sun = solar_system_barycentric(
        request.context.astro_context().ephemeris(),
        SolarSystemTarget::Sun,
        request.epoch,
    )?;
    let mut cartesian = direction
        .to_cartesian()
        .map_err(|_| ObservationError::DegenerateLineOfSight)?;
    cartesian = solar_deflection(cartesian, sun_to_observer(&sun, &observer));

    if !matches!(
        target,
        TargetKind::SolarSystem(SolarSystemTarget::Planet(MajorPlanet::Jupiter))
    ) {
        match request
            .context
            .astro_context()
            .ephemeris()
            .try_planet_barycentric(MajorPlanet::Jupiter, request.epoch)
        {
            Ok(jupiter) => {
                let jupiter_eq: BaryEq = jupiter.to_frame();
                cartesian = jupiter_deflection(cartesian, sun_to_observer(&jupiter_eq, &observer));
            }
            Err(PlanetEphemerisError::UnsupportedPoint { .. }) => {}
            Err(error) => return Err(error.into()),
        }
    }
    if !matches!(
        target,
        TargetKind::SolarSystem(SolarSystemTarget::Planet(MajorPlanet::Saturn))
    ) {
        match request
            .context
            .astro_context()
            .ephemeris()
            .try_planet_barycentric(MajorPlanet::Saturn, request.epoch)
        {
            Ok(saturn) => {
                let saturn_eq: BaryEq = saturn.to_frame();
                cartesian = saturn_deflection(cartesian, sun_to_observer(&saturn_eq, &observer));
            }
            Err(PlanetEphemerisError::UnsupportedPoint { .. }) => {}
            Err(error) => return Err(error.into()),
        }
    }
    Ok(cartesian.to_spherical())
}

fn sun_to_observer(
    body: &BaryEq,
    observer: &BaryEq,
) -> Displacement<EquatorialMeanJ2000, AstronomicalUnit> {
    Displacement::new(
        observer.x() - body.x(),
        observer.y() - body.y(),
        observer.z() - body.z(),
    )
}

fn apply_aberration<Ctx>(
    direction: spherical::Direction<EquatorialMeanJ2000>,
    request: &ObservationRequest<'_, Ctx>,
) -> Result<spherical::Direction<EquatorialMeanJ2000>, ObservationError>
where
    Ctx: TransformContext,
    Ctx::Eph: DynEphemeris,
{
    let annual = ObserverState::try_geocentric_with(
        request.epoch,
        request.context.astro_context().ephemeris(),
    )?;
    let mut velocity = *annual.velocity();
    if let ObservationCenter::Topocentric(site) = request.center {
        velocity = velocity
            + ObserverState::diurnal_velocity::<_, _, Ctx::Nut>(
                &site,
                request.epoch,
                request.context.astro_context(),
            )?;
    }
    let cartesian = direction
        .to_cartesian()
        .map_err(|_| ObservationError::DegenerateLineOfSight)?;
    Ok(apply_aberration_to_direction_with_velocity(cartesian, &velocity).to_spherical())
}

fn apply_refraction(
    horizon: spherical::Direction<Horizontal>,
    conditions: RefractionConditions,
) -> Result<spherical::Direction<Horizontal>, ObservationError> {
    let altitude = horizon.alt();
    if altitude.value() <= -1.0 {
        return Err(ObservationError::RefractionOutOfDomain { altitude });
    }
    let h = altitude.value();
    let argument = Degrees::new(h + 7.31 / (h + 4.4)).to::<Radian>();
    let refraction_arcmin = 1.0 / argument.tan();
    let scale = (conditions.pressure.value() / 1010.0) * (283.15 / conditions.temperature.value());
    let observed = altitude + Arcminutes::new(refraction_arcmin * scale).to::<Degree>();
    spherical::Direction::<Horizontal>::new(observed, horizon.az())
        .map_err(|_| ObservationError::DegenerateLineOfSight)
}
