// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Observer State
//!
//! Encapsulates the complete state of an observer required for computing
//! observation-model effects like aberration.
//!
//! The observer state includes:
//! - Position of the observer (for parallax)
//! - Velocity of the observer (for aberration)
//! - The epoch of observation
//!
//! ## Why Observer State?
//!
//! Aberration depends on the observer's velocity relative to the observed light rays.
//! This velocity has two main components:
//!
//! 1. **Earth's orbital motion** around the Sun (annual aberration, ~20.5")
//! 2. **Observer's diurnal motion** due to Earth's rotation (diurnal aberration, ~0.3")
//!
//! By encapsulating this in `ObserverState`, we ensure that aberration cannot be
//! applied without explicit observer information.

#![allow(unreachable_pub)]

use crate::astro::earth_rotation_provider::itrs_to_equatorial_mean_j2000_rotation;
use crate::astro::eop::{EopProvider, FixedEop};
use crate::astro::nutation::NutationModel;
use crate::coordinates::cartesian::Velocity;
use crate::coordinates::centers::Geodetic;
use crate::coordinates::frames::EquatorialMeanJ2000;
use crate::coordinates::frames::ECEF;
use crate::coordinates::transform::context::{AstroContext, DefaultEphemeris, TransformContext};
use crate::ephemeris::{DynEphemeris, Ephemeris};
use crate::qtty::{AstronomicalUnit, Day};
use crate::time::JulianDate;

/// Velocity unit: AU per day
pub type AuPerDay = crate::qtty::Per<AstronomicalUnit, Day>;

/// The complete state of an observer required for observation-model effects.
///
/// This struct captures everything needed to compute aberration and other
/// observer-dependent corrections:
///
/// - **velocity**: The observer's velocity (for aberration)
/// - **jd**: The Julian Date of observation
///
/// # Velocity Components
///
/// For a ground-based observer, the velocity includes:
/// - Earth's orbital velocity around the Sun
/// - Diurnal velocity from Earth's rotation
///
/// # Example
///
/// ```rust
/// use siderust::coordinates::observation::ObserverState;
/// use siderust::time::JulianDate;
///
/// // Create observer state for a geocentric observer
/// let obs = ObserverState::geocentric(siderust::J2000);
///
/// // The observer velocity is now available for aberration calculations
/// println!("Observer velocity: {:?}", obs.velocity());
/// ```
#[derive(Debug, Clone)]
pub struct ObserverState {
    /// Observer velocity in equatorial coordinates (AU/day)
    velocity: Velocity<EquatorialMeanJ2000, AuPerDay>,
    /// Julian Date of observation
    jd: JulianDate,
}

impl ObserverState {
    /// Creates an observer state for an observer at Earth's center.
    ///
    /// This is the standard case for computing annual aberration. The velocity
    /// is Earth's barycentric orbital velocity.
    ///
    /// # Arguments
    ///
    /// * `jd` - The Julian Date of observation
    ///
    /// # Example
    ///
    /// ```rust
    /// use siderust::coordinates::observation::ObserverState;
    /// use siderust::time::JulianDate;
    ///
    /// let obs = ObserverState::geocentric(siderust::J2000);
    /// ```
    pub fn geocentric(jd: JulianDate) -> Self {
        use crate::coordinates::transform::TransformFrame;

        // Use SSB-referenced (barycentric) Earth velocity for annual aberration.
        let vel_ecl = <DefaultEphemeris as Ephemeris>::earth_barycentric_velocity(jd);

        // Transform to equatorial frame
        let velocity: Velocity<EquatorialMeanJ2000, AuPerDay> = vel_ecl.to_frame();

        Self { velocity, jd }
    }

    /// Creates an observer state for a topocentric observer.
    ///
    /// This includes Earth's orbital velocity plus the diurnal velocity
    /// from the observer's location on Earth's surface.
    ///
    /// # Arguments
    ///
    /// * `site` - The observer's location on Earth
    /// * `jd` - The Julian Date of observation
    ///
    /// # Note
    ///
    /// The rotational contribution uses the default EOP-backed Earth-rotation chain.
    pub fn topocentric(site: &Geodetic<ECEF>, jd: JulianDate) -> Self {
        let ctx: AstroContext = AstroContext::default();
        Self::topocentric_with(site, jd, &ctx)
    }

    /// Compute the geocentric observer velocity using a selected ephemeris.
    pub fn try_geocentric_with(
        jd: JulianDate,
        ephemeris: &(impl DynEphemeris + ?Sized),
    ) -> Result<Self, crate::ephemeris::EphemerisError> {
        use crate::coordinates::transform::TransformFrame;
        Ok(Self {
            velocity: ephemeris.try_earth_barycentric_velocity(jd)?.to_frame(),
            jd,
        })
    }

    /// Context-aware topocentric velocity with a single complete EOP sample.
    ///
    /// Reports ephemeris and EOP failures, applying the supplied nutation
    /// model and the nominal IERS Earth rotation rate for diurnal velocity.
    pub fn try_topocentric_with<Ctx>(
        site: &Geodetic<ECEF>,
        jd: JulianDate,
        ctx: &Ctx,
    ) -> Result<Self, super::ObservationError>
    where
        Ctx: TransformContext,
        Ctx::Eph: DynEphemeris,
    {
        let astro = ctx.astro_context();
        let data = AstroContext::from_providers((), FixedEop(astro.try_eop_at_tt(jd)?));
        let annual = Self::try_geocentric_with(jd, astro.ephemeris())?;
        let diurnal = Self::diurnal_velocity::<_, _, Ctx::Nut>(site, jd, &data)?;
        Ok(Self::from_velocity(*annual.velocity() + diurnal, jd))
    }

    /// Context-aware topocentric observer velocity using the EOP provider's
    /// infallible approximation policy. Panics on failure to obtain Earth
    /// velocity from the configured ephemeris.
    pub fn topocentric_with_ctx<Eph: DynEphemeris, Eop: EopProvider, Nut: NutationModel>(
        site: &Geodetic<ECEF>,
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Self {
        let annual =
            Self::try_geocentric_with(jd, ctx.ephemeris()).expect("observer ephemeris unavailable");
        let diurnal =
            Self::diurnal_velocity::<_, _, Nut>(site, jd, ctx).expect("invalid observer site");
        Self::from_velocity(*annual.velocity() + diurnal, jd)
    }

    /// Context-aware topocentric velocity under the EOP provider's
    /// infallible approximation policy. For bounded data, use
    /// [`Self::try_topocentric_with`].
    pub fn topocentric_with<Ctx>(site: &Geodetic<ECEF>, jd: JulianDate, ctx: &Ctx) -> Self
    where
        Ctx: TransformContext,
        Ctx::Eph: DynEphemeris,
    {
        Self::topocentric_with_ctx::<Ctx::Eph, Ctx::Eop, Ctx::Nut>(site, jd, ctx.astro_context())
    }

    pub(super) fn diurnal_velocity<Eph, Eop: EopProvider, Nut: NutationModel>(
        site: &Geodetic<ECEF>,
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Result<Velocity<EquatorialMeanJ2000, AuPerDay>, super::ObservationError> {
        use crate::qtty::{unit, Meter, Seconds};

        // Use nominal IERS rotation rate; EOP determines the axes of rotation.
        const OMEGA_EARTH: f64 = 7.292_115_0e-5;
        let site_itrf_m = site
            .to_cartesian::<Meter>()
            .map_err(|_| super::ObservationError::InvalidSite)?;
        type MetersPerSecond = crate::qtty::Per<Meter, unit::Second>;
        let one_second = Seconds::new(1.0);

        let vx = (-site_itrf_m.y() * OMEGA_EARTH) / one_second;
        let vy = (site_itrf_m.x() * OMEGA_EARTH) / one_second;
        let vz = crate::qtty::Quantity::<MetersPerSecond>::zero();

        let rot = itrs_to_equatorial_mean_j2000_rotation::<Eph, Eop, Nut>(jd, ctx);
        let [x, y, z] = rot * [vx, vy, vz];
        Ok(Velocity::new(
            x.to::<AuPerDay>(),
            y.to::<AuPerDay>(),
            z.to::<AuPerDay>(),
        ))
    }

    /// Creates an observer state from explicit velocity components.
    ///
    /// Use this for custom observer scenarios (e.g., spacecraft).
    ///
    /// # Arguments
    ///
    /// * `velocity` - Observer velocity in equatorial coordinates
    /// * `jd` - The Julian Date of observation
    pub fn from_velocity(
        velocity: Velocity<EquatorialMeanJ2000, AuPerDay>,
        jd: JulianDate,
    ) -> Self {
        Self { velocity, jd }
    }

    /// Returns the observer's velocity in equatorial coordinates.
    pub fn velocity(&self) -> &Velocity<EquatorialMeanJ2000, AuPerDay> {
        &self.velocity
    }

    /// Returns the Julian Date of observation.
    pub fn jd(&self) -> JulianDate {
        self.jd
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qtty::*;

    #[test]
    fn test_geocentric_observer_state() {
        let jd = crate::J2000;
        let obs = ObserverState::geocentric(jd);

        // Earth's orbital velocity is approximately 30 km/s
        // In AU/day: ~30 km/s * 86400 s/day / 149597870.7 km/AU ≈ 0.017 AU/day
        let vel = obs.velocity();
        let speed =
            (vel.x().value().powi(2) + vel.y().value().powi(2) + vel.z().value().powi(2)).sqrt();

        // Speed should be around 0.017 AU/day (Earth's orbital velocity)
        assert!(speed > 0.015, "Earth orbital speed too low: {}", speed);
        assert!(speed < 0.020, "Earth orbital speed too high: {}", speed);
    }

    #[test]
    fn test_observer_jd() {
        let jd = crate::time::JulianDate::new(2451545.0);
        let obs = ObserverState::geocentric(jd);
        assert_eq!(obs.jd(), jd);
    }

    #[test]
    fn test_topocentric_includes_diurnal_velocity() {
        let jd = crate::J2000;
        let geo = ObserverState::geocentric(jd);
        let site = Geodetic::<ECEF>::new(0.0 * DEG, 0.0 * DEG, 0.0 * M).unwrap(); // equator
        let topo = ObserverState::topocentric(&site, jd);

        let dvx = topo.velocity().x() - geo.velocity().x();
        let dvy = topo.velocity().y() - geo.velocity().y();
        let dvz = topo.velocity().z() - geo.velocity().z();
        let dv = (dvx.value().powi(2) + dvy.value().powi(2) + dvz.value().powi(2)).sqrt();

        // Equatorial surface speed is ~465 m/s ≈ 2.685e-4 AU/day.
        assert!(dv > 2.3e-4, "diurnal speed too low: {}", dv);
        assert!(dv < 3.1e-4, "diurnal speed too high: {}", dv);
    }
}
