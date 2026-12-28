// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Reference Centers Module
//!
//! This module defines astronomical reference centers (origins) for coordinate systems.
//! A reference center specifies the origin point from which positions are measured.
//!
//! ## Architecture
//!
//! All center types implement the [`ReferenceCenter`] trait from `affn`, which provides
//! a common interface. The trait itself is re-exported from `affn` for convenience.
//!
//! ## Predefined Centers
//!
//! The following reference centers are provided:
//!
//! - [`Barycentric`]: Center of mass of the solar system.
//! - [`Heliocentric`]: Center of the Sun.
//! - [`Geocentric`]: Center of the Earth.
//! - [`Topocentric`]: Observer's location on the surface of the Earth (parameterized by [`Geodetic<ECEF>`]).
//! - [`Bodycentric`]: Generic center for any orbiting celestial body (parameterized by [`BodycentricParams`]).
//!
//! ### Planetocentric Centers
//!
//! For major solar system bodies, dedicated zero-cost center types provide
//! compile-time safety:
//!
//! - [`Mercurycentric`]: Center of mass of Mercury.
//! - [`Venuscentric`]: Center of mass of Venus.
//! - [`Marscentric`]: Center of mass of Mars.
//! - [`Selenocentric`]: Center of mass of the Moon.
//! - [`Jovicentric`]: Center of mass of Jupiter.
//! - [`Saturnocentric`]: Center of mass of Saturn.
//! - [`Uranocentric`]: Center of mass of Uranus.
//! - [`Neptunocentric`]: Center of mass of Neptune.
//! - [`Plutocentric`]: Center of mass of Pluto.
//!
//! ## Compile-Time vs Runtime Safety
//!
//! | Center            | `Params`              | Safety level                        |
//! |-------------------|-----------------------|-------------------------------------|
//! | `Barycentric`     | `()`                  | **Compile-time**, zero cost        |
//! | `Heliocentric`    | `()`                  | **Compile-time**, zero cost        |
//! | `Geocentric`      | `()`                  | **Compile-time**, zero cost        |
//! | `Topocentric`     | [`Geodetic<ECEF>`]    | **Runtime-parameterized** (see below) |
//! | `Bodycentric`     | [`BodycentricParams`] | **Runtime-parameterized** (see below) |
//!
//! For centers with `Params = ()`, the type system guarantees correctness at
//! compile time with no runtime overhead.
//!
//! For **parameterized centers**, the *center type* is still enforced at compile
//! time (you cannot mix `Topocentric` and `Geocentric` positions), but operations
//! that require *matching parameters*, such as `Position - Position` and
//! `distance_to`, verify parameter equality at **runtime**:
//!
//! - **Panicking API**, the default operators (`Sub`, `distance_to`) `assert!`
//!   in all build profiles.
//! - **Checked API**, [`Position::checked_sub`](affn::Position::checked_sub) and
//!   [`Position::try_distance_to`](affn::Position::try_distance_to) return
//!   `Result<_, CenterParamsMismatchError>`.
//!
//! ### Validated Construction
//!
//! Observatory catalog constants (e.g., in [`crate::catalogs::observatories`]) are of
//! type [`Geodetic<ECEF>`] and can be used directly as `Topocentric` parameters.
//! Use [`Geodetic::<ECEF>::new`] to construct validated geodetic coordinates
//! (longitude and latitude are normalised automatically).
//!
//! ## Extending
//!
//! To define a new reference center, use the derive macro:
//!
//! ```rust
//! use affn::prelude::*;
//!
//! #[derive(Debug, Copy, Clone, ReferenceCenter)]
//! struct Lunarcentric;
//! assert_eq!(Lunarcentric::center_name(), "Lunarcentric");
//! ```
//!
//! ## Example
//!
//! ```rust
//! use siderust::coordinates::centers::{ReferenceCenter, Geocentric};
//!
//! let name = Geocentric::center_name();
//! assert_eq!(name, "Geocentric");
//! ```

use crate::astro::orbit::KeplerianOrbit;
use crate::qtty::*;
use core::fmt::Debug;

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

// Re-export core traits from affn
pub use affn::centers::ReferenceCenter;
pub use affn::{AffineCenter, CenterParamsMismatchError, NoCenter};
// Import derives from prelude for use in this module
use affn::prelude::ReferenceCenter as DeriveReferenceCenter;

use super::frames::ECEF;

/// A geodetic position: an ellipsoidal coordinate with a geocentric origin.
///
/// The frame `F` determines which ellipsoid is used via
/// [`HasEllipsoid`](affn::ellipsoid::HasEllipsoid):
///
/// - `Geodetic<ECEF>`, WGS84 ellipsoid
/// - `Geodetic<ITRF>`, GRS80 ellipsoid
pub type Geodetic<F, U = crate::qtty::Meter> = affn::ellipsoidal::Position<Geocentric, F, U>;

/// Reference center at the center of mass of the Sun.
// Required for Transform specialization
#[derive(Debug, Copy, Clone, DeriveReferenceCenter)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct Heliocentric;

/// Reference center at the center of mass of the Solar System barycentre.
#[derive(Debug, Copy, Clone, DeriveReferenceCenter)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct Barycentric;

// =============================================================================
// Sun-Earth Lagrange centers
// =============================================================================

/// Sun-Earth Lagrange point L1.
///
/// This dynamic center represents the instantaneous Sun-Earth L1 equilibrium
/// point from the `ephemeris::lagrange` Chebyshev archive or solver.
#[cfg(feature = "lagrange-centers")]
#[derive(Debug, Copy, Clone, DeriveReferenceCenter)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct SunEarthL1;

/// Sun-Earth Lagrange point L2.
///
/// This dynamic center represents the instantaneous Sun-Earth L2 equilibrium
/// point from the `ephemeris::lagrange` Chebyshev archive or solver.
#[cfg(feature = "lagrange-centers")]
#[derive(Debug, Copy, Clone, DeriveReferenceCenter)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct SunEarthL2;

/// Sun-Earth Lagrange point L3.
///
/// This dynamic center represents the instantaneous Sun-Earth L3 equilibrium
/// point from the `ephemeris::lagrange` Chebyshev archive or solver.
#[cfg(feature = "lagrange-centers")]
#[derive(Debug, Copy, Clone, DeriveReferenceCenter)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct SunEarthL3;

/// Sun-Earth Lagrange point L4.
///
/// This dynamic center represents the instantaneous Sun-Earth L4 equilibrium
/// point from the `ephemeris::lagrange` Chebyshev archive or solver.
#[cfg(feature = "lagrange-centers")]
#[derive(Debug, Copy, Clone, DeriveReferenceCenter)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct SunEarthL4;

/// Sun-Earth Lagrange point L5.
///
/// This dynamic center represents the instantaneous Sun-Earth L5 equilibrium
/// point from the `ephemeris::lagrange` Chebyshev archive or solver.
#[cfg(feature = "lagrange-centers")]
#[derive(Debug, Copy, Clone, DeriveReferenceCenter)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct SunEarthL5;

// =============================================================================
// Topocentric Center (parameterized)
// =============================================================================

/// Observer's location on the surface of the Earth.
///
/// Unlike other reference centers, `Topocentric` is *parameterized*: coordinates
/// with this center carry a [`Geodetic<ECEF>`] that specifies the observer's
/// geographic location.  This allows horizontal coordinates to know their
/// observation site without external context.
///
/// # Example
///
/// ```rust
/// use siderust::coordinates::centers::{Topocentric, Geodetic, ReferenceCenter};
/// use siderust::coordinates::frames::ECEF;
/// use siderust::qtty::*;
///
/// // Topocentric coordinates require a geodetic site
/// let site = Geodetic::<ECEF>::new(0.0 * DEG, 51.4769 * DEG, 0.0 * M).unwrap();
///
/// // The site is stored as Topocentric::Params
/// assert_eq!(core::mem::size_of::<<Topocentric as ReferenceCenter>::Params>(),
///            core::mem::size_of::<Geodetic<ECEF>>());
/// ```
#[derive(Debug, Copy, Clone)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct Topocentric;

impl ReferenceCenter for Topocentric {
    type Params = Geodetic<ECEF>;
    fn center_name() -> &'static str {
        "Topocentric"
    }
}
impl affn::AffineCenter for Topocentric {}

impl Topocentric {
    /// Creates a Topocentric Horizontal position with observer site.
    ///
    /// Angles are canonicalized to the canonical spherical ranges:
    /// - `alt` is folded into `[-90°, +90°]`.
    /// - `az` is normalized into `[0°, 360°)`.
    /// - When `alt` overshoots a pole, `az` is rotated by 180° to keep
    ///   the represented point on the sphere consistent.
    /// - Negative `distance` is converted to a positive distance at the
    ///   antipodal direction.
    #[inline]
    pub fn horizontal<U: crate::qtty::LengthUnit, T: Into<crate::qtty::Quantity<U>>>(
        site: Geodetic<ECEF>,
        alt: crate::qtty::Degrees,
        az: crate::qtty::Degrees,
        distance: T,
    ) -> affn::spherical::Position<Topocentric, super::frames::Horizontal, U> {
        affn::spherical::Position::new_with_params(site, alt, az, distance.into())
            .expect("valid coordinates")
    }
}

/// Reference center at the center of mass of the Earth.
#[derive(Debug, Copy, Clone, DeriveReferenceCenter)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct Geocentric;

// =============================================================================
// Planetocentric Centers
// =============================================================================

/// Center of mass of Mercury.
///
/// Zero-cost, compile-time–safe center type for Mercury-centered coordinate
/// systems. Used with body-fixed frames such as [`super::frames::MercuryFixed`].
pub type Mercurycentric = crate::bodies::solar_system::Mercury;

/// Center of mass of Venus.
///
/// Zero-cost, compile-time–safe center type for Venus-centered coordinate
/// systems. Used with body-fixed frames such as [`super::frames::VenusFixed`].
pub type Venuscentric = crate::bodies::solar_system::Venus;

/// Center of mass of Mars.
///
/// Zero-cost, compile-time–safe center type for Mars-centered coordinate
/// systems. Used with body-fixed frames such as [`super::frames::MarsFixed`].
pub type Marscentric = crate::bodies::solar_system::Mars;

/// Center of mass of the Moon (selenocentric).
///
/// Zero-cost, compile-time–safe center type for Moon-centered coordinate
/// systems. Used with body-fixed frames such as
/// [`super::frames::MoonIauMeanEarth`] (NAIF `IAU_MOON` analytical Mean-Earth)
/// or a distinct lunar principal-axes frame.
pub type Selenocentric = crate::bodies::solar_system::Moon;

/// Center of mass of Jupiter (jovicentric).
///
/// Zero-cost, compile-time–safe center type for Jupiter-centered coordinate
/// systems. Used with body-fixed frames such as [`super::frames::JupiterSystemIII`].
pub type Jovicentric = crate::bodies::solar_system::Jupiter;

/// Center of mass of Saturn.
///
/// Zero-cost, compile-time–safe center type for Saturn-centered coordinate
/// systems. Used with body-fixed frames such as [`super::frames::SaturnFixed`].
pub type Saturnocentric = crate::bodies::solar_system::Saturn;

/// Center of mass of Uranus.
///
/// Zero-cost, compile-time–safe center type for Uranus-centered coordinate
/// systems. Used with body-fixed frames such as [`super::frames::UranusFixed`].
pub type Uranocentric = crate::bodies::solar_system::Uranus;

/// Center of mass of Neptune.
///
/// Zero-cost, compile-time–safe center type for Neptune-centered coordinate
/// systems. Used with body-fixed frames such as [`super::frames::NeptuneFixed`].
pub type Neptunocentric = crate::bodies::solar_system::Neptune;

/// Center of mass of Pluto.
///
/// Zero-cost, compile-time–safe center type for Pluto-centered coordinate
/// systems. Used with body-fixed frames such as [`super::frames::PlutoFixed`].
pub type Plutocentric = crate::bodies::solar_system::Pluto;

macro_rules! impl_planet_center_marker {
    ($ty:path, $name:literal) => {
        impl ReferenceCenter for $ty {
            type Params = ();
            fn center_name() -> &'static str {
                $name
            }
        }
        impl affn::AffineCenter for $ty {}
    };
}

impl_planet_center_marker!(crate::bodies::solar_system::Mercury, "Mercurycentric");
impl_planet_center_marker!(crate::bodies::solar_system::Venus, "Venuscentric");
impl_planet_center_marker!(crate::bodies::solar_system::Mars, "Marscentric");
impl_planet_center_marker!(crate::bodies::solar_system::Moon, "Selenocentric");
impl_planet_center_marker!(crate::bodies::solar_system::Jupiter, "Jovicentric");
impl_planet_center_marker!(crate::bodies::solar_system::Saturn, "Saturnocentric");
impl_planet_center_marker!(crate::bodies::solar_system::Uranus, "Uranocentric");
impl_planet_center_marker!(crate::bodies::solar_system::Neptune, "Neptunocentric");
impl_planet_center_marker!(crate::bodies::solar_system::Pluto, "Plutocentric");

// =============================================================================
// Bodycentric: Generic center for any orbiting celestial body
// =============================================================================

/// Specifies the reference center for an orbit (where the orbit is defined relative to).
///
/// When transforming to/from body-centric coordinates, the orbit must be converted
/// to match the coordinate system being transformed. This enum indicates which
/// standard center the orbit is relative to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub enum OrbitReferenceCenter {
    /// Orbit is defined relative to the solar system barycenter.
    Barycentric,
    /// Orbit is defined relative to the Sun (most common for planets, asteroids, comets).
    #[default]
    Heliocentric,
    /// Orbit is defined relative to Earth (for artificial satellites, the Moon).
    Geocentric,
}

/// Parameters for a body-centered coordinate system.
///
/// This struct specifies the orbital elements of a celestial body, which
/// reference center the orbit is defined relative to, and the gravitational
/// parameter of the central body. The gravitational parameter is used to
/// compute the mean motion from the semi-major axis during Keplerian
/// propagation.
///
/// **Intentionally elliptic:** `BodycentricParams` uses [`KeplerianOrbit`],
/// which is restricted to elliptic motion (`0 ≤ e < 1`). This is appropriate
/// for planets, moons, and bound satellites. For hyperbolic or parabolic
/// flyby bodies, use [`ConicOrbit`](crate::astro::conic::ConicOrbit)
/// directly instead of the bodycentric coordinate transform.
///
/// # Fields
///
/// - `orbit`: The Keplerian orbital elements of the body.
/// - `orbit_center`: Which center the orbit is defined relative to.
/// - `mu`: Gravitational parameter of the central body (km³/s²).
///
/// # Example
///
/// ```rust
/// use siderust::coordinates::centers::{BodycentricParams, OrbitReferenceCenter};
/// use siderust::astro::orbit::KeplerianOrbit;
/// use siderust::time::JulianDate;
/// use siderust::qtty::*;
///
/// // Mars-like orbit (heliocentric)
/// let mars_orbit = KeplerianOrbit::new(
///     1.524 * AU,           // semi-major axis
///     0.0934,               // eccentricity
///     Degrees::new(1.85),   // inclination
///     Degrees::new(49.56),  // longitude of ascending node
///     Degrees::new(286.5),  // argument of periapsis
///     Degrees::new(19.41),  // mean anomaly at epoch
///     siderust::J2000,    // epoch
/// );
///
/// let mars_params = BodycentricParams::heliocentric(mars_orbit);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct BodycentricParams {
    /// The Keplerian orbital elements of the body.
    pub orbit: KeplerianOrbit,
    /// Which standard center the orbit is defined relative to.
    pub orbit_center: OrbitReferenceCenter,
    /// Gravitational parameter of the central body (km³/s²).
    ///
    /// Used to derive mean motion from the semi-major axis. Supply
    /// [`GM_SUN`] for heliocentric orbits, [`GM_EARTH`] for geocentric,
    /// or any other body's μ from the `qtty` dynamics constants.
    pub mu: GravitationalParameter,
}

impl BodycentricParams {
    /// Creates parameters for a body-centered coordinate system.
    ///
    /// # Arguments
    ///
    /// - `orbit`: The Keplerian orbital elements of the body.
    /// - `orbit_center`: Which center the orbit is defined relative to.
    /// - `mu`: Gravitational parameter of the central body (km³/s²).
    pub const fn new(
        orbit: KeplerianOrbit,
        orbit_center: OrbitReferenceCenter,
        mu: GravitationalParameter,
    ) -> Self {
        Self {
            orbit,
            orbit_center,
            mu,
        }
    }

    /// Creates parameters for a body orbiting the Sun (heliocentric orbit).
    ///
    /// This is the most common case for planets, asteroids, and comets.
    /// Uses [`GM_SUN`] as the central body's gravitational parameter.
    pub const fn heliocentric(orbit: KeplerianOrbit) -> Self {
        Self::new(orbit, OrbitReferenceCenter::Heliocentric, GM_SUN)
    }

    /// Creates parameters for a body orbiting Earth (geocentric orbit).
    ///
    /// Use this for artificial satellites, the Moon, etc.
    /// Uses [`GM_EARTH`] as the central body's gravitational parameter.
    pub const fn geocentric(orbit: KeplerianOrbit) -> Self {
        Self::new(orbit, OrbitReferenceCenter::Geocentric, GM_EARTH)
    }

    /// Creates parameters for a body orbiting the solar system barycenter.
    ///
    /// Uses [`GM_SUN`] as an approximation for the barycentric gravitational
    /// parameter (appropriate when the barycenter is near the Sun's center).
    pub const fn barycentric(orbit: KeplerianOrbit) -> Self {
        Self::new(orbit, OrbitReferenceCenter::Barycentric, GM_SUN)
    }

    /// Creates parameters for a body orbiting any central body.
    ///
    /// Use this for moons orbiting planets other than Earth. Supply the
    /// planet's gravitational parameter from the `qtty` dynamics constants
    /// (e.g., [`GM_JUPITER`] for Galilean moons, [`GM_SATURN`] for Titan).
    pub const fn for_body(
        orbit: KeplerianOrbit,
        orbit_center: OrbitReferenceCenter,
        mu: GravitationalParameter,
    ) -> Self {
        Self::new(orbit, orbit_center, mu)
    }
}

impl Default for BodycentricParams {
    /// Returns default parameters with a circular 1 AU heliocentric orbit.
    ///
    /// Note: This default is primarily for internal use. In practice, you should
    /// always provide meaningful orbital elements for body-centric calculations.
    fn default() -> Self {
        use crate::qtty::AstronomicalUnits;

        Self {
            orbit: KeplerianOrbit::new(
                AstronomicalUnits::new(1.0),
                0.0,
                Degrees::new(0.0),
                Degrees::new(0.0),
                Degrees::new(0.0),
                Degrees::new(0.0),
                crate::J2000,
            ),
            orbit_center: OrbitReferenceCenter::Heliocentric,
            mu: GM_SUN,
        }
    }
}

/// Generic center for any orbiting celestial body.
///
/// This allows defining coordinate systems centered on satellites, planets,
/// moons, comets, asteroids, or any other body with known orbital elements.
/// The body's position at any time is computed via Keplerian propagation.
///
/// # Type Aliases
///
/// For convenience, you can use `Bodycentric` for any case, but conceptually:
/// - Satellites orbiting Earth: `Bodycentric` with `OrbitReferenceCenter::Geocentric`
/// - Planets/asteroids/comets: `Bodycentric` with `OrbitReferenceCenter::Heliocentric`
/// - Moons of other planets: Requires hierarchical orbit handling (future work)
///
/// # Example
///
/// ```rust
/// use siderust::coordinates::centers::{Bodycentric, BodycentricParams, ReferenceCenter};
/// use siderust::coordinates::cartesian::Position;
/// use siderust::coordinates::frames;
/// use siderust::astro::orbit::KeplerianOrbit;
/// use siderust::time::JulianDate;
/// use siderust::qtty::*;
///
/// // Create orbital parameters for an Earth-orbiting satellite
/// let satellite_orbit = KeplerianOrbit::new(
///     0.0000426 * AU,       // ~6378 km (low Earth orbit) in AU
///     0.001,                // nearly circular
///     Degrees::new(51.6),   // ISS-like inclination
///     Degrees::new(0.0),
///     Degrees::new(0.0),
///     Degrees::new(0.0),
///     siderust::J2000,
/// );
///
/// let sat_params = BodycentricParams::geocentric(satellite_orbit);
/// ```
#[derive(Debug, Copy, Clone, DeriveReferenceCenter)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[center(params = BodycentricParams)]
pub struct Bodycentric;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astro::orbit::KeplerianOrbit;

    #[test]
    fn center_names_are_correct() {
        assert_eq!(Barycentric::center_name(), "Barycentric");
        assert_eq!(Heliocentric::center_name(), "Heliocentric");
        assert_eq!(Topocentric::center_name(), "Topocentric");
        assert_eq!(Geocentric::center_name(), "Geocentric");
        assert_eq!(Bodycentric::center_name(), "Bodycentric");
        assert_eq!(<() as ReferenceCenter>::center_name(), "");

        // Planetocentric centers
        assert_eq!(Mercurycentric::center_name(), "Mercurycentric");
        assert_eq!(Venuscentric::center_name(), "Venuscentric");
        assert_eq!(Marscentric::center_name(), "Marscentric");
        assert_eq!(Selenocentric::center_name(), "Selenocentric");
        assert_eq!(Jovicentric::center_name(), "Jovicentric");
        assert_eq!(Saturnocentric::center_name(), "Saturnocentric");
        assert_eq!(Uranocentric::center_name(), "Uranocentric");
        assert_eq!(Neptunocentric::center_name(), "Neptunocentric");
        assert_eq!(Plutocentric::center_name(), "Plutocentric");
    }

    #[test]
    fn standard_centers_have_unit_params() {
        // Verify that standard centers use () as Params (zero-cost)
        let _: <Barycentric as ReferenceCenter>::Params = ();
        let _: <Heliocentric as ReferenceCenter>::Params = ();
        let _: <Geocentric as ReferenceCenter>::Params = ();
        let _: <() as ReferenceCenter>::Params = ();

        // Verify zero size
        assert_eq!(
            core::mem::size_of::<<Barycentric as ReferenceCenter>::Params>(),
            0
        );
        assert_eq!(
            core::mem::size_of::<<Heliocentric as ReferenceCenter>::Params>(),
            0
        );
        assert_eq!(
            core::mem::size_of::<<Geocentric as ReferenceCenter>::Params>(),
            0
        );
    }

    #[test]
    fn topocentric_has_geodetic_coord_params() {
        // Verify Topocentric uses Geodetic<ECEF> as Params
        let site = Geodetic::<ECEF>::new(0.0 * DEG, 51.4769 * DEG, 0.0 * M).unwrap();
        let _: <Topocentric as ReferenceCenter>::Params = site;

        // Verify non-zero size (stores actual data)
        assert!(core::mem::size_of::<<Topocentric as ReferenceCenter>::Params>() > 0);
    }

    #[test]
    fn geodetic_coord_default() {
        let coord = Geodetic::<ECEF>::default();
        assert_eq!(coord.longitude().value(), 0.0);
        assert_eq!(coord.latitude().value(), 0.0);
        assert_eq!(coord.ellipsoidal_height().value(), 0.0);
    }

    #[test]
    fn geodetic_coord_equality() {
        let c1 = Geodetic::<ECEF>::new(10.0 * DEG, 20.0 * DEG, 100.0 * M).unwrap();
        let c2 = Geodetic::<ECEF>::new(10.0 * DEG, 20.0 * DEG, 100.0 * M).unwrap();
        let c3 = Geodetic::<ECEF>::new(10.0 * DEG, 20.0 * DEG, 200.0 * M).unwrap();
        assert_eq!(c1, c2);
        assert_ne!(c1, c3);
    }

    #[test]
    fn bodycentric_has_params() {
        // Create a simple orbit
        let orbit = KeplerianOrbit::new(
            1.524 * AU,
            0.0934,
            Degrees::new(1.85),
            Degrees::new(49.56),
            Degrees::new(286.5),
            Degrees::new(19.41),
            crate::J2000,
        );

        let params = BodycentricParams::heliocentric(orbit);
        let _: <Bodycentric as ReferenceCenter>::Params = params;

        // Verify non-zero size (stores actual data)
        assert!(core::mem::size_of::<<Bodycentric as ReferenceCenter>::Params>() > 0);
    }

    #[test]
    fn bodycentric_params_constructors() {
        let orbit = KeplerianOrbit::new(
            1.0 * AU,
            0.0,
            Degrees::new(0.0),
            Degrees::new(0.0),
            Degrees::new(0.0),
            Degrees::new(0.0),
            crate::J2000,
        );

        let helio = BodycentricParams::heliocentric(orbit);
        assert_eq!(helio.orbit_center, OrbitReferenceCenter::Heliocentric);

        let geo = BodycentricParams::geocentric(orbit);
        assert_eq!(geo.orbit_center, OrbitReferenceCenter::Geocentric);

        let bary = BodycentricParams::barycentric(orbit);
        assert_eq!(bary.orbit_center, OrbitReferenceCenter::Barycentric);
    }

    #[test]
    fn bodycentric_params_default() {
        let params = BodycentricParams::default();
        assert_eq!(params.orbit_center, OrbitReferenceCenter::Heliocentric);
        assert_eq!(params.orbit.shape().eccentricity(), 0.0);
    }

    #[test]
    fn bodycentric_params_equality() {
        let orbit1 = KeplerianOrbit::new(
            1.0 * AU,
            0.0,
            Degrees::new(0.0),
            Degrees::new(0.0),
            Degrees::new(0.0),
            Degrees::new(0.0),
            crate::J2000,
        );
        let orbit2 = KeplerianOrbit::new(
            2.0 * AU, // Different semi-major axis
            0.0,
            Degrees::new(0.0),
            Degrees::new(0.0),
            Degrees::new(0.0),
            Degrees::new(0.0),
            crate::J2000,
        );

        let params1 = BodycentricParams::heliocentric(orbit1);
        let params2 = BodycentricParams::heliocentric(orbit1);
        let params3 = BodycentricParams::heliocentric(orbit2);

        assert_eq!(params1, params2);
        assert_ne!(params1, params3);
    }

    #[test]
    fn center_params_mismatch_error_reexported() {
        // Verify CenterParamsMismatchError is accessible through centers module
        let err = CenterParamsMismatchError { operation: "test" };
        let _: &dyn core::error::Error = &err;
    }
}
