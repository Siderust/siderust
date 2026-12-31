// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Ephemeris Provider Abstraction
//!
//! This module defines the [`Ephemeris`] trait (compile-time, static dispatch)
//! and the [`DynEphemeris`] trait (runtime, dynamic dispatch) for computing
//! fundamental solar-system body positions and velocities.
//!
//! ## Design
//!
//! - **Compile-time selection**: The [`Ephemeris`] trait uses associated
//!   functions (no `&self`), backends are zero-sized marker types; all
//!   dispatch is monomorphized away.
//! - **Runtime selection**: The [`DynEphemeris`] trait uses `&self` methods,
//!   enabling trait objects (`Box<dyn DynEphemeris>`) for runtime-loaded data.
//!   A blanket impl bridges: every `Ephemeris` implementor automatically
//!   implements `DynEphemeris`.
//! - **Body-centric user API preserved**: `Earth::vsop87e(jd)` etc. remain
//!   source-compatible, with normalized frame semantics. The traits are used internally by the coordinate transform
//!   pipeline and `AstroContext`.
//! - **Data-free**: This module stores no coefficient tables. All scientific
//!   data originates from [`siderust_archive`]; see [`provenance`] for
//!   per-dataset lineage records.
//!
//! ## Available Backends
//!
//! | Backend              | Source                     |
//! |----------------------|----------------------------|
//! | `Vsop87Ephemeris`  | VSOP87 + ELP2000-82B       |
//! | [`RuntimeEphemeris`] | ICRF J2000 BSP (runtime)     |
//!
//! ## Provenance
//!
//! Dataset lineage is exposed through the [`provenance`] sub-module, which
//! re-exports the `provenance()` accessor from each `siderust_archive` dataset
//! used by this module.

/// Dataset lineage for all coefficient tables used by the ephemeris module.
///
/// Every accessor returns a [`siderust_archive::provenance::DatasetProvenance`]
/// describing the upstream source, the generator tool, and the generation
/// timestamp for the corresponding dataset.  All provenance records are owned
/// by the [`siderust_archive`] crate; this module only re-exports them.
pub mod provenance {
    pub use crate::archive::atmosphere::provenance as atmosphere;
    #[cfg(feature = "full-ephemeris")]
    pub use crate::archive::elp::provenance as elp;
    pub use crate::archive::gravity::provenance as gravity;
    pub use crate::archive::nutation::provenance as nutation;
    pub use crate::archive::pluto::provenance as pluto;
    pub use crate::archive::time::provenance as time;
    #[cfg(feature = "full-ephemeris")]
    pub use crate::archive::vsop::provenance as vsop;
}

#[cfg(feature = "full-ephemeris")]
pub(crate) mod elp2000;
pub(crate) mod jpl;
#[cfg(feature = "lagrange-centers")]
pub mod lagrange;
pub mod pluto;
pub mod tabulated;
#[cfg(feature = "full-ephemeris")]
pub(crate) mod vsop87;

#[cfg(feature = "embedded-compact")]
mod compact_backend;
#[cfg(feature = "embedded-compact")]
pub use compact_backend::CompactEphemeris;

mod native_frames;
mod planetary;
mod runtime_backend;
#[cfg(feature = "full-ephemeris")]
mod vsop87_backend;

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar};
pub use planetary::PlanetState;
pub use pluto::Pluto;
pub use runtime_backend::RuntimeEphemeris;
#[cfg(feature = "full-ephemeris")]
pub use vsop87::VSOP87;
#[cfg(feature = "full-ephemeris")]
pub use vsop87_backend::Vsop87Ephemeris;

use crate::coordinates::{
    cartesian::{Position, Velocity},
    centers::{Barycentric, Geocentric, Heliocentric},
    frames::EclipticMeanJ2000,
};
use crate::qtty::{AstronomicalUnit, Day, Kilometer};
use crate::time::JulianDate;

/// Velocity measured in AU/day.
pub type AuPerDay = crate::qtty::Per<AstronomicalUnit, Day>;

/// Ephemeris evaluation error.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum EphemerisError {
    /// The requested epoch is not finite or lies outside the ephemeris
    /// segment coverage.
    OutOfRange {
        /// Requested Julian Date.
        jd: f64,
        /// First covered Julian Date.
        start_jd: f64,
        /// Last covered Julian Date.
        end_jd: f64,
    },
    /// Ephemeris segment metadata is internally inconsistent.
    InvalidSegment {
        /// Segment start, TDB seconds past J2000.
        init_seconds: f64,
        /// Segment interval length in seconds.
        intlen_seconds: f64,
        /// Number of coefficient records.
        n_records: usize,
    },
}

impl core::fmt::Display for EphemerisError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match *self {
            Self::OutOfRange {
                jd,
                start_jd,
                end_jd,
            } => write!(
                f,
                "ephemeris epoch JD {jd} is outside covered range [{start_jd}, {end_jd}]"
            ),
            Self::InvalidSegment {
                init_seconds,
                intlen_seconds,
                n_records,
            } => write!(
                f,
                "invalid ephemeris segment metadata: init={init_seconds}s intlen={intlen_seconds}s n_records={n_records}"
            ),
        }
    }
}

impl core::error::Error for EphemerisError {}

/// Major planets covered by the high-accuracy JPL planet APIs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MajorPlanet {
    /// Mercury.
    Mercury,
    /// Venus.
    Venus,
    /// Mars.
    Mars,
    /// Jupiter.
    Jupiter,
    /// Saturn.
    Saturn,
    /// Uranus.
    Uranus,
    /// Neptune.
    Neptune,
}

impl MajorPlanet {
    /// NAIF ID for the planetary-system barycenter carried by generic DE kernels.
    pub const fn system_barycenter_naif_id(self) -> i32 {
        match self {
            Self::Mercury => 1,
            Self::Venus => 2,
            Self::Mars => 4,
            Self::Jupiter => 5,
            Self::Saturn => 6,
            Self::Uranus => 7,
            Self::Neptune => 8,
        }
    }

    /// NAIF ID for the named planet center.
    pub const fn center_naif_id(self) -> i32 {
        match self {
            Self::Mercury => 199,
            Self::Venus => 299,
            Self::Mars => 499,
            Self::Jupiter => 599,
            Self::Saturn => 699,
            Self::Uranus => 799,
            Self::Neptune => 899,
        }
    }

    /// NAIF ID for the requested point on this planet system.
    pub const fn naif_id(self, point: PlanetPoint) -> i32 {
        match point {
            PlanetPoint::Center => self.center_naif_id(),
            PlanetPoint::SystemBarycenter => self.system_barycenter_naif_id(),
        }
    }
}

/// Planet point selected by the JPL planet APIs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PlanetPoint {
    /// The named planet center, for example Mars `499`.
    Center,
    /// The planetary-system barycenter carried by generic DE kernels.
    SystemBarycenter,
}

/// Errors from major-planet ephemeris APIs.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PlanetEphemerisError {
    /// A body outside the major-planet selector is unavailable (e.g. Pluto).
    UnsupportedBody {
        /// NAIF ID of the requested physical body center.
        target_id: i32,
    },
    /// The requested point is not provided by this ephemeris backend.
    UnsupportedPoint {
        /// Planet requested by the caller.
        planet: MajorPlanet,
        /// Point requested by the caller.
        point: PlanetPoint,
    },
    /// Segment evaluation failed for the requested epoch.
    Ephemeris(EphemerisError),
    /// A runtime kernel could not resolve the target-center chain.
    Kernel(crate::formats::spice::SpkKernelError),
}

impl core::fmt::Display for PlanetEphemerisError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::UnsupportedPoint { planet, point } => write!(
                f,
                "ephemeris backend does not provide {:?} {:?}; supply data for the requested physical center",
                planet, point
            ),
            Self::UnsupportedBody { target_id } => write!(f, "ephemeris backend does not provide body center {target_id}"),
            Self::Ephemeris(err) => err.fmt(f),
            Self::Kernel(err) => err.fmt(f),
        }
    }
}

impl core::error::Error for PlanetEphemerisError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Ephemeris(err) => Some(err),
            Self::Kernel(err) => Some(err),
            Self::UnsupportedPoint { .. } | Self::UnsupportedBody { .. } => None,
        }
    }
}

impl From<EphemerisError> for PlanetEphemerisError {
    fn from(value: EphemerisError) -> Self {
        Self::Ephemeris(value)
    }
}

/// Trait abstracting over ephemeris backends for fundamental body states
/// (**compile-time, static dispatch**).
///
/// All methods are associated functions (no `&self` receiver) because backends
/// are zero-sized marker types, the coefficient data lives in static arrays
/// generated at compile time.
///
/// All returned coordinates use the IAU 2006 J2000 ecliptic convention
/// (SOFA `ecm06` at J2000). Backends normalize their native axes before
/// constructing these types. Model accuracy does not change frame semantics.
/// Optional planetary-center support must use the same backend.
///
/// See also [`DynEphemeris`] for the runtime/dynamic-dispatch counterpart.
pub trait Ephemeris {
    /// Planet-center barycentric position from this backend (canonical ecliptic, AU).
    ///
    /// Center transformations call this method. The default rejects unsupported
    /// planets instead of substituting another ephemeris. Implementors may use
    /// their [`PlanetState`] heliocentric state plus their own Sun position.
    fn try_planet_barycentric(
        planet: MajorPlanet,
        _jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, PlanetEphemerisError>
    {
        Err(PlanetEphemerisError::UnsupportedPoint {
            planet,
            point: PlanetPoint::Center,
        })
    }

    /// Fallible Pluto-center barycentric position (canonical ecliptic, AU).
    ///
    /// The default returns an unsupported-body error; no catalogue substitution
    /// occurs. Implement this capability to support plutocentric translations.
    fn try_pluto_barycentric(
        _jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, PlanetEphemerisError>
    {
        Err(PlanetEphemerisError::UnsupportedBody { target_id: 999 })
    }

    /// Pluto-center barycentric position (canonical ecliptic, AU).
    ///
    /// Panics when unavailable. Use [`Self::try_pluto_barycentric`] to handle errors.
    fn pluto_barycentric(
        jd: JulianDate,
    ) -> Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> {
        Self::try_pluto_barycentric(jd).expect("Pluto barycentric position unavailable")
    }

    /// Fallible Sun barycentric position in ecliptic coordinates (AU).
    #[inline]
    fn try_sun_barycentric(
        jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError> {
        Ok(Self::sun_barycentric(jd))
    }

    /// Sun's position in barycentric ecliptic coordinates (AU).
    fn sun_barycentric(
        jd: JulianDate,
    ) -> Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>;

    /// Fallible Earth barycentric position in ecliptic coordinates (AU).
    #[inline]
    fn try_earth_barycentric(
        jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError> {
        Ok(Self::earth_barycentric(jd))
    }

    /// Earth's position in barycentric ecliptic coordinates (AU).
    fn earth_barycentric(
        jd: JulianDate,
    ) -> Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>;

    /// Fallible Earth heliocentric position in ecliptic coordinates (AU).
    #[inline]
    fn try_earth_heliocentric(
        jd: JulianDate,
    ) -> Result<Position<Heliocentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError> {
        Ok(Self::earth_heliocentric(jd))
    }

    /// Earth's position in heliocentric ecliptic coordinates (AU).
    fn earth_heliocentric(
        jd: JulianDate,
    ) -> Position<Heliocentric, EclipticMeanJ2000, AstronomicalUnit>;

    /// Fallible Earth barycentric velocity in ecliptic coordinates (AU/day).
    #[inline]
    fn try_earth_barycentric_velocity(
        jd: JulianDate,
    ) -> Result<Velocity<EclipticMeanJ2000, AuPerDay>, EphemerisError> {
        Ok(Self::earth_barycentric_velocity(jd))
    }

    /// Earth's velocity in barycentric ecliptic coordinates (AU/day).
    fn earth_barycentric_velocity(jd: JulianDate) -> Velocity<EclipticMeanJ2000, AuPerDay>;

    /// Fallible Moon geocentric position in ecliptic coordinates (km).
    #[inline]
    fn try_moon_geocentric(
        jd: JulianDate,
    ) -> Result<Position<Geocentric, EclipticMeanJ2000, Kilometer>, EphemerisError> {
        Ok(Self::moon_geocentric(jd))
    }

    /// Moon's position in geocentric ecliptic coordinates (km).
    fn moon_geocentric(jd: JulianDate) -> Position<Geocentric, EclipticMeanJ2000, Kilometer>;
}

/// Borrowed barycentric position of a planet center in J2000 ecliptic axes.
/// The provider retains ownership of its kernel and selects its own coverage.
pub struct PlanetTrajectory<'a, P: ?Sized> {
    provider: &'a P,
    planet: MajorPlanet,
}

impl<'a, P: DynEphemeris + ?Sized> PlanetTrajectory<'a, P> {
    /// Select a physical planet center. Coverage and support are checked on evaluation.
    pub fn new(provider: &'a P, planet: MajorPlanet) -> Self {
        Self { provider, planet }
    }
}

impl<P: DynEphemeris + ?Sized>
    crate::trajectory::Trajectory<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>>
    for PlanetTrajectory<'_, P>
{
    type Error = PlanetEphemerisError;
    fn evaluate(
        &self,
        epoch: crate::time::Time<crate::time::TT>,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, Self::Error> {
        self.provider
            .try_planet_barycentric(self.planet, epoch.to::<crate::JD>())
    }
}

/// Trait abstracting over ephemeris backends for fundamental body states
/// (**runtime, dynamic dispatch**).
///
/// This is the instance-based counterpart to [`Ephemeris`]. All methods take
/// `&self`, making this trait **object-safe**, you can use `Box<dyn DynEphemeris>`
/// or `&dyn DynEphemeris` for runtime-selected backends.
///
/// ## Blanket implementation
///
/// Every type implementing [`Ephemeris`] automatically implements `DynEphemeris`
/// (the `&self` receiver is ignored since `Ephemeris` uses associated functions).
/// Generic consumers can use analytical and loaded providers through static
/// dispatch. Use a trait object to choose implementations at runtime. Shared
/// `Arc<T>` and boxed or borrowed trait objects forward the same methods.
///
/// Implement the checked `try_*` methods with coverage and capability
/// errors. The infallible conveniences panic when evaluation fails by
/// default. All epochs are TT and all output axes use the canonical J2000
/// ecliptic convention documented by [`Ephemeris`].
///
/// ## Example
///
/// ```rust,ignore
/// use siderust::ephemeris::{DynEphemeris, Vsop87Ephemeris, RuntimeEphemeris};
///
/// // Compile-time backend used dynamically:
/// let eph: &dyn DynEphemeris = &Vsop87Ephemeris;
/// let sun = eph.sun_barycentric(jd);
///
/// // Runtime-loaded backend:
/// let rt = RuntimeEphemeris::from_bsp("path/to/de441.bsp")?;
/// let sun = rt.sun_barycentric(jd);
/// ```
pub trait DynEphemeris {
    /// Barycentric position of the physical planet center, in canonical J2000
    /// ecliptic axes and AU. A system barycenter does not satisfy this request.
    fn try_planet_barycentric(
        &self,
        planet: MajorPlanet,
        _jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, PlanetEphemerisError>
    {
        Err(PlanetEphemerisError::UnsupportedPoint {
            planet,
            point: PlanetPoint::Center,
        })
    }

    /// Barycentric position of Pluto's physical center, in canonical J2000
    /// ecliptic axes and AU.
    fn try_pluto_barycentric(
        &self,
        _jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, PlanetEphemerisError>
    {
        Err(PlanetEphemerisError::UnsupportedBody { target_id: 999 })
    }

    /// Fallible Sun barycentric position in ecliptic coordinates (AU).
    fn try_sun_barycentric(
        &self,
        jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError>;

    /// Sun's position in barycentric ecliptic coordinates (AU).
    fn sun_barycentric(
        &self,
        jd: JulianDate,
    ) -> Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> {
        self.try_sun_barycentric(jd)
            .expect("ephemeris sun barycentric unavailable")
    }

    /// Fallible Earth barycentric position in ecliptic coordinates (AU).
    fn try_earth_barycentric(
        &self,
        jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError>;

    /// Earth's position in barycentric ecliptic coordinates (AU).
    fn earth_barycentric(
        &self,
        jd: JulianDate,
    ) -> Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> {
        self.try_earth_barycentric(jd)
            .expect("ephemeris earth barycentric unavailable")
    }

    /// Fallible Earth heliocentric position in ecliptic coordinates (AU).
    fn try_earth_heliocentric(
        &self,
        jd: JulianDate,
    ) -> Result<Position<Heliocentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError>;

    /// Earth's position in heliocentric ecliptic coordinates (AU).
    fn earth_heliocentric(
        &self,
        jd: JulianDate,
    ) -> Position<Heliocentric, EclipticMeanJ2000, AstronomicalUnit> {
        self.try_earth_heliocentric(jd)
            .expect("ephemeris earth heliocentric unavailable")
    }

    /// Fallible Earth barycentric velocity in ecliptic coordinates (AU/day).
    fn try_earth_barycentric_velocity(
        &self,
        jd: JulianDate,
    ) -> Result<Velocity<EclipticMeanJ2000, AuPerDay>, EphemerisError>;

    /// Earth's velocity in barycentric ecliptic coordinates (AU/day).
    fn earth_barycentric_velocity(&self, jd: JulianDate) -> Velocity<EclipticMeanJ2000, AuPerDay> {
        self.try_earth_barycentric_velocity(jd)
            .expect("ephemeris earth barycentric velocity unavailable")
    }

    /// Fallible Moon geocentric position in ecliptic coordinates (km).
    fn try_moon_geocentric(
        &self,
        jd: JulianDate,
    ) -> Result<Position<Geocentric, EclipticMeanJ2000, Kilometer>, EphemerisError>;

    /// Moon's position in geocentric ecliptic coordinates (km).
    fn moon_geocentric(
        &self,
        jd: JulianDate,
    ) -> Position<Geocentric, EclipticMeanJ2000, Kilometer> {
        self.try_moon_geocentric(jd)
            .expect("ephemeris moon geocentric unavailable")
    }
}

/// Blanket implementation: every static `Ephemeris` backend automatically
/// implements `DynEphemeris`.
impl<T: Ephemeris> DynEphemeris for T {
    fn try_planet_barycentric(
        &self,
        planet: MajorPlanet,
        jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, PlanetEphemerisError>
    {
        <T as Ephemeris>::try_planet_barycentric(planet, jd)
    }

    fn try_pluto_barycentric(
        &self,
        jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, PlanetEphemerisError>
    {
        <T as Ephemeris>::try_pluto_barycentric(jd)
    }

    #[inline]
    fn try_sun_barycentric(
        &self,
        jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError> {
        <T as Ephemeris>::try_sun_barycentric(jd)
    }

    #[inline]
    fn sun_barycentric(
        &self,
        jd: JulianDate,
    ) -> Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> {
        <T as Ephemeris>::sun_barycentric(jd)
    }

    #[inline]
    fn try_earth_barycentric(
        &self,
        jd: JulianDate,
    ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError> {
        <T as Ephemeris>::try_earth_barycentric(jd)
    }

    #[inline]
    fn earth_barycentric(
        &self,
        jd: JulianDate,
    ) -> Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> {
        <T as Ephemeris>::earth_barycentric(jd)
    }

    #[inline]
    fn try_earth_heliocentric(
        &self,
        jd: JulianDate,
    ) -> Result<Position<Heliocentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError> {
        <T as Ephemeris>::try_earth_heliocentric(jd)
    }

    #[inline]
    fn earth_heliocentric(
        &self,
        jd: JulianDate,
    ) -> Position<Heliocentric, EclipticMeanJ2000, AstronomicalUnit> {
        <T as Ephemeris>::earth_heliocentric(jd)
    }

    #[inline]
    fn try_earth_barycentric_velocity(
        &self,
        jd: JulianDate,
    ) -> Result<Velocity<EclipticMeanJ2000, AuPerDay>, EphemerisError> {
        <T as Ephemeris>::try_earth_barycentric_velocity(jd)
    }

    #[inline]
    fn earth_barycentric_velocity(&self, jd: JulianDate) -> Velocity<EclipticMeanJ2000, AuPerDay> {
        <T as Ephemeris>::earth_barycentric_velocity(jd)
    }

    #[inline]
    fn try_moon_geocentric(
        &self,
        jd: JulianDate,
    ) -> Result<Position<Geocentric, EclipticMeanJ2000, Kilometer>, EphemerisError> {
        <T as Ephemeris>::try_moon_geocentric(jd)
    }

    #[inline]
    fn moon_geocentric(
        &self,
        jd: JulianDate,
    ) -> Position<Geocentric, EclipticMeanJ2000, Kilometer> {
        <T as Ephemeris>::moon_geocentric(jd)
    }
}

// Fundamental pointers cannot have a generic forwarding implementation
// alongside the blanket implementation for static Ephemeris backends.
macro_rules! forward_instance_ephemeris {
    (($($generics:tt)*) $pointer:ty, $this:ident => $access:expr) => {
        impl<$($generics)*> DynEphemeris for $pointer {
            fn try_planet_barycentric(
                &self,
                planet: MajorPlanet,
                jd: JulianDate,
            ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, PlanetEphemerisError> {
                { let $this = self; $access }.try_planet_barycentric(planet, jd)
            }

            fn try_pluto_barycentric(
                &self,
                jd: JulianDate,
            ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, PlanetEphemerisError> {
                { let $this = self; $access }.try_pluto_barycentric(jd)
            }

            fn try_sun_barycentric(
                &self,
                jd: JulianDate,
            ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError> {
                { let $this = self; $access }.try_sun_barycentric(jd)
            }

            fn sun_barycentric(
                &self,
                jd: JulianDate,
            ) -> Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> {
                { let $this = self; $access }.sun_barycentric(jd)
            }

            fn try_earth_barycentric(
                &self,
                jd: JulianDate,
            ) -> Result<Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError> {
                { let $this = self; $access }.try_earth_barycentric(jd)
            }

            fn earth_barycentric(
                &self,
                jd: JulianDate,
            ) -> Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> {
                { let $this = self; $access }.earth_barycentric(jd)
            }

            fn try_earth_heliocentric(
                &self,
                jd: JulianDate,
            ) -> Result<Position<Heliocentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError> {
                { let $this = self; $access }.try_earth_heliocentric(jd)
            }

            fn earth_heliocentric(
                &self,
                jd: JulianDate,
            ) -> Position<Heliocentric, EclipticMeanJ2000, AstronomicalUnit> {
                { let $this = self; $access }.earth_heliocentric(jd)
            }

            fn try_earth_barycentric_velocity(
                &self,
                jd: JulianDate,
            ) -> Result<Velocity<EclipticMeanJ2000, AuPerDay>, EphemerisError> {
                { let $this = self; $access }.try_earth_barycentric_velocity(jd)
            }

            fn earth_barycentric_velocity(&self, jd: JulianDate) -> Velocity<EclipticMeanJ2000, AuPerDay> {
                { let $this = self; $access }.earth_barycentric_velocity(jd)
            }

            fn try_moon_geocentric(
                &self,
                jd: JulianDate,
            ) -> Result<Position<Geocentric, EclipticMeanJ2000, Kilometer>, EphemerisError> {
                { let $this = self; $access }.try_moon_geocentric(jd)
            }

            fn moon_geocentric(&self, jd: JulianDate)
        -> Position<Geocentric, EclipticMeanJ2000, Kilometer> {
                { let $this = self; $access }.moon_geocentric(jd)
            }
        }
    };
}

pub(crate) struct BorrowedEphemeris<'a, E>(pub(crate) &'a E);

forward_instance_ephemeris!((E: DynEphemeris) BorrowedEphemeris<'_, E>, this => this.0);
forward_instance_ephemeris!(() &dyn DynEphemeris, this => *this);
forward_instance_ephemeris!(() &(dyn DynEphemeris + Send + Sync), this => *this);
forward_instance_ephemeris!(() alloc::boxed::Box<dyn DynEphemeris + '_>, this => &**this);
forward_instance_ephemeris!(() alloc::boxed::Box<dyn DynEphemeris + Send + Sync + '_>, this => &**this);
forward_instance_ephemeris!((T: DynEphemeris + ?Sized) alloc::sync::Arc<T>, this => &**this);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ephemeris::Vsop87Ephemeris;

    const JD_J2000: f64 = tempoch::J2000_JD_TT_DAY.value();

    fn jd() -> JulianDate {
        crate::time::JulianDate::new(JD_J2000)
    }

    // Test the DynEphemeris blanket impl via Vsop87Ephemeris (which implements Ephemeris).
    // Calling through &dyn DynEphemeris exercises the blanket impl code paths.

    #[test]
    fn dyn_ephemeris_sun_barycentric_via_blanket_impl() {
        let eph: &dyn DynEphemeris = &Vsop87Ephemeris;
        let pos = eph.sun_barycentric(jd());
        // Sun is within a few million km of SSB (~0.005 AU)
        let mag =
            (pos.x().value().powi(2) + pos.y().value().powi(2) + pos.z().value().powi(2)).sqrt();
        assert!(mag < 0.02, "Sun-SSB offset too large: {mag} AU");
        assert!(pos.x().is_finite());
    }

    #[test]
    fn dyn_ephemeris_earth_barycentric_via_blanket_impl() {
        let eph: &dyn DynEphemeris = &Vsop87Ephemeris;
        let pos = eph.earth_barycentric(jd());
        let mag =
            (pos.x().value().powi(2) + pos.y().value().powi(2) + pos.z().value().powi(2)).sqrt();
        // Earth is ~1 AU from SSB
        assert!(
            mag > 0.9 && mag < 1.1,
            "Earth-SSB distance should be ~1 AU, got {mag}"
        );
    }

    #[test]
    fn dyn_ephemeris_earth_heliocentric_via_blanket_impl() {
        let eph: &dyn DynEphemeris = &Vsop87Ephemeris;
        let pos = eph.earth_heliocentric(jd());
        let mag =
            (pos.x().value().powi(2) + pos.y().value().powi(2) + pos.z().value().powi(2)).sqrt();
        // Earth is ~1 AU from Sun
        assert!(
            mag > 0.98 && mag < 1.02,
            "Earth heliocentric should be ~1 AU, got {mag}"
        );
    }

    #[test]
    fn dyn_ephemeris_earth_barycentric_velocity_via_blanket_impl() {
        let eph: &dyn DynEphemeris = &Vsop87Ephemeris;
        let vel = eph.earth_barycentric_velocity(jd());
        // Earth's orbital speed is ~0.0172 AU/day (≈ 30 km/s)
        let speed =
            (vel.x().value().powi(2) + vel.y().value().powi(2) + vel.z().value().powi(2)).sqrt();
        assert!(
            speed > 0.01 && speed < 0.03,
            "Earth speed ~0.017 AU/day, got {speed}"
        );
    }

    #[test]
    fn dyn_ephemeris_moon_geocentric_via_blanket_impl() {
        let eph: &dyn DynEphemeris = &Vsop87Ephemeris;
        let pos = eph.moon_geocentric(jd());
        let dist =
            (pos.x().value().powi(2) + pos.y().value().powi(2) + pos.z().value().powi(2)).sqrt();
        // Moon is ~384,400 km from Earth
        assert!(
            dist > 350_000.0 && dist < 420_000.0,
            "Moon geocentric dist: {dist} km"
        );
    }

    // Also test the static Ephemeris dispatch to confirm it gives the same results.
    #[test]
    fn static_vs_dynamic_dispatch_agree() {
        let jd_val = jd();
        let pos_static = <Vsop87Ephemeris as Ephemeris>::sun_barycentric(jd_val);
        let pos_dyn = {
            let eph: &dyn DynEphemeris = &Vsop87Ephemeris;
            eph.sun_barycentric(jd_val)
        };
        assert!((pos_static.x().value() - pos_dyn.x().value()).abs() < 1e-15);
        assert!((pos_static.y().value() - pos_dyn.y().value()).abs() < 1e-15);
        assert!((pos_static.z().value() - pos_dyn.z().value()).abs() < 1e-15);
    }

    #[test]
    fn ephemeris_error_display_variants() {
        let out_of_range = EphemerisError::OutOfRange {
            jd: 2.0,
            start_jd: 2.4e6,
            end_jd: 2.5e6,
        };
        let msg = out_of_range.to_string();
        assert!(msg.contains("outside covered range"));
        assert!(msg.contains('2'));

        let invalid = EphemerisError::InvalidSegment {
            init_seconds: 1.0,
            intlen_seconds: 86400.0,
            n_records: 0,
        };
        assert!(invalid
            .to_string()
            .contains("invalid ephemeris segment metadata"));
    }

    #[test]
    fn planet_ephemeris_error_display_and_source() {
        use core::error::Error;

        let unsupported = PlanetEphemerisError::UnsupportedPoint {
            planet: MajorPlanet::Mars,
            point: PlanetPoint::Center,
        };
        assert!(unsupported.to_string().contains("Mars"));
        assert!(unsupported.source().is_none());

        let wrapped = PlanetEphemerisError::Ephemeris(EphemerisError::OutOfRange {
            jd: 1.0,
            start_jd: 2.0,
            end_jd: 3.0,
        });
        assert!(wrapped.source().is_some());
    }

    #[test]
    fn planet_trajectory_preserves_provider_results() {
        use crate::trajectory::Trajectory;
        let provider: &dyn DynEphemeris =
            &crate::coordinates::transform::context::DefaultEphemeris::default();
        let trajectory = PlanetTrajectory::new(provider, MajorPlanet::Mars);
        let actual = trajectory.evaluate(jd().into());
        let expected = provider.try_planet_barycentric(MajorPlanet::Mars, jd());
        match (actual, expected) {
            (Ok(position), Ok(reference)) => assert_eq!(position, reference),
            (Err(error), Err(reference)) => assert_eq!(error.to_string(), reference.to_string()),
            _ => panic!("trajectory and provider disagree"),
        }
    }

    #[test]
    fn major_planet_naif_ids() {
        assert_eq!(MajorPlanet::Mars.system_barycenter_naif_id(), 4);
        assert_eq!(MajorPlanet::Mars.center_naif_id(), 499);
        assert_eq!(MajorPlanet::Mars.naif_id(PlanetPoint::SystemBarycenter), 4);
        assert_eq!(MajorPlanet::Mars.naif_id(PlanetPoint::Center), 499);
    }

    #[test]
    fn try_methods_match_infallible_results() {
        let jd_val = jd();
        let pos = <Vsop87Ephemeris as Ephemeris>::sun_barycentric(jd_val);
        let try_pos = <Vsop87Ephemeris as Ephemeris>::try_sun_barycentric(jd_val).unwrap();
        assert!((pos.x().value() - try_pos.x().value()).abs() < 1e-15);

        let eph: &dyn DynEphemeris = &Vsop87Ephemeris;
        let dyn_try = eph.try_earth_heliocentric(jd_val).unwrap();
        let dyn_pos = eph.earth_heliocentric(jd_val);
        assert!((dyn_try.x().value() - dyn_pos.x().value()).abs() < 1e-15);
        assert!(eph.try_moon_geocentric(jd_val).is_ok());
    }
}
