// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Transformation Provider Traits
//!
//! This module defines the provider traits for computing time-dependent
//! coordinate transformations. Providers are implemented for specific
//! frame/center pairs and return `affn` operators.
//!
//! ## Architecture
//!
//! The transformation system uses a hub-and-spoke model to avoid a
//! combinatorial explosion of implementations:
//!
//! - **Frame hub**: `ICRS` is the canonical inertial frame. Most frame
//!   rotations are composed through `ICRS`.
//! - **Center hub**: `Barycentric` is the canonical origin. Most center
//!   shifts are composed through `Barycentric`.
//!
//! ## Module Layout
//!
//! To keep this maintainable as new frames and centers are added, providers
//! are split by domain:
//!
//! - `frames_inertial`: ICRS, ICRF, J2000, EME2000, GCRS, mean/true equators.
//! - `frames_earth`: Earth orientation chain (`CIRS`, `TIRS`, `ITRF`, `ECEF`).
//! - `frames_catalog`: Galactic and FK4 catalog frames.
//! - `frames_teme`: TEME support for SGP4/TLE workflows.
//! - `frames_planetary`: IAU body-fixed planetary frames.
//! - `centers_standard`: barycentric, heliocentric and geocentric shifts.
//! - `centers_planetary`: planetocentric, plutocentric and selenocentric shifts.
//!
//! Shared composition helpers live in this root module so each submodule can
//! stay small and focused.

use crate::astro::earth_rotation::jd_ut1_from_tt_eop;
use crate::astro::eop::EopProvider;
use crate::astro::nutation::NutationModel;
use crate::astro::{cio, era, polar_motion, precession, HasIauRotation, IauRotationParams};
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::{
    Barycentric, Geocentric, Heliocentric, Jovicentric, Marscentric, Mercurycentric,
    Neptunocentric, Plutocentric, Saturnocentric, Selenocentric, Uranocentric, Venuscentric,
};
#[cfg(feature = "lagrange-centers")]
use crate::coordinates::centers::{SunEarthL1, SunEarthL2, SunEarthL3, SunEarthL4, SunEarthL5};
use crate::coordinates::frames::planetary::{
    JupiterSystemIII, MarsFixed, MercuryFixed, MoonIauMeanEarth, NeptuneFixed, PlutoFixed,
    SaturnFixed, UranusFixed, VenusFixed,
};
use crate::coordinates::frames::{
    EclipticMeanJ2000, EquatorialMeanJ2000, EquatorialMeanOfDate, EquatorialTrueOfDate, Galactic,
    CIRS, ECEF, EME2000, FK4B1950, GCRS as GCRSFrame, ICRF, ICRS, ITRF, TEME, TIRS,
};
use crate::coordinates::transform::context::{AstroContext, TransformContext};
use crate::ephemeris::DynEphemeris;
use crate::qtty::{CipCoordinates, Radians};
use crate::time::JulianDate;
use affn::Rotation3;

#[cfg(feature = "lagrange-centers")]
mod centers_lagrange;
mod centers_planetary;
mod centers_standard;
mod frames_catalog;
mod frames_earth;
mod frames_inertial;
mod frames_planetary;
mod frames_teme;

/// Trait for computing rotation matrices between reference frames.
///
/// Implementations provide the time-dependent rotation from frame `F1` to
/// frame `F2`. The rotation is computed at a given Julian Date using the
/// provided astronomical context.
///
/// # Type Parameters
///
/// - `F1`: Source reference frame.
/// - `F2`: Target reference frame.
///
/// # Sign Convention
///
/// The returned rotation transforms vectors from `F1` to `F2`:
/// ```text
/// v_F2 = rotation(F1 → F2) * v_F1
/// ```
pub trait FrameRotationProvider<F1, F2> {
    /// Whether this route reads Earth orientation. Implementors must propagate
    /// this requirement from every rotation used by the route.
    const REQUIRES_EOP: bool;

    /// Computes the rotation using the context's infallible EOP policy.
    /// Use [`try_frame_rotation_with`] to require a validated sample.
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3;
}

/// Trait for computing translation vectors between reference centers.
///
/// Implementations provide the time-dependent translation from center `C1`
/// to center `C2`, expressed in frame `F`. The result is a typed quantity
/// array in [`AstronomicalUnit`](crate::qtty::AstronomicalUnit), matching the
/// canonical unit of the ephemeris providers.
pub trait CenterShiftProvider<C1, C2, F> {
    /// Whether the shift reads Earth orientation in its output frame.
    /// Implementors must propagate the requirement from every rotation used.
    const REQUIRES_EOP: bool;

    /// Computes a shift using one validated EOP sample where required.
    fn try_shift<Eph: DynEphemeris, Eop: EopProvider, Nut: NutationModel>(
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Result<AuShift, CenterShiftError> {
        let checked = checked_context(jd, ctx, Self::REQUIRES_EOP)?;
        Self::try_shift_with_eop_policy::<_, _, Nut>(jd, &checked)
    }

    /// Computes a shift, returning ephemeris errors and using the context's
    /// infallible EOP policy. This also serves the strict path after validation.
    fn try_shift_with_eop_policy<Eph: DynEphemeris, Eop: EopProvider, Nut: NutationModel>(
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Result<[crate::qtty::Quantity<crate::qtty::AstronomicalUnit>; 3], CenterShiftError>;

    /// Computes a translation, panicking if the selected backend cannot supply it.
    /// Use [`Self::try_shift`] to handle missing data or evaluation errors.
    fn shift<Eph: DynEphemeris, Eop: EopProvider, Nut: NutationModel>(
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> [crate::qtty::Quantity<crate::qtty::AstronomicalUnit>; 3] {
        Self::try_shift_with_eop_policy::<Eph, Eop, Nut>(jd, ctx)
            .expect("center translation unavailable")
    }
}

/// Failure to rotate between reference frames at a TT epoch.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum FrameRotationError {
    /// The epoch is non-finite.
    #[error("rotation requires a finite TT epoch")]
    InvalidEpoch,
    /// The selected Earth-orientation provider could not supply a valid sample.
    #[error("Earth orientation: {0}")]
    EarthOrientation(#[from] crate::astro::eop::EopError),
}

pub(crate) fn checked_context<Eph, Eop: EopProvider>(
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
    requires_eop: bool,
) -> Result<
    AstroContext<crate::ephemeris::BorrowedEphemeris<'_, Eph>, crate::astro::eop::FixedEop>,
    FrameRotationError,
> {
    if !jd.raw().value().is_finite() {
        return Err(FrameRotationError::InvalidEpoch);
    }
    let eop = if requires_eop {
        ctx.try_eop_at_tt(jd)?
    } else {
        // This route does not consult the EOP provider.
        Default::default()
    };
    Ok(AstroContext::from_providers(
        crate::ephemeris::BorrowedEphemeris(ctx.ephemeris()),
        crate::astro::eop::FixedEop(eop),
    ))
}

/// Failure to obtain a center translation with the selected context.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CenterShiftError {
    /// The translation could not be rotated into the requested frame.
    Rotation(FrameRotationError),
    /// A fundamental body state could not be evaluated.
    Ephemeris(crate::ephemeris::EphemerisError),
    /// A planetary capability is unavailable or failed to evaluate.
    Planet(crate::ephemeris::PlanetEphemerisError),
    /// The optional Lagrange solver failed.
    #[cfg(feature = "lagrange-centers")]
    Lagrange(crate::ephemeris::lagrange::solver::SolverError),
}

impl core::fmt::Display for CenterShiftError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Rotation(err) => err.fmt(f),
            Self::Ephemeris(err) => err.fmt(f),
            Self::Planet(err) => err.fmt(f),
            #[cfg(feature = "lagrange-centers")]
            Self::Lagrange(err) => err.fmt(f),
        }
    }
}

impl core::error::Error for CenterShiftError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Rotation(err) => Some(err),
            Self::Ephemeris(err) => Some(err),
            Self::Planet(err) => Some(err),
            #[cfg(feature = "lagrange-centers")]
            Self::Lagrange(err) => Some(err),
        }
    }
}

impl From<FrameRotationError> for CenterShiftError {
    fn from(err: FrameRotationError) -> Self {
        Self::Rotation(err)
    }
}
impl From<crate::ephemeris::EphemerisError> for CenterShiftError {
    fn from(err: crate::ephemeris::EphemerisError) -> Self {
        Self::Ephemeris(err)
    }
}
impl From<crate::ephemeris::PlanetEphemerisError> for CenterShiftError {
    fn from(err: crate::ephemeris::PlanetEphemerisError) -> Self {
        Self::Planet(err)
    }
}
#[cfg(feature = "lagrange-centers")]
impl From<crate::ephemeris::lagrange::solver::SolverError> for CenterShiftError {
    fn from(err: crate::ephemeris::lagrange::solver::SolverError) -> Self {
        Self::Lagrange(err)
    }
}

/// Identity rotation: same frame to same frame.
impl<F> FrameRotationProvider<F, F> for ()
where
    F: affn::ReferenceFrame,
{
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        _jd: JulianDate,
        _ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        Rotation3::IDENTITY
    }
}

/// Identity shift: same center to same center.
impl<C, F> CenterShiftProvider<C, C, F> for ()
where
    C: affn::ReferenceCenter,
    F: affn::ReferenceFrame,
{
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn try_shift_with_eop_policy<Eph: DynEphemeris, Eop: EopProvider, Nut: NutationModel>(
        _jd: JulianDate,
        _ctx: &AstroContext<Eph, Eop>,
    ) -> Result<AuShift, CenterShiftError> {
        use crate::qtty::AstronomicalUnit;
        Ok([
            crate::qtty::Quantity::<AstronomicalUnit>::new(0.0),
            crate::qtty::Quantity::<AstronomicalUnit>::new(0.0),
            crate::qtty::Quantity::<AstronomicalUnit>::new(0.0),
        ])
    }
}

/// Composes two frame rotations: `F1 → FM → F2`.
///
/// Equivalent to `R(FM→F2) · R(F1→FM)`, applied left-to-right.
#[inline]
fn compose_rotation<F1, FM, F2, Eph, Eop: EopProvider, Nut: NutationModel>(
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
) -> Rotation3
where
    (): FrameRotationProvider<F1, FM>,
    (): FrameRotationProvider<FM, F2>,
{
    let left = <() as FrameRotationProvider<F1, FM>>::rotation::<Eph, Eop, Nut>(jd, ctx);
    let right = <() as FrameRotationProvider<FM, F2>>::rotation::<Eph, Eop, Nut>(jd, ctx);
    right * left
}

/// Returns `R(F2→F1)` by inverting `R(F1→F2)`.
#[inline]
fn inverse_rotation<F1, F2, Eph, Eop: EopProvider, Nut: NutationModel>(
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
) -> Rotation3
where
    (): FrameRotationProvider<F2, F1>,
{
    <() as FrameRotationProvider<F2, F1>>::rotation::<Eph, Eop, Nut>(jd, ctx).inverse()
}

/// Convenience alias for a 3-component shift in astronomical units.
type AuShift = [crate::qtty::Quantity<crate::qtty::AstronomicalUnit>; 3];

/// Negates a 3-component shift vector (element-wise sign flip).
#[inline]
fn negate_shift(shift: AuShift) -> AuShift {
    [-shift[0], -shift[1], -shift[2]]
}

/// Adds two 3-component shift vectors element-wise.
#[inline]
fn add_shifts(lhs: AuShift, rhs: AuShift) -> AuShift {
    [lhs[0] + rhs[0], lhs[1] + rhs[1], lhs[2] + rhs[2]]
}

/// Returns `shift(C1→C2)` by negating `shift(C2→C1)`.
#[inline]
fn try_inverse_shift<C1, C2, F, Eph: DynEphemeris, Eop: EopProvider, Nut: NutationModel>(
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
) -> Result<AuShift, CenterShiftError>
where
    (): CenterShiftProvider<C2, C1, F>,
{
    Ok(negate_shift(
        <() as CenterShiftProvider<C2, C1, F>>::try_shift_with_eop_policy::<Eph, Eop, Nut>(
            jd, ctx,
        )?,
    ))
}

/// Composes two center shifts: `C1 → CM → C2`.
#[inline]
fn try_compose_shift<C1, CM, C2, F, Eph: DynEphemeris, Eop: EopProvider, Nut: NutationModel>(
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
) -> Result<AuShift, CenterShiftError>
where
    (): CenterShiftProvider<C1, CM, F>,
    (): CenterShiftProvider<CM, C2, F>,
{
    let left = <() as CenterShiftProvider<C1, CM, F>>::try_shift_with_eop_policy::<Eph, Eop, Nut>(
        jd, ctx,
    )?;
    let right = <() as CenterShiftProvider<CM, C2, F>>::try_shift_with_eop_policy::<Eph, Eop, Nut>(
        jd, ctx,
    )?;
    Ok(add_shifts(left, right))
}

/// Direct GCRS → CIRS rotation from the IAU 2000/2006 CIO-based chain.
///
/// Applies IERS celestial-pole corrections (dX, dY) from the EOP provider
/// before computing the CIP/CIO-based rotation matrix. A missing offset leaves
/// the IAU 2006/2000A direction uncorrected, as documented in
/// [`crate::astro::eop`].
#[inline]
fn gcrs_to_cirs_rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
) -> Rotation3 {
    let eop = ctx.eop_at_tt(jd);
    let nut = Nut::nutation(jd);
    let (x, y) = cio::cip_xy(jd, nut.dpsi, nut.deps);
    // IERS offsets are corrections to the GCRS direction cosines of the CIP.
    let dx = eop.dx.map_or(0.0, |v| Radians::from(v).value());
    let dy = eop.dy.map_or(0.0, |v| Radians::from(v).value());
    let x = x + CipCoordinates::new(dx);
    let y = y + CipCoordinates::new(dy);
    cio::gcrs_to_cirs_matrix(x, y, cio::cio_locator_s(jd, x, y))
}

/// Direct CIRS → TIRS rotation from the Earth Rotation Angle.
///
/// Converts the epoch from TT to UT1 using the EOP ΔUT1 correction,
/// then builds a single Rz rotation by the negative ERA.
#[inline]
fn cirs_to_tirs_rotation<Eph, Eop: EopProvider>(
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
) -> Rotation3 {
    let eop = ctx.eop_at_tt(jd);
    let jd_ut1 = jd_ut1_from_tt_eop(jd, &eop);
    Rotation3::rz(-era::earth_rotation_angle(jd_ut1)).expect("finite rotation angles")
}

/// Direct TIRS → ITRF rotation from polar motion.
///
/// Uses the IERS polar-motion parameters (xp, yp) from the EOP provider
/// to build the W(t) rotation matrix.
#[inline]
fn tirs_to_itrf_rotation<Eph, Eop: EopProvider>(
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
) -> Rotation3 {
    let eop = ctx.eop_at_tt(jd);
    polar_motion::polar_motion_matrix_from_eop(eop.xp, eop.yp, jd)
}

/// Rotates a typed ecliptic position into target frame `F`, returning
/// a typed `[Quantity<AstronomicalUnit>; 3]` shift vector.
///
/// Uses [`Rotation3`]'s built-in `Mul<Position>` support to rotate the
/// position in typed quantity space, no raw `f64` extraction needed.
/// The result preserves the AU unit through the rotation, then extracts
/// the three components as typed quantities.
///
/// The center type `C` is irrelevant to the rotation and is only present
/// so callers can pass any ecliptic-plane position directly without
/// first converting it to a specific center.
#[inline]
fn rotate_shift_from_ecliptic<C, F, Eph, Eop: EopProvider, Nut: NutationModel>(
    pos: Position<C, EclipticMeanJ2000, crate::qtty::AstronomicalUnit>,
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
) -> AuShift
where
    C: affn::ReferenceCenter,
    F: affn::ReferenceFrame,
    (): FrameRotationProvider<EclipticMeanJ2000, F>,
{
    let rot =
        <() as FrameRotationProvider<EclipticMeanJ2000, F>>::rotation::<Eph, Eop, Nut>(jd, ctx);
    let rotated = rot * pos;
    [rotated.x(), rotated.y(), rotated.z()]
}

macro_rules! impl_via_icrs_bidirectional {
    ($src:ty, $dst:ty) => {
        impl FrameRotationProvider<$src, $dst> for () {
            const REQUIRES_EOP: bool = <() as FrameRotationProvider<$src, ICRS>>::REQUIRES_EOP
                || <() as FrameRotationProvider<ICRS, $dst>>::REQUIRES_EOP;

            #[inline]
            fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
                jd: JulianDate,
                ctx: &AstroContext<Eph, Eop>,
            ) -> Rotation3 {
                compose_rotation::<$src, ICRS, $dst, Eph, Eop, Nut>(jd, ctx)
            }
        }

        impl FrameRotationProvider<$dst, $src> for () {
            const REQUIRES_EOP: bool = <() as FrameRotationProvider<$src, $dst>>::REQUIRES_EOP;

            #[inline]
            fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
                jd: JulianDate,
                ctx: &AstroContext<Eph, Eop>,
            ) -> Rotation3 {
                inverse_rotation::<$dst, $src, Eph, Eop, Nut>(jd, ctx)
            }
        }
    };
}

pub(crate) use impl_via_icrs_bidirectional;

/// Implements the reverse and composed `CenterShiftProvider` impls for a
/// body center that already has a direct `Center → Barycentric` impl.
///
/// Given a primary `Center → Barycentric` implementation, this macro
/// generates the five remaining directional impls:
///
/// - `Barycentric → Center` (negate)
/// - `Heliocentric → Center` (compose via Barycentric)
/// - `Center → Heliocentric` (negate)
/// - `Geocentric → Center` (compose via Barycentric)
/// - `Center → Geocentric` (negate)
macro_rules! impl_reverse_center_shifts {
    ($center:ty) => {
        impl<F> CenterShiftProvider<Barycentric, $center, F> for ()
        where
            F: affn::ReferenceFrame,
            (): FrameRotationProvider<EclipticMeanJ2000, F>,
        {
            const REQUIRES_EOP: bool =
                <() as FrameRotationProvider<EclipticMeanJ2000, F>>::REQUIRES_EOP;

            #[inline]
            fn try_shift_with_eop_policy<
                Eph: DynEphemeris,
                Eop: EopProvider,
                Nut: NutationModel,
            >(
                jd: JulianDate,
                ctx: &AstroContext<Eph, Eop>,
            ) -> Result<AuShift, CenterShiftError> {
                try_inverse_shift::<Barycentric, $center, F, Eph, Eop, Nut>(jd, ctx)
            }
        }

        impl<F> CenterShiftProvider<Heliocentric, $center, F> for ()
        where
            F: affn::ReferenceFrame,
            (): FrameRotationProvider<EclipticMeanJ2000, F>,
        {
            const REQUIRES_EOP: bool =
                <() as FrameRotationProvider<EclipticMeanJ2000, F>>::REQUIRES_EOP;

            #[inline]
            fn try_shift_with_eop_policy<
                Eph: DynEphemeris,
                Eop: EopProvider,
                Nut: NutationModel,
            >(
                jd: JulianDate,
                ctx: &AstroContext<Eph, Eop>,
            ) -> Result<AuShift, CenterShiftError> {
                try_compose_shift::<Heliocentric, Barycentric, $center, F, Eph, Eop, Nut>(jd, ctx)
            }
        }

        impl<F> CenterShiftProvider<$center, Heliocentric, F> for ()
        where
            F: affn::ReferenceFrame,
            (): FrameRotationProvider<EclipticMeanJ2000, F>,
        {
            const REQUIRES_EOP: bool =
                <() as FrameRotationProvider<EclipticMeanJ2000, F>>::REQUIRES_EOP;

            #[inline]
            fn try_shift_with_eop_policy<
                Eph: DynEphemeris,
                Eop: EopProvider,
                Nut: NutationModel,
            >(
                jd: JulianDate,
                ctx: &AstroContext<Eph, Eop>,
            ) -> Result<AuShift, CenterShiftError> {
                try_inverse_shift::<$center, Heliocentric, F, Eph, Eop, Nut>(jd, ctx)
            }
        }

        impl<F> CenterShiftProvider<Geocentric, $center, F> for ()
        where
            F: affn::ReferenceFrame,
            (): FrameRotationProvider<EclipticMeanJ2000, F>,
        {
            const REQUIRES_EOP: bool =
                <() as FrameRotationProvider<EclipticMeanJ2000, F>>::REQUIRES_EOP;

            #[inline]
            fn try_shift_with_eop_policy<
                Eph: DynEphemeris,
                Eop: EopProvider,
                Nut: NutationModel,
            >(
                jd: JulianDate,
                ctx: &AstroContext<Eph, Eop>,
            ) -> Result<AuShift, CenterShiftError> {
                try_compose_shift::<Geocentric, Barycentric, $center, F, Eph, Eop, Nut>(jd, ctx)
            }
        }

        impl<F> CenterShiftProvider<$center, Geocentric, F> for ()
        where
            F: affn::ReferenceFrame,
            (): FrameRotationProvider<EclipticMeanJ2000, F>,
        {
            const REQUIRES_EOP: bool =
                <() as FrameRotationProvider<EclipticMeanJ2000, F>>::REQUIRES_EOP;

            #[inline]
            fn try_shift_with_eop_policy<
                Eph: DynEphemeris,
                Eop: EopProvider,
                Nut: NutationModel,
            >(
                jd: JulianDate,
                ctx: &AstroContext<Eph, Eop>,
            ) -> Result<AuShift, CenterShiftError> {
                try_inverse_shift::<$center, Geocentric, F, Eph, Eop, Nut>(jd, ctx)
            }
        }
    };
}

pub(crate) use impl_reverse_center_shifts;

macro_rules! impl_reverse_center_shifts_without_geocentric {
    ($center:ty) => {
        impl<F> CenterShiftProvider<Barycentric, $center, F> for ()
        where
            F: affn::ReferenceFrame,
            (): FrameRotationProvider<EclipticMeanJ2000, F>,
        {
            const REQUIRES_EOP: bool =
                <() as FrameRotationProvider<EclipticMeanJ2000, F>>::REQUIRES_EOP;

            #[inline]
            fn try_shift_with_eop_policy<
                Eph: DynEphemeris,
                Eop: EopProvider,
                Nut: NutationModel,
            >(
                jd: JulianDate,
                ctx: &AstroContext<Eph, Eop>,
            ) -> Result<AuShift, CenterShiftError> {
                try_inverse_shift::<Barycentric, $center, F, Eph, Eop, Nut>(jd, ctx)
            }
        }

        impl<F> CenterShiftProvider<Heliocentric, $center, F> for ()
        where
            F: affn::ReferenceFrame,
            (): FrameRotationProvider<EclipticMeanJ2000, F>,
        {
            const REQUIRES_EOP: bool =
                <() as FrameRotationProvider<EclipticMeanJ2000, F>>::REQUIRES_EOP;

            #[inline]
            fn try_shift_with_eop_policy<
                Eph: DynEphemeris,
                Eop: EopProvider,
                Nut: NutationModel,
            >(
                jd: JulianDate,
                ctx: &AstroContext<Eph, Eop>,
            ) -> Result<AuShift, CenterShiftError> {
                try_compose_shift::<Heliocentric, Barycentric, $center, F, Eph, Eop, Nut>(jd, ctx)
            }
        }

        impl<F> CenterShiftProvider<$center, Heliocentric, F> for ()
        where
            F: affn::ReferenceFrame,
            (): FrameRotationProvider<EclipticMeanJ2000, F>,
        {
            const REQUIRES_EOP: bool =
                <() as FrameRotationProvider<EclipticMeanJ2000, F>>::REQUIRES_EOP;

            #[inline]
            fn try_shift_with_eop_policy<
                Eph: DynEphemeris,
                Eop: EopProvider,
                Nut: NutationModel,
            >(
                jd: JulianDate,
                ctx: &AstroContext<Eph, Eop>,
            ) -> Result<AuShift, CenterShiftError> {
                try_inverse_shift::<$center, Heliocentric, F, Eph, Eop, Nut>(jd, ctx)
            }
        }
    };
}

pub(crate) use impl_reverse_center_shifts_without_geocentric;

/// Computes the body-fixed → ICRS rotation matrix from IAU rotation parameters.
///
/// Builds a ZXZ Euler rotation from the IAU pole direction (α₀, δ₀) and
/// prime-meridian angle (W). All angles are converted to radians via
/// `qtty` before being passed to [`Rotation3::from_euler_zxz`].
#[inline]
fn iau_body_fixed_to_icrs(params: &IauRotationParams, jd: JulianDate) -> Rotation3 {
    let alpha0 = params.alpha0(jd).to::<crate::qtty::Radian>();
    let delta0 = params.delta0(jd).to::<crate::qtty::Radian>();
    let w = params.w(jd).normalize().to::<crate::qtty::Radian>();
    let right_angle = crate::qtty::Degrees::new(90.0).to::<crate::qtty::Radian>();

    // IAU right-handed body-fixed -> ICRS (active, column-vector convention):
    // Rz(alpha0 + 90°) * Rx(90° - delta0) * Rz(W).
    // affn::from_euler_zxz applies z1 first, x second, then z2.
    // Negating these angles would flip the ICRS pole's Y component.
    let z1 = w;
    let x = right_angle - delta0;
    let z2 = alpha0 + right_angle;
    Rotation3::from_euler_zxz(z1, x, z2).expect("finite rotation angles")
}

/// Computes the center shift from `C1` to `C2` in frame `F`.
#[inline]
pub fn center_shift<C1, C2, F>(
    jd: JulianDate,
    ctx: &AstroContext,
) -> [crate::qtty::Quantity<crate::qtty::AstronomicalUnit>; 3]
where
    (): CenterShiftProvider<C1, C2, F>,
{
    center_shift_with::<C1, C2, F, AstroContext>(jd, ctx)
}

/// Computes the center shift from `C1` to `C2` using the model bound to `ctx`.
#[inline]
pub fn center_shift_with<C1, C2, F, Ctx>(
    jd: JulianDate,
    ctx: &Ctx,
) -> [crate::qtty::Quantity<crate::qtty::AstronomicalUnit>; 3]
where
    Ctx: TransformContext,
    Ctx::Eph: DynEphemeris,
    (): CenterShiftProvider<C1, C2, F>,
{
    <() as CenterShiftProvider<C1, C2, F>>::shift::<Ctx::Eph, Ctx::Eop, Ctx::Nut>(
        jd,
        ctx.astro_context(),
    )
}

/// Computes the center shift from `C1` to `C2` with an explicit compile-time
/// nutation model.
#[inline]
pub fn center_shift_as<C1, C2, F, Nut, Eph, Eop>(
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
) -> [crate::qtty::Quantity<crate::qtty::AstronomicalUnit>; 3]
where
    Nut: NutationModel,
    Eph: DynEphemeris,
    Eop: EopProvider,
    (): CenterShiftProvider<C1, C2, F>,
{
    <() as CenterShiftProvider<C1, C2, F>>::shift::<Eph, Eop, Nut>(jd, ctx)
}

/// Computes the rotation matrix from frame `F1` to frame `F2`.
#[inline]
pub fn frame_rotation<F1, F2>(jd: JulianDate, ctx: &AstroContext) -> Rotation3
where
    (): FrameRotationProvider<F1, F2>,
{
    frame_rotation_with::<F1, F2, AstroContext>(jd, ctx)
}

/// Computes the rotation using the model bound to `ctx` and the provider's
/// infallible EOP policy. Use [`try_frame_rotation_with`] for strict evaluation.
#[inline]
pub fn frame_rotation_with<F1, F2, Ctx>(jd: JulianDate, ctx: &Ctx) -> Rotation3
where
    Ctx: TransformContext,
    (): FrameRotationProvider<F1, F2>,
{
    <() as FrameRotationProvider<F1, F2>>::rotation::<Ctx::Eph, Ctx::Eop, Ctx::Nut>(
        jd,
        ctx.astro_context(),
    )
}

/// Computes a frame rotation at a TT epoch, querying the selected EOP
/// provider exactly once if the route requires Earth orientation.
pub fn try_frame_rotation_with<F1, F2, Ctx>(
    jd: JulianDate,
    ctx: &Ctx,
) -> Result<Rotation3, FrameRotationError>
where
    Ctx: TransformContext,
    (): FrameRotationProvider<F1, F2>,
{
    let checked = checked_context(
        jd,
        ctx.astro_context(),
        <() as FrameRotationProvider<F1, F2>>::REQUIRES_EOP,
    )?;
    Ok(frame_rotation_with::<F1, F2, _>(
        jd,
        &checked.with_model::<Ctx::Nut>(),
    ))
}

/// Computes the rotation matrix from frame `F1` to frame `F2` with an
/// explicit compile-time nutation model.
#[inline]
pub fn frame_rotation_as<F1, F2, Nut, Eph, Eop>(
    jd: JulianDate,
    ctx: &AstroContext<Eph, Eop>,
) -> Rotation3
where
    Nut: NutationModel,
    Eop: EopProvider,
    (): FrameRotationProvider<F1, F2>,
{
    <() as FrameRotationProvider<F1, F2>>::rotation::<Eph, Eop, Nut>(jd, ctx)
}

#[cfg(test)]
mod tests;
