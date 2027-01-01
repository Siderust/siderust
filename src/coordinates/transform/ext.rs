// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Coordinate Extension Traits
//!
//! This module provides extension traits that add ergonomic transformation
//! methods to `affn` coordinate types. These traits enable method-chaining
//! style transformations with compile-time type safety.
//!
//! ## Design
//!
//! The default API uses IAU models with no context argument required:
//!
//! - `to_frame::<F2>(jd_tt)`, Rotate to a new reference frame.
//! - `to::<C2, F2>(jd_tt)`, Combined center and frame transformation.
//!
//! Center-only transforms are exposed on the [`TransformCenter`] trait:
//!
//! - `pos.to_center(params, jd)`, Shift to a new reference center (all variants).
//! - `pos.to_center_with(params, jd, &ctx)`, Same with a custom context.
//!
//! For expert overrides, a `_with` suffix variant accepts any
//! [`crate::coordinates::transform::context::TransformContext`]:
//!
//! - `to_frame_with::<F2>(jd_tt, &ctx)`, Frame rotation with custom context.
//! - `try_to_with::<C2, F2, _>(&jd_tt, &ctx)`, Combined transform with
//!   checked provider evaluation.
//! - `to_with::<C2, F2, _>(&jd_tt, &ctx)`, Combined transform with a static
//!   ephemeris and the provider's infallible EOP policy.
//!
//! A plain [`AstroContext`] uses the default IAU 2006A model. To bind another
//! model at compile time, derive a [`ModelContext`](crate::coordinates::transform::context::ModelContext)
//! with [`AstroContext::with_model`](crate::coordinates::transform::context::AstroContext::with_model):
//!
//! ```rust,ignore
//! use siderust::astro::nutation::Iau2000B;
//!
//! let ctx = AstroContext::new();
//! let low_cost = ctx.with_model::<Iau2000B>();
//! let dir = dir.to_frame_with::<EclipticMeanJ2000>(&jd, &low_cost);
//! ```
//!
//! Alternatively, wrap a coordinate with a custom context using
//! [`WithEngine`] and use the same method names:
//!
//! ```rust,ignore
//! coord.using(&engine).to_frame::<F2>(&jd);
//! ```
//!
//! ## Transformation Order
//!
//! For combined transformations (`to`), the order is:
//! 1. **Center first** (in source frame): Translate the position.
//! 2. **Then frame**: Rotate to the target frame.
//!
//! This order is chosen because:
//! - Center shifts depend on body positions which are frame-dependent.
//! - Shifting in the source frame before rotating is more intuitive.
//!
//! ## Example
//!
//! ```rust
//! use siderust::coordinates::transform::ext::PositionAstroExt;
//! use siderust::coordinates::cartesian::Position;
//! use siderust::coordinates::centers::{Barycentric, Geocentric};
//! use siderust::coordinates::frames::{EclipticMeanJ2000, ICRS};
//! use siderust::time::JulianDate;
//! use siderust::qtty::AstronomicalUnit;
//!
//! let pos = Position::<Barycentric, EclipticMeanJ2000, AstronomicalUnit>::new(1.0, 0.5, 0.2);
//! let jd = siderust::J2000;
//!
//! // Transform to Geocentric ICRS, no context needed
//! let geo_icrs: Position<Geocentric, ICRS, AstronomicalUnit> = pos.to(&jd);
//! ```

use crate::coordinates::cartesian::{Direction, Position, Vector};
use crate::coordinates::centers::{Geodetic, ReferenceCenter};
use crate::coordinates::frames::{EquatorialTrueOfDate, Horizontal, ReferenceFrame, ECEF};
use crate::coordinates::spherical;
use crate::coordinates::transform::centers::{apply_center_shift, TransformCenter};
use crate::coordinates::transform::context::{
    AstroContext, DefaultEop, DefaultEphemeris, TransformContext,
};
use crate::coordinates::transform::horizontal::FromHorizontal;
use crate::coordinates::transform::providers::{
    checked_context, frame_rotation_with, try_frame_rotation_with, CenterShiftError,
    CenterShiftProvider, FrameRotationError, FrameRotationProvider,
};
use crate::qtty::{LengthUnit, Unit};
#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar};
use crate::time::JulianDate;
use affn::Rotation3;

// =============================================================================
// DirectionAstroExt - Extension trait for Direction<F>
// =============================================================================

/// Extension trait for `Direction<F>` providing frame transformations.
///
/// Directions are unit vectors (translation-invariant), so only frame
/// rotations apply. Center transformations are not meaningful for directions.
pub trait DirectionAstroExt<F: ReferenceFrame> {
    /// Rotates this direction to a new reference frame using IAU defaults.
    ///
    /// # Type Parameters
    ///
    /// - `F2`: The target reference frame.
    ///
    /// # Arguments
    ///
    /// - `jd`: The Julian Date (TT) for time-dependent rotations.
    fn to_frame<F2: ReferenceFrame>(&self, jd: &JulianDate) -> Direction<F2>
    where
        (): FrameRotationProvider<F, F2>;

    /// Rotates this direction to a new reference frame with a custom context.
    fn to_frame_with<F2: ReferenceFrame, Ctx>(&self, jd: &JulianDate, ctx: &Ctx) -> Direction<F2>
    where
        Ctx: TransformContext,
        (): FrameRotationProvider<F, F2>;

    /// Converts this direction to ecliptic-of-date coordinates (convenience).
    ///
    /// Available for ICRS and GCRS directions via the provider system.
    fn to_ecliptic_of_date(
        &self,
        jd_tt: &JulianDate,
    ) -> Direction<crate::coordinates::frames::EclipticTrueOfDate>
    where
        Self: crate::coordinates::transform::ecliptic_of_date::ToEclipticTrueOfDate,
    {
        crate::coordinates::transform::ecliptic_of_date::ToEclipticTrueOfDate::to_ecliptic_of_date(
            self, jd_tt,
        )
    }

    /// Converts this direction using the legacy equinox-based sidereal model.
    ///
    /// The default EOP provider supplies DUT1. Use
    /// [`horizontal::project_direction_with`](super::horizontal::project_direction_with)
    /// for the full terrestrial orientation.
    fn to_horizontal(&self, jd_tt: &JulianDate, site: &Geodetic<ECEF>) -> Direction<Horizontal>
    where
        Self: crate::coordinates::transform::horizontal::ToHorizontal,
    {
        let ctx: AstroContext<DefaultEphemeris, DefaultEop> = AstroContext::default();
        let eop = ctx.eop_at_tt(*jd_tt);
        let jd_ut1 = crate::astro::earth_rotation::jd_ut1_from_tt_eop(*jd_tt, &eop);
        crate::coordinates::transform::horizontal::ToHorizontal::to_horizontal(
            self, &jd_ut1, jd_tt, site,
        )
    }

    /// Converts this direction to horizontal coordinates with explicit UT1+TT.
    ///
    /// Use this when you have a precise UT1 value (e.g. from IERS EOP).
    fn to_horizontal_precise(
        &self,
        jd_tt: &JulianDate,
        jd_ut1: &tempoch::JulianDate<tempoch::UT1>,
        site: &Geodetic<ECEF>,
    ) -> Direction<Horizontal>
    where
        Self: crate::coordinates::transform::horizontal::ToHorizontal,
    {
        crate::coordinates::transform::horizontal::ToHorizontal::to_horizontal(
            self, jd_ut1, jd_tt, site,
        )
    }

    /// Reverses the legacy equinox-based sidereal projection.
    ///
    /// The default EOP provider supplies DUT1. Use
    /// [`horizontal::unproject_direction_with`](super::horizontal::unproject_direction_with)
    /// to reverse the context-aware projection.
    fn to_equatorial(
        &self,
        jd_tt: &JulianDate,
        site: &Geodetic<ECEF>,
    ) -> Direction<EquatorialTrueOfDate>
    where
        Self: FromHorizontal,
    {
        let ctx: AstroContext<DefaultEphemeris, DefaultEop> = AstroContext::default();
        let eop = ctx.eop_at_tt(*jd_tt);
        let jd_ut1 = crate::astro::earth_rotation::jd_ut1_from_tt_eop(*jd_tt, &eop);
        FromHorizontal::to_equatorial(self, &jd_ut1, jd_tt, site)
    }

    /// Converts this horizontal direction to equatorial (true of date) with explicit UT1+TT.
    fn to_equatorial_precise(
        &self,
        jd_tt: &JulianDate,
        jd_ut1: &tempoch::JulianDate<tempoch::UT1>,
        site: &Geodetic<ECEF>,
    ) -> Direction<EquatorialTrueOfDate>
    where
        Self: FromHorizontal,
    {
        FromHorizontal::to_equatorial(self, jd_ut1, jd_tt, site)
    }
}

impl<F: ReferenceFrame> DirectionAstroExt<F> for Direction<F> {
    fn to_frame<F2: ReferenceFrame>(&self, jd: &JulianDate) -> Direction<F2>
    where
        (): FrameRotationProvider<F, F2>,
    {
        let ctx: AstroContext = AstroContext::default();
        self.to_frame_with(jd, &ctx)
    }

    fn to_frame_with<F2: ReferenceFrame, Ctx>(&self, jd: &JulianDate, ctx: &Ctx) -> Direction<F2>
    where
        Ctx: TransformContext,
        (): FrameRotationProvider<F, F2>,
    {
        let rot: Rotation3 = frame_rotation_with::<F, F2, Ctx>(*jd, ctx);
        (rot * self).relabel_frame_unchecked()
    }
}

// =============================================================================
// SphericalDirectionAstroExt - Extension trait for spherical::Direction<F>
// =============================================================================

/// Extension trait for `spherical::Direction<F>` providing time-dependent
/// frame transformations via the provider system.
///
/// This is the spherical counterpart of [`DirectionAstroExt`]. Internally,
/// it converts to a cartesian [`Direction`], applies the rotation, and converts
/// back.
pub trait SphericalDirectionAstroExt<F: ReferenceFrame> {
    /// Rotates this spherical direction to a new reference frame (IAU defaults).
    fn to_frame<F2: ReferenceFrame>(&self, jd: &JulianDate) -> spherical::Direction<F2>
    where
        (): FrameRotationProvider<F, F2>;

    /// Rotates this spherical direction to a new reference frame with custom context.
    fn to_frame_with<F2: ReferenceFrame, Ctx>(
        &self,
        jd: &JulianDate,
        ctx: &Ctx,
    ) -> spherical::Direction<F2>
    where
        Ctx: TransformContext,
        (): FrameRotationProvider<F, F2>;

    /// Converts this spherical direction to horizontal coordinates using TT only.
    fn to_horizontal(
        &self,
        jd_tt: &JulianDate,
        site: &Geodetic<ECEF>,
    ) -> spherical::Direction<Horizontal>
    where
        Direction<F>: crate::coordinates::transform::horizontal::ToHorizontal;

    /// Converts this spherical direction to horizontal coordinates with explicit UT1+TT.
    fn to_horizontal_precise(
        &self,
        jd_tt: &JulianDate,
        jd_ut1: &tempoch::JulianDate<tempoch::UT1>,
        site: &Geodetic<ECEF>,
    ) -> spherical::Direction<Horizontal>
    where
        Direction<F>: crate::coordinates::transform::horizontal::ToHorizontal;

    /// Converts this horizontal spherical direction to equatorial (true of date) using TT only.
    fn to_equatorial(
        &self,
        jd_tt: &JulianDate,
        site: &Geodetic<ECEF>,
    ) -> spherical::Direction<EquatorialTrueOfDate>
    where
        Direction<F>: FromHorizontal;

    /// Converts this horizontal spherical direction to equatorial (true of date) with explicit UT1+TT.
    fn to_equatorial_precise(
        &self,
        jd_tt: &JulianDate,
        jd_ut1: &tempoch::JulianDate<tempoch::UT1>,
        site: &Geodetic<ECEF>,
    ) -> spherical::Direction<EquatorialTrueOfDate>
    where
        Direction<F>: FromHorizontal;
}

impl<F: ReferenceFrame> SphericalDirectionAstroExt<F> for spherical::Direction<F> {
    fn to_frame<F2: ReferenceFrame>(&self, jd: &JulianDate) -> spherical::Direction<F2>
    where
        (): FrameRotationProvider<F, F2>,
    {
        let ctx: AstroContext = AstroContext::default();
        self.to_frame_with(jd, &ctx)
    }

    fn to_frame_with<F2: ReferenceFrame, Ctx>(
        &self,
        jd: &JulianDate,
        ctx: &Ctx,
    ) -> spherical::Direction<F2>
    where
        Ctx: TransformContext,
        (): FrameRotationProvider<F, F2>,
    {
        let cart: Direction<F> = self.to_cartesian().expect("finite nonzero direction");
        let cart_f2: Direction<F2> = cart.to_frame_with(jd, ctx);
        spherical::Direction::from_cartesian(&cart_f2)
    }

    fn to_horizontal(
        &self,
        jd_tt: &JulianDate,
        site: &Geodetic<ECEF>,
    ) -> spherical::Direction<Horizontal>
    where
        Direction<F>: crate::coordinates::transform::horizontal::ToHorizontal,
    {
        let cart = self.to_cartesian().expect("valid Cartesian projection");
        let horiz_cart = cart.to_horizontal(jd_tt, site);
        spherical::Direction::from_cartesian(&horiz_cart)
    }

    fn to_horizontal_precise(
        &self,
        jd_tt: &JulianDate,
        jd_ut1: &tempoch::JulianDate<tempoch::UT1>,
        site: &Geodetic<ECEF>,
    ) -> spherical::Direction<Horizontal>
    where
        Direction<F>: crate::coordinates::transform::horizontal::ToHorizontal,
    {
        let cart = self.to_cartesian().expect("valid Cartesian projection");
        let horiz_cart = cart.to_horizontal_precise(jd_tt, jd_ut1, site);
        spherical::Direction::from_cartesian(&horiz_cart)
    }

    fn to_equatorial(
        &self,
        jd_tt: &JulianDate,
        site: &Geodetic<ECEF>,
    ) -> spherical::Direction<EquatorialTrueOfDate>
    where
        Direction<F>: FromHorizontal,
    {
        let cart = self.to_cartesian().expect("valid Cartesian projection");
        let equ_cart = DirectionAstroExt::to_equatorial(&cart, jd_tt, site);
        spherical::Direction::from_cartesian(&equ_cart)
    }

    fn to_equatorial_precise(
        &self,
        jd_tt: &JulianDate,
        jd_ut1: &tempoch::JulianDate<tempoch::UT1>,
        site: &Geodetic<ECEF>,
    ) -> spherical::Direction<EquatorialTrueOfDate>
    where
        Direction<F>: FromHorizontal,
    {
        let cart = self.to_cartesian().expect("valid Cartesian projection");
        let equ_cart = DirectionAstroExt::to_equatorial_precise(&cart, jd_tt, jd_ut1, site);
        spherical::Direction::from_cartesian(&equ_cart)
    }
}

// =============================================================================
// VectorAstroExt - Extension trait for Vector<F, U>
// =============================================================================

/// Extension trait for `Vector<F, U>` providing frame transformations.
///
/// Vectors (displacements, velocities) are free vectors that are
/// translation-invariant. Only frame rotations apply.
pub trait VectorAstroExt<F: ReferenceFrame, U: Unit> {
    /// Rotates this vector to a new reference frame (IAU defaults).
    fn to_frame<F2: ReferenceFrame>(&self, jd: &JulianDate) -> Vector<F2, U>
    where
        (): FrameRotationProvider<F, F2>;

    /// Rotates this vector to a new reference frame with custom context.
    fn to_frame_with<F2: ReferenceFrame, Ctx>(&self, jd: &JulianDate, ctx: &Ctx) -> Vector<F2, U>
    where
        Ctx: TransformContext,
        (): FrameRotationProvider<F, F2>;
}

impl<F: ReferenceFrame, U: Unit> VectorAstroExt<F, U> for Vector<F, U> {
    fn to_frame<F2: ReferenceFrame>(&self, jd: &JulianDate) -> Vector<F2, U>
    where
        (): FrameRotationProvider<F, F2>,
    {
        let ctx: AstroContext = AstroContext::default();
        self.to_frame_with(jd, &ctx)
    }

    fn to_frame_with<F2: ReferenceFrame, Ctx>(&self, jd: &JulianDate, ctx: &Ctx) -> Vector<F2, U>
    where
        Ctx: TransformContext,
        (): FrameRotationProvider<F, F2>,
    {
        let rot: Rotation3 = frame_rotation_with::<F, F2, Ctx>(*jd, ctx);
        let [x, y, z] = rot * [self.x(), self.y(), self.z()];
        Vector::new(x, y, z)
    }
}

// =============================================================================
// PositionAstroExt - Extension trait for Position<C, F, U>
// =============================================================================

/// Extension trait for `Position<C, F, U>` providing frame transformations
/// and combined center+frame transformations.
///
/// Frame rotations preserve the position's center parameters. The combined
/// methods operate on standard centers whose parameters are `()`.
///
/// ```rust
/// use siderust::coordinates::{cartesian::Position, centers::Barycentric,
///     frames::{EclipticMeanJ2000, ICRS}, transform::PositionAstroExt};
/// use siderust::qtty::Au;
///
/// let position = Position::<Barycentric, ICRS, Au>::new(1.0, 0.5, 0.0);
/// let ecliptic = position.to_frame::<EclipticMeanJ2000>(&siderust::J2000);
/// # let _ = ecliptic;
/// ```
///
/// **Center-only transforms** are provided by [`TransformCenter`] (use
/// `pos.to_center(params, jd)`).
///
/// Default methods use IAU models with no context argument.
/// `_with` variants accept an [`AstroContext`] for expert overrides.
pub trait PositionAstroExt<C: ReferenceCenter, F: ReferenceFrame, U: LengthUnit> {
    /// Rotates this position to a new reference frame (IAU defaults).
    fn to_frame<F2: ReferenceFrame>(&self, jd: &JulianDate) -> Position<C, F2, U>
    where
        (): FrameRotationProvider<F, F2>;

    /// Rotates this position to a new reference frame with custom context.
    fn to_frame_with<F2: ReferenceFrame, Ctx>(
        &self,
        jd: &JulianDate,
        ctx: &Ctx,
    ) -> Position<C, F2, U>
    where
        Ctx: TransformContext,
        (): FrameRotationProvider<F, F2>;

    /// Transforms this position to a new center and frame (IAU defaults).
    ///
    /// # Transformation Order
    ///
    /// 1. Center shift (in source frame F): `C → C2`
    /// 2. Frame rotation: `F → F2`
    fn to<C2: ReferenceCenter<Params = ()>, F2: ReferenceFrame>(
        &self,
        jd: &JulianDate,
    ) -> Position<C2, F2, U>
    where
        C: ReferenceCenter<Params = ()>,
        (): CenterShiftProvider<C, C2, F>,
        (): FrameRotationProvider<F, F2>;

    /// Transforms this position with a statically selected ephemeris and
    /// the provider's infallible Earth-orientation policy.
    ///
    /// # Panics
    ///
    /// Panics if the selected ephemeris cannot supply the center shift. Use
    /// [`Self::try_to_with`] to handle runtime data availability and require
    /// validated Earth orientation.
    fn to_with<C2: ReferenceCenter<Params = ()>, F2: ReferenceFrame, Ctx>(
        &self,
        jd: &JulianDate,
        ctx: &Ctx,
    ) -> Position<C2, F2, U>
    where
        Ctx: TransformContext,
        Ctx::Eph: crate::ephemeris::Ephemeris,
        C: ReferenceCenter<Params = ()>,
        (): CenterShiftProvider<C, C2, F>,
        (): FrameRotationProvider<F, F2>;

    /// Rotates position axes with validated Earth orientation where required.
    fn try_to_frame_with<F2: ReferenceFrame, Ctx>(
        &self,
        jd: &JulianDate,
        ctx: &Ctx,
    ) -> Result<Position<C, F2, U>, FrameRotationError>
    where
        Ctx: TransformContext,
        (): FrameRotationProvider<F, F2>;

    /// Shifts the center in the original axes, then rotates the result.
    ///
    /// The two stages share one validated Earth-orientation sample when
    /// either stage requires it. Ephemeris and orientation failures are
    /// returned to the caller.
    fn try_to_with<C2: ReferenceCenter<Params = ()>, F2: ReferenceFrame, Ctx>(
        &self,
        jd: &JulianDate,
        ctx: &Ctx,
    ) -> Result<Position<C2, F2, U>, CenterShiftError>
    where
        Ctx: TransformContext,
        Ctx::Eph: crate::ephemeris::DynEphemeris,
        C: ReferenceCenter<Params = ()>,
        (): CenterShiftProvider<C, C2, F>,
        (): FrameRotationProvider<F, F2>;
}

impl<C, F, U> PositionAstroExt<C, F, U> for Position<C, F, U>
where
    C: ReferenceCenter,
    F: ReferenceFrame,
    U: LengthUnit,
{
    fn to_frame<F2: ReferenceFrame>(&self, jd: &JulianDate) -> Position<C, F2, U>
    where
        (): FrameRotationProvider<F, F2>,
    {
        let ctx: AstroContext = AstroContext::default();
        self.to_frame_with(jd, &ctx)
    }

    fn to_frame_with<F2: ReferenceFrame, Ctx>(
        &self,
        jd: &JulianDate,
        ctx: &Ctx,
    ) -> Position<C, F2, U>
    where
        Ctx: TransformContext,
        (): FrameRotationProvider<F, F2>,
    {
        let rot: Rotation3 = frame_rotation_with::<F, F2, Ctx>(*jd, ctx);
        let [x, y, z] = rot * [self.x(), self.y(), self.z()];
        Position::from_array(self.center_params().clone(), [x, y, z])
    }

    fn to<C2: ReferenceCenter<Params = ()>, F2: ReferenceFrame>(
        &self,
        jd: &JulianDate,
    ) -> Position<C2, F2, U>
    where
        C: ReferenceCenter<Params = ()>,
        (): CenterShiftProvider<C, C2, F>,
        (): FrameRotationProvider<F, F2>,
    {
        let ctx: AstroContext = AstroContext::default();
        self.to_with(jd, &ctx)
    }

    fn to_with<C2: ReferenceCenter<Params = ()>, F2: ReferenceFrame, Ctx>(
        &self,
        jd: &JulianDate,
        ctx: &Ctx,
    ) -> Position<C2, F2, U>
    where
        Ctx: TransformContext,
        Ctx::Eph: crate::ephemeris::Ephemeris,
        C: ReferenceCenter<Params = ()>,
        (): CenterShiftProvider<C, C2, F>,
        (): FrameRotationProvider<F, F2>,
    {
        // Order: center first (in source frame), then rotate
        <Self as TransformCenter<C2, F, U>>::to_center_with(self, (), *jd, ctx)
            .to_frame_with::<F2, Ctx>(jd, ctx)
    }

    fn try_to_frame_with<F2: ReferenceFrame, Ctx>(
        &self,
        jd: &JulianDate,
        ctx: &Ctx,
    ) -> Result<Position<C, F2, U>, FrameRotationError>
    where
        Ctx: TransformContext,
        (): FrameRotationProvider<F, F2>,
    {
        let rot = try_frame_rotation_with::<F, F2, _>(*jd, ctx)?;
        Ok(Position::from_array(
            self.center_params().clone(),
            rot * [self.x(), self.y(), self.z()],
        ))
    }

    fn try_to_with<C2: ReferenceCenter<Params = ()>, F2: ReferenceFrame, Ctx>(
        &self,
        jd: &JulianDate,
        ctx: &Ctx,
    ) -> Result<Position<C2, F2, U>, CenterShiftError>
    where
        Ctx: TransformContext,
        Ctx::Eph: crate::ephemeris::DynEphemeris,
        C: ReferenceCenter<Params = ()>,
        (): CenterShiftProvider<C, C2, F>,
        (): FrameRotationProvider<F, F2>,
    {
        let requires_eop = <() as CenterShiftProvider<C, C2, F>>::REQUIRES_EOP
            || <() as FrameRotationProvider<F, F2>>::REQUIRES_EOP;
        let checked = checked_context(*jd, ctx.astro_context(), requires_eop)?;
        let shift =
            <() as CenterShiftProvider<C, C2, F>>::try_shift_with_eop_policy::<_, _, Ctx::Nut>(
                *jd, &checked,
            )?;
        Ok(apply_center_shift::<_, C2, _, _>(self, shift)
            .to_frame_with(jd, &checked.with_model::<Ctx::Nut>()))
    }
}

// =============================================================================
// WithEngine - Builder for custom context
// =============================================================================

/// A wrapper that pairs a coordinate reference with a custom transform
/// context,
/// enabling `.using(&engine).to_frame::<F2>(&jd)` style calls.
///
/// # Example
///
/// ```rust,ignore
/// let engine = AstroContext::new();
/// let result = direction.using(&engine).to_frame::<EclipticMeanJ2000>(&jd);
/// ```
pub struct WithEngine<'a, T, Ctx> {
    inner: &'a T,
    ctx: &'a Ctx,
}

/// Helper trait to create [`WithEngine`] wrappers.
pub trait UsingEngine: Sized {
    /// Wrap this coordinate with a custom transform context for the next
    /// transformation call.
    fn using<'a, Ctx>(&'a self, engine: &'a Ctx) -> WithEngine<'a, Self, Ctx>
    where
        Ctx: TransformContext,
    {
        WithEngine {
            inner: self,
            ctx: engine,
        }
    }
}

// Blanket impl: every type gets `.using()`
impl<T> UsingEngine for T {}

// --- WithEngine impls for Direction<F> ---

impl<'a, F: ReferenceFrame, Ctx> WithEngine<'a, Direction<F>, Ctx>
where
    Ctx: TransformContext,
{
    /// Rotates this direction to a new reference frame using the wrapped context.
    pub fn to_frame<F2: ReferenceFrame>(&self, jd: &JulianDate) -> Direction<F2>
    where
        (): FrameRotationProvider<F, F2>,
    {
        self.inner.to_frame_with(jd, self.ctx)
    }
}

// --- WithEngine impls for Position<C, F, U> ---

impl<'a, C, F, U, Ctx> WithEngine<'a, Position<C, F, U>, Ctx>
where
    C: ReferenceCenter<Params = ()>,
    Ctx: TransformContext,
    Ctx::Eph: crate::ephemeris::DynEphemeris,
    F: ReferenceFrame,
    U: LengthUnit,
{
    /// Rotates this position to a new reference frame using the wrapped context.
    pub fn to_frame<F2: ReferenceFrame>(&self, jd: &JulianDate) -> Position<C, F2, U>
    where
        (): FrameRotationProvider<F, F2>,
    {
        self.inner.to_frame_with(jd, self.ctx)
    }

    /// Translates using a static ephemeris and the infallible EOP policy.
    ///
    /// Use [`Self::try_to_center`] for checked center translation.
    pub fn to_center<C2: ReferenceCenter<Params = ()>>(&self, jd: &JulianDate) -> Position<C2, F, U>
    where
        Ctx::Eph: crate::ephemeris::Ephemeris,
        (): CenterShiftProvider<C, C2, F>,
    {
        <Position<C, F, U> as TransformCenter<C2, F, U>>::to_center_with(
            self.inner,
            (),
            *jd,
            self.ctx,
        )
    }

    /// Translates using checked ephemeris and Earth-orientation evaluation.
    pub fn try_to_center<C2: ReferenceCenter<Params = ()>>(
        &self,
        jd: &JulianDate,
    ) -> Result<Position<C2, F, U>, CenterShiftError>
    where
        (): CenterShiftProvider<C, C2, F>,
    {
        super::try_to_center_with(self.inner, *jd, self.ctx)
    }

    /// Combined center + frame transform using the wrapped context.
    pub fn to<C2: ReferenceCenter<Params = ()>, F2: ReferenceFrame>(
        &self,
        jd: &JulianDate,
    ) -> Position<C2, F2, U>
    where
        Ctx::Eph: crate::ephemeris::Ephemeris,
        (): CenterShiftProvider<C, C2, F>,
        (): FrameRotationProvider<F, F2>,
    {
        self.inner.to_with(jd, self.ctx)
    }

    /// Combined center and frame transform with checked provider evaluation.
    pub fn try_to<C2: ReferenceCenter<Params = ()>, F2: ReferenceFrame>(
        &self,
        jd: &JulianDate,
    ) -> Result<Position<C2, F2, U>, CenterShiftError>
    where
        (): CenterShiftProvider<C, C2, F>,
        (): FrameRotationProvider<F, F2>,
    {
        self.inner.try_to_with(jd, self.ctx)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordinates::centers::{Barycentric, Geocentric};
    use crate::coordinates::frames::{EclipticMeanJ2000, ICRS};
    use crate::qtty::{AstronomicalUnit, AstronomicalUnits};

    const EPSILON: f64 = 1e-10;
    const AU_EPS: AstronomicalUnits = AstronomicalUnits::new(EPSILON);
    const AU_TIGHT: AstronomicalUnits = AstronomicalUnits::new(1e-15);

    #[test]
    fn test_direction_frame_transform() {
        let dir = Direction::<ICRS>::new(1.0, 0.0, 0.0).unwrap();
        let jd = crate::J2000;

        // ICRS to EclipticMeanJ2000 includes a small frame-bias; don't assume exact axis invariance.
        let dir_ecl: Direction<EclipticMeanJ2000> = dir.to_frame(&jd);

        // Must be finite and length-preserving.
        assert!(dir_ecl.x().is_finite() && dir_ecl.y().is_finite() && dir_ecl.z().is_finite());
        let n0 = (dir.x() * dir.x() + dir.y() * dir.y() + dir.z() * dir.z()).sqrt();
        let n1 =
            (dir_ecl.x() * dir_ecl.x() + dir_ecl.y() * dir_ecl.y() + dir_ecl.z() * dir_ecl.z())
                .sqrt();
        assert!((n0 - n1).abs() < 1e-12);
    }

    #[test]
    fn test_direction_frame_transform_with_ctx() {
        let dir = Direction::<ICRS>::new(1.0, 0.0, 0.0).unwrap();
        let ctx: AstroContext = AstroContext::default();
        let jd = crate::J2000;

        let dir_ecl: Direction<EclipticMeanJ2000> = dir.to_frame_with(&jd, &ctx);
        let dir_ecl_default: Direction<EclipticMeanJ2000> = dir.to_frame(&jd);

        assert!((dir_ecl.x() - dir_ecl_default.x()).abs() < 1e-15);
        assert!((dir_ecl.y() - dir_ecl_default.y()).abs() < 1e-15);
        assert!((dir_ecl.z() - dir_ecl_default.z()).abs() < 1e-15);
    }

    #[test]
    fn test_direction_frame_roundtrip() {
        let dir = Direction::<ICRS>::new(1.0, 2.0, 3.0).unwrap();
        let jd = crate::J2000;

        let dir_ecl: Direction<EclipticMeanJ2000> = dir.to_frame(&jd);
        let dir_back: Direction<ICRS> = dir_ecl.to_frame(&jd);

        assert!((dir_back.x() - dir.x()).abs() < EPSILON);
        assert!((dir_back.y() - dir.y()).abs() < EPSILON);
        assert!((dir_back.z() - dir.z()).abs() < EPSILON);
    }

    #[test]
    fn test_position_frame_transform() {
        let pos = Position::<Barycentric, ICRS, AstronomicalUnit>::new(1.0, 0.0, 0.0);
        let jd = crate::J2000;

        let pos_ecl: Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> = pos.to_frame(&jd);

        assert!(pos_ecl.x().is_finite() && pos_ecl.y().is_finite() && pos_ecl.z().is_finite());

        // Length must be preserved under pure rotation.
        let n0 =
            (pos.x().value().powi(2) + pos.y().value().powi(2) + pos.z().value().powi(2)).sqrt();
        let n1 = (pos_ecl.x().value().powi(2)
            + pos_ecl.y().value().powi(2)
            + pos_ecl.z().value().powi(2))
        .sqrt();
        assert!((n0 - n1).abs() < 1e-12);
    }

    #[test]
    fn test_position_center_transform() {
        let jd = crate::J2000;

        // A point at the Geocentric origin should map to Earth's position in Barycentric
        let geo_origin =
            Position::<Geocentric, EclipticMeanJ2000, AstronomicalUnit>::new(0.0, 0.0, 0.0);
        let bary: Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> =
            geo_origin.to_center(jd);

        // Should be non-zero (Earth is ~1 AU from barycenter)
        let dist = bary.distance();
        assert!(
            dist.value() > 0.9 && dist.value() < 1.1,
            "Earth should be ~1 AU from barycenter, got {}",
            dist
        );
    }

    #[test]
    fn test_position_combined_transform() {
        let jd = crate::J2000;

        let pos = Position::<Barycentric, EclipticMeanJ2000, AstronomicalUnit>::new(1.0, 0.5, 0.2);

        // Combined transform: Barycentric EclipticMeanJ2000 -> Geocentric ICRS
        let result: Position<Geocentric, ICRS, AstronomicalUnit> = pos.to(&jd);

        // Verify it's not the same as the input (transformation happened)
        assert!(
            (result.x() - pos.x()).abs() > AU_EPS
                || (result.y() - pos.y()).abs() > AU_EPS
                || (result.z() - pos.z()).abs() > AU_EPS
        );
    }

    #[test]
    fn test_position_identity_transforms() {
        let jd = crate::J2000;

        let pos = Position::<Barycentric, ICRS, AstronomicalUnit>::new(1.5, 2.5, 3.5);

        // Identity frame transform
        let same_frame: Position<Barycentric, ICRS, AstronomicalUnit> = pos.to_frame(&jd);
        assert!((same_frame.x() - pos.x()).abs() < AU_EPS);
        assert!((same_frame.y() - pos.y()).abs() < AU_EPS);
        assert!((same_frame.z() - pos.z()).abs() < AU_EPS);

        // Identity center transform (via ShiftCenter)
        let same_center: Position<Barycentric, ICRS, AstronomicalUnit> = pos.to_center(jd);
        assert!((same_center.x() - pos.x()).abs() < AU_EPS);
        assert!((same_center.y() - pos.y()).abs() < AU_EPS);
        assert!((same_center.z() - pos.z()).abs() < AU_EPS);
    }

    #[test]
    fn test_using_engine() {
        let dir = Direction::<ICRS>::new(1.0, 0.0, 0.0).unwrap();
        let engine: AstroContext = AstroContext::default();
        let jd = crate::J2000;

        let dir_ecl: Direction<EclipticMeanJ2000> = dir.using(&engine).to_frame(&jd);
        let dir_ecl_direct: Direction<EclipticMeanJ2000> = dir.to_frame(&jd);

        assert!((dir_ecl.x() - dir_ecl_direct.x()).abs() < 1e-15);
        assert!((dir_ecl.y() - dir_ecl_direct.y()).abs() < 1e-15);
        assert!((dir_ecl.z() - dir_ecl_direct.z()).abs() < 1e-15);
    }

    #[test]
    fn test_phantom_model_selection_affects_true_of_date_rotation() {
        use crate::astro::nutation::{Iau2006, Iau2006A};

        let dir = Direction::<ICRS>::new(1.0, 0.0, 0.0).unwrap();
        let jd = crate::time::JulianDate::new(2_458_850.0);
        let ctx: AstroContext<DefaultEphemeris, DefaultEop> = AstroContext::default();

        let with_nutation = dir
            .to_frame_with::<crate::coordinates::frames::EquatorialTrueOfDate, _>(
                &jd,
                &ctx.with_model::<Iau2006A>(),
            );
        let precession_only = dir
            .to_frame_with::<crate::coordinates::frames::EquatorialTrueOfDate, _>(
                &jd,
                &ctx.with_model::<Iau2006>(),
            );

        let delta = ((with_nutation.x() - precession_only.x()).powi(2)
            + (with_nutation.y() - precession_only.y()).powi(2)
            + (with_nutation.z() - precession_only.z()).powi(2))
        .sqrt();

        assert!(
            delta > 1e-9,
            "model presets should produce distinct rotations"
        );
    }

    // =====================================================================
    // SphericalDirectionAstroExt tests
    // =====================================================================

    #[test]
    fn test_spherical_direction_frame_transform() {
        use super::SphericalDirectionAstroExt;
        use crate::coordinates::spherical;
        use crate::qtty::DEG;

        let sph_dir = spherical::Direction::<ICRS>::new(45.0 * DEG, 30.0 * DEG).unwrap();
        let jd = crate::J2000;

        let sph_ecl: spherical::Direction<EclipticMeanJ2000> = sph_dir.to_frame(&jd);

        // Should be finite
        assert!(sph_ecl.azimuth_angle().is_finite());
        assert!(sph_ecl.polar_angle().is_finite());
    }

    #[test]
    fn test_spherical_direction_roundtrip() {
        use super::SphericalDirectionAstroExt;
        use crate::coordinates::spherical;
        use crate::qtty::DEG;

        let sph_dir = spherical::Direction::<ICRS>::new(123.0 * DEG, -45.0 * DEG).unwrap();
        let jd = crate::J2000;

        let sph_ecl: spherical::Direction<EclipticMeanJ2000> = sph_dir.to_frame(&jd);
        let sph_back: spherical::Direction<ICRS> = sph_ecl.to_frame(&jd);

        assert!(
            (sph_back.azimuth_angle() - sph_dir.azimuth_angle())
                .abs()
                .value()
                < 1e-8
        );
        assert!(
            (sph_back.polar_angle() - sph_dir.polar_angle())
                .abs()
                .value()
                < 1e-8
        );
    }

    #[test]
    fn test_spherical_direction_with_ctx() {
        use super::SphericalDirectionAstroExt;
        use crate::coordinates::spherical;
        use crate::qtty::DEG;

        let sph_dir = spherical::Direction::<ICRS>::new(90.0 * DEG, 0.0 * DEG).unwrap();
        let ctx: AstroContext = AstroContext::default();
        let jd = crate::J2000;

        let with_ctx: spherical::Direction<EclipticMeanJ2000> = sph_dir.to_frame_with(&jd, &ctx);
        let without_ctx: spherical::Direction<EclipticMeanJ2000> = sph_dir.to_frame(&jd);

        assert!(
            (with_ctx.azimuth_angle() - without_ctx.azimuth_angle())
                .abs()
                .value()
                < 1e-15
        );
        assert!(
            (with_ctx.polar_angle() - without_ctx.polar_angle())
                .abs()
                .value()
                < 1e-15
        );
    }

    // =====================================================================
    // VectorAstroExt tests
    // =====================================================================

    #[test]
    fn test_vector_frame_transform() {
        use super::VectorAstroExt;

        let vec = Vector::<ICRS, AstronomicalUnit>::new(
            AstronomicalUnits::new(1.0),
            AstronomicalUnits::new(2.0),
            AstronomicalUnits::new(3.0),
        );
        let jd = crate::J2000;

        let vec_ecl: Vector<EclipticMeanJ2000, AstronomicalUnit> = vec.to_frame(&jd);
        assert!(vec_ecl.x().is_finite() && vec_ecl.y().is_finite() && vec_ecl.z().is_finite());

        // Length should be preserved
        let n0 = (vec.x() * vec.x() + vec.y() * vec.y() + vec.z() * vec.z())
            .value()
            .sqrt();
        let n1 =
            (vec_ecl.x() * vec_ecl.x() + vec_ecl.y() * vec_ecl.y() + vec_ecl.z() * vec_ecl.z())
                .value()
                .sqrt();
        assert!((n0 - n1).abs() < 1e-12);
    }

    #[test]
    fn test_vector_frame_roundtrip() {
        use super::VectorAstroExt;

        let vec = Vector::<ICRS, AstronomicalUnit>::new(
            AstronomicalUnits::new(0.5),
            AstronomicalUnits::new(-0.3),
            AstronomicalUnits::new(0.8),
        );
        let jd = crate::J2000;

        let vec_ecl: Vector<EclipticMeanJ2000, AstronomicalUnit> = vec.to_frame(&jd);
        let vec_back: Vector<ICRS, AstronomicalUnit> = vec_ecl.to_frame(&jd);

        assert!((vec_back.x() - vec.x()).abs() < AU_EPS);
        assert!((vec_back.y() - vec.y()).abs() < AU_EPS);
        assert!((vec_back.z() - vec.z()).abs() < AU_EPS);
    }

    #[test]
    fn test_vector_frame_with_ctx() {
        use super::VectorAstroExt;

        let vec = Vector::<ICRS, AstronomicalUnit>::new(
            AstronomicalUnits::new(1.0),
            AstronomicalUnits::new(0.0),
            AstronomicalUnits::new(0.0),
        );
        let ctx: AstroContext = AstroContext::default();
        let jd = crate::J2000;

        let with_ctx: Vector<EclipticMeanJ2000, AstronomicalUnit> = vec.to_frame_with(&jd, &ctx);
        let without_ctx: Vector<EclipticMeanJ2000, AstronomicalUnit> = vec.to_frame(&jd);

        assert!((with_ctx.x() - without_ctx.x()).abs() < AU_TIGHT);
        assert!((with_ctx.y() - without_ctx.y()).abs() < AU_TIGHT);
        assert!((with_ctx.z() - without_ctx.z()).abs() < AU_TIGHT);
    }

    // =====================================================================
    // WithEngine for positions
    // =====================================================================

    #[test]
    fn test_using_engine_position_frame() {
        let pos = Position::<Barycentric, ICRS, AstronomicalUnit>::new(1.0, 0.5, 0.2);
        let engine: AstroContext = AstroContext::default();
        let jd = crate::J2000;

        let via_engine: Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> =
            pos.using(&engine).to_frame(&jd);
        let direct: Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> = pos.to_frame(&jd);

        assert!((via_engine.x() - direct.x()).abs() < AU_TIGHT);
        assert!((via_engine.y() - direct.y()).abs() < AU_TIGHT);
        assert!((via_engine.z() - direct.z()).abs() < AU_TIGHT);
    }

    #[test]
    fn test_using_engine_position_center() {
        let pos = Position::<Geocentric, EclipticMeanJ2000, AstronomicalUnit>::new(0.0, 0.0, 0.0);
        let engine: AstroContext = AstroContext::default();
        let jd = crate::J2000;

        let via_engine: Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> =
            pos.using(&engine).to_center(&jd);
        let direct: Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> = pos.to_center(jd);

        assert!((via_engine.x() - direct.x()).abs() < AU_TIGHT);
        assert!((via_engine.y() - direct.y()).abs() < AU_TIGHT);
        assert!((via_engine.z() - direct.z()).abs() < AU_TIGHT);
    }

    #[test]
    fn test_using_engine_position_combined() {
        let pos = Position::<Barycentric, EclipticMeanJ2000, AstronomicalUnit>::new(1.0, 0.5, 0.2);
        let engine: AstroContext = AstroContext::default();
        let jd = crate::J2000;

        let via_engine: Position<Geocentric, ICRS, AstronomicalUnit> = pos.using(&engine).to(&jd);
        let direct: Position<Geocentric, ICRS, AstronomicalUnit> = pos.to(&jd);

        assert!((via_engine.x() - direct.x()).abs() < AU_TIGHT);
        assert!((via_engine.y() - direct.y()).abs() < AU_TIGHT);
        assert!((via_engine.z() - direct.z()).abs() < AU_TIGHT);
    }

    // =====================================================================
    // Position with_ctx variants
    // =====================================================================

    #[test]
    fn test_position_frame_with_ctx() {
        let pos = Position::<Barycentric, ICRS, AstronomicalUnit>::new(1.0, 2.0, 3.0);
        let ctx: AstroContext = AstroContext::default();
        let jd = crate::J2000;

        let with_ctx: Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> =
            pos.to_frame_with(&jd, &ctx);
        let default_ctx: Position<Barycentric, EclipticMeanJ2000, AstronomicalUnit> =
            pos.to_frame(&jd);

        assert!((with_ctx.x() - default_ctx.x()).abs() < AU_TIGHT);
        assert!((with_ctx.y() - default_ctx.y()).abs() < AU_TIGHT);
        assert!((with_ctx.z() - default_ctx.z()).abs() < AU_TIGHT);
    }

    #[test]
    fn test_position_combined_with_ctx() {
        let pos = Position::<Barycentric, EclipticMeanJ2000, AstronomicalUnit>::new(1.0, 0.5, 0.2);
        let ctx: AstroContext = AstroContext::default();
        let jd = crate::J2000;

        let with_ctx: Position<Geocentric, ICRS, AstronomicalUnit> = pos.to_with(&jd, &ctx);
        let default_ctx: Position<Geocentric, ICRS, AstronomicalUnit> = pos.to(&jd);

        assert!((with_ctx.x() - default_ctx.x()).abs() < AU_TIGHT);
        assert!((with_ctx.y() - default_ctx.y()).abs() < AU_TIGHT);
        assert!((with_ctx.z() - default_ctx.z()).abs() < AU_TIGHT);
    }
}
