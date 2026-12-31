// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Center Transformations
//!
//! This module provides transformations between different astronomical reference centers
//! for **position** types only.
//!
//! ## Mathematical Foundations
//!
//! Center transformations are translations in affine space - they change the origin
//! from which positions are measured. Only affine objects (positions) can undergo
//! center transformations.
//!
//! **Directions and velocities are free vectors and cannot be center-transformed.**
//! Attempting to "change the center" of a direction is mathematically undefined.
//!
//! ## For Observer-Dependent Directions
//!
//! To compute the direction to a target as seen from an observer, use
//! [`line_of_sight`](crate::coordinates::cartesian::line_of_sight) with two positions:
//!
//! ```rust
//! use siderust::coordinates::cartesian::{line_of_sight, Position};
//! use siderust::coordinates::centers::Geocentric;
//! use siderust::coordinates::frames::EquatorialMeanJ2000;
//! use siderust::qtty::*;
//!
//! let observer =
//!     Position::<Geocentric, EquatorialMeanJ2000, AstronomicalUnit>::new(0.0, 0.0, 0.0);
//! let target =
//!     Position::<Geocentric, EquatorialMeanJ2000, AstronomicalUnit>::new(1.0, 1.0, 1.0);
//!
//! let direction = line_of_sight(&observer, &target);
//! ```

pub mod position;

// Re-export expert API for topocentric transforms with custom context.
pub use position::to_topocentric::{to_topocentric_with, to_topocentric_with_ctx};

use crate::astro::eop::EopProvider;
use crate::astro::nutation::NutationModel;
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::*;
use crate::coordinates::frames::ReferenceFrame;
use crate::coordinates::transform::context::{AstroContext, TransformContext};
use crate::coordinates::transform::providers::{CenterShiftError, CenterShiftProvider};
use crate::ephemeris::DynEphemeris;
use crate::qtty::LengthUnit;
use crate::time::JulianDate;

// =============================================================================
// IntoTransformArgs, converts (params, jd) or just jd into the full argument
// =============================================================================

/// Converts a caller-supplied value into the `(params, jd)` pair required by
/// [`TransformCenter::to_center`].
///
/// This allows calling `to_center` with different argument styles:
///
/// | Call site | `args` type | Condition |
/// |---|---|---|
/// | `pos.to_center(jd)` | [`JulianDate`] | `C2::Params = ()` |
/// | `pos.to_center((site, jd))` | `(Geodetic<ECEF>, JulianDate)` | `C2 = Topocentric` |
/// | `pos.to_center((orbit_params, jd))` | `(BodycentricParams, JulianDate)` | `C2 = Bodycentric` |
pub trait IntoTransformArgs<Params> {
    /// Decompose into parameters and Julian date.
    fn into_params_jd(self) -> (Params, JulianDate);
}

/// For standard centers (`Params = ()`): passing just a [`JulianDate`] is enough.
impl IntoTransformArgs<()> for JulianDate {
    #[inline]
    fn into_params_jd(self) -> ((), JulianDate) {
        ((), self)
    }
}

/// For **any** center: passing a `(Params, JulianDate)` tuple always works.
///
/// This is the canonical form for non-trivial parameter types like
/// [`crate::coordinates::centers::BodycentricParams`] or
/// `Geodetic<ECEF>`.
impl<P: Clone> IntoTransformArgs<P> for (P, JulianDate) {
    #[inline]
    fn into_params_jd(self) -> (P, JulianDate) {
        self
    }
}

/// Trait for transforming a [`Position`] to a different reference center.
///
/// This is the **single, canonical API** for all center shifts.
///
/// | Target center | Call site | Notes |
/// |---|---|---|
/// | Barycentric / Heliocentric / Geocentric (identity too) | `pos.to_center(jd)` | Pass only the [`JulianDate`], no `()` |
/// | Bodycentric | `pos.to_center((orbit_params, jd))` | [`crate::coordinates::centers::BodycentricParams`] |
/// | Topocentric | `pos.to_center((site, jd))` | `Geodetic<ECEF>` |
/// | Bodycentric → Geocentric | `bary.to_center(jd)` | Same as standard |
/// | Topocentric → Geocentric | `topo.to_center(jd)` | Same as standard |
///
/// # Type Parameters
///
/// - `C2`: Target reference center.  Its [`ReferenceCenter::Params`] type
///   determines what `args` must be passed.
/// - `F`: Shared reference frame (center shifts are frame-respecting translations).
/// - `U`: Length unit.
pub trait TransformCenter<C2: ReferenceCenter, F: ReferenceFrame, U: LengthUnit> {
    /// Transform to the target center using the default ephemeris / EOP.
    ///
    /// `args` is either a bare [`JulianDate`] (for standard centers whose
    /// `Params = ()`) or a `(params, jd)` tuple for parameterised centers.
    /// See [`IntoTransformArgs`] for all supported forms.
    fn to_center<A: IntoTransformArgs<C2::Params>>(&self, args: A) -> Position<C2, F, U>
    where
        Self: Sized,
    {
        let (params, jd) = args.into_params_jd();
        let ctx: AstroContext = AstroContext::default();
        self.to_center_with(params, jd, &ctx)
    }

    /// Transform to the target center with a custom transform context.
    ///
    /// Use this to override the ephemeris, EOP, or compile-time nutation model.
    /// Standard-center transformations panic on missing capabilities or data.
    /// Use [`try_to_center_with`] for fallible standard-center translations.
    fn to_center_with<Ctx>(
        &self,
        params: C2::Params,
        jd: JulianDate,
        ctx: &Ctx,
    ) -> Position<C2, F, U>
    where
        Ctx: TransformContext,
        Ctx::Eph: DynEphemeris,
        Self: Sized,
    {
        self.to_center_as::<Ctx::Eph, Ctx::Eop, Ctx::Nut>(params, jd, ctx.astro_context())
    }

    /// Transform to the target center with an explicit compile-time nutation model.
    fn to_center_as<Eph: DynEphemeris, Eop: EopProvider, Nut: NutationModel>(
        &self,
        params: C2::Params,
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Position<C2, F, U>;
}

/// Translate a position between centers with `Params = ()`, using the selected
/// context and returning missing-capability or evaluation errors without fallback.
///
/// Preserves the frame and units. A shift expressed in terrestrial axes
/// uses one validated EOP sample at the requested TT epoch.
/// [`TransformCenter::to_center_with`] instead follows the provider's
/// infallible Earth-orientation policy and panics on ephemeris failure.
///
/// ```rust
/// use siderust::coordinates::{
///     cartesian::Position, centers::{Barycentric, Marscentric},
///     frames::EclipticMeanJ2000,
///     transform::{try_to_center_with, AstroContext, CenterShiftError},
/// };
/// use siderust::qtty::AstronomicalUnit;
/// # fn main() -> Result<(), CenterShiftError> {
/// let context: AstroContext = AstroContext::default();
/// let input = Position::<Barycentric, EclipticMeanJ2000, AstronomicalUnit>::new(1., 0., 0.);
/// let mars: Position<Marscentric, EclipticMeanJ2000, AstronomicalUnit> =
///     try_to_center_with(&input, siderust::J2000, &context)?;
/// # Ok(())
/// # }
/// ```
pub fn try_to_center_with<C1, C2, F, U, Ctx>(
    position: &Position<C1, F, U>,
    jd: JulianDate,
    ctx: &Ctx,
) -> Result<Position<C2, F, U>, CenterShiftError>
where
    C1: ReferenceCenter<Params = ()>,
    C2: ReferenceCenter<Params = ()>,
    F: ReferenceFrame,
    U: LengthUnit,
    Ctx: TransformContext,
    Ctx::Eph: DynEphemeris,
    (): CenterShiftProvider<C1, C2, F>,
{
    let shift = <() as CenterShiftProvider<C1, C2, F>>::try_shift::<Ctx::Eph, Ctx::Eop, Ctx::Nut>(
        jd,
        ctx.astro_context(),
    )?;
    Ok(apply_center_shift(position, shift))
}

pub(crate) fn apply_center_shift<C1, C2, F, U>(
    position: &Position<C1, F, U>,
    shift: [crate::qtty::Quantity<crate::qtty::AstronomicalUnit>; 3],
) -> Position<C2, F, U>
where
    C1: ReferenceCenter,
    C2: ReferenceCenter<Params = ()>,
    F: ReferenceFrame,
    U: LengthUnit,
{
    Position::new(
        position.x() + shift[0].to::<U>(),
        position.y() + shift[1].to::<U>(),
        position.z() + shift[2].to::<U>(),
    )
}

// =============================================================================
// Blanket impl for standard (Params = ()) centers via CenterShiftProvider
// =============================================================================

/// Blanket implementation covering all standard-center pairs
/// (Barycentric ↔ Heliocentric ↔ Geocentric, and identity).
///
/// The shift vector is looked up from [`CenterShiftProvider`], which
/// consults the configured ephemeris. No extra concrete per-pair impl is
/// needed; deleting the old `to_barycentric.rs`, `to_geocentric.rs`, and
/// `to_heliocentric.rs` files is intentional.
impl<C1, C2, F, U> TransformCenter<C2, F, U> for Position<C1, F, U>
where
    C1: ReferenceCenter<Params = ()>,
    C2: ReferenceCenter<Params = ()>,
    F: ReferenceFrame,
    U: LengthUnit,
    (): CenterShiftProvider<C1, C2, F>,
{
    fn to_center_as<Eph: DynEphemeris, Eop: EopProvider, Nut: NutationModel>(
        &self,
        _params: (),
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Position<C2, F, U> {
        apply_center_shift(
            self,
            <() as CenterShiftProvider<C1, C2, F>>::shift::<Eph, Eop, Nut>(jd, ctx),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordinates::cartesian;
    use crate::coordinates::transform::context::DefaultEphemeris;
    use crate::coordinates::transform::Transform;
    use crate::ephemeris::Ephemeris;
    use crate::macros::assert_cartesian_eq;
    use crate::qtty::AstronomicalUnit;

    const EPSILON: f64 = 1e-8;

    #[test]
    fn test_position_barycentric_to_geocentric() {
        let earth_bary = <DefaultEphemeris as Ephemeris>::earth_barycentric(crate::J2000);
        let earth_geo: cartesian::position::EclipticMeanJ2000<AstronomicalUnit, Geocentric> =
            earth_bary.transform(crate::J2000);
        let expected_earth_geo =
            cartesian::position::EclipticMeanJ2000::<AstronomicalUnit, Geocentric>::CENTER;
        assert_cartesian_eq!(
            &earth_geo,
            &expected_earth_geo,
            EPSILON,
            "Earth in Geocentric should be at origin. Current: {:?}",
            earth_geo
        );
    }

    #[test]
    fn test_position_heliocentric_to_geocentric() {
        let earth_helio = <DefaultEphemeris as Ephemeris>::earth_heliocentric(crate::J2000);
        let earth_geo: cartesian::position::EclipticMeanJ2000<AstronomicalUnit, Geocentric> =
            earth_helio.transform(crate::J2000);
        let expected =
            cartesian::position::EclipticMeanJ2000::<AstronomicalUnit, Geocentric>::CENTER;
        assert_cartesian_eq!(&earth_geo, &expected, EPSILON);
    }
}
