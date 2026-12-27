// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Geometric altitude and azimuth for fixed mean J2000 sightlines.
//!
//! Each result follows the same rotations as
//! [`SphericalDirectionAstroExt::to_frame_with`](crate::coordinates::transform::SphericalDirectionAstroExt::to_frame_with)
//! to true equator and equinox of date followed by [`super::project_direction_with`].
//! Azimuth runs from north through east. The observer supplies the horizon
//! basis. Direction-only targets have no range or parallax. No proper motion,
//! aberration, light time or refraction is applied. The context selects the
//! nutation and Earth orientation models. No ephemeris lookup is needed.
//!
//! The iterators yield one result per input, including duplicates and errors,
//! in slice order. Use `extend` to reuse a buffer, or process items directly.
//! A failed EOP lookup is never replaced with an approximate rotation.
//! In particular, the default IERS provider requires coverage for each TT
//! epoch. The scalar projection's infallible fallback is not used here.
//! For its angular conventions at zenith and nadir, see [the parent module](super).
//!
//! ```
//! use siderust::astro::eop::NullEop;
//! use siderust::coordinates::{
//!     centers::Geodetic, frames::{ECEF, EquatorialMeanJ2000}, spherical::Direction,
//!     transform::{AstroContext, context::DefaultEphemeris,
//!         horizontal::batch::{at_epoch, over_epochs}},
//! };
//! use siderust::qtty::{DEG, M};
//! use siderust::{J2000, JulianDate};
//!
//! // Explicit demonstration model: UT1 = UTC and zero pole offsets.
//! let ctx = AstroContext::<DefaultEphemeris, NullEop>::default();
//! let site = Geodetic::<ECEF>::new(-17.9 * DEG, 28.8 * DEG, 2300.0 * M);
//! let stars = [45., 93.].map(|ra| Direction::<EquatorialMeanJ2000>::new(ra * DEG, 20. * DEG));
//! let mut out: Vec<_> = at_epoch(&stars, &site, J2000, &ctx).collect();
//! let first = out[0].as_ref().unwrap().az();
//! out.clear();
//! out.extend(over_epochs(&stars[0], &site, &[J2000, JulianDate::new(2451545.25)], &ctx));
//! assert_eq!(out[0].as_ref().unwrap().az(), first);
//! assert_ne!(out[1].as_ref().unwrap().az(), first);
//! ```

use super::{
    frame_rotation_with, project_with_basis, EnuBasis, EquatorialTrueOfDate, Geodetic, Horizontal,
    JulianDate, Rotation3, TransformContext, ECEF,
};
use crate::astro::eop::{EopError, EopProvider, EopValues};
use crate::coordinates::{
    cartesian, frames::EquatorialMeanJ2000, spherical::Direction, transform::AstroContext,
};

/// Failure of one geometric horizon observation.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum ProjectionError {
    /// Non-finite site coordinates or latitude outside ±90 degrees.
    #[error("invalid geodetic observer")]
    InvalidSite,
    /// Non-finite angles or declination outside ±90 degrees.
    #[error("invalid J2000 sightline")]
    InvalidDirection,
    /// Infinite TT epochs cannot specify an observation.
    #[error("non-finite TT epoch")]
    InvalidEpoch,
    /// Earth orientation or time conversion unavailable at this epoch.
    #[error(transparent)]
    EarthOrientation(#[from] EopError),
    /// The selected model produced non-finite data.
    #[error("invalid Earth orientation or frame rotation")]
    InvalidRotation,
}

/// Project many directions at one TT epoch. Rotations are computed once on
/// first use. A shared site or epoch failure is returned at every index.
pub fn at_epoch<'a>(
    targets: &'a [Direction<EquatorialMeanJ2000>],
    site: &Geodetic<ECEF>,
    tt: JulianDate,
    ctx: &'a impl TransformContext,
) -> impl ExactSizeIterator<Item = Result<Direction<Horizontal>, ProjectionError>> + 'a {
    let basis = observer(site);
    let mut rotations = None;
    targets.iter().map(move |target| {
        let basis = basis?;
        let epoch = (*rotations.get_or_insert_with(|| Epoch::prepare(tt, ctx)))?;
        Ok(epoch.project(sightline(target)?, basis))
    })
}

/// Project one fixed direction over TT epochs, sharing the sightline and
/// observer basis. Each epoch uses its own EOP sample, even for repeated
/// times. A malformed site or target fails every item.
pub fn over_epochs<'a>(
    target: &Direction<EquatorialMeanJ2000>,
    site: &Geodetic<ECEF>,
    epochs: &'a [JulianDate],
    ctx: &'a impl TransformContext,
) -> impl ExactSizeIterator<Item = Result<Direction<Horizontal>, ProjectionError>> + 'a {
    let basis = observer(site);
    let ray = sightline(target);
    epochs.iter().map(move |&tt| {
        let basis = basis?;
        let ray = ray?;
        Ok(Epoch::prepare(tt, ctx)?.project(ray, basis))
    })
}

fn observer(site: &Geodetic<ECEF>) -> Result<EnuBasis, ProjectionError> {
    if !site.lon.value().is_finite()
        || !(-90.0..=90.0).contains(&site.lat.value())
        || !site.height.value().is_finite()
    {
        return Err(ProjectionError::InvalidSite);
    }
    Ok(EnuBasis::geodetic(site.lon, site.lat))
}

fn sightline(
    target: &Direction<EquatorialMeanJ2000>,
) -> Result<cartesian::Direction<EquatorialMeanJ2000>, ProjectionError> {
    if !target.azimuth.value().is_finite() || !(-90.0..=90.0).contains(&target.polar.value()) {
        return Err(ProjectionError::InvalidDirection);
    }
    Ok(target.to_cartesian())
}

#[derive(Clone, Copy)]
struct Epoch {
    to_date: Rotation3,
    to_fixed: Rotation3,
}

impl Epoch {
    fn prepare<C: TransformContext>(tt: JulianDate, ctx: &C) -> Result<Self, ProjectionError> {
        // Keep the fallible sample local to this epoch. The Earth rotation
        // chain otherwise queries the infallible provider at each step.
        struct Sample(EopValues);
        impl EopProvider for Sample {
            fn eop_at(&self, _: tempoch::JulianDate<tempoch::UTC>) -> EopValues {
                self.0
            }
        }
        if !tt.raw().value().is_finite() {
            return Err(ProjectionError::InvalidEpoch);
        }
        let utc = tt.try_to::<tempoch::UTC>().map_err(EopError::from)?;
        let eop = ctx.astro_context().try_eop_at(utc)?;
        // Check the civil offset required by jd_ut1_from_tt_eop before
        // entering the infallible frame provider chain.
        crate::time::TimeContext::new()
            .allow_pre_definition_utc()
            .tai_minus_utc(utc)
            .map_err(EopError::from)?;
        if ![
            eop.dut1.value(),
            eop.xp.value(),
            eop.yp.value(),
            eop.dx.value(),
            eop.dy.value(),
        ]
        .into_iter()
        .all(f64::is_finite)
        {
            return Err(ProjectionError::InvalidRotation);
        }
        let context = AstroContext::<C::Eph, _>::from_eop(Sample(eop));
        let model = context.with_model::<C::Nut>();
        let epoch = Self {
            to_date: frame_rotation_with::<EquatorialMeanJ2000, EquatorialTrueOfDate, _>(
                tt, &model,
            ),
            to_fixed: frame_rotation_with::<EquatorialTrueOfDate, ECEF, _>(tt, &model),
        };
        if ![epoch.to_date, epoch.to_fixed]
            .iter()
            .all(|r| r.as_matrix().iter().flatten().all(|x| x.is_finite()))
        {
            return Err(ProjectionError::InvalidRotation);
        }
        Ok(epoch)
    }

    fn project(
        &self,
        ray: cartesian::Direction<EquatorialMeanJ2000>,
        basis: EnuBasis,
    ) -> Direction<Horizontal> {
        let [x, y, z] = self.to_date.apply_array(ray.as_array());
        let of_date = Direction::from_cartesian(&cartesian::Direction::new_unchecked(x, y, z));
        project_with_basis(&of_date, basis, self.to_fixed)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astro::nutation::Iau2000B;
    use crate::coordinates::transform::{
        context::DefaultEphemeris, horizontal::project_direction_with, SphericalDirectionAstroExt,
    };
    use crate::qtty::{Degrees, DEG, M};
    use crate::J2000;
    use core::cell::Cell;

    #[derive(Default)]
    struct Measured(Cell<usize>);

    impl EopProvider for Measured {
        fn try_eop_at(
            &self,
            utc: tempoch::JulianDate<tempoch::UTC>,
        ) -> Result<EopValues, EopError> {
            self.0.set(self.0.get() + 1);
            let jd_utc = utc.try_raw_with(&crate::time::TimeContext::new())?.value();
            if jd_utc < 2451544.0 {
                return Err(EopError::NoData {
                    jd_utc,
                    mjd_utc: jd_utc - 2400000.5,
                });
            }
            Ok(EopValues {
                dut1: crate::qtty::Seconds::new(0.3),
                xp: crate::qtty::Arcseconds::new(0.2),
                dy: crate::qtty::MilliArcseconds::new(-0.15),
                ..Default::default()
            })
        }
        fn eop_at(&self, utc: tempoch::JulianDate<tempoch::UTC>) -> EopValues {
            self.try_eop_at(utc).expect("no fallback in this fixture")
        }
    }

    fn site() -> Geodetic<ECEF> {
        Geodetic::new(-17.9 * DEG, 28.8 * DEG, 2300. * M)
    }

    fn stars() -> [Direction<EquatorialMeanJ2000>; 3] {
        [(359.9, -80.), (0., 90.), (131., 28.)]
            .map(|(ra, dec)| Direction::<EquatorialMeanJ2000>::new(ra * DEG, dec * DEG))
    }

    fn same_angles(actual: Direction<Horizontal>, expected: Direction<Horizontal>) {
        assert_eq!(actual.alt(), expected.alt());
        assert_eq!(actual.az(), expected.az());
    }

    #[test]
    fn both_orders_match_scalar_with_nonzero_eop_and_selected_nutation() {
        let ctx = AstroContext::<DefaultEphemeris, Measured>::default();
        let model = ctx.with_model::<Iau2000B>();
        let epochs = [JulianDate::new(2460310.25), J2000, J2000];
        let stars = stars();
        for tt in epochs {
            let results = at_epoch(&stars, &site(), tt, &model);
            assert_eq!(results.len(), stars.len());
            for (star, result) in stars.iter().zip(results) {
                let of_date = star.to_frame_with::<EquatorialTrueOfDate, _>(&tt, &model);
                let expected = project_direction_with(&of_date, &site(), tt, &model);
                same_angles(result.unwrap(), expected);
            }
        }
        let results = over_epochs(&stars[0], &site(), &epochs, &model);
        assert_eq!(results.len(), epochs.len());
        for (tt, result) in epochs.into_iter().zip(results) {
            let of_date = stars[0].to_frame_with::<EquatorialTrueOfDate, _>(&tt, &model);
            same_angles(
                result.unwrap(),
                project_direction_with(&of_date, &site(), tt, &model),
            );
        }
    }

    #[test]
    fn one_lookup_per_shared_epoch_including_failure() {
        let ctx = AstroContext::<DefaultEphemeris, Measured>::default();
        let stars = stars();
        assert!(at_epoch(&[], &site(), J2000, &ctx).next().is_none());
        assert_eq!(ctx.eop().0.get(), 0);
        assert!(at_epoch(&stars, &site(), J2000, &ctx).all(|x| x.is_ok()));
        assert_eq!(ctx.eop().0.get(), 1);
        let gap = JulianDate::new(2451540.);
        assert!(at_epoch(&stars, &site(), gap, &ctx).all(|x| matches!(
            x,
            Err(ProjectionError::EarthOrientation(EopError::NoData { .. }))
        )));
        assert_eq!(ctx.eop().0.get(), 2);
        let times = [J2000, gap, JulianDate::new(f64::INFINITY), J2000];
        let mut results = over_epochs(&stars[0], &site(), &times, &ctx);
        let first = results.next().unwrap().unwrap();
        assert!(matches!(
            results.next(),
            Some(Err(ProjectionError::EarthOrientation(_)))
        ));
        assert!(matches!(
            results.next(),
            Some(Err(ProjectionError::InvalidEpoch))
        ));
        same_angles(results.next().unwrap().unwrap(), first);
        assert_eq!(ctx.eop().0.get(), 5);
    }

    #[test]
    fn nonfinite_orientation_is_rejected_before_projection() {
        #[derive(Default)]
        struct Invalid;
        impl EopProvider for Invalid {
            fn eop_at(&self, _: tempoch::JulianDate<tempoch::UTC>) -> EopValues {
                EopValues {
                    dut1: crate::qtty::Seconds::new(f64::NAN),
                    ..Default::default()
                }
            }
        }
        let ctx = AstroContext::<DefaultEphemeris, Invalid>::default();
        assert!(at_epoch(&stars(), &site(), J2000, &ctx)
            .all(|item| matches!(item, Err(ProjectionError::InvalidRotation))));
    }

    #[test]
    fn invalid_inputs_do_not_shift_results() {
        let ctx = AstroContext::<DefaultEphemeris, Measured>::default();
        let mut stars = stars();
        stars[1].polar = Degrees::new(f64::NAN);
        let mut results = at_epoch(&stars, &site(), J2000, &ctx);
        assert!(results.next().unwrap().is_ok());
        assert!(matches!(
            results.next(),
            Some(Err(ProjectionError::InvalidDirection))
        ));
        assert!(results.next().unwrap().is_ok());
        let mut invalid = site();
        invalid.lat = Degrees::new(91.);
        assert!(at_epoch(&stars, &invalid, J2000, &ctx)
            .all(|x| matches!(x, Err(ProjectionError::InvalidSite))));
        assert_eq!(ctx.eop().0.get(), 1);
    }
}
