// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Center-shift providers for dynamic Sun-Earth Lagrange centers.
//!
//! The N-body solver computes each center using the caller-selected ephemeris.

use super::*;
use crate::ephemeris::lagrange::{solver::solve_sun_earth_lagrange_dyn, SunEarthLagrangePoint};

macro_rules! impl_lagrange_center_shift {
    ($center:ty, $point:expr) => {
        impl<F> CenterShiftProvider<$center, Barycentric, F> for ()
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
                let bary_pos = solve_sun_earth_lagrange_dyn(ctx.ephemeris(), $point, jd)?
                    .position
                    .to_unit::<crate::qtty::AstronomicalUnit>();
                Ok(rotate_shift_from_ecliptic::<_, F, Eph, Eop, Nut>(
                    bary_pos, jd, ctx,
                ))
            }
        }

        impl_reverse_center_shifts!($center);
    };
}

impl_lagrange_center_shift!(SunEarthL1, SunEarthLagrangePoint::L1);
impl_lagrange_center_shift!(SunEarthL2, SunEarthLagrangePoint::L2);
impl_lagrange_center_shift!(SunEarthL3, SunEarthLagrangePoint::L3);
impl_lagrange_center_shift!(SunEarthL4, SunEarthLagrangePoint::L4);
impl_lagrange_center_shift!(SunEarthL5, SunEarthLagrangePoint::L5);
