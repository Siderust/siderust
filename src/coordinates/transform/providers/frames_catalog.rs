// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Frame-rotation providers for **catalog coordinate systems**.
//!
//! - **Galactic ↔ ICRS**: constant rotation matrix from the IAU 1958
//!   Galactic pole direction (l_NCP, b_NCP).
//! - **FK4 B1950 ↔ ICRS**: the classical FK4→FK5 rotation combined with
//!   the ICRS↔J2000 frame bias.
//!
//! Both frames are epoch-independent (constant rotation).

use super::*;
use crate::coordinates::transform::frames::{bias, galactic};

impl FrameRotationProvider<Galactic, ICRS> for () {
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        _jd: JulianDate,
        _ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        galactic::galactic_to_icrs()
    }
}

impl FrameRotationProvider<ICRS, Galactic> for () {
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        _jd: JulianDate,
        _ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        galactic::icrs_to_galactic()
    }
}

impl_via_icrs_bidirectional!(Galactic, EquatorialMeanJ2000);
impl_via_icrs_bidirectional!(Galactic, EclipticMeanJ2000);

const FK4_TO_FK5: [[f64; 3]; 3] = [
    [
        0.999_925_679_495_687_7,
        -0.011_181_483_220_466_2,
        -0.004_859_003_815_359_2,
    ],
    [
        0.011_181_483_239_171_7,
        0.999_937_484_893_313_5,
        -0.000_027_162_594_714_2,
    ],
    [
        0.004_859_003_772_314_3,
        -0.000_027_170_293_744_0,
        0.999_988_194_602_374_2,
    ],
];

fn fk4_to_fk5() -> Rotation3 {
    static ROTATION: spin::Once<Rotation3> = spin::Once::new();
    *ROTATION
        .call_once(|| Rotation3::try_from_matrix(FK4_TO_FK5).expect("valid FK4 to FK5 rotation"))
}

impl FrameRotationProvider<FK4B1950, ICRS> for () {
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        _jd: JulianDate,
        _ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        bias::frame_bias_j2000_to_icrs() * fk4_to_fk5()
    }
}

impl FrameRotationProvider<ICRS, FK4B1950> for () {
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        _jd: JulianDate,
        _ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        fk4_to_fk5().inverse() * bias::frame_bias_icrs_to_j2000()
    }
}

impl FrameRotationProvider<FK4B1950, EquatorialMeanJ2000> for () {
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        _jd: JulianDate,
        _ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        fk4_to_fk5()
    }
}

impl FrameRotationProvider<EquatorialMeanJ2000, FK4B1950> for () {
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        inverse_rotation::<EquatorialMeanJ2000, FK4B1950, Eph, Eop, Nut>(jd, ctx)
    }
}
