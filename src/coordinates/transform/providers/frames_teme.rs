// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Frame-rotation provider for **TEME** (True Equator Mean Equinox).
//!
//! TEME is the output frame of SGP4/SDP4 propagators used with TLE data.
//! It shares the true equator of date but uses a simplified equinox
//! definition (the "equation of the equinoxes" shortcut).
//!
//! These providers rotate independent vectors and positions. They do not
//! implement a full coordinate-velocity state conversion: time-dependent frame
//! changes require `v_B = R v_A + Rdot r_A`, and moving origins additionally
//! require origin velocity terms. Neither a vector rotation nor affn's
//! `BlockDiagRotation6` supplies those terms.
//!
//! The rotation chain is:
//!
//! ```text
//! TEME → EquatorialTrueOfDate → (precession/nutation) → ICRS
//! ```
//!
//! The first step is Rz(Δψ cos εA), which removes the approximate
//! equinox offset.

use super::*;
#[cfg(not(feature = "std"))]
use crate::qtty::{Scalar, Transcendental};

impl FrameRotationProvider<TEME, EquatorialTrueOfDate> for () {
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        jd: JulianDate,
        _ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        let nut = Nut::nutation(jd);
        Rotation3::rz(nut.dpsi * nut.mean_obliquity.cos()).expect("finite rotation angles")
    }
}

impl FrameRotationProvider<EquatorialTrueOfDate, TEME> for () {
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        inverse_rotation::<EquatorialTrueOfDate, TEME, Eph, Eop, Nut>(jd, ctx)
    }
}

impl FrameRotationProvider<TEME, ICRS> for () {
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        compose_rotation::<TEME, EquatorialTrueOfDate, ICRS, Eph, Eop, Nut>(jd, ctx)
    }
}

impl FrameRotationProvider<ICRS, TEME> for () {
    const REQUIRES_EOP: bool = false;

    #[inline]
    fn rotation<Eph, Eop: EopProvider, Nut: NutationModel>(
        jd: JulianDate,
        ctx: &AstroContext<Eph, Eop>,
    ) -> Rotation3 {
        inverse_rotation::<ICRS, TEME, Eph, Eop, Nut>(jd, ctx)
    }
}

// GCRS axes are aligned with ICRS, so numerical propagation in GCRS can start
// from an SGP4 state without naming the intermediate frame.
impl_via_icrs_bidirectional!(TEME, GCRSFrame);
