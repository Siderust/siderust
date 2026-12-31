// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Explicit frame changes of trajectories and states.

use core::marker::PhantomData;

use affn::{ReferenceFrame, Rotation3};
use principia::DynamicsState;

use super::{
    BoundedTrajectory, EventSide, FiniteTrajectory, GeocentricTrajectory, InstantaneousTrajectory,
    OrbitMotionBounds, PiecewiseTrajectory, StateTrajectory, Validity,
};
use crate::coordinates::cartesian::{Position, Velocity};
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::{
    EclipticMeanJ2000, EquatorialMeanJ2000, EquatorialMeanOfDate, EquatorialTrueOfDate, EME2000,
    GCRS, ICRF, ICRS, TEME,
};
use crate::coordinates::transform::providers::{frame_rotation_with, FrameRotationProvider};
use crate::coordinates::transform::TransformContext;
use crate::qtty::unit::Kilometer;
use crate::qtty::KmPerSecond;
use crate::time::{Time, JD, TT};
use alloc::vec::Vec;

mod sealed {
    pub trait Sealed {}
}

/// Celestial frame whose axes are fixed or drift only with precession and
/// nutation.
///
/// Precession (7.7e-12 rad/s) and the main nutation terms stay below
/// 2e-11 rad/s together. Rotating a velocity with the instantaneous rotation
/// alone therefore neglects less than 0.2 mm/s at LEO and less than 1 mm/s at
/// geostationary radius. Earth-fixed and intermediate frames
/// rotate daily, need a transport term and are deliberately excluded:
///
/// ```compile_fail,E0277
/// use siderust::coordinates::frames::ECEF;
/// use siderust::trajectory::QuasiInertialFrame;
///
/// fn quasi_inertial<F: QuasiInertialFrame>() {}
/// quasi_inertial::<ECEF>();
/// ```
///
/// The trait is sealed because the bound above is a property of each frame.
pub trait QuasiInertialFrame: ReferenceFrame + sealed::Sealed {}

macro_rules! quasi_inertial {
    ($($frame:ty),+ $(,)?) => {$(
        impl sealed::Sealed for $frame {}
        impl QuasiInertialFrame for $frame {}
    )+};
}

quasi_inertial!(
    ICRS,
    ICRF,
    GCRS,
    EME2000,
    EquatorialMeanJ2000,
    EclipticMeanJ2000,
    EquatorialMeanOfDate,
    EquatorialTrueOfDate,
    TEME,
);

/// View of a trajectory in another quasi-inertial frame.
///
/// The rotation is evaluated at each epoch with the precession-nutation model
/// of the context. Rotations between these frames do not use Earth
/// orientation parameters. The provider's capabilities are preserved, so an
/// SGP4 trajectory seen in ICRS is still not an
/// [`InstantaneousTrajectory`].
///
/// ```
/// use siderust::astro::{eop::NullEop, sgp4::TlePropagator};
/// use siderust::coordinates::frames::ICRS;
/// use siderust::coordinates::transform::{context::DefaultEphemeris, AstroContext};
/// use siderust::formats::tle::parse_3le;
/// use siderust::time::TT;
/// use siderust::trajectory::{InFrame, StateTrajectory};
///
/// let tle = parse_3le(
///     "ISS (ZARYA)",
///     "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
///     "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
/// ).unwrap();
/// let context = AstroContext::<DefaultEphemeris, NullEop>::from_eop(NullEop);
/// let iss = InFrame::<ICRS, _, _>::new(TlePropagator::from_tle(&tle).unwrap(), &context);
/// let state = iss.state_at(tle.epoch.to::<TT>().into()).unwrap();
/// assert!((6_600.0..6_900.0).contains(&state.position_norm()));
/// ```
#[derive(Debug)]
pub struct InFrame<'a, F, T, Ctx> {
    trajectory: T,
    context: &'a Ctx,
    frame: PhantomData<F>,
}

impl<'a, F, T, Ctx> InFrame<'a, F, T, Ctx>
where
    F: QuasiInertialFrame,
    T: GeocentricTrajectory<Frame: QuasiInertialFrame>,
    Ctx: TransformContext,
    (): FrameRotationProvider<T::Frame, F>,
{
    /// Express `trajectory` in frame `F` using the model of `context`.
    #[must_use]
    pub const fn new(trajectory: T, context: &'a Ctx) -> Self {
        Self {
            trajectory,
            context,
            frame: PhantomData,
        }
    }

    fn rotation(&self, epoch: Time<TT>) -> Rotation3 {
        frame_rotation_with::<T::Frame, F, _>(epoch.to::<JD>(), self.context)
    }
}

impl<F, T, Ctx> InFrame<'_, F, T, Ctx> {
    /// Trajectory in its native frame.
    #[must_use]
    pub const fn get_ref(&self) -> &T {
        &self.trajectory
    }
}

fn rotate_state<A: ReferenceFrame, B: ReferenceFrame>(
    rotation: Rotation3,
    state: &DynamicsState<TT, Geocentric, A>,
) -> DynamicsState<TT, Geocentric, B> {
    let [vx, vy, vz] = rotation
        * [
            state.velocity.x().value(),
            state.velocity.y().value(),
            state.velocity.z().value(),
        ];
    DynamicsState::new(
        state.epoch,
        rotate_position(rotation, &state.position),
        Velocity::<B, KmPerSecond>::new(vx, vy, vz),
    )
}

fn rotate_position<A: ReferenceFrame, B: ReferenceFrame>(
    rotation: Rotation3,
    position: &Position<Geocentric, A, Kilometer>,
) -> Position<Geocentric, B, Kilometer> {
    let [x, y, z] = rotation
        * [
            position.x().value(),
            position.y().value(),
            position.z().value(),
        ];
    Position::new(x, y, z)
}

impl<F, T, Ctx> GeocentricTrajectory for InFrame<'_, F, T, Ctx>
where
    F: QuasiInertialFrame,
    T: GeocentricTrajectory<Frame: QuasiInertialFrame>,
    Ctx: TransformContext,
    (): FrameRotationProvider<T::Frame, F>,
{
    type Frame = F;
    type Error = T::Error;

    fn position_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, F, Kilometer>, Self::Error> {
        let native = self.trajectory.position_at(epoch)?;
        Ok(rotate_position(self.rotation(epoch), &native))
    }
}

impl<F, T, Ctx> StateTrajectory for InFrame<'_, F, T, Ctx>
where
    F: QuasiInertialFrame,
    T: StateTrajectory<Frame: QuasiInertialFrame>,
    Ctx: TransformContext,
    (): FrameRotationProvider<T::Frame, F>,
{
    fn state_at(&self, epoch: Time<TT>) -> Result<DynamicsState<TT, Geocentric, F>, Self::Error> {
        let native = self.trajectory.state_at(epoch)?;
        Ok(rotate_state(self.rotation(epoch), &native))
    }
}

impl<F, T, Ctx> BoundedTrajectory for InFrame<'_, F, T, Ctx>
where
    F: QuasiInertialFrame,
    T: BoundedTrajectory<Frame: QuasiInertialFrame>,
    Ctx: TransformContext,
    (): FrameRotationProvider<T::Frame, F>,
{
    fn motion_bounds(&self) -> OrbitMotionBounds {
        self.trajectory.motion_bounds()
    }
}

impl<F, T, Ctx> FiniteTrajectory for InFrame<'_, F, T, Ctx>
where
    F: QuasiInertialFrame,
    T: FiniteTrajectory<Frame: QuasiInertialFrame>,
    Ctx: TransformContext,
    (): FrameRotationProvider<T::Frame, F>,
{
    fn validity(&self) -> Validity<TT> {
        self.trajectory.validity()
    }
}

impl<F, T, Ctx> PiecewiseTrajectory for InFrame<'_, F, T, Ctx>
where
    F: QuasiInertialFrame,
    T: PiecewiseTrajectory<Frame: QuasiInertialFrame>,
    Ctx: TransformContext,
    (): FrameRotationProvider<T::Frame, F>,
{
    fn boundaries(&self) -> Vec<Time<TT>> {
        self.trajectory.boundaries()
    }

    fn state_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<DynamicsState<TT, Geocentric, F>, Self::Error> {
        let native = self.trajectory.state_on(epoch, side)?;
        Ok(rotate_state(self.rotation(epoch), &native))
    }
}

impl<F, T, Ctx> InstantaneousTrajectory for InFrame<'_, F, T, Ctx>
where
    F: QuasiInertialFrame,
    T: InstantaneousTrajectory<Frame: QuasiInertialFrame>,
    Ctx: TransformContext,
    (): FrameRotationProvider<T::Frame, F>,
{
}

/// Relabel a geocentric GCRS state with ICRS axes.
///
/// This is a **directional alignment**, not a change of reference system. By
/// definition the GCRS axes are kinematically non-rotating with respect to
/// the BCRS and share the ICRS orientation, so components are copied. The
/// origin remains the geocenter. The function applies
///
/// - no frame bias: that relates mean J2000 axes to GCRS, not GCRS to ICRS;
/// - no translation to the barycenter;
/// - no relativistic rescaling between geocentric and barycentric coordinate
///   lengths and times (relative size about 1.5e-8), and no geodesic
///   precession, which matter only when TCB/TCG coordinates are compared.
///
/// It is the same alignment that siderust's `GCRS → ICRS` frame rotation
/// uses. The inverse is [`icrs_to_gcrs_axes`].
///
/// Reference: IAU 2000 Resolution B1.3; IERS Conventions (2010), §5.1 and §10.1.
#[must_use]
pub fn gcrs_to_icrs_axes(
    state: &DynamicsState<TT, Geocentric, GCRS>,
) -> DynamicsState<TT, Geocentric, ICRS> {
    relabel(state)
}

/// Relabel a geocentric state on ICRS axes as GCRS.
///
/// Exact inverse of [`gcrs_to_icrs_axes`], with the same limits.
#[must_use]
pub fn icrs_to_gcrs_axes(
    state: &DynamicsState<TT, Geocentric, ICRS>,
) -> DynamicsState<TT, Geocentric, GCRS> {
    relabel(state)
}

fn relabel<A: ReferenceFrame, B: ReferenceFrame>(
    state: &DynamicsState<TT, Geocentric, A>,
) -> DynamicsState<TT, Geocentric, B> {
    DynamicsState::new(
        state.epoch,
        Position::new(state.position.x(), state.position.y(), state.position.z()),
        Velocity::new(state.velocity.x(), state.velocity.y(), state.velocity.z()),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astro::eop::NullEop;
    use crate::coordinates::transform::{context::DefaultEphemeris, AstroContext};

    fn state() -> DynamicsState<TT, Geocentric, GCRS> {
        DynamicsState::new(
            Time::<TT>::new(8.0e8),
            Position::new(6_524.834, 6_862.875, 6_448.296),
            Velocity::new(4.901_327, 5.533_756, -1.976_341),
        )
    }

    #[test]
    fn alignment_is_lossless_and_matches_the_frame_provider() {
        let gcrs = state();
        let icrs = gcrs_to_icrs_axes(&gcrs);
        assert_eq!(icrs_to_gcrs_axes(&icrs), gcrs);

        let context = AstroContext::<DefaultEphemeris, NullEop>::from_eop(NullEop);
        let rotated = InFrame::<ICRS, _, _>::new(gcrs, &context)
            .state_at(gcrs.epoch)
            .unwrap();
        assert_eq!(rotated, icrs);
    }

    #[test]
    fn neglected_axis_drift_stays_below_the_documented_bound() {
        // Finite-difference the TEME -> ICRS rotation applied to a fixed
        // geostationary-radius vector: this is the transport term that
        // `InFrame` neglects in the velocity.
        let context = AstroContext::<DefaultEphemeris, NullEop>::from_eop(NullEop);
        let dt = 3_600.0;
        for days in [0.0, 9.0, 45.0, 170.0, 3_000.0] {
            let epoch = Time::<TT>::new(8.0e8 + days * 86_400.0);
            let later = epoch + crate::qtty::Seconds::new(dt);
            for vector in [[42_164.0, 0.0, 0.0], [0.0, 0.0, 42_164.0]] {
                let a = frame_rotation_with::<TEME, ICRS, _>(epoch.to::<JD>(), &context) * vector;
                let b = frame_rotation_with::<TEME, ICRS, _>(later.to::<JD>(), &context) * vector;
                let shift = (0..3).map(|i| (b[i] - a[i]).powi(2)).sum::<f64>().sqrt();
                assert!(shift / dt < 5.0e-7, "drift {} km/s", shift / dt);
            }
        }
    }
}
