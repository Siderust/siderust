// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Explicit frame changes of trajectories and states.

use core::marker::PhantomData;

use affn::{ReferenceFrame, Rotation3};
use principia::DynamicsState;

use super::{
    BoundedTrajectory, EventSide, FiniteTrajectory, GeocentricTrajectory, OrbitMotionBounds,
    PiecewiseTrajectory, StateTrajectory, Validity,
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
use crate::qtty::{KmPerSecond, Seconds};
use crate::time::{Time, JD, TT};
use alloc::vec::Vec;

mod sealed {
    pub trait Sealed {
        const FIXED_AXES: bool;
    }
}

/// Supported celestial axes for an explicit geocentric trajectory rotation.
///
/// This includes equator/equinox-of-date axes. Use [`NonRotatingFrame`] for
/// equations of motion that omit rotating-frame forces. The sealed set uses
/// Siderust's celestial rotations, which need no Earth orientation data.
pub trait QuasiInertialFrame: ReferenceFrame + sealed::Sealed + 'static {}

/// Celestial axes whose orientation is constant in Siderust's Newtonian
/// geocentric dynamics. The center and time scale are independent of the
/// orientation. External frame owners may implement this trait for fixed
/// axes. An implementation promises that the frame uses no time-dependent
/// basis rotation within the modeled domain.
///
/// ```compile_fail,E0277
/// use siderust::{coordinates::frames::TEME, trajectory::NonRotatingFrame};
/// fn accepts_fixed_axes<F: NonRotatingFrame>() {}
/// accepts_fixed_axes::<TEME>();
/// ```
pub trait NonRotatingFrame: ReferenceFrame {}

macro_rules! celestial_axes {
    ($fixed:literal; $($frame:ty),+ $(,)?) => {$(
        impl sealed::Sealed for $frame {
            const FIXED_AXES: bool = $fixed;
        }
        impl QuasiInertialFrame for $frame {}
    )+};
}

celestial_axes!(true; ICRS, ICRF, GCRS, EME2000, EquatorialMeanJ2000, EclipticMeanJ2000);
celestial_axes!(false; EquatorialMeanOfDate, EquatorialTrueOfDate, TEME);

impl NonRotatingFrame for ICRS {}
impl NonRotatingFrame for ICRF {}
impl NonRotatingFrame for GCRS {}
impl NonRotatingFrame for EME2000 {}
impl NonRotatingFrame for EquatorialMeanJ2000 {}
impl NonRotatingFrame for EclipticMeanJ2000 {}

/// View of a trajectory on different celestial axes with the same geocenter.
///
/// For moving axes the Cartesian state includes the transport term
/// `dR/dt · r`. The rotation derivative is computed from a centered 16 s
/// stencil of the selected precession-nutation model, using elapsed TT
/// seconds. This is a numerical derivative of the model, with the accuracy
/// limited by the model, time representation, and stencil truncation.
/// Fixed-axis transforms use a single rotation and preserve motion bounds.
/// An identity rotation requires no derivative, including in a moving frame.
///
/// This adapter performs an axis rotation. A moving origin would also require
/// its position and velocity. GCRS/ICRS here means directional alignment at
/// the geocenter (see [`gcrs_to_icrs_axes`]).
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
/// let iss = InFrame::<ICRS, _, _, _>::new(TlePropagator::from_tle(&tle).unwrap(), &context);
/// let state = iss.state_at(tle.epoch.to::<TT>().into()).unwrap();
/// assert!((6_600.0..6_900.0).contains(&state.position_norm()));
/// ```
#[derive(Debug)]
pub struct InFrame<'a, F, T, Ctx, A> {
    trajectory: T,
    context: &'a Ctx,
    frame: PhantomData<(A, F)>,
}

impl<'a, F, T, Ctx, A: QuasiInertialFrame> InFrame<'a, F, T, Ctx, A>
where
    F: QuasiInertialFrame,
    Ctx: TransformContext,
    (): FrameRotationProvider<A, F>,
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
        frame_rotation_with::<A, F, _>(epoch.to::<JD>(), self.context)
    }

    fn transform_state(
        &self,
        state: &DynamicsState<TT, Geocentric, A>,
    ) -> DynamicsState<TT, Geocentric, F> {
        let mut rotated = rotate_state(self.rotation(state.epoch), state);
        if (<A as sealed::Sealed>::FIXED_AXES && F::FIXED_AXES)
            || core::any::TypeId::of::<A>() == core::any::TypeId::of::<F>()
        {
            return rotated;
        }

        // Difference the rotation applied to one fixed position, to isolate
        // the frame transport term from the trajectory's native velocity.
        let step = Seconds::new(8.0);
        let before = rotate_position::<_, F>(self.rotation(state.epoch - step), &state.position);
        let after = rotate_position::<_, F>(self.rotation(state.epoch + step), &state.position);
        let displacement = after - before;
        let elapsed = step * 2.0;
        rotated.velocity = rotated.velocity + displacement.div_quantity(elapsed);
        rotated
    }
}

impl<F, T, Ctx, A: QuasiInertialFrame> InFrame<'_, F, T, Ctx, A> {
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

impl<F, T, Ctx, A: QuasiInertialFrame>
    crate::trajectory::Trajectory<Position<Geocentric, F, Kilometer>> for InFrame<'_, F, T, Ctx, A>
where
    F: QuasiInertialFrame,
    T: GeocentricTrajectory<A>,
    Ctx: TransformContext,
    (): FrameRotationProvider<A, F>,
{
    type Error = T::Error;

    fn evaluate(&self, epoch: Time<TT>) -> Result<Position<Geocentric, F, Kilometer>, Self::Error> {
        let native = self.trajectory.position_at(epoch)?;
        Ok(rotate_position(self.rotation(epoch), &native))
    }

    fn sample_boundaries(&self) -> Vec<Time<TT>> {
        self.trajectory.position_discontinuities()
    }

    fn evaluate_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<Position<Geocentric, F, Kilometer>, Self::Error> {
        let native = self.trajectory.position_on(epoch, side)?;
        Ok(rotate_position(self.rotation(epoch), &native))
    }
}

impl<F, T, Ctx, A: QuasiInertialFrame>
    crate::trajectory::Trajectory<DynamicsState<TT, Geocentric, F>> for InFrame<'_, F, T, Ctx, A>
where
    F: QuasiInertialFrame,
    T: StateTrajectory<A>,
    Ctx: TransformContext,
    (): FrameRotationProvider<A, F>,
{
    type Error = T::Error;
    fn evaluate(&self, epoch: Time<TT>) -> Result<DynamicsState<TT, Geocentric, F>, Self::Error> {
        let native = self.trajectory.state_at(epoch)?;
        Ok(self.transform_state(&native))
    }

    fn evaluate_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<DynamicsState<TT, Geocentric, F>, Self::Error> {
        let native = self.trajectory.state_on(epoch, side)?;
        Ok(self.transform_state(&native))
    }

    fn sample_boundaries(&self) -> Vec<Time<TT>> {
        self.trajectory.boundaries()
    }
}

impl<F, T, Ctx, A: QuasiInertialFrame> BoundedTrajectory<F> for InFrame<'_, F, T, Ctx, A>
where
    F: QuasiInertialFrame + NonRotatingFrame,
    T: BoundedTrajectory<A>,
    A: NonRotatingFrame,
    Ctx: TransformContext,
    (): FrameRotationProvider<A, F>,
{
    fn motion_bounds(&self) -> OrbitMotionBounds {
        self.trajectory.motion_bounds()
    }
}

impl<F, T, Ctx, A: QuasiInertialFrame> FiniteTrajectory for InFrame<'_, F, T, Ctx, A>
where
    F: QuasiInertialFrame,
    T: FiniteTrajectory,
    Ctx: TransformContext,
    (): FrameRotationProvider<A, F>,
{
    fn validity(&self) -> Validity<TT> {
        self.trajectory.validity()
    }
}

impl<F, T, Ctx, A: QuasiInertialFrame> PiecewiseTrajectory<DynamicsState<TT, Geocentric, F>>
    for InFrame<'_, F, T, Ctx, A>
where
    F: QuasiInertialFrame,
    T: PiecewiseTrajectory<DynamicsState<TT, Geocentric, A>>,
    Ctx: TransformContext,
    (): FrameRotationProvider<A, F>,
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
/// See [IAU Resolution B2 (2006)](https://iauarchive.eso.org/static/resolutions/IAU2006_Resol2.pdf)
/// and IERS Conventions (2010), §5.1 and §10.1.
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
        let rotated = InFrame::<ICRS, _, _, _>::new(gcrs, &context)
            .state_at(gcrs.epoch)
            .unwrap();
        assert_eq!(rotated, icrs);
    }

    #[test]
    fn rotating_axes_transport_matches_position_derivative() {
        let context = AstroContext::<DefaultEphemeris, NullEop>::from_eop(NullEop);
        let epoch = Time::<TT>::new(8.0e8);
        let native = DynamicsState::<TT, Geocentric, TEME>::new(
            epoch,
            Position::new(42_164.0, 0.0, 0.0),
            Velocity::new(0.0, 0.0, 0.0),
        );
        let transformed = InFrame::<ICRS, _, _, _>::new(native, &context);
        let actual = transformed.state_at(epoch).unwrap().velocity;
        let h = Seconds::new(60.0);
        let before = rotate_position::<_, ICRS>(transformed.rotation(epoch - h), &native.position);
        let after = rotate_position::<_, ICRS>(transformed.rotation(epoch + h), &native.position);
        let derivative = after - before;
        let expected = derivative.div_quantity(h * 2.0);
        assert!(expected.magnitude().value() > 1e-8);
        assert!((actual - expected).magnitude().value() < 5e-11);
    }
}
