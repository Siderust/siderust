// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Capability traits implemented by trajectory providers.

use alloc::boxed::Box;
use alloc::sync::Arc;
use alloc::vec::Vec;
use core::fmt;

use affn::ReferenceFrame;
use principia::DynamicsState;

use super::{EventSide, OrbitMotionBounds, Segment, Validity};
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::Geocentric;
use crate::qtty::unit::Kilometer;
use crate::time::{Time, TT};

/// Evaluate a physical sample on a continuous time scale.
///
/// The sample type selects the projection. A provider can expose motion,
/// mass and attitude independently, each with its own boundaries. This
/// contract makes no assumption about the origin, coverage or dynamics.
/// Use the specialized traits for geocentric geometry and motion bounds.
pub trait Trajectory<T, S: tempoch::ContinuousScale = TT> {
    /// Evaluation failure, including unsupported epochs.
    type Error: core::error::Error + Send + Sync + 'static;

    /// Evaluate at the provider's documented default side.
    fn evaluate(&self, epoch: Time<S>) -> Result<T, Self::Error>;

    /// Evaluate a one-sided limit. Override for discontinuous samples.
    fn evaluate_on(&self, epoch: Time<S>, _side: EventSide) -> Result<T, Self::Error> {
        self.evaluate(epoch)
    }

    /// Ordered, unique epochs where this sample or its dynamics can change
    /// abruptly. Continuous providers without switches use the default.
    fn sample_boundaries(&self) -> Vec<Time<S>> {
        Vec::new()
    }
}

/// Geocentric position projection in frame F. Implement the corresponding
/// Trajectory directly. Position jumps are independent of velocity resets.
pub trait GeocentricTrajectory<F: ReferenceFrame>:
    Trajectory<Position<Geocentric, F, Kilometer>>
{
    /// Position at the default side.
    fn position_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, F, Kilometer>, Self::Error> {
        self.evaluate(epoch)
    }

    /// One-sided position.
    fn position_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<Position<Geocentric, F, Kilometer>, Self::Error> {
        self.evaluate_on(epoch, side)
    }

    /// Position discontinuities, excluding velocity-only resets.
    fn position_discontinuities(&self) -> Vec<Time<TT>> {
        self.sample_boundaries()
    }
}

impl<F: ReferenceFrame, P: Trajectory<Position<Geocentric, F, Kilometer>> + ?Sized>
    GeocentricTrajectory<F> for P
{
}

/// Geocentric Cartesian motion in F. Velocity is the derivative of position
/// in those axes. Numerical derivatives must document their accuracy.
pub trait StateTrajectory<F: ReferenceFrame>: Trajectory<DynamicsState<TT, Geocentric, F>> {
    /// Motion at the default side.
    fn state_at(&self, epoch: Time<TT>) -> Result<DynamicsState<TT, Geocentric, F>, Self::Error> {
        self.evaluate(epoch)
    }

    /// One-sided motion.
    fn state_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<DynamicsState<TT, Geocentric, F>, Self::Error> {
        self.evaluate_on(epoch, side)
    }

    /// Changes in motion or its governing model.
    fn boundaries(&self) -> Vec<Time<TT>> {
        self.sample_boundaries()
    }
}

impl<F: ReferenceFrame, P: Trajectory<DynamicsState<TT, Geocentric, F>> + ?Sized> StateTrajectory<F>
    for P
{
}

/// Conservative geocentric motion envelope over the evaluation domain.
pub trait BoundedTrajectory<F: ReferenceFrame>: GeocentricTrajectory<F> {
    /// Envelope holding over every supported epoch.
    fn motion_bounds(&self) -> OrbitMotionBounds;
}

/// Closed coverage shared by a provider's samples on this time scale.
pub trait FiniteTrajectory<S: tempoch::ContinuousScale = TT> {
    /// Closed interval in which the provider supports evaluation.
    fn validity(&self) -> Validity<S>;
}

/// Continuous arcs of one sample projection on a closed domain.
pub trait PiecewiseTrajectory<T, S: tempoch::ContinuousScale = TT>:
    Trajectory<T, S> + FiniteTrajectory<S>
{
    /// Split at interior boundaries of this projection. Adjacent arcs share
    /// the boundary epoch and evaluate it from their own interior.
    fn segments(&self) -> Vec<Segment<'_, Self, S>>
    where
        Self: Sized,
    {
        Segment::split::<T>(self)
    }
}

macro_rules! forward_contracts {
    ($($pointer:ty),+ $(,)?) => {$(
        impl<T: ?Sized, Q, S: tempoch::ContinuousScale> Trajectory<Q, S> for $pointer
        where T: Trajectory<Q, S> {
            type Error = T::Error;
            fn evaluate(&self, epoch: Time<S>) -> Result<Q, Self::Error> { (**self).evaluate(epoch) }
            fn evaluate_on(&self, epoch: Time<S>, side: EventSide) -> Result<Q, Self::Error> {
                (**self).evaluate_on(epoch, side)
            }
            fn sample_boundaries(&self) -> Vec<Time<S>> { (**self).sample_boundaries() }
        }

        impl<F: ReferenceFrame, T: BoundedTrajectory<F> + ?Sized> BoundedTrajectory<F> for $pointer {
            fn motion_bounds(&self) -> OrbitMotionBounds { (**self).motion_bounds() }
        }

        impl<T: FiniteTrajectory<S> + ?Sized, S: tempoch::ContinuousScale> FiniteTrajectory<S> for $pointer {
            fn validity(&self) -> Validity<S> { (**self).validity() }
        }

        impl<T: PiecewiseTrajectory<Q, S> + ?Sized, Q, S: tempoch::ContinuousScale> PiecewiseTrajectory<Q, S> for $pointer {}
    )+};
}

forward_contracts!(&T, Box<T>, Arc<T>);

/// A single Cartesian state was evaluated at an epoch it does not cover.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SingleEpochError {
    requested: Time<TT>,
    available: Time<TT>,
}

impl SingleEpochError {
    /// Requested epoch.
    #[must_use]
    pub const fn requested(self) -> Time<TT> {
        self.requested
    }

    /// Only epoch at which the state is defined.
    #[must_use]
    pub const fn available(self) -> Time<TT> {
        self.available
    }
}

impl fmt::Display for SingleEpochError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "a single state at {} cannot be evaluated at {}",
            self.available, self.requested
        )
    }
}

impl core::error::Error for SingleEpochError {}

/// A state is the trajectory of one instant: any other epoch is an error.
impl<F: ReferenceFrame> crate::trajectory::Trajectory<Position<Geocentric, F, Kilometer>>
    for DynamicsState<TT, Geocentric, F>
{
    type Error = SingleEpochError;

    fn evaluate(&self, epoch: Time<TT>) -> Result<Position<Geocentric, F, Kilometer>, Self::Error> {
        Ok(self.state_at(epoch)?.position)
    }
}

impl<F: ReferenceFrame> crate::trajectory::Trajectory<DynamicsState<TT, Geocentric, F>>
    for DynamicsState<TT, Geocentric, F>
{
    type Error = SingleEpochError;
    fn evaluate(&self, epoch: Time<TT>) -> Result<Self, Self::Error> {
        if self.epoch == epoch {
            Ok(*self)
        } else {
            Err(SingleEpochError {
                requested: epoch,
                available: self.epoch,
            })
        }
    }
}
