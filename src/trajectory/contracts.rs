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
    type Error;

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

impl<P: GeocentricTrajectory + ?Sized> Trajectory<Position<Geocentric, P::Frame, Kilometer>> for P {
    type Error = P::Error;
    fn evaluate(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, P::Frame, Kilometer>, Self::Error> {
        self.position_at(epoch)
    }
    fn evaluate_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<Position<Geocentric, P::Frame, Kilometer>, Self::Error> {
        self.position_on(epoch, side)
    }
    fn sample_boundaries(&self) -> Vec<Time<TT>> {
        self.position_discontinuities()
    }
}

impl<P: StateTrajectory + ?Sized> Trajectory<DynamicsState<TT, Geocentric, P::Frame>> for P {
    type Error = P::Error;
    fn evaluate(
        &self,
        epoch: Time<TT>,
    ) -> Result<DynamicsState<TT, Geocentric, P::Frame>, Self::Error> {
        self.state_at(epoch)
    }
    fn evaluate_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<DynamicsState<TT, Geocentric, P::Frame>, Self::Error> {
        self.state_on(epoch, side)
    }
    fn sample_boundaries(&self) -> Vec<Time<TT>> {
        self.boundaries()
    }
}

/// Geocentric position as a function of a TT epoch.
///
/// This is the smallest trajectory contract. Implement it alone when velocity
/// is unknown; consumers that need velocity require [`StateTrajectory`] and
/// reject the provider at compile time.
///
/// The trait is dyn compatible. Shared references, `Box` and `Arc` forward it.
pub trait GeocentricTrajectory {
    /// Native frame of the returned positions, for example TEME for SGP4.
    type Frame: ReferenceFrame;
    /// Provider-specific failure.
    type Error: core::error::Error + Send + Sync + 'static;

    /// Geocentric position at `epoch`.
    ///
    /// # Errors
    ///
    /// Provider-defined: propagation failure, epoch outside the validity of
    /// the model, time-scale conversion failure. A provider must report an
    /// epoch it cannot evaluate and must not extrapolate silently.
    fn position_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, Self::Frame, Kilometer>, Self::Error>;

    /// Ordered, unique, finite epochs at which the position has distinct
    /// incoming and outgoing limits. Position is continuous on each
    /// connected part of the evaluation domain between these epochs.
    ///
    /// The default describes continuous positions. Velocity changes alone
    /// (for example impulsive maneuvers) do not require a position cut.
    fn position_discontinuities(&self) -> Vec<Time<TT>> {
        Vec::new()
    }

    /// One-sided position at `epoch`.
    ///
    /// Providers that declare position discontinuities must override this
    /// method to return the corresponding limit.
    ///
    /// # Errors
    ///
    /// Same as [`Self::position_at`].
    fn position_on(
        &self,
        epoch: Time<TT>,
        _side: EventSide,
    ) -> Result<Position<Geocentric, Self::Frame, Kilometer>, Self::Error> {
        self.position_at(epoch)
    }
}

/// Geocentric position and velocity as a function of a TT epoch.
///
/// The velocity is the time derivative of the position in the same frame.
/// Do not implement this trait by differencing positions unless the provider
/// documents the resulting accuracy.
pub trait StateTrajectory: GeocentricTrajectory {
    /// Cartesian state at `epoch`. The returned state carries that epoch.
    ///
    /// At a discontinuity the provider returns the side it documents. Use
    /// [`Self::state_on`] to select a side.
    ///
    /// # Errors
    ///
    /// Same as [`GeocentricTrajectory::position_at`].
    fn state_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error>;

    /// One-sided Cartesian state at `epoch`. Its position agrees with
    /// [`GeocentricTrajectory::position_on`] on the same side.
    ///
    /// Providers with state discontinuities must override this method to
    /// return the corresponding limit. Continuous states use the default.
    ///
    /// # Errors
    ///
    /// Same as [`Self::state_at`].
    fn state_on(
        &self,
        epoch: Time<TT>,
        _side: EventSide,
    ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error> {
        self.state_at(epoch)
    }

    /// Ordered, unique, finite epochs at which the state or its governing
    /// model can change abruptly. Typical examples are an impulse or the
    /// start and end of a finite burn. The default reports only the
    /// declared position discontinuities.
    fn boundaries(&self) -> Vec<Time<TT>> {
        self.position_discontinuities()
    }
}

/// Trajectory with a conservative kinematic envelope.
///
/// Event searches may use the envelope to exclude intervals when the relevant
/// observable has a known relationship to the trajectory motion.
pub trait BoundedTrajectory: GeocentricTrajectory {
    /// Envelope that holds over every epoch the provider can evaluate.
    fn motion_bounds(&self) -> OrbitMotionBounds;
}

/// Trajectory defined only on a closed interval.
///
/// Analytical theories without a sharp limit, such as SGP4, do not implement
/// this trait and document their degradation instead.
pub trait FiniteTrajectory: GeocentricTrajectory {
    /// Closed interval in which every epoch can be evaluated.
    fn validity(&self) -> Validity<TT>;
}

/// Trajectory made of continuous arcs joined at known epochs.
///
/// Consumers that interpolate or require continuous velocity can operate
/// on one [`Segment`] at a time. Position-only consumers need to split
/// only at the discontinuities reported by
/// [`GeocentricTrajectory::position_discontinuities`].
pub trait PiecewiseTrajectory: StateTrajectory + FiniteTrajectory {
    /// Continuous arcs in time order. Adjacent arcs share their boundary
    /// epoch, evaluated from the inside of each arc.
    fn segments(&self) -> Vec<Segment<'_, Self>>
    where
        Self: Sized,
    {
        Segment::split(self)
    }
}

macro_rules! forward_contracts {
    ($($pointer:ty),+ $(,)?) => {$(
        impl<T: GeocentricTrajectory + ?Sized> GeocentricTrajectory for $pointer {
            type Frame = T::Frame;
            type Error = T::Error;

            fn position_at(
                &self,
                epoch: Time<TT>,
            ) -> Result<Position<Geocentric, Self::Frame, Kilometer>, Self::Error> {
                (**self).position_at(epoch)
            }

            fn position_discontinuities(&self) -> Vec<Time<TT>> {
                (**self).position_discontinuities()
            }

            fn position_on(
                &self,
                epoch: Time<TT>,
                side: EventSide,
            ) -> Result<Position<Geocentric, Self::Frame, Kilometer>, Self::Error> {
                (**self).position_on(epoch, side)
            }
        }

        impl<T: StateTrajectory + ?Sized> StateTrajectory for $pointer {
            fn state_at(
                &self,
                epoch: Time<TT>,
            ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error> {
                (**self).state_at(epoch)
            }

            fn state_on(
                &self,
                epoch: Time<TT>,
                side: EventSide,
            ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error> {
                (**self).state_on(epoch, side)
            }

            fn boundaries(&self) -> Vec<Time<TT>> {
                (**self).boundaries()
            }
        }

        impl<T: BoundedTrajectory + ?Sized> BoundedTrajectory for $pointer {
            fn motion_bounds(&self) -> OrbitMotionBounds {
                (**self).motion_bounds()
            }
        }

        impl<T: FiniteTrajectory + ?Sized> FiniteTrajectory for $pointer {
            fn validity(&self) -> Validity<TT> {
                (**self).validity()
            }
        }

        impl<T: PiecewiseTrajectory + ?Sized> PiecewiseTrajectory for $pointer {}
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
impl<F: ReferenceFrame> GeocentricTrajectory for DynamicsState<TT, Geocentric, F> {
    type Frame = F;
    type Error = SingleEpochError;

    fn position_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, F, Kilometer>, Self::Error> {
        Ok(self.state_at(epoch)?.position)
    }
}

impl<F: ReferenceFrame> StateTrajectory for DynamicsState<TT, Geocentric, F> {
    fn state_at(&self, epoch: Time<TT>) -> Result<Self, Self::Error> {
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
