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
    /// [`PiecewiseTrajectory::state_on`] to select a side.
    ///
    /// # Errors
    ///
    /// Same as [`GeocentricTrajectory::position_at`].
    fn state_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error>;
}

/// Trajectory with a conservative kinematic envelope.
///
/// Event searches use the envelope to certify that no crossing was skipped.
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
/// Continuous trajectories do not implement this trait. A consumer that
/// interpolates or searches must work on one [`Segment`] at a time.
pub trait PiecewiseTrajectory: StateTrajectory + FiniteTrajectory {
    /// Epochs strictly inside [`validity`](FiniteTrajectory::validity) at which the
    /// state or its derivatives may change abruptly, in increasing order.
    fn boundaries(&self) -> Vec<Time<TT>>;

    /// One-sided state at `epoch`.
    ///
    /// `side` matters only on a discontinuity.
    ///
    /// # Errors
    ///
    /// Same as [`StateTrajectory::state_at`].
    fn state_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error>;

    /// Continuous arcs in time order. Adjacent arcs share their boundary
    /// epoch, evaluated from the inside of each arc.
    fn segments(&self) -> Vec<Segment<'_, Self>>
    where
        Self: Sized,
    {
        Segment::split(self)
    }
}

/// Marker for providers whose state is an instantaneous Cartesian solution.
///
/// Attitude-dependent loads need the actual geometry at an instant. Two
/// families of trajectory do not provide it and therefore do not implement
/// this marker:
///
/// - DSST integrates mean elements and adds a truncated short-period map, so
///   attitude-dependent loads were already averaged over a revolution.
/// - SGP4 evaluates a TEME theory fitted to two-line elements.
///
/// ```compile_fail,E0277
/// use siderust::astro::sgp4::TlePropagator;
/// use siderust::trajectory::InstantaneousTrajectory;
///
/// fn loads_need_instantaneous_geometry<T: InstantaneousTrajectory>() {}
/// loads_need_instantaneous_geometry::<TlePropagator>();
/// ```
pub trait InstantaneousTrajectory: StateTrajectory {}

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
        }

        impl<T: StateTrajectory + ?Sized> StateTrajectory for $pointer {
            fn state_at(
                &self,
                epoch: Time<TT>,
            ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error> {
                (**self).state_at(epoch)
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

        impl<T: PiecewiseTrajectory + ?Sized> PiecewiseTrajectory for $pointer {
            fn boundaries(&self) -> Vec<Time<TT>> {
                (**self).boundaries()
            }

            fn state_on(
                &self,
                epoch: Time<TT>,
                side: EventSide,
            ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error> {
                (**self).state_on(epoch, side)
            }
        }

        impl<T: InstantaneousTrajectory + ?Sized> InstantaneousTrajectory for $pointer {}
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

impl<F: ReferenceFrame> InstantaneousTrajectory for DynamicsState<TT, Geocentric, F> {}
