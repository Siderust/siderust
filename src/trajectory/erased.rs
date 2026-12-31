// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Error erasure for heterogeneous trajectory collections.

use alloc::boxed::Box;
use alloc::vec::Vec;
use core::fmt;

use principia::DynamicsState;

use super::{
    BoundedTrajectory, EventSide, FiniteTrajectory, GeocentricTrajectory, OrbitMotionBounds,
    PiecewiseTrajectory, StateTrajectory, Validity,
};
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::Geocentric;
use crate::qtty::unit::Kilometer;
use crate::time::{Time, TT};

/// A trajectory failure whose concrete type was erased.
///
/// The message and [`source`](core::error::Error::source) are those of the
/// original error, which stays reachable through [`Self::get_ref`] and
/// [`Self::downcast_ref`].
#[derive(Debug)]
pub struct TrajectoryError(Box<dyn core::error::Error + Send + Sync>);

impl TrajectoryError {
    /// Erase a provider-specific error.
    #[must_use]
    pub fn new(error: impl core::error::Error + Send + Sync + 'static) -> Self {
        Self(Box::new(error))
    }

    /// Original error.
    #[must_use]
    pub fn get_ref(&self) -> &(dyn core::error::Error + Send + Sync + 'static) {
        &*self.0
    }

    /// Original error as a concrete type.
    #[must_use]
    pub fn downcast_ref<E: core::error::Error + 'static>(&self) -> Option<&E> {
        self.0.downcast_ref()
    }
}

impl fmt::Display for TrajectoryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)
    }
}

impl core::error::Error for TrajectoryError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        self.0.source()
    }
}

/// Adapter that reports every failure as [`TrajectoryError`].
///
/// Static dispatch over one provider does not need it. Use it when providers
/// with different error types share a collection or cross a `dyn` boundary.
///
/// ```
/// use siderust::astro::dynamics::{OrbitState, GM_EARTH};
/// use siderust::astro::dynamics::state::{Position, Velocity};
/// use siderust::coordinates::frames::GCRS;
/// use siderust::time::{Time, TT};
/// use siderust::trajectory::{
///     ErasedTrajectory, KeplerTrajectory, StateTrajectory, TrajectoryError,
/// };
///
/// let epoch = Time::<TT>::new(0.0);
/// let state: OrbitState = OrbitState::new(
///     epoch,
///     Position::new(7_000.0, 0.0, 0.0),
///     Velocity::new(0.0, 7.5, 0.0),
/// );
/// let orbit = KeplerTrajectory::new(state, GM_EARTH).unwrap();
///
/// type Dyn = dyn StateTrajectory<Frame = GCRS, Error = TrajectoryError>;
/// let providers: Vec<Box<Dyn>> = vec![
///     Box::new(ErasedTrajectory::new(state)),
///     Box::new(ErasedTrajectory::new(orbit)),
/// ];
/// for provider in &providers {
///     assert_eq!(provider.state_at(epoch).unwrap().epoch, epoch);
/// }
/// ```
#[derive(Debug, Clone, Copy)]
pub struct ErasedTrajectory<T> {
    inner: T,
}

impl<T> ErasedTrajectory<T> {
    /// Wrap a trajectory.
    #[must_use]
    pub const fn new(trajectory: T) -> Self {
        Self { inner: trajectory }
    }

    /// Wrapped trajectory.
    #[must_use]
    pub const fn get_ref(&self) -> &T {
        &self.inner
    }

    /// Recover the wrapped trajectory.
    #[must_use]
    pub fn into_inner(self) -> T {
        self.inner
    }
}

impl<T: GeocentricTrajectory> GeocentricTrajectory for ErasedTrajectory<T> {
    type Frame = T::Frame;
    type Error = TrajectoryError;

    fn position_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, Self::Frame, Kilometer>, Self::Error> {
        self.inner.position_at(epoch).map_err(TrajectoryError::new)
    }

    fn position_discontinuities(&self) -> Vec<Time<TT>> {
        self.inner.position_discontinuities()
    }

    fn position_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<Position<Geocentric, Self::Frame, Kilometer>, Self::Error> {
        self.inner
            .position_on(epoch, side)
            .map_err(TrajectoryError::new)
    }
}

impl<T: StateTrajectory> StateTrajectory for ErasedTrajectory<T> {
    fn state_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error> {
        self.inner.state_at(epoch).map_err(TrajectoryError::new)
    }

    fn state_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error> {
        self.inner
            .state_on(epoch, side)
            .map_err(TrajectoryError::new)
    }

    fn boundaries(&self) -> Vec<Time<TT>> {
        self.inner.boundaries()
    }
}

impl<T: BoundedTrajectory> BoundedTrajectory for ErasedTrajectory<T> {
    fn motion_bounds(&self) -> OrbitMotionBounds {
        self.inner.motion_bounds()
    }
}

impl<T: FiniteTrajectory> FiniteTrajectory for ErasedTrajectory<T> {
    fn validity(&self) -> Validity<TT> {
        self.inner.validity()
    }
}

impl<T: PiecewiseTrajectory> PiecewiseTrajectory for ErasedTrajectory<T> {}
