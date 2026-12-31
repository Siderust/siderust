// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Continuous arcs of a piecewise trajectory.

use alloc::vec::Vec;
use core::fmt;

use principia::DynamicsState;

use super::{
    BoundedTrajectory, EventSide, FiniteTrajectory, GeocentricTrajectory, InstantaneousTrajectory,
    OrbitMotionBounds, PiecewiseTrajectory, StateTrajectory, Validity,
};
use crate::coordinates::cartesian::Position;
use crate::coordinates::centers::Geocentric;
use crate::qtty::unit::Kilometer;
use crate::time::{Interval, ModifiedJulianDate, Time, MJD, TT};

/// Failure while evaluating one continuous arc.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SegmentError<E> {
    /// The epoch lies outside the closed arc.
    OutsideSegment {
        /// Requested epoch.
        epoch: Time<TT>,
        /// Extent of the arc.
        segment: Validity<TT>,
    },
    /// The underlying trajectory failed.
    Trajectory(E),
}

impl<E: fmt::Display> fmt::Display for SegmentError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutsideSegment { epoch, segment } => write!(
                f,
                "epoch {epoch} is outside the continuous arc [{}, {}]",
                segment.start(),
                segment.end()
            ),
            Self::Trajectory(error) => write!(f, "trajectory evaluation failed: {error}"),
        }
    }
}

impl<E: core::error::Error + 'static> core::error::Error for SegmentError<E> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Trajectory(error) => Some(error),
            Self::OutsideSegment { .. } => None,
        }
    }
}

/// One continuous arc of a [`PiecewiseTrajectory`].
///
/// The arc is closed. Its start epoch is evaluated from the right and every
/// other epoch from the left, so both endpoints belong to this arc even when
/// they coincide with a velocity jump.
///
/// `Segment` implements the same contracts as its trajectory and can be
/// passed directly to event searches and pointing laws.
pub struct Segment<'a, T> {
    trajectory: &'a T,
    extent: Validity<TT>,
}

impl<T> Clone for Segment<'_, T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for Segment<'_, T> {}

impl<T> fmt::Debug for Segment<'_, T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Segment")
            .field("extent", &self.extent)
            .finish_non_exhaustive()
    }
}

impl<'a, T> Segment<'a, T> {
    /// Trajectory that owns the arc.
    #[must_use]
    pub const fn trajectory(&self) -> &'a T {
        self.trajectory
    }

    /// Part of `window` covered by this arc, or `None` when they share no
    /// time span.
    ///
    /// ```text
    /// for arc in trajectory.segments() {
    ///     if let Some(window) = arc.clip(query) { /* search one arc */ }
    /// }
    /// ```
    #[must_use]
    pub fn clip(
        &self,
        window: Interval<ModifiedJulianDate>,
    ) -> Option<Interval<ModifiedJulianDate>> {
        Interval::new(
            self.extent.start().to::<MJD>(),
            self.extent.end().to::<MJD>(),
        )
        .intersection(&window)
    }
}

impl<'a, T: PiecewiseTrajectory> Segment<'a, T> {
    pub(super) fn split(trajectory: &'a T) -> Vec<Self> {
        let validity = trajectory.validity();
        let mut cuts = Vec::new();
        cuts.push(validity.start());
        cuts.extend(
            trajectory
                .boundaries()
                .into_iter()
                .filter(|epoch| *epoch > validity.start() && *epoch < validity.end()),
        );
        cuts.push(validity.end());
        cuts.windows(2)
            .filter(|pair| pair[1] > pair[0])
            .filter_map(|pair| {
                Some(Self {
                    trajectory,
                    extent: Validity::new(pair[0], pair[1]).ok()?,
                })
            })
            .collect()
    }
}

impl<T: PiecewiseTrajectory> GeocentricTrajectory for Segment<'_, T> {
    type Frame = T::Frame;
    type Error = SegmentError<T::Error>;

    fn position_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, Self::Frame, Kilometer>, Self::Error> {
        Ok(self.state_at(epoch)?.position)
    }
}

impl<T: PiecewiseTrajectory> StateTrajectory for Segment<'_, T> {
    fn state_at(
        &self,
        epoch: Time<TT>,
    ) -> Result<DynamicsState<TT, Geocentric, Self::Frame>, Self::Error> {
        if !self.extent.contains(epoch) {
            return Err(SegmentError::OutsideSegment {
                epoch,
                segment: self.extent,
            });
        }
        let side = if epoch == self.extent.start() {
            EventSide::Right
        } else {
            EventSide::Left
        };
        self.trajectory
            .state_on(epoch, side)
            .map_err(SegmentError::Trajectory)
    }
}

impl<T: PiecewiseTrajectory> FiniteTrajectory for Segment<'_, T> {
    fn validity(&self) -> Validity<TT> {
        self.extent
    }
}

impl<T: PiecewiseTrajectory + BoundedTrajectory> BoundedTrajectory for Segment<'_, T> {
    fn motion_bounds(&self) -> OrbitMotionBounds {
        self.trajectory.motion_bounds()
    }
}

impl<T: PiecewiseTrajectory + InstantaneousTrajectory> InstantaneousTrajectory for Segment<'_, T> {}
