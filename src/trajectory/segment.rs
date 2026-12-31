// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Continuous arcs of a piecewise trajectory.

use alloc::vec::Vec;
use core::fmt;

use super::{
    BoundedTrajectory, EventSide, FiniteTrajectory, OrbitMotionBounds, Trajectory, Validity,
};
use crate::time::{Interval, ModifiedJulianDate, Time, MJD, TT};
use tempoch::ContinuousScale;

/// Failure while evaluating one continuous arc.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SegmentError<E, S: ContinuousScale = TT> {
    /// The epoch lies outside the closed arc.
    OutsideSegment {
        /// Requested epoch.
        epoch: Time<S>,
        /// Extent of the arc.
        segment: Validity<S>,
    },
    /// The underlying trajectory failed.
    Trajectory(E),
}

impl<E: fmt::Display, S: ContinuousScale> fmt::Display for SegmentError<E, S> {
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

impl<E: core::error::Error + 'static, S: ContinuousScale> core::error::Error
    for SegmentError<E, S>
{
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Trajectory(error) => Some(error),
            Self::OutsideSegment { .. } => None,
        }
    }
}

/// One continuous arc of a [`super::PiecewiseTrajectory`].
///
/// The arc is closed. Its start epoch is evaluated from the right and its
/// end from the left, so both endpoints belong to this arc even when
/// they coincide with a velocity jump.
///
/// Each projection keeps its own interior boundaries. A segment split on
/// motion can still contain an attitude switch.
pub struct Segment<'a, T, S: ContinuousScale = TT> {
    trajectory: &'a T,
    extent: Validity<S>,
}

impl<T, S: ContinuousScale> Clone for Segment<'_, T, S> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T, S: ContinuousScale> Copy for Segment<'_, T, S> {}

impl<T, S: ContinuousScale> fmt::Debug for Segment<'_, T, S> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Segment")
            .field("extent", &self.extent)
            .finish_non_exhaustive()
    }
}

impl<'a, T, S: ContinuousScale> Segment<'a, T, S> {
    /// Trajectory that owns the arc.
    #[must_use]
    pub const fn trajectory(&self) -> &'a T {
        self.trajectory
    }
}

impl<T> Segment<'_, T, TT> {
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

impl<'a, T, S: ContinuousScale> Segment<'a, T, S> {
    pub(super) fn split<Q>(trajectory: &'a T) -> Vec<Self>
    where
        T: Trajectory<Q, S> + FiniteTrajectory<S>,
    {
        let validity = trajectory.validity();
        let mut cuts = Vec::new();
        cuts.push(validity.start());
        cuts.extend(
            trajectory
                .sample_boundaries()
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

impl<T: Trajectory<Q, S>, Q, S: ContinuousScale> Trajectory<Q, S> for Segment<'_, T, S> {
    type Error = SegmentError<T::Error, S>;
    fn evaluate(&self, epoch: Time<S>) -> Result<Q, Self::Error> {
        self.evaluate_on(epoch, EventSide::Right)
    }
    fn evaluate_on(&self, epoch: Time<S>, side: EventSide) -> Result<Q, Self::Error> {
        if !self.extent.contains(epoch) {
            return Err(SegmentError::OutsideSegment {
                epoch,
                segment: self.extent,
            });
        }
        let side = if epoch == self.extent.start() {
            EventSide::Right
        } else if epoch == self.extent.end() {
            EventSide::Left
        } else {
            side
        };
        self.trajectory
            .evaluate_on(epoch, side)
            .map_err(SegmentError::Trajectory)
    }
    fn sample_boundaries(&self) -> Vec<Time<S>> {
        self.trajectory
            .sample_boundaries()
            .into_iter()
            .filter(|epoch| *epoch > self.extent.start() && *epoch < self.extent.end())
            .collect()
    }
}

impl<T, S: ContinuousScale> FiniteTrajectory<S> for Segment<'_, T, S> {
    fn validity(&self) -> Validity<S> {
        self.extent
    }
}

impl<F: affn::ReferenceFrame, T: BoundedTrajectory<F>> BoundedTrajectory<F> for Segment<'_, T> {
    fn motion_bounds(&self) -> OrbitMotionBounds {
        self.trajectory.motion_bounds()
    }
}
