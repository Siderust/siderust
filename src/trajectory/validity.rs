// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Closed validity intervals and one-sided evaluation at a discontinuity.

use core::fmt;

use crate::time::Time;
use tempoch::ContinuousScale;

/// Which one-sided value to use at a discontinuity.
///
/// Away from discontinuities both sides are identical.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EventSide {
    /// Incoming value, immediately before the discontinuity.
    Left,
    /// Outgoing value, immediately after the discontinuity.
    Right,
}

/// Rejected validity interval.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ValidityError {
    /// An endpoint is not a finite instant.
    NonFinite,
    /// The end precedes the start.
    Reversed,
}

impl fmt::Display for ValidityError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NonFinite => "validity interval endpoint is not finite",
            Self::Reversed => "validity interval ends before it starts",
        })
    }
}

impl core::error::Error for ValidityError {}

/// Closed coverage interval `[start, end]` on one continuous time scale.
///
/// Coverage is closed because a propagated product is known *at* its last
/// epoch. It differs from [`Interval`](crate::time::Interval), the half-open
/// interval used for event windows, where adjacent windows must not overlap.
///
/// ```
/// use siderust::qtty::Seconds;
/// use siderust::time::{Time, TT};
/// use siderust::trajectory::{Validity, ValidityError};
///
/// let start = Time::<TT>::new(0.0);
/// let coverage = Validity::new(start, start + Seconds::new(60.0)).unwrap();
/// assert!(coverage.contains(coverage.end()));
/// assert_eq!(
///     Validity::new(start, start - Seconds::new(1.0)),
///     Err(ValidityError::Reversed)
/// );
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Validity<S: ContinuousScale> {
    start: Time<S>,
    end: Time<S>,
}

impl<S: ContinuousScale> Validity<S> {
    /// Require a finite interval that does not run backwards.
    ///
    /// # Errors
    ///
    /// Returns [`ValidityError`] when an endpoint is not finite or `end`
    /// precedes `start`.
    pub fn new(start: Time<S>, end: Time<S>) -> Result<Self, ValidityError> {
        if !is_finite(start) || !is_finite(end) {
            return Err(ValidityError::NonFinite);
        }
        if end < start {
            return Err(ValidityError::Reversed);
        }
        Ok(Self { start, end })
    }

    /// Inclusive start epoch.
    #[must_use]
    pub const fn start(self) -> Time<S> {
        self.start
    }

    /// Inclusive end epoch.
    #[must_use]
    pub const fn end(self) -> Time<S> {
        self.end
    }

    /// True when `epoch` lies in the closed interval.
    #[must_use]
    pub fn contains(self, epoch: Time<S>) -> bool {
        epoch >= self.start && epoch <= self.end
    }
}

/// True when both words of the compensated epoch are finite.
pub(crate) fn is_finite<S: ContinuousScale>(epoch: Time<S>) -> bool {
    let (hi, lo) = epoch.raw_seconds_pair();
    hi.is_finite() && lo.is_finite()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qtty::Seconds;
    use crate::time::TT;

    #[test]
    fn closed_interval_contains_both_endpoints() {
        let start = Time::<TT>::new(10.0);
        let end = start + Seconds::new(5.0);
        let validity = Validity::new(start, end).unwrap();
        assert!(validity.contains(start) && validity.contains(end));
        assert!(!validity.contains(start - Seconds::new(1e-3)));
        assert!(!validity.contains(end + Seconds::new(1e-3)));
        assert!(Validity::new(start, start).unwrap().contains(start));
    }

    #[test]
    fn invalid_endpoints_are_classified() {
        let start = Time::<TT>::new(10.0);
        assert_eq!(
            Validity::new(start, start - Seconds::new(1.0)),
            Err(ValidityError::Reversed)
        );
        assert!(!ValidityError::NonFinite.to_string().is_empty());
    }
}
