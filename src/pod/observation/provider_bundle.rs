// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Provider bundle trait for dynamic data look-ups inside observation models.

use super::error::PodObservationsError;
use crate::astro::dynamics::{Position, Velocity};
use crate::coordinates::frames::GCRS;
use crate::time::{Time, TT};
use qtty::Meter;

/// Bundled dynamic data sources consumed by observation model implementations.
///
/// The trait is deliberately minimal and object-safe so that observation models
/// can receive it as `&dyn ProviderBundle`.  Concrete implementations are
/// expected to wrap clock-product files, SP3 ephemeris readers, etc.
///
/// Missing clock products are errors. Select [NullProviderBundle] explicitly for zero biases.
///
/// # Examples
///
/// ```
/// use siderust::pod::observation::provider_bundle::{ProviderBundle, NullProviderBundle};
/// use siderust::time::{Time, TT};
///
/// fn check(pb: &dyn ProviderBundle) {
///     assert_eq!(pb.receiver_clock_m(Time::<TT>::from_raw_j2000_seconds(qtty::Second::new(0.0)).unwrap()).unwrap().value(), 0.0);
///     assert!(pb.gnss_satellite_state_gcrs("G01", Time::<TT>::from_raw_j2000_seconds(qtty::Second::new(0.0)).unwrap()).is_none());
/// }
/// check(&NullProviderBundle);
/// ```
pub trait ProviderBundle: Send + Sync {
    /// Optional GCRS transmitter state at the TT epoch. A missing state
    /// does not imply zero position or velocity.
    fn gnss_satellite_state_gcrs(
        &self,
        _prn: &str,
        _epoch: Time<TT>,
    ) -> Option<(Position<GCRS>, Velocity<GCRS>)> {
        None
    }

    /// Satellite clock bias in metres (positive when ahead of GPS time).
    fn gnss_satellite_clock_m(
        &self,
        prn: &str,
        _epoch: Time<TT>,
    ) -> Result<Meter, PodObservationsError> {
        Err(PodObservationsError::MissingClock { id: prn.into() })
    }

    /// Receiver clock bias in metres at the observation epoch.
    fn receiver_clock_m(&self, _epoch: Time<TT>) -> Result<Meter, PodObservationsError> {
        Err(PodObservationsError::MissingClock {
            id: "receiver".into(),
        })
    }

    /// Optional GCRS station position at the TT epoch.
    fn station_gcrs_km(&self, _station_id: &str, _epoch: Time<TT>) -> Option<Position<GCRS>> {
        None
    }
}

// ─── Null implementation ─────────────────────────────────────────────────────

/// A [`ProviderBundle`] that returns zero biases and no satellite/station
/// states.  Useful for unit tests and scenarios where the geometric range
/// is known in advance.
///
/// # Examples
///
/// ```
/// use siderust::pod::observation::provider_bundle::{ProviderBundle, NullProviderBundle};
/// use siderust::time::{Time, TT};
///
/// let epoch = Time::<TT>::from_raw_j2000_seconds(qtty::Second::new(0.0)).unwrap();
/// assert_eq!(NullProviderBundle.receiver_clock_m(epoch).unwrap().value(), 0.0);
/// assert!(NullProviderBundle.gnss_satellite_state_gcrs("G05", epoch).is_none());
/// assert_eq!(NullProviderBundle.gnss_satellite_clock_m("G05", epoch).unwrap().value(), 0.0);
/// assert!(NullProviderBundle.station_gcrs_km("7840", epoch).is_none());
/// ```
pub struct NullProviderBundle;

impl ProviderBundle for NullProviderBundle {
    fn gnss_satellite_clock_m(
        &self,
        _prn: &str,
        _epoch: Time<TT>,
    ) -> Result<Meter, PodObservationsError> {
        Ok(Meter::new(0.0))
    }

    fn receiver_clock_m(&self, _epoch: Time<TT>) -> Result<Meter, PodObservationsError> {
        Ok(Meter::new(0.0))
    }
}
