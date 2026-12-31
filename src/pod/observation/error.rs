// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Error type for the observation-model crate.

use alloc::{boxed::Box, string::String};
use core::error::Error;
use tempoch::{Time, TDB};

use crate::ephemeris::tabulated::TabulatedEphemerisError;

/// Unified error type for all observation-model failures.
///
/// # Examples
///
/// ```
/// use siderust::pod::observation::PodObservationsError;
///
/// let e = PodObservationsError::MissingSatelliteState {
///     prn: "G01".to_string(),
///     epoch_jd: 2_451_545.0,
/// };
/// assert!(e.to_string().contains("G01"));
/// ```
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum PodObservationsError {
    /// The state and measurement refer to different TT epochs.
    #[error("observation and state epochs differ")]
    EpochMismatch,
    /// Standard deviation must be finite and strictly positive.
    #[error("invalid observation standard deviation")]
    InvalidUncertainty,
    /// The standardized residual is not finite.
    #[error("non-finite normalized residual")]
    NonFiniteResidual,
    /// A requested clock correction is unavailable.
    #[error("clock correction unavailable for {id}")]
    MissingClock {
        /// Receiver or transmitter identifier.
        id: String,
    },
    /// A carrier frequency must be finite and positive.
    #[error("invalid carrier frequency")]
    InvalidFrequency,
    /// Satellite state (position/velocity) is not available for the requested
    /// PRN and epoch.
    #[error("satellite state not available for PRN {prn} at JD {epoch_jd:.6}")]
    MissingSatelliteState {
        /// GNSS PRN or body identifier.
        prn: String,
        /// Julian date of the request.
        epoch_jd: f64,
    },

    /// Station position is not available for the requested station identifier.
    #[error("station position not available for station '{station_id}'")]
    MissingStationPosition {
        /// Station identifier (e.g. DOMES number or 4-char code).
        station_id: String,
    },

    /// Computed elevation is below the atmospheric model cutoff.
    #[error("elevation {el_deg:.1}° is below the atmospheric model cutoff")]
    ElevationTooLow {
        /// Elevation in degrees.
        el_deg: f64,
    },

    /// An ephemeris lookup failed at the reception or estimated emission epoch.
    #[error("ephemeris query failed for NAIF body {body_naif_id} at {epoch:?}")]
    Ephemeris {
        /// Requested body identifier.
        body_naif_id: i32,
        /// Requested TDB epoch.
        epoch: Time<TDB>,
        /// Provider error, including its coverage error when available.
        #[source]
        source: Box<dyn Error + Send + Sync>,
    },

    /// Computed Cartesian separation was non-finite.
    #[error("one-way range requires finite Cartesian separations")]
    NonFiniteSeparation,

    /// The estimated emission epoch is not representable.
    #[error("invalid estimated emission epoch")]
    EmissionEpoch(#[source] TabulatedEphemerisError),

    /// Light-time iteration failed to converge within the allowed iterations.
    #[error("light-time iteration did not converge")]
    LightTimeNotConverged,
}
