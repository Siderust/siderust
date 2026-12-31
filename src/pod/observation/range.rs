// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Inter-satellite range helpers.

use affn::{ReferenceCenter, ReferenceFrame};
use alloc::boxed::Box;
use tempoch::{Time, TDB};

use crate::ephemeris::tabulated::{offset_tdb_epoch, TabulatedCartesianState};
use crate::pod::observation::error::PodObservationsError;
use crate::pod::providers::EphemerisProvider;
use crate::qtty::{unit::Meter, Kilometers, Meters, Seconds, SPEED_OF_LIGHT_KM_S};
use crate::trajectory::NonRotatingFrame;

/// Computes one-way geometric range with one light-time correction.
///
/// The receiver and transmitter are evaluated first at reception. The initial
/// range divided by light speed supplies the estimated light time. The
/// transmitter is evaluated again at the corresponding emission epoch.
///
/// The model uses non-rotating axes and treats the shared center as fixed
/// over the light time. Use positions with a shared inertial origin when
/// center motion matters. The result is a single-correction approximation
/// in metres, with no iterative convergence or relativistic corrections.
///
/// # Errors
///
/// Returns [`PodObservationsError::Ephemeris`] for failure at any of the
/// three lookups, including a request outside provider coverage. Also
/// rejects non-finite separations and unrepresentable emission epochs.
///
/// ```compile_fail,E0277
/// use siderust::coordinates::{centers::Geocentric, frames::ECEF};
/// use siderust::ephemeris::tabulated::TabulatedEphemerisProvider;
/// use siderust::pod::observation::one_way_light_time_range;
/// use siderust::tempoch::{Time, TDB};
/// fn range(provider: &TabulatedEphemerisProvider<Geocentric, ECEF>, epoch: Time<TDB>) {
///     let _ = one_way_light_time_range(provider, 1, 2, epoch);
/// }
/// ```
pub fn one_way_light_time_range<P, C, F>(
    provider: &P,
    receiver_id: i32,
    transmitter_id: i32,
    receive_epoch: Time<TDB>,
) -> Result<Meters, PodObservationsError>
where
    P: EphemerisProvider<State = TabulatedCartesianState<C, F>> + ?Sized,
    C: ReferenceCenter<Params = ()>,
    F: NonRotatingFrame,
{
    let query = |body_naif_id, epoch| {
        provider
            .state_at(body_naif_id, epoch)
            .map_err(|source| PodObservationsError::Ephemeris {
                body_naif_id,
                epoch,
                source: Box::new(source),
            })
    };
    let receiver = query(receiver_id, receive_epoch)?;
    let transmitter_at_receive = query(transmitter_id, receive_epoch)?;
    let initial_range = separation(&receiver, &transmitter_at_receive)?;
    let light_time: Seconds = initial_range / SPEED_OF_LIGHT_KM_S;
    let emit_epoch = offset_tdb_epoch(receive_epoch, -light_time)
        .map_err(PodObservationsError::EmissionEpoch)?;
    let transmitter_at_emit = query(transmitter_id, emit_epoch)?;

    Ok(separation(&receiver, &transmitter_at_emit)?.to::<Meter>())
}

fn separation<C, F>(
    a: &TabulatedCartesianState<C, F>,
    b: &TabulatedCartesianState<C, F>,
) -> Result<Kilometers, PodObservationsError>
where
    C: ReferenceCenter<Params = ()>,
    F: ReferenceFrame,
{
    let distance = (a.position - b.position).magnitude();
    if distance.value().is_finite() {
        Ok(distance)
    } else {
        Err(PodObservationsError::NonFiniteSeparation)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordinates::centers::Heliocentric;
    use crate::coordinates::frames::EME2000;
    use crate::ephemeris::tabulated::{
        read_oem_tdb_ephemeris, TabulatedEphemeris, TabulatedEphemerisError,
        TabulatedEphemerisProvider,
    };

    const OEM_A: &str = "\
CCSDS_OEM_VERS = 2.0\n\
CREATION_DATE  = 2024-01-01T00:00:00\n\
ORIGINATOR     = TEST\n\
\n\
META_START\n\
OBJECT_NAME          = A\n\
OBJECT_ID            = -1001\n\
CENTER_NAME          = SUN\n\
REF_FRAME            = EME2000\n\
TIME_SYSTEM          = TDB\n\
START_TIME           = 2036-02-12T12:00:00.000\n\
STOP_TIME            = 2036-02-12T13:00:00.000\n\
META_STOP\n\
\n\
2036-02-12T12:00:00.000  0.0  0.0  0.0  0.0  0.0  0.0\n\
2036-02-12T13:00:00.000  0.0  0.0  0.0  0.0  0.0  0.0\n";

    const OEM_B: &str = "\
CCSDS_OEM_VERS = 2.0\n\
CREATION_DATE  = 2024-01-01T00:00:00\n\
ORIGINATOR     = TEST\n\
\n\
META_START\n\
OBJECT_NAME          = B\n\
OBJECT_ID            = -1002\n\
CENTER_NAME          = SUN\n\
REF_FRAME            = EME2000\n\
TIME_SYSTEM          = TDB\n\
START_TIME           = 2036-02-12T12:00:00.000\n\
STOP_TIME            = 2036-02-12T13:00:00.000\n\
META_STOP\n\
\n\
2036-02-12T12:00:00.000  1000.0  0.0  0.0  0.0  0.0  0.0\n\
2036-02-12T13:00:00.000  1000.0  0.0  0.0  0.0  0.0  0.0\n";

    type LisaEphemeris = TabulatedEphemeris<Heliocentric, EME2000>;
    type LisaProvider = TabulatedEphemerisProvider<Heliocentric, EME2000>;

    fn provider() -> (LisaProvider, Time<TDB>) {
        let a: LisaEphemeris = read_oem_tdb_ephemeris(-1001, OEM_A.as_bytes()).unwrap();
        let b: LisaEphemeris = read_oem_tdb_ephemeris(-1002, OEM_B.as_bytes()).unwrap();
        let (start, _) = a.coverage().unwrap();
        (LisaProvider::new(vec![a, b]).unwrap(), start)
    }

    #[test]
    fn one_way_range_matches_static_separation() {
        let (provider, start) = provider();
        let epoch = offset_tdb_epoch(start, qtty::Second::new(10.0)).unwrap();
        let range = one_way_light_time_range(&provider, -1001, -1002, epoch).unwrap();
        assert!((range.value() - 1_000_000.0).abs() < 1e-6);
    }

    #[test]
    fn emission_coverage_error_retains_provider_cause_and_epoch() {
        let (provider, start) = provider();
        let error = one_way_light_time_range(&provider, -1001, -1002, start).unwrap_err();
        let PodObservationsError::Ephemeris {
            body_naif_id,
            epoch,
            source,
        } = error
        else {
            panic!("expected an ephemeris error, found {error}");
        };
        assert_eq!(body_naif_id, -1002);
        assert!(epoch < start);
        assert!(matches!(
            source.downcast_ref::<TabulatedEphemerisError>(),
            Some(TabulatedEphemerisError::Interpolation(_))
        ));
    }
}
