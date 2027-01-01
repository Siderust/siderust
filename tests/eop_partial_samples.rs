//! Earth orientation from real IERS rows that omit LOD, dX or dY.

use std::path::Path;
use std::sync::Once;

use siderust::astro::eop::{EopError, EopProvider, IersEop, RequireCipOffsets};
use siderust::astro::sgp4::TlePropagator;
use siderust::catalogs::observatories::ROQUE_DE_LOS_MUCHACHOS;
use siderust::coordinates::observation::{
    observe_solar_system, ObservationCenter, ObservationClass, ObservationRequest,
    SolarSystemTarget,
};
use siderust::coordinates::transform::context::{AstroContext, DefaultEphemeris};
use siderust::event::altitude::{OrbitalAltitudeTarget, SearchOpts, TryAltitudeEventsExt};
use siderust::formats::tle::parse_tle;
use siderust::qtty::{Degrees, Seconds};
use siderust::time::{Interval, JulianDate, ModifiedJulianDate};
use tempoch::UTC;

/// 12:00 TT on observed, predicted and uncorrected days of the excerpt.
const OBSERVED: f64 = 61_396.5; // 2026-12-22
const NO_LOD: f64 = 61_407.5; // 2027-01-02
const NO_CIP_OFFSETS: f64 = 61_496.5; // 2027-04-01
const OUTSIDE: f64 = 61_526.5; // 2027-05-01

/// Activate the excerpt for this test binary, without network access.
fn load_excerpt() {
    static LOAD: Once = Once::new();
    LOAD.call_once(|| {
        let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/iers_time_data");
        let data = Path::new(env!("CARGO_TARGET_TMPDIR")).join("iers_time_data");
        let bundle = data.join("bundle");
        std::fs::create_dir_all(&bundle).unwrap();
        for file in [
            "finals2000A.all",
            "deltat.data",
            "deltat.preds",
            "UTC-TAI.history",
            "time_data.provenance.toml",
        ] {
            std::fs::copy(source.join(file), bundle.join(file)).unwrap();
        }
        std::env::set_var("TEMPOCH_DATA_DIR", &data);
        tempoch::update_runtime_time_data().unwrap();
        assert_eq!(IersEop::new().len(), 105, "the excerpt is not active");
    });
}

fn utc(mjd: f64) -> tempoch::JulianDate<UTC> {
    JulianDate::new(mjd + 2_400_000.5).to::<UTC>()
}

#[test]
fn observed_rows_supply_every_parameter() {
    load_excerpt();
    let sample = IersEop::new().try_eop_at(utc(OBSERVED)).unwrap();
    assert!(sample.dx.is_some() && sample.dy.is_some() && sample.lod.is_some());
}

#[test]
fn predicted_rows_report_missing_values_without_failing() {
    load_excerpt();
    let predicted = IersEop::new().try_eop_at(utc(NO_LOD)).unwrap();
    assert!(predicted.lod.is_none());
    assert!(predicted.dx.is_some() && predicted.dy.is_some());
    assert!((predicted.dut1.value() + 0.126).abs() < 0.002);

    let uncorrected = IersEop::new().try_eop_at(utc(NO_CIP_OFFSETS)).unwrap();
    assert!(uncorrected.dx.is_none() && uncorrected.dy.is_none() && uncorrected.lod.is_none());
}

#[test]
fn cip_offsets_can_be_required() {
    load_excerpt();
    let strict = RequireCipOffsets(IersEop::new());
    assert!(strict.try_eop_at(utc(NO_LOD)).is_ok());
    assert_eq!(
        strict.try_eop_at(utc(NO_CIP_OFFSETS)).unwrap_err(),
        EopError::Incomplete {
            epoch: utc(NO_CIP_OFFSETS),
            parameter: "dX",
        }
    );
    assert!(strict.eop_at(utc(NO_CIP_OFFSETS)).dx.is_none());
}

#[test]
fn epochs_outside_coverage_are_errors() {
    load_excerpt();
    assert!(matches!(
        IersEop::new().try_eop_at(utc(OUTSIDE)),
        Err(EopError::NoData { .. })
    ));
}

#[test]
fn topocentric_observation_succeeds_on_predicted_dates() {
    load_excerpt();
    let context: AstroContext<DefaultEphemeris, IersEop> = AstroContext::default();
    let site = ObservationCenter::Topocentric(ROQUE_DE_LOS_MUCHACHOS.geodetic());
    for mjd in [NO_LOD, NO_CIP_OFFSETS] {
        let request = ObservationRequest::new(
            JulianDate::new(mjd + 2_400_000.5),
            site,
            ObservationClass::Apparent,
            &context,
        );
        let sun = observe_solar_system(SolarSystemTarget::Sun, &request).unwrap();
        assert!(sun.horizontal.is_some());
    }
}

#[test]
fn pass_search_succeeds_on_predicted_dates() {
    load_excerpt();
    let tle = parse_tle(
        "1 25544U 98067A   20194.88612269 -.00002218  00000-0 -31515-4 0  9992",
        "2 25544  51.6461 221.2784 0001413  89.1723 280.4612 15.49507896236008",
    )
    .unwrap();
    let target: OrbitalAltitudeTarget<_, IersEop> = OrbitalAltitudeTarget::heuristic(
        TlePropagator::from_tle(&tle).unwrap(),
        IersEop::new(),
        Seconds::new(30.0),
    )
    .unwrap();
    for mjd in [NO_LOD, NO_CIP_OFFSETS] {
        let window = Interval::new(
            ModifiedJulianDate::new(mjd),
            ModifiedJulianDate::new(mjd + 1.0),
        );
        let passes = target
            .try_above_threshold(
                &ROQUE_DE_LOS_MUCHACHOS.geodetic(),
                window,
                Degrees::new(10.0),
                SearchOpts::default(),
            )
            .unwrap();
        assert!(!passes.is_empty());
    }
}
