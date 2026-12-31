// SPDX-License-Identifier: AGPL-3.0-only
//! Public POD extension and measurement normalization contracts.
#![cfg(feature = "pod")]

use siderust::astro::dynamics::{Position, Velocity};
use siderust::pod::estimation::NormalEquations;
use siderust::pod::observation::{
    AnyObservation, CartesianState, GnssPseudorangeObs, IonoModel, NullProviderBundle, ObsType,
    Observation, ObservationBatch, PodObservationsError, ProviderBundle, TropModel,
};
use siderust::qtty::{
    unit::{Meter, Per, Second},
    Hertzs, Meters, Quantity,
};
use siderust::time::{Time, J2000, TT};

type Rate = Per<Meter, Second>;

struct RangeRate {
    measured: Quantity<Rate>,
    sigma: Quantity<Rate>,
}

impl Observation for RangeRate {
    type Unit = Rate;
    fn epoch(&self) -> Time<TT> {
        J2000.into()
    }
    fn obs_type(&self) -> ObsType {
        ObsType::Doppler
    }
    fn sigma(&self) -> Quantity<Rate> {
        self.sigma
    }
    fn residual(
        &self,
        state: &CartesianState,
        _: &dyn ProviderBundle,
    ) -> Result<Quantity<Rate>, PodObservationsError> {
        // Geocentric range rate for a stationary origin.
        let r = state.position;
        let v = state.velocity;
        let radial = (r.x().value() * v.x().value()
            + r.y().value() * v.y().value()
            + r.z().value() * v.z().value())
            / r.distance().value();
        Ok(self.measured - Quantity::new(1000.0 * radial))
    }
}

fn state() -> CartesianState {
    CartesianState::new(
        J2000.into(),
        Position::new(7000.0, 0.0, 0.0),
        Velocity::new(0.001, 7.5, 0.0),
    )
}

#[test]
fn mixed_units_are_normalized_before_estimation() {
    let state = state();
    let mut code = GnssPseudorangeObs {
        prn: "G01".into(),
        epoch: J2000.into(),
        measured_m: Meters::new(0.0),
        sigma: Meters::new(2.0),
        sat_pos_gcrs_km: Position::new(26000.0, 0.0, 0.0),
        sat_vel_gcrs_km_s: Velocity::new(0.0, 3.0, 0.0),
        trop: TropModel::None,
        iono: IonoModel::IonoFree,
        frequency_hz: Hertzs::new(1_575_420_000.0),
    };
    code.measured_m = Meters::new(6.0) - code.residual(&state, &NullProviderBundle).unwrap();
    let rate = RangeRate {
        measured: Quantity::new(1.5),
        sigma: Quantity::new(0.25),
    };
    let mut batch = ObservationBatch::new();
    batch.push(Box::new(code));
    batch.push(Box::new(rate));
    assert_eq!(batch.count_at_epoch(J2000.into()), 2);
    let rows = batch.normalized_at_epoch(J2000.into(), &state, &NullProviderBundle);
    assert_eq!(rows[0].as_ref().unwrap().value(), 3.0);
    assert_eq!(rows[1].as_ref().unwrap().value(), 2.0);
    let mut equations = NormalEquations::new(2);
    for (index, row) in rows.into_iter().enumerate() {
        equations
            .add_normalized_row(&[(index, 1.0)], row.unwrap())
            .unwrap();
    }
    assert_eq!(equations.chi2(), 13.0);

    struct NoClocks;
    impl ProviderBundle for NoClocks {}
    let missing = batch.normalized_at_epoch(J2000.into(), &state, &NoClocks);
    assert!(matches!(
        missing[0],
        Err(PodObservationsError::MissingClock { .. })
    ));
    assert!(missing[1].is_ok());
}

#[test]
fn invalid_uncertainty_and_stale_state_are_rejected() {
    let mut rate = RangeRate {
        measured: Quantity::new(1.5),
        sigma: Quantity::new(0.0),
    };
    assert!(matches!(
        rate.normalized_residual(&state(), &NullProviderBundle),
        Err(PodObservationsError::InvalidUncertainty)
    ));
    rate.sigma = Quantity::new(1.0);
    let mut stale = state();
    stale.epoch += siderust::qtty::Seconds::new(1.0e-6);
    assert_eq!(stale.epoch.to::<siderust::JD>().value(), J2000.value());
    let mut batch = ObservationBatch::new();
    batch.push(Box::new(RangeRate {
        measured: rate.measured,
        sigma: rate.sigma,
    }));
    assert_eq!(batch.count_at_epoch(stale.epoch), 0);
    assert_eq!(
        batch.count_at_epoch(state().epoch + siderust::qtty::Seconds::new(0.25e-6)),
        1
    );
    assert!(matches!(
        rate.normalized_residual(&stale, &NullProviderBundle),
        Err(PodObservationsError::EpochMismatch)
    ));
}
