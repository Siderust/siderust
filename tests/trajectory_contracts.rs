// SPDX-License-Identifier: AGPL-3.0-only

//! Public trajectory contracts seen from downstream code.
//!
//! The capability matrix here mirrors the provider table in the
//! `siderust::trajectory` documentation. A row changes only when a provider
//! gains or loses a capability.

mod support;

use std::error::Error as _;

use siderust::affn::DeriveReferenceFrame;
use siderust::apside::sequence::Policy;
use siderust::astro::dynamics::forces::{CompositeModel, DragForce, TwoBody};
use siderust::astro::dynamics::propagation::{
    Dop853Propagator, NumericalTrajectory, NumericalTrajectoryError, PropagatorConfig,
};
use siderust::astro::dynamics::{DynamicsContext, DynamicsError, ProviderKind, GM_EARTH};
use siderust::astro::eop::NullEop;
use siderust::astro::sgp4::TlePropagator;
use siderust::coordinates::cartesian::Position;
use siderust::coordinates::centers::{Geocentric, Geodetic};
use siderust::coordinates::frames::{ECEF, GCRS, ICRS, TEME};
use siderust::coordinates::transform::context::DefaultEphemeris;
use siderust::event::altitude::{OrbitalAltitudeTarget, SearchOpts};
use siderust::mission::attitude::{
    CoupledTrajectory, PrescribedOrbitTrajectory, PrescribedTrajectory,
};
use siderust::mission::geometry::surface::{
    earth_sphere, overflight_windows, surface_vertex, InteriorSelection, Polygon, SurfaceRegion,
};
use siderust::mission::maneuver::{
    propagate_schedule, ImpulseCommand, ManeuverSchedule, ManeuverTrajectory, PropagatorKind,
    SamplingPolicy,
};
use siderust::mission::prelude::*;
use siderust::principia::coupled::Loads;
use siderust::principia::mass::{Mass, MassiveState};
use siderust::principia::state::Velocity;
use siderust::principia::{Dop853, DynamicsState, PrincipiaError};
use siderust::qtty::unit::Kilometer;
use siderust::qtty::{
    AreaToMass, Degrees, DragCoefficient, Kilograms, Kilometers, Meters, Second, Seconds,
};
use siderust::trajectory::{
    gcrs_to_icrs_axes, NonRotatingFrame, QuasiInertialFrame, SegmentError, SingleEpochError,
};
use support::implements;

#[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
struct Bus;

type State<F> = DynamicsState<TT, Geocentric, F>;
type LoadsFn = fn(
    &State<ICRS>,
    &siderust::principia::attitude::State<Bus, ICRS, TT>,
) -> Result<Loads<Bus, ICRS>, PrincipiaError>;
type Coupled = CoupledTrajectory<Bus, LoadsFn>;
type PrescribedLaw =
    PrescribedTrajectory<'static, Bus, ICRS, TT, siderust::principia::pointing::Fixed<Bus, ICRS>>;
type Prescribed = PrescribedOrbitTrajectory<Bus, PrescribedLaw, LoadsFn>;
type Context = AstroContext<DefaultEphemeris, NullEop>;

const RADIUS_KM: f64 = 7_000.0;

fn origin() -> Time<TT> {
    J2000.into()
}

fn circular<F: siderust::affn::ReferenceFrame>() -> State<F> {
    let speed = (GM_EARTH.value() / RADIUS_KM).sqrt();
    let tilt = 51.6_f64.to_radians();
    DynamicsState::new(
        origin(),
        Position::new(RADIUS_KM, 0.0, 0.0),
        Velocity::new(0.0, speed * tilt.cos(), speed * tilt.sin()),
    )
}

fn window(length: f64) -> Interval<ModifiedJulianDate> {
    let start = origin();
    Interval::new(
        start.to::<MJD>(),
        (start + Seconds::new(length)).to::<MJD>(),
    )
}

fn station() -> Geodetic<ECEF> {
    Geodetic::new(Degrees::new(2.17), Degrees::new(41.39), Meters::new(12.0)).unwrap()
}

fn impulse_plan(burn: Time<TT>) -> ManeuverTrajectory<ICRS> {
    let schedule = ManeuverSchedule::new(
        vec![ImpulseCommand::new(
            1,
            burn,
            Velocity::<ICRS>::new(0.0, 0.0, 0.05),
        )],
        Vec::new(),
        Policy::Reject,
    )
    .unwrap();
    propagate_schedule(
        MassiveState {
            motion: circular::<ICRS>(),
            mass: Mass::new(Kilograms::new(500.0), None).unwrap(),
        },
        origin() + Seconds::new(3_600.0),
        &schedule,
        PropagatorKind::Kepler,
        SamplingPolicy::new(
            Second::new(30.0),
            Second::new(1.0),
            principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9),
            100_000,
            EventSide::Right,
        )
        .unwrap(),
        GM_EARTH,
    )
    .unwrap()
}

/// A downstream provider that knows positions and nothing else.
struct GroundTrack;

#[derive(Debug, PartialEq, thiserror::Error)]
#[error("sample file ends at {0} s")]
struct EndOfFile(f64);

impl siderust::trajectory::Trajectory<Position<Geocentric, ECEF, Kilometer>> for GroundTrack {
    type Error = EndOfFile;

    fn evaluate(
        &self,
        epoch: Time<TT>,
    ) -> Result<Position<Geocentric, ECEF, Kilometer>, Self::Error> {
        let elapsed = (epoch - origin()).to::<siderust::qtty::unit::Second>();
        if elapsed.value() > 600.0 {
            return Err(EndOfFile(600.0));
        }
        let (sin, cos) = (elapsed.value() * 0.06).to_radians().sin_cos();
        Ok(Position::new(RADIUS_KM * cos, RADIUS_KM * sin, 0.0))
    }
}

macro_rules! capabilities {
    ($type:ty, $frame:ty) => {
        [
            implements!($type: GeocentricTrajectory<$frame>),
            implements!($type: StateTrajectory<$frame>),
            implements!($type: BoundedTrajectory<$frame>),
            implements!($type: FiniteTrajectory),
            implements!($type: PiecewiseTrajectory<State<$frame>>),
        ]
    };
}

#[test]
fn providers_claim_only_the_capabilities_they_support() {
    const Y: bool = true;
    const N: bool = false;
    type Numerical<'p> = NumericalTrajectory<'p, Dop853, GCRS, TwoBody>;

    // Columns: position, state, bounds, finite, piecewise.
    assert_eq!(capabilities!(GroundTrack, ECEF), [Y, N, N, N, N]);
    assert_eq!(capabilities!(State<GCRS>, GCRS), [Y, Y, N, N, N]);
    assert_eq!(capabilities!(KeplerTrajectory<GCRS>, GCRS), [Y, Y, Y, N, N]);
    assert_eq!(capabilities!(TlePropagator, TEME), [Y, Y, N, N, N]);
    assert_eq!(capabilities!(Numerical<'static>, GCRS), [Y, Y, N, Y, N]);
    assert_eq!(
        capabilities!(ManeuverTrajectory<ICRS>, ICRS),
        [Y, Y, N, Y, Y]
    );
    assert_eq!(capabilities!(Coupled, ICRS), [Y, Y, N, Y, N]);
    assert_eq!(capabilities!(Prescribed, ICRS), [Y, Y, N, Y, Y]);
    // One continuous arc is no longer piecewise.
    assert_eq!(
        capabilities!(Segment<'static, ManeuverTrajectory<ICRS>>, ICRS),
        [Y, Y, N, Y, N]
    );
    #[cfg(feature = "dsst")]
    assert_eq!(
        capabilities!(siderust::astro::dsst::DsstTrajectory<'static>, ICRS),
        [Y, Y, N, N, N]
    );

    // Attitude is a separate contract.
    assert!(implements!(Coupled: AttitudeTrajectory<Bus, ICRS, TT>));
    assert!(implements!(Prescribed: AttitudeTrajectory<Bus, ICRS, TT>));
    assert!(!implements!(ManeuverTrajectory<ICRS>: AttitudeTrajectory<Bus, ICRS, TT>));
}

#[test]
fn capabilities_survive_pointers_erasure_and_frame_changes() {
    type Plan = ManeuverTrajectory<ICRS>;
    let all = capabilities!(Plan, ICRS);
    assert_eq!(capabilities!(&'static Plan, ICRS), all);
    assert_eq!(capabilities!(Box<Plan>, ICRS), all);
    assert_eq!(capabilities!(std::sync::Arc<Plan>, ICRS), all);
    assert_eq!(capabilities!(ErasedTrajectory<Plan>, ICRS), all);
    assert_eq!(
        capabilities!(InFrame<'static, GCRS, Plan, Context, ICRS>, GCRS),
        all
    );
    // A wrapper never adds a capability.
    assert_eq!(
        capabilities!(ErasedTrajectory<GroundTrack>, ECEF),
        capabilities!(GroundTrack, ECEF)
    );
    assert_eq!(
        capabilities!(InFrame<'static, GCRS, TlePropagator, Context, TEME>, GCRS),
        capabilities!(TlePropagator, TEME)
    );
}

#[test]
fn velocity_is_not_rotated_into_a_rotating_frame() {
    // A rotation alone would drop the Earth-rotation term of the velocity.
    assert!(implements!(TEME: QuasiInertialFrame));
    assert!(!implements!(TEME: NonRotatingFrame));
    assert!(!implements!(ECEF: QuasiInertialFrame));
    assert!(
        !implements!(InFrame<'static, ECEF, TlePropagator, Context, TEME>: StateTrajectory<ECEF>)
    );
}

#[test]
fn sgp4_reaches_gcrs_and_icrs_through_the_same_rotation() {
    let tle = siderust::formats::tle::parse_3le(
        "ISS (ZARYA)",
        "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
        "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
    )
    .unwrap();
    let sgp4 = TlePropagator::from_tle(&tle).unwrap();
    let epoch = tle.epoch.to::<TT>();
    let context = Context::from_eop(NullEop);
    let teme = sgp4.state_at(epoch).unwrap();
    let transformed = InFrame::<GCRS, _, _, _>::new(&sgp4, &context);
    let gcrs = transformed.state_at(epoch).unwrap();
    // Independently differentiate the transformed position on a 2 s
    // five-point stencil and compare with its reported kinematic velocity.
    let h = Seconds::new(0.5);
    let outer = transformed.position_at(epoch + h * 2.0).unwrap()
        - transformed.position_at(epoch - h * 2.0).unwrap();
    let inner =
        transformed.position_at(epoch + h).unwrap() - transformed.position_at(epoch - h).unwrap();
    let velocity = (inner.scale(8.0) - outer).div_quantity(h * 12.0);
    assert!((velocity - gcrs.velocity).magnitude().value() < 5e-7);
    let icrs = InFrame::<ICRS, _, _, _>::new(&sgp4, &context)
        .state_at(epoch)
        .unwrap();
    assert_eq!(gcrs_to_icrs_axes(&gcrs), icrs);
    // Precession since J2000 separates the axes, so the state must change.
    let moved = (gcrs.position.x() - teme.position.x()).abs();
    assert!(moved > Kilometers::new(1.0), "{moved}");
    let stretch = gcrs.position.distance() - teme.position.distance();
    assert!(stretch.abs() < Kilometers::new(1e-9));
}

#[test]
fn every_state_provider_agrees_on_two_body_motion() {
    let end = origin() + Seconds::new(3_600.0);
    let kepler = KeplerTrajectory::new(circular::<ICRS>(), GM_EARTH).unwrap();
    let config = PropagatorConfig::default();
    let propagator = Dop853Propagator::new(
        Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
        TwoBody::new(GM_EARTH),
        config,
        DynamicsContext::empty(),
    );
    let numerical = propagator
        .trajectory(circular::<GCRS>(), Second::new(3_600.0), Second::new(300.0))
        .unwrap();
    let plan = impulse_plan(end - Seconds::new(1.0));
    let context = Context::from_eop(NullEop);

    trait FleetOrbit:
        StateTrajectory<ICRS, Error = TrajectoryError>
        + GeocentricTrajectory<ICRS, Error = TrajectoryError>
    {
    }
    impl<
            T: StateTrajectory<ICRS, Error = TrajectoryError>
                + GeocentricTrajectory<ICRS, Error = TrajectoryError>,
        > FleetOrbit for T
    {
    }
    let fleet: Vec<Box<dyn FleetOrbit + '_>> = vec![
        Box::new(ErasedTrajectory::new(&kepler)),
        Box::new(ErasedTrajectory::new(InFrame::new(&numerical, &context))),
        Box::new(ErasedTrajectory::new(&plan)),
    ];
    let epoch = origin() + Seconds::new(1_234.5);
    let reference = kepler.state_at(epoch).unwrap();
    for orbit in &fleet {
        let state = orbit.state_at(epoch).unwrap();
        assert_eq!(state.epoch, epoch);
        assert_eq!(state.position, orbit.position_at(epoch).unwrap());
        // The plan interpolates between nodes 30 s apart. The others do not.
        let miss = (state.position - reference.position).magnitude();
        assert!(miss < Kilometers::new(1e-5), "{miss}");
        let slip = (state.velocity - reference.velocity).magnitude();
        assert!(slip.value() < 5e-6, "{slip}");
    }
}

#[test]
fn one_trajectory_feeds_visibility_look_angles_and_overflight() {
    let kepler = KeplerTrajectory::new(circular::<GCRS>(), GM_EARTH).unwrap();
    let query = window(86_400.0);
    let target = OrbitalAltitudeTarget::with_eop(&kepler, NullEop);
    let passes = target
        .try_above_threshold(&station(), query, Degrees::new(10.0), SearchOpts::default())
        .unwrap();
    assert!(!passes.is_empty());
    let middle = passes[0].start() + (passes[0].end() - passes[0].start()) * 0.5;
    let look = target.try_look_angles_at(&station(), middle).unwrap();
    assert!(look.elevation > Degrees::new(10.0));
    let selected = target
        .try_look_windows(
            &station(),
            query,
            sinum::events::SearchOptions::new(Seconds::new(30.0), Seconds::new(0.1)),
            |look| look.elevation > Degrees::new(10.0) && look.range < Meters::new(2_000_000.0),
        )
        .unwrap();
    assert!(!selected.is_empty());
    for span in selected {
        let middle = span.start() + (span.end() - span.start()) * 0.5;
        let look = target.try_look_angles_at(&station(), middle).unwrap();
        assert!(look.elevation > Degrees::new(10.0));
        assert!(look.range < Meters::new(2_000_000.0));
    }

    // The same value, now over a 20° square around the station.
    let sphere = earth_sphere(Kilometers::new(6_371.0)).unwrap();
    let corner = |lon, lat| surface_vertex(&sphere, Degrees::new(lon), Degrees::new(lat)).unwrap();
    let region = SurfaceRegion::try_new(vec![Polygon::try_from_vertices(
        &sphere,
        vec![
            corner(-8.0, 31.0),
            corner(12.0, 31.0),
            corner(12.0, 51.0),
            corner(-8.0, 51.0),
        ],
        InteriorSelection::Oriented,
        [],
    )
    .unwrap()])
    .unwrap();
    let context = Context::from_eop(NullEop);
    let search =
        siderust::mission::geometry::WindowSearch::new(Seconds::new(10.0), Seconds::new(0.1));
    let overflights = overflight_windows(&kepler, &region, &context, query, search).unwrap();
    assert!(!overflights.is_empty());

    // A position-only provider reaches the same consumer, and its own error
    // comes back typed.
    let error = overflight_windows(&GroundTrack, &region, &context, query, search).unwrap_err();
    let mut cause = error.source();
    while let Some(inner) = cause {
        if inner.downcast_ref::<EndOfFile>() == Some(&EndOfFile(600.0)) {
            return;
        }
        cause = inner.source();
    }
    panic!("provider error was lost: {error}");
}

#[test]
fn impulses_split_a_plan_into_continuous_segments() {
    let burn = origin() + Seconds::new(1_800.0);
    let plan = impulse_plan(burn);
    assert_eq!(plan.boundaries(), [burn]);

    let mass: &dyn Trajectory<MassiveState<TT, Geocentric, ICRS>, Error = _> = &plan;
    assert_eq!(mass.sample_boundaries(), [burn]);
    let position: &dyn Trajectory<Position<Geocentric, ICRS, Kilometer>, Error = _> = &plan;
    assert!(position.sample_boundaries().is_empty());
    let before = plan.state_on(burn, EventSide::Left).unwrap();
    assert_eq!(
        mass.evaluate_on(burn, EventSide::Left).unwrap().motion,
        before
    );
    assert_eq!(position.evaluate(burn).unwrap(), before.position);
    let after = plan.state_on(burn, EventSide::Right).unwrap();
    assert_eq!(before.position, after.position);
    let jump = (after.velocity - before.velocity).z().value();
    assert!((jump - 0.05).abs() < 1e-12, "{jump}");

    let segments = plan.segments();
    assert_eq!(segments.len(), 2);
    assert_eq!(segments[0].validity().start(), plan.validity().start());
    assert_eq!(segments[0].validity().end(), burn);
    assert_eq!(segments[1].validity().start(), burn);
    assert_eq!(segments[1].validity().end(), plan.validity().end());
    // At the shared epoch, each arc returns its own one-sided state.
    assert_eq!(segments[0].state_at(burn).unwrap(), before);
    assert_eq!(segments[1].state_at(burn).unwrap(), after);

    let outside = segments[0].state_at(burn + Seconds::new(1e-3)).unwrap_err();
    assert!(matches!(outside, SegmentError::OutsideSegment { .. }));
    assert!(segments[0].clip(window(60.0)).is_some());
    assert!(segments[1].clip(window(60.0)).is_none());
}

#[test]
fn a_single_state_is_not_extrapolated() {
    let state = circular::<GCRS>();
    assert_eq!(state.state_at(origin()).unwrap(), state);
    let later = origin() + Seconds::new(1.0);
    let error: SingleEpochError = state.state_at(later).unwrap_err();
    assert_eq!((error.requested(), error.available()), (later, origin()));

    // Type erasure keeps the concrete error reachable.
    let erased = ErasedTrajectory::new(state).state_at(later).unwrap_err();
    assert_eq!(erased.downcast_ref::<SingleEpochError>(), Some(&error));
}

#[test]
fn numerical_failures_are_classified() {
    let config = PropagatorConfig::default();
    let two_body = Dop853Propagator::new(
        Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
        TwoBody::new(GM_EARTH),
        config.clone(),
        DynamicsContext::empty(),
    );
    let arc = two_body
        .trajectory(circular::<GCRS>(), Second::new(600.0), Second::new(60.0))
        .unwrap();
    let end = origin() + Seconds::new(600.0);
    assert_eq!(arc.validity(), Validity::new(origin(), end).unwrap());
    assert!(arc.state_at(end).is_ok());
    assert!(matches!(
        arc.state_at(end + Seconds::new(1e-3)),
        Err(NumericalTrajectoryError::OutsideCoverage { .. })
    ));

    // The numerical nodes give no conservative envelope.
    OrbitalAltitudeTarget::heuristic(&arc, NullEop, Seconds::new(30.0))
        .unwrap()
        .try_look_angles_at(&station(), origin().to::<MJD>())
        .unwrap();

    // A force model without its provider names the missing provider.
    let forces = CompositeModel::empty()
        .push(Box::new(TwoBody::new(GM_EARTH)))
        .push(Box::new(DragForce::new(
            DragCoefficient::new(2.2),
            AreaToMass::new(0.004),
        )));
    let drag = Dop853Propagator::new(
        Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
        forces,
        config,
        DynamicsContext::empty(),
    );
    let error = drag
        .trajectory(circular::<GCRS>(), Second::new(600.0), Second::new(60.0))
        .unwrap_err();
    let NumericalTrajectoryError::Integration(cause) = error else {
        panic!("unexpected category: {error}");
    };
    assert!(matches!(
        cause,
        DynamicsError::MissingProvider(ProviderKind::Atmosphere)
    ));
}

#[test]
fn impulse_schedule_accepts_a_prepared_model_and_rejects_stale_results() {
    use siderust::mission::maneuver::{
        propagate_impulses_with, Coast, ManeuverError, RunStatus, StopCause,
    };

    struct Stale;
    impl Coast<ICRS> for Stale {
        fn advance(
            &self,
            state: &MassiveState<TT, Geocentric, ICRS>,
            _: Time<TT>,
        ) -> Result<State<ICRS>, ManeuverError> {
            Ok(state.motion)
        }
    }

    let initial = || MassiveState {
        motion: circular::<ICRS>(),
        mass: Mass::new(Kilograms::new(500.0), None).unwrap(),
    };
    let burn = origin() + Seconds::new(60.0);
    let schedule = ManeuverSchedule::new(
        vec![ImpulseCommand::new(1, burn, Velocity::new(0.0, 0.0, 0.05))],
        Vec::new(),
        Policy::Reject,
    )
    .unwrap();
    let end = burn + Seconds::new(60.0);
    let run = |model: &dyn Coast<ICRS>| {
        propagate_impulses_with(
            initial(),
            end,
            &schedule,
            model,
            Seconds::new(30.0),
            EventSide::Left,
        )
        .unwrap()
    };
    let numerical = Dop853Propagator::new(
        Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
        TwoBody::new(GM_EARTH),
        PropagatorConfig::default(),
        DynamicsContext::empty(),
    );
    let plan = run(&numerical);
    assert!(plan.status().is_complete());
    assert_eq!(
        plan.state_at(burn).unwrap(),
        plan.state_on(burn, EventSide::Left).unwrap()
    );
    assert_eq!(plan.validity().end(), end);
    let partial = run(&Stale);
    assert!(matches!(
        partial.status(),
        RunStatus::Partial {
            cause: StopCause::Failed(ManeuverError::InvalidCoast),
            ..
        }
    ));
    assert_eq!(partial.validity().end(), origin());
}

#[test]
fn tabular_trajectory_keeps_its_center_and_tdb_scale() {
    use siderust::coordinates::centers::Barycentric;
    use siderust::ephemeris::tabulated::{TabulatedCartesianState, TabulatedEphemeris};
    use siderust::time::TDB;
    type Sample = TabulatedCartesianState<Barycentric, ICRS>;
    let epoch = Time::<TDB>::from_raw_j2000_seconds(Seconds::new(0.0)).unwrap();
    let sample = |seconds: f64| Sample {
        epoch: epoch + Seconds::new(seconds),
        position: Position::new(100.0 + seconds, 0.0, 0.0),
        velocity: Velocity::new(1.0, 0.0, 0.0),
    };
    let table = TabulatedEphemeris::new(499, vec![sample(0.0), sample(60.0)]).unwrap();
    assert_eq!(table.validity().end(), epoch + Seconds::new(60.0));
    let position: Position<Barycentric, ICRS, Kilometer> =
        table.evaluate(epoch + Seconds::new(30.0)).unwrap();
    assert_eq!(position, sample(30.0).position);
    let trajectory: &dyn Trajectory<Sample, TDB, Error = _> = &table;
    let actual = trajectory.evaluate(epoch + Seconds::new(30.0)).unwrap();
    let expected = sample(30.0);
    assert_eq!(actual.epoch, expected.epoch);
    assert_eq!(actual.position, expected.position);
    assert_eq!(actual.velocity, expected.velocity);
    assert!(trajectory.evaluate(epoch + Seconds::new(61.0)).is_err());
}

#[test]
fn atmosphere_reuses_one_epoch_dependent_provider_across_consumers() {
    use siderust::astro::dynamics::{
        AltitudeModel, AtmosphereRequest, AtmosphereRotation, DensityProvider,
    };
    use siderust::mission::environment::{
        atmosphere_density, EarthRotation, EnvironmentInputs, GravityFrame,
    };
    use siderust::qtty::{KilogramsPerCubicMeter, Pascals};

    struct AtEpoch;
    impl DensityProvider for AtEpoch {
        fn name(&self) -> &'static str {
            "epoch fixture"
        }
        fn density_at(
            &self,
            request: &AtmosphereRequest,
        ) -> Result<KilogramsPerCubicMeter, DynamicsError> {
            assert_eq!(request.position().x(), Kilometers::new(RADIUS_KM));
            assert_eq!(request.altitude_model(), AltitudeModel::Wgs84Identity);
            if request.epoch() != origin() {
                return Err(DynamicsError::MissingProvider(ProviderKind::Atmosphere));
            }
            Ok(KilogramsPerCubicMeter::new(1e-12))
        }
    }
    let ctx = DynamicsContext::builder()
        .with_atmosphere(std::sync::Arc::new(AtEpoch))
        .build();
    let inputs = EnvironmentInputs::new(
        AltitudeModel::Wgs84Identity,
        AtmosphereRotation::Inertial,
        GravityFrame::InertialZonal,
        EarthRotation::DeltaT,
        Pascals::new(4.56e-6),
        Kilometers::new(149_597_870.7),
    )
    .with_context(&ctx);
    let mut state = circular::<ICRS>();
    let density = atmosphere_density(&state, &inputs).unwrap();
    let invalid = siderust::astro::dynamics::ConstantDensity {
        rho: KilogramsPerCubicMeter::new(-1.0),
    };
    let request = AtmosphereRequest::new(
        &siderust::trajectory::icrs_to_gcrs_axes(&state),
        AltitudeModel::Wgs84Identity,
    )
    .unwrap();
    assert!(matches!(
        request.density(&invalid),
        Err(DynamicsError::InvalidDensity { .. })
    ));
    assert_eq!(density.value(), 1e-12);
    #[cfg(feature = "dsst")]
    {
        let air = siderust::astro::dsst::air_sample(
            ctx.require_atmosphere().unwrap().as_ref(),
            &state,
            AltitudeModel::Wgs84Identity,
            AtmosphereRotation::Inertial,
        )
        .unwrap();
        assert_eq!(air.density, density);
    }
    state.epoch = origin() + Seconds::new(1.0);
    assert!(atmosphere_density(&state, &inputs).is_err());
}

#[test]
fn coast_receives_the_mass_after_propellant_consumption() {
    use siderust::mission::maneuver::{propagate_impulses_with, Coast, ManeuverError};
    use siderust::principia::mass::Exhaust;
    use std::cell::Cell;

    struct Recorder(Cell<Kilograms>);
    impl Coast<ICRS> for Recorder {
        fn advance(
            &self,
            state: &MassiveState<TT, Geocentric, ICRS>,
            epoch: Time<TT>,
        ) -> Result<State<ICRS>, ManeuverError> {
            self.0.set(state.mass.total());
            siderust::apside::problem::KeplerProblem::new(GM_EARTH).advance(state, epoch)
        }
    }

    let burn = origin() + Seconds::new(30.0);
    let engine = Exhaust::new(
        Second::new(300.0),
        siderust::qtty::MetersPerSecondSquared::new(9.80665),
    )
    .unwrap();
    let command = ImpulseCommand::new(1, burn, Velocity::new(0.0, 0.0, 0.05)).with_engine(engine);
    let schedule = ManeuverSchedule::new(vec![command], Vec::new(), Policy::Reject).unwrap();
    let recorder = Recorder(Cell::new(Kilograms::new(0.0)));
    let plan = propagate_impulses_with(
        MassiveState {
            motion: circular::<ICRS>(),
            mass: Mass::new(Kilograms::new(500.0), None).unwrap(),
        },
        burn + Seconds::new(30.0),
        &schedule,
        &recorder,
        Second::new(30.0),
        EventSide::Right,
    )
    .unwrap();
    assert!(plan.status().is_complete());
    assert!(recorder.0.get() < Kilograms::new(500.0));
    assert_eq!(recorder.0.get(), plan.resets()[0].right.mass.total());
}

#[test]
fn external_position_projection_composes_with_visibility_and_erasure() {
    type Sample = Position<Geocentric, ECEF, Kilometer>;
    let provider: std::sync::Arc<dyn Trajectory<Sample, Error = EndOfFile>> =
        std::sync::Arc::new(GroundTrack);
    let target = OrbitalAltitudeTarget::heuristic(
        ErasedTrajectory::new(provider),
        NullEop,
        Seconds::new(10.0),
    )
    .unwrap();
    assert!(target
        .try_look_angles_at(&station(), origin().to::<MJD>())
        .is_ok());
    let failure = target
        .try_look_angles_at(&station(), (origin() + Seconds::new(601.0)).to::<MJD>())
        .unwrap_err();
    let siderust::event::altitude::OrbitalAltitudeError::Trajectory(error) = failure else {
        panic!("expected provider failure")
    };
    assert_eq!(error.downcast_ref::<EndOfFile>(), Some(&EndOfFile(600.0)));
}

#[test]
fn restartable_models_share_absolute_epoch_propagation() {
    use siderust::astro::dynamics::propagation::PropagateTo;
    let initial = circular::<GCRS>();
    let epoch = origin() + Seconds::new(60.0);
    let kepler = siderust::apside::problem::KeplerProblem::new(GM_EARTH);
    let numerical = Dop853Propagator::new(
        Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
        TwoBody::new(GM_EARTH),
        PropagatorConfig::default(),
        DynamicsContext::empty(),
    );
    let a = kepler.propagate_to(&initial, epoch).unwrap();
    let b = numerical.propagate_to(&initial, epoch).unwrap();
    assert_eq!(a.epoch, epoch);
    assert_eq!(b.epoch, epoch);
    assert!((a.position - b.position).magnitude() < Kilometers::new(1e-5));
}
