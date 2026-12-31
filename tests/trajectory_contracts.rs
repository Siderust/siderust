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

impl GeocentricTrajectory for GroundTrack {
    type Frame = ECEF;
    type Error = EndOfFile;

    fn position_at(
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
    ($type:ty) => {
        [
            implements!($type: GeocentricTrajectory),
            implements!($type: StateTrajectory),
            implements!($type: BoundedTrajectory),
            implements!($type: FiniteTrajectory),
            implements!($type: PiecewiseTrajectory),
        ]
    };
}

#[test]
fn providers_claim_only_the_capabilities_they_support() {
    const Y: bool = true;
    const N: bool = false;
    type Numerical<'p> = NumericalTrajectory<'p, Dop853, GCRS, TwoBody>;

    // Columns: position, state, bounds, finite, piecewise.
    assert_eq!(capabilities!(GroundTrack), [Y, N, N, N, N]);
    assert_eq!(capabilities!(State<GCRS>), [Y, Y, N, N, N]);
    assert_eq!(capabilities!(KeplerTrajectory<GCRS>), [Y, Y, Y, N, N]);
    assert_eq!(capabilities!(TlePropagator), [Y, Y, N, N, N]);
    assert_eq!(capabilities!(Numerical<'static>), [Y, Y, N, Y, N]);
    assert_eq!(capabilities!(ManeuverTrajectory<ICRS>), [Y, Y, N, Y, Y]);
    assert_eq!(capabilities!(Coupled), [Y, Y, N, Y, N]);
    assert_eq!(capabilities!(Prescribed), [Y, Y, N, Y, Y]);
    // One continuous arc is no longer piecewise.
    assert_eq!(
        capabilities!(Segment<'static, ManeuverTrajectory<ICRS>>),
        [Y, Y, N, Y, N]
    );
    #[cfg(feature = "dsst")]
    assert_eq!(
        capabilities!(siderust::astro::dsst::DsstTrajectory<'static>),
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
    let all = capabilities!(Plan);
    assert_eq!(capabilities!(&'static Plan), all);
    assert_eq!(capabilities!(Box<Plan>), all);
    assert_eq!(capabilities!(std::sync::Arc<Plan>), all);
    assert_eq!(capabilities!(ErasedTrajectory<Plan>), all);
    assert_eq!(capabilities!(InFrame<'static, GCRS, Plan, Context>), all);
    // A wrapper never adds a capability.
    assert_eq!(
        capabilities!(ErasedTrajectory<GroundTrack>),
        capabilities!(GroundTrack)
    );
    assert_eq!(
        capabilities!(InFrame<'static, GCRS, TlePropagator, Context>),
        capabilities!(TlePropagator)
    );
}

#[test]
fn velocity_is_not_rotated_into_a_rotating_frame() {
    // A rotation alone would drop the Earth-rotation term of the velocity.
    assert!(implements!(TEME: QuasiInertialFrame));
    assert!(!implements!(TEME: NonRotatingFrame));
    assert!(!implements!(ECEF: QuasiInertialFrame));
    assert!(!implements!(InFrame<'static, ECEF, TlePropagator, Context>: StateTrajectory));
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
    let transformed = InFrame::<GCRS, _, _>::new(&sgp4, &context);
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
    let icrs = InFrame::<ICRS, _, _>::new(&sgp4, &context)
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

    let fleet: Vec<Box<dyn StateTrajectory<Frame = ICRS, Error = TrajectoryError> + '_>> = vec![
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

    let before = plan.state_on(burn, EventSide::Left).unwrap();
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
