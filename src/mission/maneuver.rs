// SPDX-License-Identifier: AGPL-3.0-only

//! Maneuver-aware propagation and piecewise trajectories.
//!
//! ## Scientific scope
//!
//! An impulsive maneuver changes velocity at one epoch and leaves position
//! continuous. A finite burn changes acceleration and mass over `[start, stop)`.
//! Either case produces a trajectory that is smooth only between those
//! boundaries. Sampling, interpolation and event searches stay inside one
//! continuous arc and name the left or right state at an impulse.
//!
//! Two-body Kepler propagation is compatible with impulses because the
//! post-impulse Cartesian state restarts a new conic. Finite thrust is not a
//! Kepler force, so analytical Kepler propagation rejects finite burns.
//! Numerical two-body propagation accepts both impulses and finite burns.
//! DSST and SGP4 remain unsupported until a dedicated mean-element reset is
//! scientifically justified.
//!
//! Frames must implement [`InertialFrame`]. GCRS is not an inertial marker
//! in Principia 0.8; use ICRS or ICRF. The time scale is TT.
//!
//! ## Technical scope
//!
//! [`propagate_schedule`] executes an Apside [`Plan`] and returns a
//! [`ManeuverTrajectory`] with left/right impulse states, mass samples and
//! execution reports. It implements the [`crate::trajectory`] contracts;
//! [`PiecewiseTrajectory::segments`] yields the continuous arcs that an event
//! search or an interpolating consumer must visit one at a time.
//!
//! Between stored samples the motion is a cubic Hermite interpolant of the
//! position and velocity of the two neighbouring samples, and mass is linear.
//! The interpolation error grows with the fourth power of the cadence. For a
//! two-body LEO arc it is about 0.3 m at 60 s.

use affn::cartesian::{Direction, Position};
use alloc::vec::Vec;
use apside::{
    impulsive::{Impulse, Increment, Mode, Trigger},
    problem::KeplerProblem,
    sequence::{Action, Conflict, Outcome, Plan, Policy, Receipt, Report},
};
use principia::state::Velocity;
use principia::{
    finite_thrust::{Output, Thrust},
    frames::InertialFrame,
    mass::{Exhaust, Kg, Mass, MassiveState},
    models::{AccelerationModel, TwoBody},
    propagation::{propagate, PropagationConfig, PropagationError},
    state::Acceleration,
    Dop853, DynamicsState, IntegratorTolerances, PrincipiaError,
};
use qtty::{dynamics::GravitationalParameter, Second};

use crate::astro::dynamics::{propagation::Propagator, DynamicsContext, OrbitState};
use crate::coordinates::centers::Geocentric;
use crate::qtty::{Kilometer, KmPerSeconds};
use crate::time::{Time, TT};
use crate::trajectory::{
    EventSide, FiniteTrajectory, PiecewiseTrajectory, StateTrajectory, Validity, ValidityError,
};

/// Propagator families considered by the maneuver capability check.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PropagatorKind {
    /// Adaptive numerical two-body integration.
    Numerical,
    /// Analytical two-body Kepler propagation.
    Kepler,
    /// Mean-element DSST. Not enabled for maneuvers.
    Dsst,
    /// SGP4/SDP4 TLE propagation. Not enabled for maneuvers.
    Sgp4,
}

/// Maneuver class used by the capability check.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ManeuverClass {
    /// Instantaneous velocity reset.
    Impulse,
    /// Finite-duration thrust arc.
    Finite,
}

/// Supported maneuver classes for one propagator family.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct Capability {
    /// Impulsive resets can be applied and the propagator restarted.
    pub impulses: bool,
    /// Finite thrust can be integrated with mass depletion.
    pub finite_burns: bool,
}

impl PropagatorKind {
    /// Declared maneuver support. DSST and SGP4 report no support.
    #[must_use]
    pub const fn capability(self) -> Capability {
        match self {
            Self::Numerical => Capability {
                impulses: true,
                finite_burns: true,
            },
            Self::Kepler => Capability {
                impulses: true,
                finite_burns: false,
            },
            Self::Dsst | Self::Sgp4 => Capability {
                impulses: false,
                finite_burns: false,
            },
        }
    }

    /// Reject a maneuver class that this propagator does not support.
    ///
    /// # Errors
    /// Returns [`ManeuverError::Unsupported`] when the class is not declared.
    pub fn require(self, class: ManeuverClass) -> Result<(), ManeuverError> {
        let supported = match class {
            ManeuverClass::Impulse => self.capability().impulses,
            ManeuverClass::Finite => self.capability().finite_burns,
        };
        if supported {
            Ok(())
        } else {
            Err(ManeuverError::Unsupported {
                propagator: self,
                class,
            })
        }
    }
}

/// Control rejected by [`SamplingPolicy::new`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SamplingParameter {
    /// Output spacing.
    Cadence,
    /// Fixed step of a finite burn.
    FiniteStep,
    /// Step budget of one coast.
    MaxSteps,
}

/// Explicit sampling and integration controls. Every value is required.
#[derive(Debug, Clone, Copy)]
pub struct SamplingPolicy {
    cadence: Second,
    finite_step: Second,
    tolerances: IntegratorTolerances,
    max_steps: usize,
    reset_side: EventSide,
}

impl SamplingPolicy {
    /// Validate the controls.
    ///
    /// - `cadence`: output spacing on each continuous arc.
    /// - `finite_step`: fixed step used only while a finite burn is active.
    /// - `tolerances`, `max_steps`: numerical coast controls.
    /// - `reset_side`: side that [`StateTrajectory::state_at`] and
    ///   [`GeocentricTrajectory::position_at`](crate::trajectory::GeocentricTrajectory::position_at) return exactly at an impulse.
    ///
    /// # Errors
    /// Returns [`ManeuverError::InvalidPolicy`] when a duration is not finite
    /// and positive or the step budget is zero.
    pub fn new(
        cadence: Second,
        finite_step: Second,
        tolerances: IntegratorTolerances,
        max_steps: usize,
        reset_side: EventSide,
    ) -> Result<Self, ManeuverError> {
        let positive = |value: Second| value.is_finite() && value.value() > 0.0;
        for (valid, parameter) in [
            (positive(cadence), SamplingParameter::Cadence),
            (positive(finite_step), SamplingParameter::FiniteStep),
            (max_steps > 0, SamplingParameter::MaxSteps),
        ] {
            if !valid {
                return Err(ManeuverError::InvalidPolicy { parameter });
            }
        }
        Ok(Self {
            cadence,
            finite_step,
            tolerances,
            max_steps,
            reset_side,
        })
    }

    /// Output spacing on each continuous arc.
    #[must_use]
    pub const fn cadence(&self) -> Second {
        self.cadence
    }

    /// Side returned at an impulse epoch when the query does not choose one.
    #[must_use]
    pub const fn reset_side(&self) -> EventSide {
        self.reset_side
    }
}

/// One date-triggered inertial impulse.
#[non_exhaustive]
pub struct ImpulseCommand<F: InertialFrame> {
    /// Stable identifier used in reports.
    pub id: u64,
    /// Simultaneous-impulse order. Ignored when the plan rejects ties.
    pub priority: u32,
    /// Exact TT epoch of the impulse.
    pub epoch: Time<TT>,
    /// Inertial velocity increment in km/s.
    pub delta: Velocity<F>,
    /// `None` keeps mass constant. `Some` applies the ideal rocket equation.
    pub engine: Option<Exhaust>,
}

impl<F: InertialFrame> ImpulseCommand<F> {
    /// Impulse with priority 0 that keeps the mass constant.
    #[must_use]
    pub const fn new(id: u64, epoch: Time<TT>, delta: Velocity<F>) -> Self {
        Self {
            id,
            priority: 0,
            epoch,
            delta,
            engine: None,
        }
    }

    /// Order of this impulse among simultaneous ones.
    #[must_use]
    pub const fn with_priority(mut self, priority: u32) -> Self {
        self.priority = priority;
        self
    }

    /// Consume propellant according to the ideal rocket equation.
    #[must_use]
    pub const fn with_engine(mut self, engine: Exhaust) -> Self {
        self.engine = Some(engine);
        self
    }
}

/// One date-triggered finite burn with inertial steering.
#[non_exhaustive]
pub struct FiniteCommand<F: InertialFrame> {
    /// Stable identifier used in reports.
    pub id: u64,
    /// Ignition epoch. The burn owns `[start, stop)`.
    pub start: Time<TT>,
    /// Exclusive cutoff epoch.
    pub stop: Time<TT>,
    /// Constant commanded thrust.
    pub thrust: Thrust,
    /// Inertial thrust direction.
    pub direction: Direction<F>,
    /// Engine used for mass flow.
    pub exhaust: Exhaust,
}

impl<F: InertialFrame> FiniteCommand<F> {
    /// Constant thrust along a fixed inertial `direction` over `[start, stop)`.
    #[must_use]
    pub const fn new(
        id: u64,
        start: Time<TT>,
        stop: Time<TT>,
        thrust: Thrust,
        direction: Direction<F>,
        exhaust: Exhaust,
    ) -> Self {
        Self {
            id,
            start,
            stop,
            thrust,
            direction,
            exhaust,
        }
    }
}

/// Validated date-triggered maneuver schedule.
pub struct ManeuverSchedule<F: InertialFrame> {
    impulses: Vec<ImpulseCommand<F>>,
    finites: Vec<FiniteCommand<F>>,
    plan: Plan<TT>,
}

impl<F: InertialFrame> Increment<TT, Geocentric, F> for Velocity<F> {
    fn resolve(
        &self,
        _before: &DynamicsState<TT, Geocentric, F>,
    ) -> Result<Velocity<F>, apside::impulsive::Error> {
        Ok(*self)
    }
}

impl<F: InertialFrame> ManeuverSchedule<F> {
    /// Validate identifiers, epochs and overlaps before any propagation.
    ///
    /// # Errors
    /// Returns [`ManeuverError::Conflict`] when Apside rejects the plan, or
    /// [`ManeuverError::EmptyBurn`] when a finite interval is empty.
    pub fn new(
        impulses: Vec<ImpulseCommand<F>>,
        finites: Vec<FiniteCommand<F>>,
        policy: Policy,
    ) -> Result<Self, ManeuverError> {
        let mut actions = Vec::new();
        for command in &impulses {
            actions.push(Action::impulse(command.id, command.epoch, command.priority));
        }
        for command in &finites {
            if command.stop <= command.start {
                return Err(ManeuverError::EmptyBurn { id: command.id });
            }
            actions.push(Action::burn(command.id, command.start, command.stop));
        }
        let plan = Plan::new(actions, policy)?;
        Ok(Self {
            impulses,
            finites,
            plan,
        })
    }

    fn impulse(&self, id: u64) -> Option<&ImpulseCommand<F>> {
        self.impulses.iter().find(|command| command.id == id)
    }

    fn finite(&self, id: u64) -> Option<&FiniteCommand<F>> {
        self.finites.iter().find(|command| command.id == id)
    }
}

/// One stored sample on a continuous arc.
#[non_exhaustive]
pub struct TrajectorySample<F: InertialFrame> {
    /// Sample epoch.
    pub epoch: Time<TT>,
    /// Side represented by this sample.
    pub side: EventSide,
    /// Cartesian motion and mass.
    pub state: MassiveState<TT, Geocentric, F>,
}

/// Left and right states recorded at one impulse, or the identical states at
/// a finite-burn boundary.
#[non_exhaustive]
pub struct ResetRecord<F: InertialFrame> {
    /// Maneuver identifier.
    pub id: u64,
    /// Boundary epoch.
    pub epoch: Time<TT>,
    /// Incoming state.
    pub left: MassiveState<TT, Geocentric, F>,
    /// Outgoing state.
    pub right: MassiveState<TT, Geocentric, F>,
}

/// Trajectory of an executed maneuver schedule.
///
/// It is complete, or partial up to the last committed state: inspect
/// [`Self::status`]. [`FiniteTrajectory::validity`] always ends at that state.
pub struct ManeuverTrajectory<F: InertialFrame> {
    validity: Validity<TT>,
    samples: Vec<TrajectorySample<F>>,
    resets: Vec<ResetRecord<F>>,
    reports: Vec<Report<TT>>,
    reset_side: EventSide,
    status: RunStatus,
}

/// Why a maneuver run stopped before its requested end.
#[derive(Debug)]
#[non_exhaustive]
pub enum StopCause {
    /// A finite burn used all the available propellant before its cutoff.
    PropellantExhausted,
    /// A coast or an action failed.
    Failed(ManeuverError),
}

/// Terminal status of a maneuver run.
#[derive(Debug)]
pub enum RunStatus {
    /// Every scheduled action completed and the end epoch was reached.
    Complete,
    /// Execution stopped after the last committed state.
    Partial {
        /// Action that failed, if the failure belonged to a maneuver.
        failed_id: Option<u64>,
        /// Reason, with its original error.
        cause: StopCause,
    },
}

impl RunStatus {
    /// True when every action ran and the end epoch was reached.
    #[must_use]
    pub const fn is_complete(&self) -> bool {
        matches!(self, Self::Complete)
    }
}

/// Recoverable maneuver failure.
///
/// [`propagate_schedule`] returns it when nothing was committed. A failure
/// after the start is stored in [`RunStatus::Partial`] instead, next to the
/// states computed before it.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum ManeuverError {
    /// Sampling or integration control is unusable.
    #[error("maneuver sampling policy has an unusable {parameter:?}")]
    InvalidPolicy {
        /// Rejected control.
        parameter: SamplingParameter,
    },
    /// A finite burn does not end after it starts.
    #[error("finite burn {id} does not end after its ignition")]
    EmptyBurn {
        /// Identifier of the burn.
        id: u64,
    },
    /// Apside rejected overlapping or duplicate actions.
    #[error("maneuver schedule conflict: {0}")]
    Conflict(#[from] Conflict),
    /// An action does not lie inside the propagated span.
    #[error("maneuver {id} is outside the propagated span")]
    ActionOutsideSpan {
        /// Identifier of the action.
        id: u64,
    },
    /// The initial epoch and the end epoch do not form an interval.
    #[error("maneuver span: {0}")]
    Span(#[from] ValidityError),
    /// The initial motion is not finite.
    #[error("maneuver initial state is not finite")]
    NonFiniteState,
    /// The selected propagator does not support the requested maneuver class.
    #[error("{propagator:?} propagation does not support {class:?} maneuvers")]
    Unsupported {
        /// Requested propagator family.
        propagator: PropagatorKind,
        /// Requested maneuver class.
        class: ManeuverClass,
    },
    /// An impulse-only model cannot supply finite-thrust dynamics.
    #[error("custom coast propagation requires an impulse-only schedule")]
    FiniteBurnUnsupported,
    /// The coast did not return a finite state at the requested epoch.
    #[error("coast returned an invalid state or an unexpected epoch")]
    InvalidCoast,
    /// The configured numerical propagator failed.
    #[error("configured coast failed: {0}")]
    Dynamics(#[from] crate::astro::dynamics::DynamicsError),
    /// The query epoch lies outside the propagated span.
    #[error("epoch {epoch} is outside the maneuver trajectory [{}, {}]", validity.start(), validity.end())]
    OutsideCoverage {
        /// Requested epoch.
        epoch: Time<TT>,
        /// Propagated span.
        validity: Validity<TT>,
    },
    /// An impulsive reset was rejected.
    #[error("impulsive reset failed: {0}")]
    Impulse(#[source] apside::impulsive::Error),
    /// The analytical two-body coast failed.
    #[error("two-body coast failed: {0}")]
    Kepler(#[from] apside::problem::PropagationError),
    /// The numerical coast failed.
    #[error("numerical coast failed: {0}")]
    Numerical(#[from] PropagationError),
    /// Thrust, mass flow or acceleration of a finite burn could not be
    /// evaluated, or the burn would consume the dry mass.
    #[error("finite burn failed: {0}")]
    Burn(#[source] PrincipiaError),
}

impl<F: InertialFrame> ManeuverTrajectory<F> {
    /// Stored samples, including both sides of every impulse.
    #[must_use]
    pub fn samples(&self) -> &[TrajectorySample<F>] {
        &self.samples
    }

    /// Recorded impulse and burn boundaries in execution order.
    #[must_use]
    pub fn resets(&self) -> &[ResetRecord<F>] {
        &self.resets
    }

    /// Mass and delta-v reports in execution order.
    #[must_use]
    pub fn reports(&self) -> &[Report<TT>] {
        &self.reports
    }

    /// Completion or partial-failure status.
    #[must_use]
    pub fn status(&self) -> &RunStatus {
        &self.status
    }

    /// Motion and mass at `epoch` on the requested side.
    ///
    /// `side` matters only at an impulse. Interpolation stays between
    /// neighbouring samples of one continuous arc.
    ///
    /// # Errors
    /// Returns [`ManeuverError::OutsideCoverage`] when `epoch` is outside the
    /// span.
    pub fn massive_state_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<MassiveState<TT, Geocentric, F>, ManeuverError> {
        // Simultaneous impulses leave several records at one epoch: the
        // incoming state is the first left side, the outgoing state the last
        // right side.
        let mut at_epoch = self.resets.iter().filter(|reset| reset.epoch == epoch);
        let one_sided = match side {
            EventSide::Left => at_epoch.next().map(|reset| &reset.left),
            EventSide::Right => at_epoch.next_back().map(|reset| &reset.right),
        };
        if let Some(state) = one_sided {
            return Ok(clone_state(state));
        }
        let next = self.samples.partition_point(|sample| sample.epoch <= epoch);
        let outside = || ManeuverError::OutsideCoverage {
            epoch,
            validity: self.validity,
        };
        let left = self.samples[..next].last().ok_or_else(outside)?;
        if left.epoch == epoch {
            return Ok(clone_state(&left.state));
        }
        let right = self.samples.get(next).ok_or_else(outside)?;
        Ok(hermite_state(&left.state, &right.state, epoch))
    }
}

impl<F: InertialFrame> crate::trajectory::Trajectory<MassiveState<TT, Geocentric, F>>
    for ManeuverTrajectory<F>
{
    type Error = ManeuverError;
    fn evaluate(&self, epoch: Time<TT>) -> Result<MassiveState<TT, Geocentric, F>, Self::Error> {
        self.massive_state_on(epoch, self.reset_side)
    }
    fn evaluate_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<MassiveState<TT, Geocentric, F>, Self::Error> {
        self.massive_state_on(epoch, side)
    }
    fn sample_boundaries(&self) -> Vec<Time<TT>> {
        self.boundaries()
    }
}

impl<F: InertialFrame> crate::trajectory::Trajectory<Position<Geocentric, F, Kilometer>>
    for ManeuverTrajectory<F>
{
    type Error = ManeuverError;

    fn evaluate(&self, epoch: Time<TT>) -> Result<Position<Geocentric, F, Kilometer>, Self::Error> {
        Ok(self.state_at(epoch)?.position)
    }
}

impl<F: InertialFrame> crate::trajectory::Trajectory<DynamicsState<TT, Geocentric, F>>
    for ManeuverTrajectory<F>
{
    type Error = ManeuverError;
    fn evaluate(&self, epoch: Time<TT>) -> Result<DynamicsState<TT, Geocentric, F>, Self::Error> {
        self.state_on(epoch, self.reset_side)
    }

    fn evaluate_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<DynamicsState<TT, Geocentric, F>, Self::Error> {
        Ok(self.massive_state_on(epoch, side)?.motion)
    }

    /// Impulse epochs and finite-burn ignition and cutoff epochs.
    fn sample_boundaries(&self) -> Vec<Time<TT>> {
        let mut epochs: Vec<_> = self
            .resets
            .iter()
            .map(|reset| reset.epoch)
            .filter(|epoch| *epoch > self.validity.start() && *epoch < self.validity.end())
            .collect();
        epochs.dedup();
        epochs
    }
}

impl<F: InertialFrame> FiniteTrajectory for ManeuverTrajectory<F> {
    fn validity(&self) -> Validity<TT> {
        self.validity
    }
}

impl<F: InertialFrame> PiecewiseTrajectory<DynamicsState<TT, Geocentric, F>>
    for ManeuverTrajectory<F>
{
}

/// Propagate `initial` to `end` while executing `schedule`.
///
/// The returned trajectory always contains the last committed state. A
/// mechanical failure after the start is reported through
/// [`ManeuverTrajectory::status`].
///
/// # Errors
/// Returns a [`ManeuverError`] when the policy, schedule or propagator
/// capability is invalid before propagation starts.
pub fn propagate_schedule<F: InertialFrame>(
    initial: MassiveState<TT, Geocentric, F>,
    end: Time<TT>,
    schedule: &ManeuverSchedule<F>,
    propagator: PropagatorKind,
    policy: SamplingPolicy,
    mu: GravitationalParameter,
) -> Result<ManeuverTrajectory<F>, ManeuverError> {
    if !schedule.finites.is_empty() {
        propagator.require(ManeuverClass::Finite)?;
    }
    if !schedule.impulses.is_empty() {
        propagator.require(ManeuverClass::Impulse)?;
    }
    let coast = BuiltInCoast {
        propagator,
        mu,
        policy,
    };
    run_schedule(
        initial,
        end,
        schedule,
        &coast,
        policy.cadence,
        policy.reset_side,
        Some((mu, policy.finite_step)),
    )
}

/// Restartable Cartesian coast between impulses. The model must accept a
/// velocity reset and return motion at the requested TT epoch. The schedule
/// owns mass and applies impulses. A coast must preserve mass and must not
/// introduce unreported discontinuities within a step.
pub trait Coast<F: InertialFrame> {
    /// Advance from the supplied state to a later epoch. The mass includes
    /// all preceding resets. Mass-dependent models must derive their force
    /// parameters from it. The returned motion leaves the mass unchanged.
    fn advance(
        &self,
        state: &MassiveState<TT, Geocentric, F>,
        epoch: Time<TT>,
    ) -> Result<OrbitState<Geocentric, F>, ManeuverError>;
}

impl<F: InertialFrame> Coast<F> for KeplerProblem<Geocentric, F> {
    fn advance(
        &self,
        state: &MassiveState<TT, Geocentric, F>,
        epoch: Time<TT>,
    ) -> Result<OrbitState<Geocentric, F>, ManeuverError> {
        Ok(crate::astro::dynamics::propagation::kepler_step(
            self,
            &state.motion,
            epoch,
        )?)
    }
}

/// The prepared numerical model uses its configured parameters unchanged.
/// For a force that depends on changing mass, implement Coast and update
/// the force parameters from the supplied mass before integrating.
impl<I, F, FM> Coast<F> for Propagator<I, Geocentric, F, FM>
where
    F: InertialFrame + crate::trajectory::NonRotatingFrame,
    I: principia::AdaptiveStepper<DynamicsContext, TT, Geocentric, F>,
    FM: AccelerationModel<DynamicsContext, TT, Geocentric, F>,
{
    fn advance(
        &self,
        state: &MassiveState<TT, Geocentric, F>,
        epoch: Time<TT>,
    ) -> Result<OrbitState<Geocentric, F>, ManeuverError> {
        use crate::astro::dynamics::propagation::PropagateTo;
        Ok(self.propagate_to(&state.motion, epoch)?)
    }
}

/// Execute an impulse-only schedule with a prepared coast model. The model
/// owns integration controls. Cadence controls the interpolation nodes and
/// the reset side selects the default sample at each impulse.
///
/// Invalid schedules and cadence fail before execution. A coast failure
/// produces a partial trajectory with the last committed sample.
pub fn propagate_impulses_with<F: InertialFrame>(
    initial: MassiveState<TT, Geocentric, F>,
    end: Time<TT>,
    schedule: &ManeuverSchedule<F>,
    coast: &(impl Coast<F> + ?Sized),
    cadence: Second,
    reset_side: EventSide,
) -> Result<ManeuverTrajectory<F>, ManeuverError> {
    if !schedule.finites.is_empty() {
        return Err(ManeuverError::FiniteBurnUnsupported);
    }
    if !cadence.is_finite() || cadence.value() <= 0.0 {
        return Err(ManeuverError::InvalidPolicy {
            parameter: SamplingParameter::Cadence,
        });
    }
    run_schedule(initial, end, schedule, coast, cadence, reset_side, None)
}

fn run_schedule<F: InertialFrame, P: Coast<F> + ?Sized>(
    initial: MassiveState<TT, Geocentric, F>,
    end: Time<TT>,
    schedule: &ManeuverSchedule<F>,
    coast: &P,
    cadence: Second,
    reset_side: EventSide,
    finite: Option<(GravitationalParameter, Second)>,
) -> Result<ManeuverTrajectory<F>, ManeuverError> {
    if !initial.motion.is_finite() {
        return Err(ManeuverError::NonFiniteState);
    }
    let span = Validity::new(initial.motion.epoch, end)?;
    for command in &schedule.impulses {
        if !span.contains(command.epoch) {
            return Err(ManeuverError::ActionOutsideSpan { id: command.id });
        }
    }
    for command in &schedule.finites {
        if !span.contains(command.start) || !span.contains(command.stop) {
            return Err(ManeuverError::ActionOutsideSpan { id: command.id });
        }
    }

    let mut engine = Engine {
        state: clone_state(&initial),
        samples: Vec::new(),
        resets: Vec::new(),
        reports: Vec::new(),
        coast,
        cadence,
        finite,
        status: RunStatus::Complete,
    };
    engine.push_sample(EventSide::Right);

    for action in schedule.plan.actions() {
        if !engine.status.is_complete() {
            break;
        }
        if let Err(error) = engine.execute(schedule, action) {
            engine.status = RunStatus::Partial {
                failed_id: Some(action.id),
                cause: StopCause::Failed(error),
            };
            break;
        }
    }
    if engine.status.is_complete() && engine.state.motion.epoch < end {
        if let Err(error) = engine.coast_to(end) {
            engine.status = RunStatus::Partial {
                failed_id: None,
                cause: StopCause::Failed(error),
            };
        }
    }

    Ok(ManeuverTrajectory {
        validity: Validity::new(span.start(), engine.state.motion.epoch)?,
        samples: engine.samples,
        resets: engine.resets,
        reports: engine.reports,
        reset_side,
        status: engine.status,
    })
}

struct Engine<'a, F: InertialFrame, P: ?Sized> {
    state: MassiveState<TT, Geocentric, F>,
    samples: Vec<TrajectorySample<F>>,
    resets: Vec<ResetRecord<F>>,
    reports: Vec<Report<TT>>,
    coast: &'a P,
    cadence: Second,
    finite: Option<(GravitationalParameter, Second)>,
    status: RunStatus,
}

impl<F: InertialFrame, P: Coast<F> + ?Sized> Engine<'_, F, P> {
    fn execute(
        &mut self,
        schedule: &ManeuverSchedule<F>,
        action: &Action<TT>,
    ) -> Result<(), ManeuverError> {
        if let Some(command) = schedule.impulse(action.id) {
            return self.apply_impulse(command);
        }
        let command = schedule
            .finite(action.id)
            .expect("every plan action was built from a command of this schedule");
        self.apply_finite(command)
    }

    fn apply_impulse(&mut self, command: &ImpulseCommand<F>) -> Result<(), ManeuverError> {
        self.coast_to(command.epoch)?;
        let left = clone_state(&self.state);
        self.push_sample(EventSide::Left);
        let mut impulse = Impulse::new(Trigger::Date(command.epoch), command.delta, command.engine);
        let right = impulse
            .fire(&left, Mode::ForwardReset)
            .map_err(ManeuverError::Impulse)?;
        let propellant = left.mass.total() - right.mass.total();
        let scalar = (right.motion.velocity - left.motion.velocity).magnitude();
        self.state = right;
        self.resets.push(ResetRecord {
            id: command.id,
            epoch: command.epoch,
            left,
            right: clone_state(&self.state),
        });
        self.push_sample(EventSide::Right);
        self.reports.push(Report {
            id: command.id,
            start: command.epoch,
            elapsed: Second::zero(),
            receipt: Receipt::instant(command.epoch, propellant, scalar),
        });
        Ok(())
    }

    fn apply_finite(&mut self, command: &FiniteCommand<F>) -> Result<(), ManeuverError> {
        let (mu, step) = self.finite.ok_or(ManeuverError::FiniteBurnUnsupported)?;
        self.coast_to(command.start)?;
        let left = clone_state(&self.state);
        self.push_sample(EventSide::Left);
        self.resets.push(ResetRecord {
            id: command.id,
            epoch: command.start,
            left: clone_state(&left),
            right: clone_state(&left),
        });

        let start_mass = left.mass.total();
        let mut scalar = KmPerSeconds::zero();
        while self.state.motion.epoch < command.stop {
            let next = (self.state.motion.epoch + step).min(command.stop);
            let (advanced, delivered) = rk4_burn(&self.state, next, command, mu)?;
            scalar += delivered;
            self.state = advanced;
            self.push_sample(EventSide::Right);
            if self.state.mass.dry() == Some(self.state.mass.total()) {
                break;
            }
        }

        let exhausted = self.state.mass.dry() == Some(self.state.mass.total())
            && self.state.motion.epoch < command.stop;
        let outcome = if exhausted {
            Outcome::Exhausted
        } else {
            Outcome::Complete
        };
        let receipt = Receipt {
            end: self.state.motion.epoch,
            propellant: start_mass - self.state.mass.total(),
            scalar_delta_v: scalar,
            outcome,
        };
        self.resets.push(ResetRecord {
            id: command.id,
            epoch: self.state.motion.epoch,
            left: clone_state(&self.state),
            right: clone_state(&self.state),
        });
        self.reports.push(Report {
            id: command.id,
            start: command.start,
            elapsed: receipt.end - command.start,
            receipt,
        });
        if exhausted {
            self.status = RunStatus::Partial {
                failed_id: Some(command.id),
                cause: StopCause::PropellantExhausted,
            };
        }
        Ok(())
    }

    fn coast_to(&mut self, epoch: Time<TT>) -> Result<(), ManeuverError> {
        let mut cursor = self.state.motion.epoch;
        while cursor < epoch {
            let next = (cursor + self.cadence).min(epoch);
            if next <= cursor {
                return Err(ManeuverError::InvalidCoast);
            }
            let motion = self.coast.advance(&self.state, next)?;
            if motion.epoch != next || !motion.is_finite() {
                return Err(ManeuverError::InvalidCoast);
            }
            self.state.motion = motion;
            self.push_sample(EventSide::Right);
            cursor = next;
        }
        Ok(())
    }

    fn push_sample(&mut self, side: EventSide) {
        self.samples.push(TrajectorySample {
            epoch: self.state.motion.epoch,
            side,
            state: clone_state(&self.state),
        });
    }
}

fn clone_state<F: InertialFrame>(
    state: &MassiveState<TT, Geocentric, F>,
) -> MassiveState<TT, Geocentric, F> {
    MassiveState {
        motion: state.motion,
        mass: state.mass,
    }
}

struct BuiltInCoast {
    propagator: PropagatorKind,
    mu: GravitationalParameter,
    policy: SamplingPolicy,
}

impl<F: InertialFrame> Coast<F> for BuiltInCoast {
    fn advance(
        &self,
        state: &MassiveState<TT, Geocentric, F>,
        epoch: Time<TT>,
    ) -> Result<OrbitState<Geocentric, F>, ManeuverError> {
        match self.propagator {
            PropagatorKind::Kepler => {
                KeplerProblem::<Geocentric, F>::new(self.mu).advance(state, epoch)
            }
            PropagatorKind::Numerical => {
                let cfg =
                    PropagationConfig::<(), TT, Geocentric, F>::new(state.motion.epoch, epoch)
                        .with_tolerances(self.policy.tolerances)
                        .with_max_steps(self.policy.max_steps);
                let result = propagate(
                    &Dop853::new(self.policy.tolerances),
                    &TwoBody::new(self.mu),
                    state.motion,
                    &cfg,
                    &(),
                )?;
                result
                    .samples
                    .last()
                    .copied()
                    .ok_or(ManeuverError::InvalidCoast)
            }
            PropagatorKind::Dsst | PropagatorKind::Sgp4 => Err(ManeuverError::Unsupported {
                propagator: self.propagator,
                class: ManeuverClass::Impulse,
            }),
        }
    }
}

struct BurnDerivative {
    vx: f64,
    vy: f64,
    vz: f64,
    ax: f64,
    ay: f64,
    az: f64,
    mdot: f64,
    thrust: f64,
}

fn rk4_burn<F: InertialFrame>(
    state: &MassiveState<TT, Geocentric, F>,
    epoch: Time<TT>,
    command: &FiniteCommand<F>,
    mu: GravitationalParameter,
) -> Result<(MassiveState<TT, Geocentric, F>, KmPerSeconds), ManeuverError> {
    let dt = epoch - state.motion.epoch;
    let half = Second::new(dt.value() * 0.5);
    let k1 = burn_derivative(state, command, mu)?;
    let k2 = burn_derivative(&advance_massive(state, &k1, half)?, command, mu)?;
    let k3 = burn_derivative(&advance_massive(state, &k2, half)?, command, mu)?;
    let k4 = burn_derivative(&advance_massive(state, &k3, dt)?, command, mu)?;
    let h = dt.value();
    let next = MassiveState {
        motion: DynamicsState::new(
            epoch,
            Position::new(
                state.motion.position.x().value()
                    + h * (k1.vx + 2.0 * k2.vx + 2.0 * k3.vx + k4.vx) / 6.0,
                state.motion.position.y().value()
                    + h * (k1.vy + 2.0 * k2.vy + 2.0 * k3.vy + k4.vy) / 6.0,
                state.motion.position.z().value()
                    + h * (k1.vz + 2.0 * k2.vz + 2.0 * k3.vz + k4.vz) / 6.0,
            ),
            Velocity::new(
                state.motion.velocity.x().value()
                    + h * (k1.ax + 2.0 * k2.ax + 2.0 * k3.ax + k4.ax) / 6.0,
                state.motion.velocity.y().value()
                    + h * (k1.ay + 2.0 * k2.ay + 2.0 * k3.ay + k4.ay) / 6.0,
                state.motion.velocity.z().value()
                    + h * (k1.az + 2.0 * k2.az + 2.0 * k3.az + k4.az) / 6.0,
            ),
        ),
        mass: Mass::new(
            Kg::new(
                state.mass.total().value()
                    + h * (k1.mdot + 2.0 * k2.mdot + 2.0 * k3.mdot + k4.mdot) / 6.0,
            ),
            state.mass.dry(),
        )
        .map_err(ManeuverError::Burn)?,
    };
    let delivered =
        KmPerSeconds::new(h * (k1.thrust + 2.0 * k2.thrust + 2.0 * k3.thrust + k4.thrust) / 6.0);
    Ok((next, delivered))
}

fn burn_derivative<F: InertialFrame>(
    state: &MassiveState<TT, Geocentric, F>,
    command: &FiniteCommand<F>,
    mu: GravitationalParameter,
) -> Result<BurnDerivative, ManeuverError> {
    let gravity = TwoBody::new(mu)
        .acceleration(&state.motion, &())
        .map_err(ManeuverError::Burn)?;
    let output = Output::engine(command.thrust, command.direction, command.exhaust)
        .map_err(ManeuverError::Burn)?;
    let accel = state
        .mass
        .acceleration(output.force, gravity)
        .map_err(ManeuverError::Burn)?;
    let thrust = state
        .mass
        .acceleration(output.force, Acceleration::<F>::new(0.0, 0.0, 0.0))
        .map_err(ManeuverError::Burn)?
        .magnitude()
        .value();
    Ok(BurnDerivative {
        vx: state.motion.velocity.x().value(),
        vy: state.motion.velocity.y().value(),
        vz: state.motion.velocity.z().value(),
        ax: accel.x().value(),
        ay: accel.y().value(),
        az: accel.z().value(),
        mdot: output.rate.value(),
        thrust,
    })
}

fn advance_massive<F: InertialFrame>(
    state: &MassiveState<TT, Geocentric, F>,
    deriv: &BurnDerivative,
    dt: Second,
) -> Result<MassiveState<TT, Geocentric, F>, ManeuverError> {
    let h = dt.value();
    Ok(MassiveState {
        motion: DynamicsState::new(
            state.motion.epoch + dt,
            Position::new(
                state.motion.position.x().value() + h * deriv.vx,
                state.motion.position.y().value() + h * deriv.vy,
                state.motion.position.z().value() + h * deriv.vz,
            ),
            Velocity::new(
                state.motion.velocity.x().value() + h * deriv.ax,
                state.motion.velocity.y().value() + h * deriv.ay,
                state.motion.velocity.z().value() + h * deriv.az,
            ),
        ),
        mass: Mass::new(
            Kg::new(state.mass.total().value() + h * deriv.mdot),
            state.mass.dry(),
        )
        .map_err(ManeuverError::Burn)?,
    })
}

/// Cubic Hermite motion and linear mass between two samples of one arc.
///
/// The velocity is the derivative of the interpolated position.
fn hermite_state<F: InertialFrame>(
    left: &MassiveState<TT, Geocentric, F>,
    right: &MassiveState<TT, Geocentric, F>,
    epoch: Time<TT>,
) -> MassiveState<TT, Geocentric, F> {
    let h = (right.motion.epoch - left.motion.epoch).value();
    let t = (epoch - left.motion.epoch).value() / h;
    let (p0, p1) = (&left.motion.position, &right.motion.position);
    let (v0, v1) = (&left.motion.velocity, &right.motion.velocity);
    let position = |p0: f64, p1: f64, v0: f64, v1: f64| {
        let chord = p1 - p0;
        p0 + t
            * (h * v0 + t * (3.0 * chord - h * (2.0 * v0 + v1) + t * (h * (v0 + v1) - 2.0 * chord)))
    };
    let velocity = |p0: f64, p1: f64, v0: f64, v1: f64| {
        let mean = (p1 - p0) / h;
        v0 + t * (2.0 * (3.0 * mean - 2.0 * v0 - v1) + 3.0 * t * (v0 + v1 - 2.0 * mean))
    };
    let axes = [
        (p0.x(), p1.x(), v0.x(), v1.x()),
        (p0.y(), p1.y(), v0.y(), v1.y()),
        (p0.z(), p1.z(), v0.z(), v1.z()),
    ]
    .map(|(p0, p1, v0, v1)| (p0.value(), p1.value(), v0.value(), v1.value()));
    let [x, y, z] = axes.map(|(p0, p1, v0, v1)| position(p0, p1, v0, v1));
    let [vx, vy, vz] = axes.map(|(p0, p1, v0, v1)| velocity(p0, p1, v0, v1));
    let (m0, m1) = (left.mass.total().value(), right.mass.total().value());
    MassiveState {
        motion: DynamicsState::new(epoch, Position::new(x, y, z), Velocity::new(vx, vy, vz)),
        // Both ends respect the dry mass, so every value between them does.
        mass: Mass::new(Kg::new(m0 + t * (m1 - m0)), left.mass.dry()).unwrap_or(left.mass),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astro::dynamics::GM_EARTH;
    use crate::coordinates::frames::ICRS;
    use crate::trajectory::KeplerTrajectory;

    fn initial() -> MassiveState<TT, Geocentric, ICRS> {
        MassiveState {
            motion: DynamicsState::new(
                Time::<TT>::new(8.0e8),
                Position::new(7_000.0, 0.0, 0.0),
                Velocity::new(0.0, 7.5, 0.3),
            ),
            mass: Mass::new(Kg::new(500.0), None).unwrap(),
        }
    }

    #[test]
    fn sample_envelope_misses_a_hermite_interior_extremum() {
        let mut left = initial();
        left.motion.velocity = Velocity::new(4.0, 0.0, 0.0);
        let mut right = clone_state(&left);
        right.motion.epoch = left.motion.epoch + Second::new(100.0);
        right.motion.velocity = Velocity::new(-4.0, 0.0, 0.0);
        let midpoint = hermite_state(&left, &right, left.motion.epoch + Second::new(50.0));
        let estimate = crate::trajectory::MotionBoundsEstimate::from_states(
            [&left.motion, &right.motion],
            1.01,
        )
        .unwrap();
        assert!((midpoint.motion.position_norm() - 7_100.0).abs() < 1e-10);
        assert!(midpoint.motion.position_norm() > estimate.max_radius().value());
        assert_eq!(midpoint.motion.velocity_norm(), 0.0);
    }

    fn policy(cadence: f64) -> SamplingPolicy {
        SamplingPolicy::new(
            Second::new(cadence),
            Second::new(1.0),
            IntegratorTolerances::uniform(1e-10, 1e-9, 1e-12),
            10_000,
            EventSide::Right,
        )
        .unwrap()
    }

    fn run(
        impulses: Vec<ImpulseCommand<ICRS>>,
        policy_for_ties: Policy,
    ) -> ManeuverTrajectory<ICRS> {
        let schedule = ManeuverSchedule::new(impulses, Vec::new(), policy_for_ties).unwrap();
        propagate_schedule(
            initial(),
            initial().motion.epoch + Second::new(1_200.0),
            &schedule,
            PropagatorKind::Kepler,
            policy(60.0),
            GM_EARTH,
        )
        .unwrap()
    }

    #[test]
    fn interpolated_states_stay_within_the_documented_error() {
        let trajectory = run(Vec::new(), Policy::Reject);
        let kepler = KeplerTrajectory::new(initial().motion, GM_EARTH).unwrap();
        for k in 0..400 {
            let epoch = initial().motion.epoch + Second::new(f64::from(k) * 2.9);
            let sampled = trajectory.state_at(epoch).unwrap();
            let exact = kepler.state_at(epoch).unwrap();
            let position = (sampled.position - exact.position).magnitude().value();
            let velocity = (sampled.velocity - exact.velocity).magnitude().value();
            assert!(position < 5.0e-4, "{position} km at sample {k}");
            assert!(velocity < 5.0e-5, "{velocity} km/s at sample {k}");
        }
    }

    #[test]
    fn simultaneous_impulses_expose_the_state_before_and_after_all_of_them() {
        let epoch = initial().motion.epoch + Second::new(300.0);
        let kick = |id, dv| {
            ImpulseCommand::new(id, epoch, Velocity::new(0.0, 0.0, dv)).with_priority(id as u32)
        };
        let trajectory = run(vec![kick(1, 0.01), kick(2, 0.02)], Policy::Priority);
        let left = trajectory.state_on(epoch, EventSide::Left).unwrap();
        let right = trajectory.state_on(epoch, EventSide::Right).unwrap();
        let jump = (right.velocity - left.velocity).magnitude().value();
        assert!((jump - 0.03).abs() < 1e-12, "jump {jump}");
        assert_eq!(trajectory.boundaries(), [epoch]);
        assert_eq!(trajectory.segments().len(), 2);
    }
}
