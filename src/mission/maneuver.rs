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
//! [`PiecewiseTrajectory`] with left/right impulse states, mass samples and
//! execution reports. [`continuous_windows`] splits an event window at
//! maneuver boundaries so [`GeocentricTrajectory`] consumers never interpolate
//! across a jump.

use affn::cartesian::{Direction, Position};
use alloc::vec::Vec;
use apside::{
    impulsive::{Impulse, Increment, Mode, Trigger},
    problem::KeplerProblem,
    sequence::{Action, Outcome, Plan, Policy, Receipt, Report},
    state::CartesianState,
};
use principia::state::Velocity;
use principia::{
    finite_thrust::{Output, Thrust},
    frames::InertialFrame,
    mass::{Exhaust, Kg, Mass, MassiveState},
    models::{AccelerationModel, TwoBody},
    propagation::{propagate, PropagationConfig},
    state::Acceleration,
    Dop853, DynamicsState, IntegratorTolerances,
};
use qtty::{dynamics::GravitationalParameter, Second};

use crate::coordinates::centers::Geocentric;
use crate::event::altitude::{GeocentricTrajectory, OrbitMotionBounds};
#[cfg(not(feature = "std"))]
use crate::qtty::Real;
use crate::qtty::{Days, Kilometer, Kilometers, KmPerSeconds};
use crate::time::{JulianDate, Time, JD, TT};

/// Which one-sided state to use at an impulse epoch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EventSide {
    /// Incoming state, immediately before the impulse.
    Left,
    /// Outgoing state, immediately after the impulse.
    Right,
}

/// Propagator families considered by the maneuver capability check.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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
pub enum ManeuverClass {
    /// Instantaneous velocity reset.
    Impulse,
    /// Finite-duration thrust arc.
    Finite,
}

/// Supported maneuver classes for one propagator family.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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

/// Explicit sampling and integration controls. Every field is required.
#[derive(Debug, Clone, Copy)]
pub struct SamplingPolicy {
    /// Positive output spacing on each continuous arc.
    pub cadence: Second,
    /// Side returned by [`PiecewiseTrajectory::position_at`] at an impulse.
    pub reset_side: EventSide,
    /// Positive fixed step used only while a finite burn is active.
    pub finite_step: Second,
    /// Numerical coast tolerances.
    pub tolerances: IntegratorTolerances,
    /// Maximum accepted numerical steps on one coast.
    pub max_steps: usize,
}

impl SamplingPolicy {
    /// Validate that every control is finite and usable.
    ///
    /// # Errors
    /// Returns [`ManeuverError::InvalidPolicy`] when a control is missing or
    /// non-positive.
    pub fn validate(self) -> Result<Self, ManeuverError> {
        let positive = |value: f64| value.is_finite() && value > 0.0;
        if !positive(self.cadence.value())
            || !positive(self.finite_step.value())
            || self.max_steps == 0
        {
            return Err(ManeuverError::InvalidPolicy);
        }
        Ok(self)
    }
}

/// One date-triggered inertial impulse.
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

/// One date-triggered finite burn with inertial steering.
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
    /// [`ManeuverError::InvalidSchedule`] when a finite interval is empty.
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
                return Err(ManeuverError::InvalidSchedule);
            }
            actions.push(Action::burn(command.id, command.start, command.stop));
        }
        let plan = Plan::new(actions, policy).map_err(|_| ManeuverError::Conflict)?;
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

/// Completed or partial piecewise trajectory.
pub struct PiecewiseTrajectory<F: InertialFrame> {
    start: Time<TT>,
    end: Time<TT>,
    samples: Vec<TrajectorySample<F>>,
    resets: Vec<ResetRecord<F>>,
    reports: Vec<Report<TT>>,
    policy: SamplingPolicy,
    bounds: OrbitMotionBounds,
    status: RunStatus,
}

/// Terminal status of a maneuver run.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RunStatus {
    /// Every scheduled action completed and the end epoch was reached.
    Complete,
    /// Execution stopped after the last committed state.
    Partial {
        /// Action that failed, if the failure belonged to a maneuver.
        failed_id: Option<u64>,
        /// Static reason recorded for the caller.
        reason: &'static str,
    },
}

/// Recoverable maneuver-propagation failure before any state is committed.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum ManeuverError {
    /// Sampling or integration control is unusable.
    #[error("invalid maneuver sampling policy")]
    InvalidPolicy,
    /// Schedule epochs or identifiers are unusable.
    #[error("invalid maneuver schedule")]
    InvalidSchedule,
    /// Apside rejected overlapping or duplicate actions.
    #[error("maneuver schedule conflict")]
    Conflict,
    /// The selected propagator does not support the requested maneuver class.
    #[error("propagator does not support the requested maneuver class")]
    Unsupported {
        /// Requested propagator family.
        propagator: PropagatorKind,
        /// Requested maneuver class.
        class: ManeuverClass,
    },
    /// The query epoch lies outside the propagated span.
    #[error("epoch outside the maneuver trajectory")]
    OutOfRange,
    /// A single-epoch query crossed a reset without selecting a continuous arc.
    #[error("query crosses a maneuver reset")]
    Discontinuity,
    /// Propagation or a mechanical reset failed.
    #[error("{0}")]
    Failed(&'static str),
}

impl<F: InertialFrame> PiecewiseTrajectory<F> {
    /// First epoch of the trajectory.
    #[must_use]
    pub fn start(&self) -> Time<TT> {
        self.start
    }

    /// Last committed epoch.
    #[must_use]
    pub fn end(&self) -> Time<TT> {
        self.end
    }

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

    /// Conservative motion envelope used by event consumers.
    #[must_use]
    pub fn bounds(&self) -> OrbitMotionBounds {
        self.bounds
    }

    /// Evaluate the massive state at `epoch` on the requested side.
    ///
    /// At an epoch that is not an impulse the side is ignored. Interpolation
    /// is linear between neighbouring samples of the same continuous arc and
    /// is never performed across an impulse.
    ///
    /// # Errors
    /// Returns [`ManeuverError::OutOfRange`] when `epoch` is outside the span.
    pub fn state_at(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<MassiveState<TT, Geocentric, F>, ManeuverError> {
        if epoch < self.start || epoch > self.end {
            return Err(ManeuverError::OutOfRange);
        }
        if let Some(reset) = self
            .resets
            .iter()
            .find(|reset| reset.epoch == epoch && velocities_differ(&reset.left, &reset.right))
        {
            return Ok(clone_state(match side {
                EventSide::Left => &reset.left,
                EventSide::Right => &reset.right,
            }));
        }
        interpolate_arc(&self.samples, epoch)
    }

    /// Continuous views that never include both sides of an impulse.
    #[must_use]
    pub fn continuous_segments(&self) -> Vec<ContinuousSegment<'_, F>> {
        let mut cuts = Vec::with_capacity(self.resets.len() + 2);
        cuts.push(self.start);
        for reset in &self.resets {
            if reset.epoch > self.start && reset.epoch < self.end && !cuts.contains(&reset.epoch) {
                cuts.push(reset.epoch);
            }
        }
        cuts.push(self.end);
        cuts.windows(2)
            .filter(|pair| pair[1] > pair[0])
            .map(|pair| ContinuousSegment {
                trajectory: self,
                start: pair[0],
                end: pair[1],
            })
            .collect()
    }
}

/// One continuous arc of a piecewise trajectory.
pub struct ContinuousSegment<'a, F: InertialFrame> {
    trajectory: &'a PiecewiseTrajectory<F>,
    start: Time<TT>,
    end: Time<TT>,
}

impl<F: InertialFrame> ContinuousSegment<'_, F> {
    /// Inclusive start of this arc.
    #[must_use]
    pub fn start(&self) -> Time<TT> {
        self.start
    }

    /// Inclusive end of this arc.
    #[must_use]
    pub fn end(&self) -> Time<TT> {
        self.end
    }
}

impl<F: InertialFrame> GeocentricTrajectory for ContinuousSegment<'_, F> {
    type Frame = F;
    type Error = ManeuverError;

    fn position_at(
        &self,
        epoch_tt: JulianDate,
    ) -> Result<Position<Geocentric, Self::Frame, Kilometer>, Self::Error> {
        let epoch = epoch_tt.to_j2000s();
        if epoch < self.start || epoch > self.end {
            return Err(ManeuverError::OutOfRange);
        }
        let side = if epoch == self.start {
            EventSide::Right
        } else {
            EventSide::Left
        };
        Ok(self.trajectory.state_at(epoch, side)?.motion.position)
    }

    fn motion_bounds(&self) -> OrbitMotionBounds {
        self.trajectory.bounds
    }
}

impl<F: InertialFrame> GeocentricTrajectory for PiecewiseTrajectory<F> {
    type Frame = F;
    type Error = ManeuverError;

    fn position_at(
        &self,
        epoch_tt: JulianDate,
    ) -> Result<Position<Geocentric, Self::Frame, Kilometer>, Self::Error> {
        let epoch = epoch_tt.to_j2000s();
        Ok(self
            .state_at(epoch, self.policy.reset_side)?
            .motion
            .position)
    }

    fn motion_bounds(&self) -> OrbitMotionBounds {
        self.bounds
    }
}

/// Split `[start, end]` at every maneuver boundary that lies strictly inside
/// the window.
///
/// Each returned interval belongs to one continuous arc. Event searches must
/// evaluate each interval with the matching [`ContinuousSegment`].
///
/// # Errors
/// Returns [`ManeuverError::OutOfRange`] when the window is not finite or is
/// reversed.
pub fn continuous_windows<F: InertialFrame>(
    trajectory: &PiecewiseTrajectory<F>,
    start: JulianDate,
    end: JulianDate,
) -> Result<Vec<(JulianDate, JulianDate)>, ManeuverError> {
    if !start.raw().value().is_finite() || !end.raw().value().is_finite() || end < start {
        return Err(ManeuverError::OutOfRange);
    }
    let mut cuts = Vec::new();
    cuts.push(start);
    for reset in trajectory.resets() {
        let epoch = reset.epoch.to::<JD>();
        if epoch > start && epoch < end && !cuts.contains(&epoch) {
            cuts.push(epoch);
        }
    }
    cuts.push(end);
    Ok(cuts.windows(2).map(|pair| (pair[0], pair[1])).collect())
}

/// Propagate `initial` to `end` while executing `schedule`.
///
/// The returned trajectory always contains the last committed state. A
/// mechanical failure after the start is reported through
/// [`PiecewiseTrajectory::status`].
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
) -> Result<PiecewiseTrajectory<F>, ManeuverError> {
    let policy = policy.validate()?;
    if end < initial.motion.epoch || !initial.motion.is_finite() {
        return Err(ManeuverError::InvalidSchedule);
    }
    if !schedule.finites.is_empty() {
        propagator.require(ManeuverClass::Finite)?;
    }
    if !schedule.impulses.is_empty() {
        propagator.require(ManeuverClass::Impulse)?;
    }
    for command in &schedule.impulses {
        if command.epoch < initial.motion.epoch || command.epoch > end {
            return Err(ManeuverError::InvalidSchedule);
        }
    }
    for command in &schedule.finites {
        if command.start < initial.motion.epoch || command.stop > end {
            return Err(ManeuverError::InvalidSchedule);
        }
    }

    let mut engine = Engine {
        state: clone_state(&initial),
        samples: Vec::new(),
        resets: Vec::new(),
        reports: Vec::new(),
        propagator,
        policy,
        mu,
        status: RunStatus::Complete,
    };
    engine.push_sample(EventSide::Right);

    for action in schedule.plan.actions() {
        if engine.status != RunStatus::Complete {
            break;
        }
        if let Err(error) = engine.execute(schedule, action) {
            engine.status = RunStatus::Partial {
                failed_id: Some(action.id),
                reason: error_reason(&error),
            };
            break;
        }
    }
    if engine.status == RunStatus::Complete && engine.state.motion.epoch < end {
        if let Err(error) = engine.coast_to(end) {
            engine.status = RunStatus::Partial {
                failed_id: None,
                reason: error_reason(&error),
            };
        }
    }

    let bounds = motion_bounds(&engine.samples, mu)?;
    Ok(PiecewiseTrajectory {
        start: initial.motion.epoch,
        end: engine.state.motion.epoch,
        samples: engine.samples,
        resets: engine.resets,
        reports: engine.reports,
        policy,
        bounds,
        status: engine.status,
    })
}

struct Engine<F: InertialFrame> {
    state: MassiveState<TT, Geocentric, F>,
    samples: Vec<TrajectorySample<F>>,
    resets: Vec<ResetRecord<F>>,
    reports: Vec<Report<TT>>,
    propagator: PropagatorKind,
    policy: SamplingPolicy,
    mu: GravitationalParameter,
    status: RunStatus,
}

impl<F: InertialFrame> Engine<F> {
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
            .ok_or(ManeuverError::InvalidSchedule)?;
        self.apply_finite(command)
    }

    fn apply_impulse(&mut self, command: &ImpulseCommand<F>) -> Result<(), ManeuverError> {
        self.coast_to(command.epoch)?;
        let left = clone_state(&self.state);
        self.push_sample(EventSide::Left);
        let mut impulse = Impulse::new(Trigger::Date(command.epoch), command.delta, command.engine);
        let right = impulse
            .fire(&left, Mode::ForwardReset)
            .map_err(|_| ManeuverError::Failed("impulse reset failed"))?;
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
            let next = (self.state.motion.epoch + self.policy.finite_step).min(command.stop);
            let (advanced, delivered) = rk4_burn(&self.state, next, command, self.mu)?;
            if advanced.mass.total() < advanced.mass.dry().unwrap_or(Kg::zero()) {
                return Err(ManeuverError::Failed("finite burn depleted the dry mass"));
            }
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
                reason: "finite burn exhausted the available propellant",
            };
        }
        Ok(())
    }

    fn coast_to(&mut self, epoch: Time<TT>) -> Result<(), ManeuverError> {
        if epoch < self.state.motion.epoch {
            return Err(ManeuverError::Failed("coast target is in the past"));
        }
        if epoch == self.state.motion.epoch {
            return Ok(());
        }
        let mut cursor = self.state.motion.epoch;
        while cursor < epoch {
            let next = (cursor + self.policy.cadence).min(epoch);
            self.state = match self.propagator {
                PropagatorKind::Kepler => kepler_advance(&self.state, next, self.mu)?,
                PropagatorKind::Numerical => {
                    numerical_advance(&self.state, next, self.mu, self.policy)?
                }
                PropagatorKind::Dsst | PropagatorKind::Sgp4 => {
                    return Err(ManeuverError::Unsupported {
                        propagator: self.propagator,
                        class: ManeuverClass::Impulse,
                    })
                }
            };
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

fn velocities_differ<F: InertialFrame>(
    left: &MassiveState<TT, Geocentric, F>,
    right: &MassiveState<TT, Geocentric, F>,
) -> bool {
    left.motion.velocity != right.motion.velocity
}

fn kepler_advance<F: InertialFrame>(
    state: &MassiveState<TT, Geocentric, F>,
    epoch: Time<TT>,
    mu: GravitationalParameter,
) -> Result<MassiveState<TT, Geocentric, F>, ManeuverError> {
    let dt = epoch - state.motion.epoch;
    let cartesian = CartesianState::new(state.motion.position, state.motion.velocity);
    let next = KeplerProblem::<Geocentric, F>::new(mu)
        .propagate(&cartesian, dt)
        .map_err(|_| ManeuverError::Failed("Kepler propagation failed"))?;
    Ok(MassiveState {
        motion: DynamicsState::new(epoch, next.position, next.velocity),
        mass: state.mass,
    })
}

fn numerical_advance<F: InertialFrame>(
    state: &MassiveState<TT, Geocentric, F>,
    epoch: Time<TT>,
    mu: GravitationalParameter,
    policy: SamplingPolicy,
) -> Result<MassiveState<TT, Geocentric, F>, ManeuverError> {
    let cfg = PropagationConfig::<(), TT, Geocentric, F>::new(state.motion.epoch, epoch)
        .with_tolerances(policy.tolerances)
        .with_max_steps(policy.max_steps);
    let result = propagate(
        &Dop853::new(policy.tolerances),
        &TwoBody::new(mu),
        state.motion,
        &cfg,
        &(),
    )
    .map_err(|_| ManeuverError::Failed("numerical propagation failed"))?;
    let motion = result.samples.last().cloned().ok_or(ManeuverError::Failed(
        "numerical propagation produced no sample",
    ))?;
    Ok(MassiveState {
        motion,
        mass: state.mass,
    })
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
        .map_err(|_| ManeuverError::Failed("finite burn depleted the dry mass"))?,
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
        .map_err(|_| ManeuverError::Failed("two-body acceleration failed"))?;
    let output = Output::engine(command.thrust, command.direction, command.exhaust)
        .map_err(|_| ManeuverError::Failed("invalid finite-burn command"))?;
    let accel = state
        .mass
        .acceleration(output.force, gravity)
        .map_err(|_| ManeuverError::Failed("finite-burn acceleration failed"))?;
    let thrust = state
        .mass
        .acceleration(output.force, Acceleration::<F>::new(0.0, 0.0, 0.0))
        .map_err(|_| ManeuverError::Failed("finite-burn scalar acceleration failed"))?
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
        .map_err(|_| ManeuverError::Failed("finite burn depleted the dry mass"))?,
    })
}

fn interpolate_arc<F: InertialFrame>(
    samples: &[TrajectorySample<F>],
    epoch: Time<TT>,
) -> Result<MassiveState<TT, Geocentric, F>, ManeuverError> {
    if let Some(sample) = samples.iter().rev().find(|sample| sample.epoch == epoch) {
        return Ok(clone_state(&sample.state));
    }
    let mut previous: Option<&TrajectorySample<F>> = None;
    for sample in samples {
        if sample.epoch > epoch {
            let left = previous.ok_or(ManeuverError::OutOfRange)?;
            if left.epoch == sample.epoch {
                return Err(ManeuverError::Discontinuity);
            }
            let span = (sample.epoch - left.epoch).value();
            let theta = (epoch - left.epoch).value() / span;
            return Ok(lerp_state(&left.state, &sample.state, theta, epoch));
        }
        previous = Some(sample);
    }
    Err(ManeuverError::OutOfRange)
}

fn lerp_state<F: InertialFrame>(
    left: &MassiveState<TT, Geocentric, F>,
    right: &MassiveState<TT, Geocentric, F>,
    theta: f64,
    epoch: Time<TT>,
) -> MassiveState<TT, Geocentric, F> {
    let mix = |a: f64, b: f64| a + theta * (b - a);
    MassiveState {
        motion: DynamicsState::new(
            epoch,
            Position::new(
                mix(
                    left.motion.position.x().value(),
                    right.motion.position.x().value(),
                ),
                mix(
                    left.motion.position.y().value(),
                    right.motion.position.y().value(),
                ),
                mix(
                    left.motion.position.z().value(),
                    right.motion.position.z().value(),
                ),
            ),
            Velocity::new(
                mix(
                    left.motion.velocity.x().value(),
                    right.motion.velocity.x().value(),
                ),
                mix(
                    left.motion.velocity.y().value(),
                    right.motion.velocity.y().value(),
                ),
                mix(
                    left.motion.velocity.z().value(),
                    right.motion.velocity.z().value(),
                ),
            ),
        ),
        mass: Mass::new(
            Kg::new(mix(left.mass.total().value(), right.mass.total().value())),
            left.mass.dry(),
        )
        .unwrap_or(left.mass),
    }
}

fn motion_bounds<F: InertialFrame>(
    samples: &[TrajectorySample<F>],
    mu: GravitationalParameter,
) -> Result<OrbitMotionBounds, ManeuverError> {
    let mut min_radius = f64::INFINITY;
    let mut max_radius = 0.0_f64;
    let mut max_speed = 0.0_f64;
    for sample in samples {
        let radius = sample.state.motion.position_norm();
        let speed = sample.state.motion.velocity_norm();
        min_radius = min_radius.min(radius);
        max_radius = max_radius.max(radius);
        max_speed = max_speed.max(speed);
    }
    if !min_radius.is_finite() || min_radius <= 0.0 || max_speed <= 0.0 {
        return Err(ManeuverError::Failed("trajectory samples are degenerate"));
    }
    let margin = 1.05;
    let period_s =
        2.0 * core::f64::consts::PI * (max_radius * max_radius * max_radius / mu.value()).sqrt();
    OrbitMotionBounds::new(
        Days::new(period_s / 86_400.0),
        Kilometers::new(min_radius / margin),
        Kilometers::new(max_radius * margin),
        KmPerSeconds::new(max_speed * margin),
    )
    .map_err(|_| ManeuverError::Failed("trajectory motion bounds are invalid"))
}

fn error_reason(error: &ManeuverError) -> &'static str {
    match error {
        ManeuverError::Failed(reason) => reason,
        ManeuverError::Unsupported { .. } => "propagator does not support the requested maneuver",
        _ => "maneuver propagation failed",
    }
}
