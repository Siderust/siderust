// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Public attitude trajectories and optional coupled spacecraft propagation.
//!
//! ## Scientific scope
//!
//! An attitude sample is a body-to-inertial map at one continuous epoch.
//! Orientation-only samples omit angular velocity. Rotational samples carry
//! a body rate and may also carry angular acceleration. Prescribed laws
//! evaluate an externally supplied orientation. Dynamic trajectories
//! integrate Euler's equations for a rigid body of fixed inertia. Optional
//! coupled propagation advances translation and rotation at the same stage
//! epochs with a constant mass and inertia.
//!
//! Principia owns the rotational state, provider contract, slews, rigid-body
//! kernel and coupled kernel. Apside owns orbit-relative alignment and
//! time- or event-triggered switching. This module exposes those products
//! to sensors, communication links, maneuvers and environment loads. It
//! does not introduce a second attitude representation.
//!
//! Instantaneous two-vector laws such as [`crate::mission::pointing`] remain
//! orientation-only unless a caller supplies derivatives. A propagated
//! [`State`] covers one instant. Interior dynamic samples re-integrate a
//! shortened step from the previous accepted endpoint. There is no dense
//! quaternion polynomial and no interpolation across a switch.
//!
//! At a switching boundary the caller names [`EventSide::Left`] for the
//! incoming law and [`EventSide::Right`] for the outgoing law. Continuous
//! prescribed and dynamic arcs report the same sample on both sides.
//!
//! Frames must implement [`InertialFrame`]. GCRS is not an inertial marker
//! in Principia 0.8; use ICRS or ICRF. Coupled and prescribed-orbit samples
//! use geocentric ICRS axes and TT.
//!
//! ## Limits
//!
//! Coupled propagation holds mass and inertia fixed. Variable mass is not
//! variable inertia. DSST and SGP4 products are not accepted as coupled
//! initial states. Independent Orekit or Basilisk qualification belongs to
//! a later validation increment.
//!
//! ## References
//!
//! - Schaub, H. and Junkins, J. L. (2018). *Analytical Mechanics of Space
//!   Systems*, 4th ed. Rigid-body kinematics and Euler's equations.
//! - Wertz, J. R. (1978). *Spacecraft Attitude Determination and Control*.
//! - Markley, F. L. and Crassidis, J. L. (2014). *Fundamentals of Spacecraft
//!   Attitude Determination and Control*.

#![forbid(unsafe_code)]

use alloc::vec::Vec;
use core::marker::PhantomData;

use affn::{
    cartesian::{Direction, Position},
    centers::ReferenceCenter,
    frames::ReferenceFrame,
};
use apside::switching::{Program, Side};
use principia::{
    attitude::{evaluate, AngularAcceleration, Provider, Rate, State},
    coupled::{Loads, Sample, Vehicle},
    force::Force,
    frames::InertialFrame,
    mass::Mass,
    models::{AccelerationModel, TwoBody},
    rigid::{self, Inertia},
    surface::{Torque, Wrench},
    DynamicsState, PrincipiaError,
};
use qtty::{Quantity, Second};
use tempoch::{ContinuousScale, Time};

use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::ICRS;
use crate::mission::geometry::{CircularFov, PointedCone, SensorPointingError};
use crate::mission::maneuver::EventSide;
use crate::mission::pointing::GeocentricTrajectory;
use crate::qtty::Kilometer;
use crate::time::TT;

#[cfg(not(feature = "std"))]
use crate::qtty::Real;

/// Geocentric ICRS Cartesian sample on TT.
pub type IcrsMotion = DynamicsState<TT, Geocentric, ICRS>;

/// How the attitude was obtained.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AttitudeKind {
    /// Externally supplied law, hold or slew.
    Prescribed,
    /// Rigid-body or coupled integration.
    Dynamic,
}

/// Whether the sample carries angular kinematics.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AttitudeContent {
    /// Body-to-inertial map only. Angular velocity is unknown.
    OrientationOnly,
    /// Known body rate. Angular acceleration may still be unknown.
    Rotational,
}

/// Closed validity interval on one continuous scale.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Validity<S: ContinuousScale> {
    start: Time<S>,
    end: Time<S>,
}

impl<S: ContinuousScale> Validity<S> {
    /// Require a finite, non-reversed interval.
    ///
    /// # Errors
    ///
    /// Returns [`AttitudeError::Validity`] when either epoch is non-finite
    /// or `end` precedes `start`.
    pub fn new(start: Time<S>, end: Time<S>) -> Result<Self, AttitudeError> {
        let (start_hi, start_lo) = start.raw_seconds_pair();
        let (end_hi, end_lo) = end.raw_seconds_pair();
        if !start_hi.is_finite()
            || !start_lo.is_finite()
            || !end_hi.is_finite()
            || !end_lo.is_finite()
            || end < start
        {
            return Err(AttitudeError::Validity);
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

/// One classified attitude sample.
pub struct AttitudeSample<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale> {
    kind: AttitudeKind,
    side: EventSide,
    state: State<B, F, S>,
}

impl<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale> AttitudeSample<B, F, S> {
    /// Classify a Principia state without changing its kinematics.
    ///
    /// # Errors
    ///
    /// Returns [`AttitudeError::Principia`] when the stored map or
    /// derivatives cannot be reconstructed.
    pub fn new(
        kind: AttitudeKind,
        side: EventSide,
        state: &State<B, F, S>,
    ) -> Result<Self, AttitudeError> {
        Ok(Self {
            kind,
            side,
            state: copy_state(state)?,
        })
    }

    /// Prescribed or dynamic origin.
    #[must_use]
    pub const fn kind(&self) -> AttitudeKind {
        self.kind
    }

    /// Orientation-only or rotational content.
    #[must_use]
    pub fn content(&self) -> AttitudeContent {
        content_of(&self.state)
    }

    /// Side used at a discontinuity. Continuous arcs report the requested side.
    #[must_use]
    pub const fn side(&self) -> EventSide {
        self.side
    }

    /// Underlying Principia sample.
    #[must_use]
    pub const fn state(&self) -> &State<B, F, S> {
        &self.state
    }
}

impl<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale> Provider<B, F, S>
    for AttitudeSample<B, F, S>
{
    fn sample(&self, epoch: Time<S>) -> Result<State<B, F, S>, PrincipiaError> {
        self.state.sample(epoch)
    }
}

/// Angular kinematics and rotation diagnostics at one sample.
pub struct AttitudeDiagnostics<B: ReferenceFrame> {
    /// Prescribed or dynamic origin.
    pub kind: AttitudeKind,
    /// Orientation-only or rotational content.
    pub content: AttitudeContent,
    /// Scalar-first Hamilton quaternion of the body-to-inertial map.
    pub quaternion: [f64; 4],
    /// Euclidean norm of [`Self::quaternion`].
    pub quaternion_norm: f64,
    /// Body rate in rad/s, if known.
    pub rate: Option<Rate<B>>,
    /// Body angular acceleration in rad/s², if known.
    pub acceleration: Option<AngularAcceleration<B>>,
}

/// Torque-free rigid-body invariants in SI units.
pub struct RotationalInvariants {
    /// Rotational kinetic energy, joules.
    pub kinetic_energy_j: f64,
    /// Body angular momentum, N·m·s.
    pub angular_momentum_nms: [f64; 3],
}

/// Fixed-step integration controls. There is no hidden default.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IntegrationPolicy {
    /// Positive step used between accepted endpoints.
    pub step: Second,
    /// Inclusive bound on accepted steps, including a shortened last step.
    pub max_steps: usize,
}

/// Recoverable attitude-trajectory failures.
#[derive(Debug, thiserror::Error)]
pub enum AttitudeError {
    /// The validity interval is non-finite or reversed.
    #[error("attitude validity interval is invalid")]
    Validity,
    /// The requested epoch lies outside declared coverage.
    #[error("attitude epoch is outside coverage")]
    Coverage,
    /// The integration policy is non-finite, non-positive or empty.
    #[error("attitude integration policy is invalid")]
    Policy,
    /// The initial sample cannot start the requested dynamics.
    #[error("attitude initial state is incompatible: {0}")]
    Initial(&'static str),
    /// A sensor, communication or force consumer failed.
    #[error("attitude consumer failed: {0}")]
    Consumer(&'static str),
    /// A Principia attitude, rigid-body or coupled evaluation failed.
    #[error(transparent)]
    Principia(#[from] PrincipiaError),
    /// An Apside switching program rejected the sample.
    #[error(transparent)]
    Switching(#[from] apside::switching::Error),
    /// Sensor pointing rejected the attitude or mounting axis.
    #[error(transparent)]
    Sensor(#[from] SensorPointingError),
}

/// Classify a Principia sample by the presence of a body rate.
#[must_use]
pub fn content_of<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
    state: &State<B, F, S>,
) -> AttitudeContent {
    if state.rate().is_some() {
        AttitudeContent::Rotational
    } else {
        AttitudeContent::OrientationOnly
    }
}

/// Require a known body rate.
///
/// # Errors
///
/// Returns [`AttitudeError::Initial`] when the sample is orientation-only.
pub fn require_rotational<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
    state: &State<B, F, S>,
) -> Result<Rate<B>, AttitudeError> {
    state
        .rate()
        .ok_or(AttitudeError::Initial("rotational state required"))
}

/// Diagnose quaternion components and available angular kinematics.
///
/// # Errors
///
/// Returns [`AttitudeError::Consumer`] when the body-to-inertial map cannot
/// be converted to a unit quaternion.
pub fn diagnose<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
    sample: &AttitudeSample<B, F, S>,
) -> Result<AttitudeDiagnostics<B>, AttitudeError> {
    let quaternion = sample
        .state
        .basis()
        .rotation()
        .to_quaternion()
        .map_err(|_| AttitudeError::Consumer("attitude quaternion unavailable"))?
        .components();
    let quaternion_norm = quaternion
        .iter()
        .map(|component| component * component)
        .sum::<f64>()
        .sqrt();
    Ok(AttitudeDiagnostics {
        kind: sample.kind,
        content: sample.content(),
        quaternion,
        quaternion_norm,
        rate: sample.state.rate(),
        acceleration: sample.state.acceleration(),
    })
}

/// Evaluate body angular momentum and rotational kinetic energy.
///
/// The inertia tensor and body rate must use SI units. The sample must be
/// rotational.
///
/// # Errors
///
/// Returns an error when the rate is missing or the products are non-finite.
pub fn rotational_invariants<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
    state: &State<B, F, S>,
    inertia: &Inertia<B>,
) -> Result<RotationalInvariants, AttitudeError> {
    let rate = require_rotational(state)?;
    let omega = rate.as_array().map(Quantity::value);
    let tensor = inertia.entries();
    let mut momentum = [0.0; 3];
    for (row, momentum_row) in tensor.iter().zip(momentum.iter_mut()) {
        *momentum_row = row
            .iter()
            .zip(omega.iter())
            .map(|(entry, component)| entry.value() * component)
            .sum();
    }
    let kinetic_energy_j = 0.5
        * omega
            .iter()
            .zip(momentum.iter())
            .map(|(component, momentum_component)| component * momentum_component)
            .sum::<f64>();
    if !kinetic_energy_j.is_finite() || momentum.iter().any(|component| !component.is_finite()) {
        return Err(AttitudeError::Consumer(
            "rotational invariants are non-finite",
        ));
    }
    Ok(RotationalInvariants {
        kinetic_energy_j,
        angular_momentum_nms: momentum,
    })
}

/// Prescribed attitude law restricted to a closed validity interval.
pub struct PrescribedTrajectory<'a, B, F, S, P>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    P: Provider<B, F, S>,
{
    provider: &'a P,
    validity: Validity<S>,
    frames: PhantomData<(B, F)>,
}

impl<'a, B, F, S, P> PrescribedTrajectory<'a, B, F, S, P>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    P: Provider<B, F, S>,
{
    /// Borrow a Principia provider and declare its coverage.
    #[must_use]
    pub const fn new(provider: &'a P, validity: Validity<S>) -> Self {
        Self {
            provider,
            validity,
            frames: PhantomData,
        }
    }

    /// Declared coverage.
    #[must_use]
    pub const fn validity(&self) -> Validity<S> {
        self.validity
    }

    /// Evaluate the prescribed law at an epoch inside the validity interval.
    ///
    /// Continuous laws return the same sample for either side.
    ///
    /// # Errors
    ///
    /// Returns [`AttitudeError::Coverage`] outside the interval, or a
    /// provider failure.
    pub fn sample(
        &self,
        epoch: Time<S>,
        side: EventSide,
    ) -> Result<AttitudeSample<B, F, S>, AttitudeError> {
        require_coverage(self.validity, epoch)?;
        let state = evaluate(self.provider, epoch)?;
        AttitudeSample::new(AttitudeKind::Prescribed, side, &state)
    }
}

impl<B, F, S, P> Provider<B, F, S> for PrescribedTrajectory<'_, B, F, S, P>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    P: Provider<B, F, S>,
{
    fn sample(&self, epoch: Time<S>) -> Result<State<B, F, S>, PrincipiaError> {
        if !self.validity.contains(epoch) {
            return Err(PrincipiaError::InvalidParameter {
                reason: "outside attitude coverage",
            });
        }
        evaluate(self.provider, epoch)
    }
}

/// Apside switching program evaluated on a caller-supplied trajectory.
pub struct SwitchingTrajectory<'a, B, F, Traj>
where
    B: ReferenceFrame,
    F: InertialFrame,
    Traj: GeocentricTrajectory<F>,
{
    program: &'a Program<'a, TT, Geocentric, F, B>,
    trajectory: &'a Traj,
    validity: Validity<TT>,
    side: EventSide,
}

impl<'a, B, F, Traj> SwitchingTrajectory<'a, B, F, Traj>
where
    B: ReferenceFrame,
    F: InertialFrame,
    Traj: GeocentricTrajectory<F>,
{
    /// Bind a validated switching program, trajectory, coverage and the
    /// side used when a provider query lands on a boundary.
    #[must_use]
    pub const fn new(
        program: &'a Program<'a, TT, Geocentric, F, B>,
        trajectory: &'a Traj,
        validity: Validity<TT>,
        side: EventSide,
    ) -> Self {
        Self {
            program,
            trajectory,
            validity,
            side,
        }
    }

    /// Evaluate the active law at the trajectory epoch.
    ///
    /// # Errors
    ///
    /// Returns a coverage, trajectory or switching failure.
    pub fn sample_at(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<AttitudeSample<B, F, TT>, AttitudeError> {
        require_coverage(self.validity, epoch)?;
        let motion = self
            .trajectory
            .state_at(epoch)
            .map_err(|_| AttitudeError::Coverage)?;
        let state = self.program.sample(&motion, switching_side(side))?;
        AttitudeSample::new(AttitudeKind::Prescribed, side, &state)
    }
}

impl<B, F, Traj> Provider<B, F, TT> for SwitchingTrajectory<'_, B, F, Traj>
where
    B: ReferenceFrame,
    F: InertialFrame,
    Traj: GeocentricTrajectory<F>,
{
    fn sample(&self, epoch: Time<TT>) -> Result<State<B, F, TT>, PrincipiaError> {
        let sample = self
            .sample_at(epoch, self.side)
            .map_err(principia_from_attitude)?;
        copy_state(sample.state())
    }
}

/// Propagated rigid-body trajectory with stored accepted endpoints.
pub struct RigidBodyTrajectory<B, F, S, T>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
{
    inertia: Inertia<B>,
    policy: IntegrationPolicy,
    samples: Vec<State<B, F, S>>,
    torque: T,
}

impl<B, F, S, T> RigidBodyTrajectory<B, F, S, T>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    T: Fn(&State<B, F, S>) -> Result<Torque<B>, PrincipiaError>,
{
    /// Integration controls used to build the trajectory.
    #[must_use]
    pub const fn policy(&self) -> IntegrationPolicy {
        self.policy
    }

    /// Accepted endpoints, including the initial state.
    #[must_use]
    pub fn samples(&self) -> &[State<B, F, S>] {
        &self.samples
    }

    /// Coverage from the first to the last accepted epoch.
    ///
    /// # Errors
    ///
    /// Returns [`AttitudeError::Initial`] when no sample was stored.
    pub fn validity(&self) -> Result<Validity<S>, AttitudeError> {
        let start = self
            .samples
            .first()
            .ok_or(AttitudeError::Initial("empty rigid-body trajectory"))?
            .epoch();
        let end = self
            .samples
            .last()
            .ok_or(AttitudeError::Initial("empty rigid-body trajectory"))?
            .epoch();
        Validity::new(start, end)
    }

    /// Sample a stored epoch or re-integrate a shortened step.
    ///
    /// Both sides return the same continuous sample.
    ///
    /// # Errors
    ///
    /// Returns a coverage or integration failure.
    pub fn sample(
        &self,
        epoch: Time<S>,
        side: EventSide,
    ) -> Result<AttitudeSample<B, F, S>, AttitudeError> {
        let validity = self.validity()?;
        require_coverage(validity, epoch)?;
        if let Some(stored) = self.samples.iter().find(|sample| sample.epoch() == epoch) {
            return AttitudeSample::new(AttitudeKind::Dynamic, side, stored);
        }
        let previous = previous_sample(&self.samples, epoch)?;
        let dt = epoch - previous.epoch();
        let advanced = rigid::step(previous, &self.inertia, dt, |state| (self.torque)(state))?;
        AttitudeSample::new(AttitudeKind::Dynamic, side, &advanced)
    }
}

impl<B, F, S, T> Provider<B, F, S> for RigidBodyTrajectory<B, F, S, T>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    T: Fn(&State<B, F, S>) -> Result<Torque<B>, PrincipiaError>,
{
    fn sample(&self, epoch: Time<S>) -> Result<State<B, F, S>, PrincipiaError> {
        let sample = self
            .sample(epoch, EventSide::Right)
            .map_err(principia_from_attitude)?;
        copy_state(sample.state())
    }
}

/// Integrate a rotational initial state to `end` with caller-supplied torque.
///
/// # Errors
///
/// Returns an error when the initial sample is orientation-only, the policy
/// is invalid, the end epoch is not after the start, or a step fails.
pub fn propagate_rigid_body<B, F, S, T>(
    initial: &State<B, F, S>,
    end: Time<S>,
    inertia: Inertia<B>,
    policy: IntegrationPolicy,
    torque: T,
) -> Result<RigidBodyTrajectory<B, F, S, T>, AttitudeError>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    T: Fn(&State<B, F, S>) -> Result<Torque<B>, PrincipiaError>,
{
    require_rotational(initial)?;
    validate_policy(policy)?;
    if end <= initial.epoch() {
        return Err(AttitudeError::Initial(
            "rigid-body end epoch must follow the start",
        ));
    }
    let mut samples = Vec::new();
    samples.push(copy_state(initial)?);
    let mut current = copy_state(initial)?;
    let mut steps = 0;
    while current.epoch() < end {
        if steps >= policy.max_steps {
            return Err(AttitudeError::Policy);
        }
        let remaining = end - current.epoch();
        let dt = if remaining < policy.step {
            remaining
        } else {
            policy.step
        };
        current = rigid::step(&current, &inertia, dt, |state| torque(state))?;
        samples.push(copy_state(&current)?);
        steps += 1;
    }
    Ok(RigidBodyTrajectory {
        inertia,
        policy,
        samples,
        torque,
    })
}

/// One stored coupled or prescribed-orbit sample.
pub struct CoupledSample<B: ReferenceFrame> {
    motion: IcrsMotion,
    attitude: State<B, ICRS, TT>,
}

impl<B: ReferenceFrame> CoupledSample<B> {
    /// Translational state.
    #[must_use]
    pub const fn motion(&self) -> &IcrsMotion {
        &self.motion
    }

    /// Attitude at the same epoch.
    #[must_use]
    pub const fn attitude(&self) -> &State<B, ICRS, TT> {
        &self.attitude
    }
}

/// Coupled orbit-attitude trajectory with stored accepted endpoints.
pub struct CoupledTrajectory<B, L>
where
    B: ReferenceFrame,
{
    vehicle: Vehicle<B>,
    policy: IntegrationPolicy,
    samples: Vec<CoupledSample<B>>,
    loads: L,
}

impl<B, L> CoupledTrajectory<B, L>
where
    B: ReferenceFrame,
    L: Fn(&IcrsMotion, &State<B, ICRS, TT>) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    /// Integration controls used to build the trajectory.
    #[must_use]
    pub const fn policy(&self) -> IntegrationPolicy {
        self.policy
    }

    /// Accepted endpoints, including the initial sample.
    #[must_use]
    pub fn samples(&self) -> &[CoupledSample<B>] {
        &self.samples
    }

    /// Coverage from the first to the last accepted epoch.
    ///
    /// # Errors
    ///
    /// Returns [`AttitudeError::Initial`] when no sample was stored.
    pub fn validity(&self) -> Result<Validity<TT>, AttitudeError> {
        let start = self
            .samples
            .first()
            .ok_or(AttitudeError::Initial("empty coupled trajectory"))?
            .motion
            .epoch;
        let end = self
            .samples
            .last()
            .ok_or(AttitudeError::Initial("empty coupled trajectory"))?
            .motion
            .epoch;
        Validity::new(start, end)
    }

    /// Sample a stored epoch or re-integrate a shortened coupled step.
    ///
    /// # Errors
    ///
    /// Returns a coverage or integration failure.
    pub fn sample(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<(IcrsMotion, AttitudeSample<B, ICRS, TT>), AttitudeError> {
        let validity = self.validity()?;
        require_coverage(validity, epoch)?;
        if let Some(stored) = self
            .samples
            .iter()
            .find(|sample| sample.motion.epoch == epoch)
        {
            return Ok((
                copy_motion(&stored.motion),
                AttitudeSample::new(AttitudeKind::Dynamic, side, &stored.attitude)?,
            ));
        }
        let previous = previous_coupled(&self.samples, epoch)?;
        let start = Sample::new(
            copy_motion(&previous.motion),
            copy_state(&previous.attitude)?,
        )?;
        let dt = epoch - previous.motion.epoch;
        let advanced = self.vehicle.step(&start, dt, |motion, attitude| {
            (self.loads)(motion, attitude)
        })?;
        Ok((
            copy_motion(advanced.motion()),
            AttitudeSample::new(AttitudeKind::Dynamic, side, advanced.attitude())?,
        ))
    }
}

impl<B, L> Provider<B, ICRS, TT> for CoupledTrajectory<B, L>
where
    B: ReferenceFrame,
    L: Fn(&IcrsMotion, &State<B, ICRS, TT>) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    fn sample(&self, epoch: Time<TT>) -> Result<State<B, ICRS, TT>, PrincipiaError> {
        let (_, sample) = self
            .sample(epoch, EventSide::Right)
            .map_err(principia_from_attitude)?;
        copy_state(sample.state())
    }
}

/// Integrate coupled translation and rotation with fixed mass and inertia.
///
/// # Errors
///
/// Returns an error when the initial attitude is orientation-only, the
/// epochs disagree, the policy is invalid, or a step fails.
pub fn propagate_coupled<B, L>(
    initial_motion: &IcrsMotion,
    initial_attitude: &State<B, ICRS, TT>,
    end: Time<TT>,
    vehicle: Vehicle<B>,
    policy: IntegrationPolicy,
    loads: L,
) -> Result<CoupledTrajectory<B, L>, AttitudeError>
where
    B: ReferenceFrame,
    L: Fn(&IcrsMotion, &State<B, ICRS, TT>) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    require_rotational(initial_attitude)?;
    validate_policy(policy)?;
    if initial_motion.epoch != initial_attitude.epoch() || end <= initial_motion.epoch {
        return Err(AttitudeError::Initial(
            "coupled epochs must match and advance",
        ));
    }
    let mut samples = Vec::new();
    samples.push(CoupledSample {
        motion: copy_motion(initial_motion),
        attitude: copy_state(initial_attitude)?,
    });
    let mut current = Sample::new(copy_motion(initial_motion), copy_state(initial_attitude)?)?;
    let mut steps = 0;
    while current.motion().epoch < end {
        if steps >= policy.max_steps {
            return Err(AttitudeError::Policy);
        }
        let remaining = end - current.motion().epoch;
        let dt = if remaining < policy.step {
            remaining
        } else {
            policy.step
        };
        current = vehicle.step(&current, dt, |motion, attitude| loads(motion, attitude))?;
        samples.push(CoupledSample {
            motion: copy_motion(current.motion()),
            attitude: copy_state(current.attitude())?,
        });
        steps += 1;
    }
    Ok(CoupledTrajectory {
        vehicle,
        policy,
        samples,
        loads,
    })
}

/// Prescribed-attitude orbit trajectory. Applied torque is ignored.
pub struct PrescribedOrbitTrajectory<B, P, L>
where
    B: ReferenceFrame,
{
    mass: Mass,
    policy: IntegrationPolicy,
    samples: Vec<CoupledSample<B>>,
    provider: P,
    loads: L,
}

impl<B, P, L> PrescribedOrbitTrajectory<B, P, L>
where
    B: ReferenceFrame,
    P: Provider<B, ICRS, TT>,
    L: Fn(&IcrsMotion, &State<B, ICRS, TT>) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    /// Integration controls used to build the trajectory.
    #[must_use]
    pub const fn policy(&self) -> IntegrationPolicy {
        self.policy
    }

    /// Accepted endpoints, including the initial sample.
    #[must_use]
    pub fn samples(&self) -> &[CoupledSample<B>] {
        &self.samples
    }

    /// Coverage from the first to the last accepted epoch.
    ///
    /// # Errors
    ///
    /// Returns [`AttitudeError::Initial`] when no sample was stored.
    pub fn validity(&self) -> Result<Validity<TT>, AttitudeError> {
        let start = self
            .samples
            .first()
            .ok_or(AttitudeError::Initial("empty prescribed-orbit trajectory"))?
            .motion
            .epoch;
        let end = self
            .samples
            .last()
            .ok_or(AttitudeError::Initial("empty prescribed-orbit trajectory"))?
            .motion
            .epoch;
        Validity::new(start, end)
    }

    /// Sample a stored epoch or re-integrate a shortened prescribed step.
    ///
    /// # Errors
    ///
    /// Returns a coverage or integration failure.
    pub fn sample(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<(IcrsMotion, AttitudeSample<B, ICRS, TT>), AttitudeError> {
        let validity = self.validity()?;
        require_coverage(validity, epoch)?;
        if let Some(stored) = self
            .samples
            .iter()
            .find(|sample| sample.motion.epoch == epoch)
        {
            return Ok((
                copy_motion(&stored.motion),
                AttitudeSample::new(AttitudeKind::Prescribed, side, &stored.attitude)?,
            ));
        }
        let previous = previous_coupled(&self.samples, epoch)?;
        let dt = epoch - previous.motion.epoch;
        let motion = Vehicle::<B>::prescribed(
            self.mass,
            &previous.motion,
            &self.provider,
            dt,
            |state, attitude| (self.loads)(state, attitude),
        )?;
        let attitude = evaluate(&self.provider, motion.epoch)?;
        Ok((
            copy_motion(&motion),
            AttitudeSample::new(AttitudeKind::Prescribed, side, &attitude)?,
        ))
    }
}

impl<B, P, L> Provider<B, ICRS, TT> for PrescribedOrbitTrajectory<B, P, L>
where
    B: ReferenceFrame,
    P: Provider<B, ICRS, TT>,
    L: Fn(&IcrsMotion, &State<B, ICRS, TT>) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    fn sample(&self, epoch: Time<TT>) -> Result<State<B, ICRS, TT>, PrincipiaError> {
        evaluate(&self.provider, epoch)
    }
}

/// Integrate translation under a prescribed attitude law.
///
/// The prescription is externally enforced, so the load torque is unused.
///
/// # Errors
///
/// Returns an error when the policy is invalid, the end epoch does not
/// advance, or a stage evaluation fails.
pub fn propagate_prescribed_orbit<B, P, L>(
    initial_motion: &IcrsMotion,
    end: Time<TT>,
    mass: Mass,
    provider: P,
    policy: IntegrationPolicy,
    loads: L,
) -> Result<PrescribedOrbitTrajectory<B, P, L>, AttitudeError>
where
    B: ReferenceFrame,
    P: Provider<B, ICRS, TT>,
    L: Fn(&IcrsMotion, &State<B, ICRS, TT>) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    validate_policy(policy)?;
    if end <= initial_motion.epoch {
        return Err(AttitudeError::Initial(
            "prescribed-orbit end epoch must follow the start",
        ));
    }
    let initial_attitude = evaluate(&provider, initial_motion.epoch)?;
    let mut samples = Vec::new();
    samples.push(CoupledSample {
        motion: copy_motion(initial_motion),
        attitude: copy_state(&initial_attitude)?,
    });
    let mut motion = copy_motion(initial_motion);
    let mut steps = 0;
    while motion.epoch < end {
        if steps >= policy.max_steps {
            return Err(AttitudeError::Policy);
        }
        let remaining = end - motion.epoch;
        let dt = if remaining < policy.step {
            remaining
        } else {
            policy.step
        };
        motion = Vehicle::<B>::prescribed(mass, &motion, &provider, dt, |state, attitude| {
            loads(state, attitude)
        })?;
        let attitude = evaluate(&provider, motion.epoch)?;
        samples.push(CoupledSample {
            motion: copy_motion(&motion),
            attitude,
        });
        steps += 1;
    }
    Ok(PrescribedOrbitTrajectory {
        mass,
        policy,
        samples,
        provider,
        loads,
    })
}

/// Two-body gravity plus a caller-supplied body wrench.
///
/// # Errors
///
/// Returns a Principia failure when the gravitational acceleration cannot
/// be evaluated.
pub fn two_body_loads<B: ReferenceFrame>(
    model: &TwoBody,
    motion: &IcrsMotion,
    body: Wrench<B>,
) -> Result<Loads<B, ICRS>, PrincipiaError> {
    Ok(Loads {
        acceleration: model.acceleration(motion, &())?,
        body,
    })
}

/// Point a circular sensor with a shared attitude provider.
///
/// # Errors
///
/// Returns a sensor or attitude failure.
pub fn sensor_coverage<B, F, S>(
    fov: CircularFov,
    mounting_axis: Direction<B>,
    epoch: Time<S>,
    provider: &impl Provider<B, F, S>,
) -> Result<PointedCone<F>, AttitudeError>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
{
    Ok(fov.point_with_attitude(mounting_axis, epoch, provider)?)
}

/// Communication-link sample from a body-mounted antenna and a target.
pub struct LinkSample<F: ReferenceFrame> {
    /// Antenna boresight in inertial axes.
    pub boresight: Direction<F>,
    /// Geometric line of sight from spacecraft to target.
    pub line_of_sight: Direction<F>,
    /// True when the target lies inside the closed circular beam.
    pub covered: bool,
}

/// Evaluate whether a body-mounted circular beam covers a target.
///
/// Positions share one centre and inertial frame. The line of sight is
/// geometric and uses the same epoch as the attitude sample.
///
/// # Errors
///
/// Returns an error when the positions coincide, the centres disagree, or
/// the attitude or beam is invalid.
pub fn communication_coverage<B, F, S, C>(
    fov: CircularFov,
    mounting_axis: Direction<B>,
    epoch: Time<S>,
    provider: &impl Provider<B, F, S>,
    spacecraft: Position<C, F, Kilometer>,
    target: Position<C, F, Kilometer>,
) -> Result<LinkSample<F>, AttitudeError>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    C: ReferenceCenter<Params = ()>,
{
    let cone = sensor_coverage(fov, mounting_axis, epoch, provider)?;
    let displacement = target
        .checked_sub(&spacecraft)
        .map_err(|_| AttitudeError::Consumer("communication centres disagree"))?;
    let line_of_sight = Direction::<F>::new(
        displacement.x().value(),
        displacement.y().value(),
        displacement.z().value(),
    )
    .map_err(|_| AttitudeError::Consumer("communication line of sight is undefined"))?;
    let covered = cone
        .contains(line_of_sight)
        .map_err(|_| AttitudeError::Consumer("communication sight line is invalid"))?;
    Ok(LinkSample {
        boresight: cone.boresight(),
        line_of_sight,
        covered,
    })
}

/// Rotate a body force into inertial axes with the shared attitude sample.
///
/// # Errors
///
/// Returns [`AttitudeError::Consumer`] when the force cannot be rotated.
pub fn inertial_force<B, F, S>(
    state: &State<B, F, S>,
    force: Force<B>,
) -> Result<Force<F>, AttitudeError>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
{
    state
        .basis()
        .apply_vector(force)
        .map_err(|_| AttitudeError::Consumer("body force cannot be rotated"))
}

/// Inertial direction of a body force.
///
/// # Errors
///
/// Returns an error when the force is zero or cannot be rotated.
pub fn force_direction<B, F, S>(
    state: &State<B, F, S>,
    force: Force<B>,
) -> Result<Direction<F>, AttitudeError>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
{
    let inertial = inertial_force(state, force)?;
    Direction::<F>::new(
        inertial.x().value(),
        inertial.y().value(),
        inertial.z().value(),
    )
    .map_err(|_| AttitudeError::Consumer("force direction is undefined"))
}

fn copy_state<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
    state: &State<B, F, S>,
) -> Result<State<B, F, S>, PrincipiaError> {
    State::new(
        state.epoch(),
        state.basis(),
        state.rate(),
        state.acceleration(),
    )
}

fn copy_motion(state: &IcrsMotion) -> IcrsMotion {
    DynamicsState::new(state.epoch, state.position, state.velocity)
}

fn require_coverage<S: ContinuousScale>(
    validity: Validity<S>,
    epoch: Time<S>,
) -> Result<(), AttitudeError> {
    if validity.contains(epoch) {
        Ok(())
    } else {
        Err(AttitudeError::Coverage)
    }
}

fn validate_policy(policy: IntegrationPolicy) -> Result<(), AttitudeError> {
    if !policy.step.is_finite() || policy.step <= Second::zero() || policy.max_steps == 0 {
        Err(AttitudeError::Policy)
    } else {
        Ok(())
    }
}

fn previous_sample<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
    samples: &[State<B, F, S>],
    epoch: Time<S>,
) -> Result<&State<B, F, S>, AttitudeError> {
    samples
        .iter()
        .rev()
        .find(|sample| sample.epoch() < epoch)
        .ok_or(AttitudeError::Coverage)
}

fn previous_coupled<B: ReferenceFrame>(
    samples: &[CoupledSample<B>],
    epoch: Time<TT>,
) -> Result<&CoupledSample<B>, AttitudeError> {
    samples
        .iter()
        .rev()
        .find(|sample| sample.motion.epoch < epoch)
        .ok_or(AttitudeError::Coverage)
}

fn switching_side(side: EventSide) -> Side {
    match side {
        EventSide::Left => Side::Before,
        EventSide::Right => Side::After,
    }
}

fn principia_from_attitude(error: AttitudeError) -> PrincipiaError {
    match error {
        AttitudeError::Principia(inner) => inner,
        AttitudeError::Coverage => PrincipiaError::InvalidParameter {
            reason: "outside attitude coverage",
        },
        _ => PrincipiaError::InvalidParameter {
            reason: "attitude trajectory unavailable",
        },
    }
}
