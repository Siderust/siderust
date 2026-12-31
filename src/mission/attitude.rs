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
//! [`State`] covers one instant.
//!
//! Every trajectory in this module implements [`AttitudeTrajectory`]. Coupled
//! and prescribed-orbit products also implement the orbital contracts of
//! [`crate::trajectory`], so the same value drives visibility searches,
//! pointing laws, sensors and environment loads.
//!
//! ## Dense output
//!
//! Interior dynamic samples re-integrate a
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
    cartesian::{Direction, Position, Vector},
    centers::ReferenceCenter,
    frames::ReferenceFrame,
    ops::UnitQuaternion,
    NumericalError,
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
use qtty::{
    energy::Joules,
    time::Seconds,
    unit::{Meter, Newton, Prod, Second},
};
use tempoch::{ContinuousScale, Time};

use crate::astro::dynamics::OrbitState;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::ICRS;
use crate::mission::geometry::{CircularFov, PointedCone, SensorError, SensorPointingError};
use crate::qtty::unit::Kilometer;
use crate::time::TT;
use crate::trajectory::{
    EventSide, FiniteTrajectory, PiecewiseTrajectory, StateTrajectory, TrajectoryError, Validity,
    ValidityError,
};

#[cfg(not(feature = "std"))]
use crate::qtty::Real;

/// Angular momentum in N·m·s, expressed in frame `F`.
pub type AngularMomentum<F> = Vector<F, Prod<Prod<Newton, Meter>, Second>>;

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

/// Attitude as a function of epoch, with declared coverage and side selection.
///
/// The supertrait [`Provider`] is the canonical contract of Principia: any
/// sensor, pointing or load function that accepts a `Provider` accepts these
/// trajectories. This trait adds what a mission sequence needs and a bare
/// law does not have.
///
/// The trait is dyn compatible.
pub trait AttitudeTrajectory<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>:
    Provider<B, F, S>
    + FiniteTrajectory<S>
    + crate::trajectory::Trajectory<AttitudeSample<B, F, S>, S, Error = AttitudeError>
{
    /// Epochs where the attitude or its derivatives can change abruptly.
    fn attitude_boundaries(&self) -> Vec<Time<S>> {
        self.sample_boundaries()
    }

    /// Classified, one-sided sample. Coverage and model failures propagate.
    fn attitude_at(
        &self,
        epoch: Time<S>,
        side: EventSide,
    ) -> Result<AttitudeSample<B, F, S>, AttitudeError> {
        self.evaluate_on(epoch, side)
    }
}

impl<B, F, S, P> AttitudeTrajectory<B, F, S> for P
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    P: Provider<B, F, S>
        + FiniteTrajectory<S>
        + crate::trajectory::Trajectory<AttitudeSample<B, F, S>, S, Error = AttitudeError>
        + ?Sized,
{
}

/// Adapts a borrowed or owned pointer to a Principia attitude provider.
///
/// Wrap a reference, box or shared pointer with [`Self::new`]. If the
/// pointee also implements [`AttitudeTrajectory`], this handle forwards
/// its coverage, boundaries and one-sided evaluations.
#[derive(Debug, Clone, Copy)]
pub struct AttitudeHandle<P>(P);

impl<P> AttitudeHandle<P> {
    /// Wrap a pointer to a provider without allocating or taking an extra reference.
    #[must_use]
    pub const fn new(pointer: P) -> Self {
        Self(pointer)
    }
}

impl<B, F, S, P> Provider<B, F, S> for AttitudeHandle<P>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    P: core::ops::Deref,
    P::Target: Provider<B, F, S>,
{
    fn sample(&self, epoch: Time<S>) -> Result<State<B, F, S>, PrincipiaError> {
        self.0.sample(epoch)
    }
}

impl<S: ContinuousScale, P: core::ops::Deref> FiniteTrajectory<S> for AttitudeHandle<P>
where
    P::Target: FiniteTrajectory<S>,
{
    fn validity(&self) -> Validity<S> {
        self.0.validity()
    }
}

impl<Q, S: ContinuousScale, P: core::ops::Deref> crate::trajectory::Trajectory<Q, S>
    for AttitudeHandle<P>
where
    P::Target: crate::trajectory::Trajectory<Q, S>,
{
    type Error = <P::Target as crate::trajectory::Trajectory<Q, S>>::Error;
    fn evaluate(&self, epoch: Time<S>) -> Result<Q, Self::Error> {
        self.0.evaluate(epoch)
    }
    fn evaluate_on(&self, epoch: Time<S>, side: EventSide) -> Result<Q, Self::Error> {
        self.0.evaluate_on(epoch, side)
    }
    fn sample_boundaries(&self) -> Vec<Time<S>> {
        self.0.sample_boundaries()
    }
}

/// Angular kinematics and orientation of one sample.
#[non_exhaustive]
pub struct AttitudeDiagnostics<B: ReferenceFrame> {
    /// Prescribed or dynamic origin.
    pub kind: AttitudeKind,
    /// Orientation-only or rotational content.
    pub content: AttitudeContent,
    /// Body-to-inertial Hamilton quaternion, scalar first.
    pub quaternion: UnitQuaternion<f64>,
    /// Body rate, if known.
    pub rate: Option<Rate<B>>,
    /// Body angular acceleration, if known.
    pub acceleration: Option<AngularAcceleration<B>>,
}

/// Quantities conserved by a torque-free rigid body.
///
/// The kinetic energy is conserved. The angular momentum is conserved in
/// inertial axes, so its body components change while its norm does not.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct RotationalInvariants<B: ReferenceFrame> {
    /// Rotational kinetic energy.
    pub kinetic_energy: Joules,
    /// Angular momentum in body axes.
    pub angular_momentum: AngularMomentum<B>,
}

/// Fixed-step integration controls. There is no hidden default.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IntegrationPolicy {
    step: Seconds,
    max_steps: usize,
}

impl IntegrationPolicy {
    /// Use a positive finite `step` and accept at most `max_steps` steps,
    /// including a shortened last step.
    ///
    /// # Errors
    ///
    /// Returns [`AttitudeError::InvalidPolicy`] naming the rejected control.
    pub fn new(step: Seconds, max_steps: usize) -> Result<Self, AttitudeError> {
        let parameter = if !step.is_finite() || step <= Seconds::zero() {
            IntegrationParameter::Step
        } else if max_steps == 0 {
            IntegrationParameter::MaxSteps
        } else {
            return Ok(Self { step, max_steps });
        };
        Err(AttitudeError::InvalidPolicy { parameter })
    }

    /// Step between accepted endpoints.
    #[must_use]
    pub const fn step(self) -> Seconds {
        self.step
    }

    /// Inclusive bound on accepted steps.
    #[must_use]
    pub const fn max_steps(self) -> usize {
        self.max_steps
    }
}

/// Control rejected by [`IntegrationPolicy::new`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum IntegrationParameter {
    /// The step is not finite or not positive.
    Step,
    /// The step budget is zero.
    MaxSteps,
}

impl core::fmt::Display for IntegrationParameter {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Step => "step",
            Self::MaxSteps => "max_steps",
        })
    }
}

/// Recoverable attitude-trajectory failures.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum AttitudeError {
    /// The propagated span is not a valid interval.
    #[error(transparent)]
    Validity(#[from] ValidityError),
    /// The requested epoch lies outside declared coverage.
    #[error("attitude epoch lies {offset} outside coverage")]
    OutsideCoverage {
        /// Signed distance to the nearest endpoint: negative before the
        /// start, positive after the end.
        offset: Seconds,
    },
    /// An integration control is unusable.
    #[error("attitude integration policy has an invalid {parameter}")]
    InvalidPolicy {
        /// Rejected control.
        parameter: IntegrationParameter,
    },
    /// The span needs more steps than the policy allows.
    #[error("attitude integration needs more than {max_steps} steps")]
    StepBudgetExhausted {
        /// Budget declared by the policy.
        max_steps: usize,
    },
    /// The operation needs a body rate and the sample carries none.
    #[error("the attitude sample has no body rate")]
    OrientationOnly,
    /// An attitude sample and its requested orbit epoch differ.
    #[error("attitude sample is {offset} away from the orbit epoch")]
    EpochMismatch {
        /// Attitude epoch minus orbit epoch.
        offset: Seconds,
    },
    /// The end epoch does not follow the start.
    #[error("the end epoch must follow the initial epoch")]
    NotAdvancing,
    /// A boundary list contains a non-finite, repeated, or unsorted epoch.
    #[error("attitude boundaries must be finite and strictly ordered")]
    InvalidBoundaries,
    /// Energy or angular momentum is not finite.
    #[error("rotational invariants are not finite")]
    NonFiniteInvariants,
    /// The line of sight or force direction cannot be normalized, or the
    /// orientation cannot be converted.
    #[error("attitude geometry is degenerate: {0}")]
    Geometry(#[from] NumericalError),
    /// The orbital trajectory feeding an orbit-relative law failed.
    #[error("orbit for the attitude law is unavailable: {0}")]
    Trajectory(#[source] TrajectoryError),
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
/// Returns [`AttitudeError::OrientationOnly`] when the rate is unknown.
pub fn require_rotational<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
    state: &State<B, F, S>,
) -> Result<Rate<B>, AttitudeError> {
    state.rate().ok_or(AttitudeError::OrientationOnly)
}

/// Diagnose the orientation and available angular kinematics.
///
/// # Errors
///
/// Returns [`AttitudeError::Geometry`] when the body-to-inertial map cannot
/// be converted to a unit quaternion.
pub fn diagnose<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
    sample: &AttitudeSample<B, F, S>,
) -> Result<AttitudeDiagnostics<B>, AttitudeError> {
    let quaternion = sample.state.basis().rotation().to_quaternion()?;
    Ok(AttitudeDiagnostics {
        kind: sample.kind,
        content: sample.content(),
        quaternion,
        rate: sample.state.rate(),
        acceleration: sample.state.acceleration(),
    })
}

/// Evaluate body angular momentum and rotational kinetic energy.
///
/// # Errors
///
/// Returns an error when the rate is missing or the products are not finite.
pub fn rotational_invariants<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
    state: &State<B, F, S>,
    inertia: &Inertia<B>,
) -> Result<RotationalInvariants<B>, AttitudeError> {
    // kg·m² times rad/s is N·m·s; the angle is dimensionless in SI.
    let omega = require_rotational(state)?.as_array().map(|w| w.value());
    let momentum = inertia.entries().map(|row| {
        row.iter()
            .zip(omega)
            .map(|(entry, component)| entry.value() * component)
            .sum::<f64>()
    });
    let kinetic_energy = 0.5
        * omega
            .iter()
            .zip(momentum)
            .map(|(rate, momentum)| rate * momentum)
            .sum::<f64>();
    if !kinetic_energy.is_finite() || momentum.iter().any(|component| !component.is_finite()) {
        return Err(AttitudeError::NonFiniteInvariants);
    }
    let [x, y, z] = momentum;
    Ok(RotationalInvariants {
        kinetic_energy: Joules::new(kinetic_energy),
        angular_momentum: AngularMomentum::new(x, y, z),
    })
}

/// Continuous prescribed attitude law restricted to a closed interval.
///
/// The supplied law must be smooth over this interval. Scheduled transitions
/// can instead use [`SwitchingTrajectory`].
pub struct PrescribedTrajectory<'a, B, F, S, P>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    P: Provider<B, F, S> + ?Sized,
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
    P: Provider<B, F, S> + ?Sized,
{
    /// Borrow a continuous Principia law and declare its coverage.
    #[must_use]
    pub const fn new(provider: &'a P, validity: Validity<S>) -> Self {
        Self {
            provider,
            validity,
            frames: PhantomData,
        }
    }
}

impl<B, F, S, P> FiniteTrajectory<S> for PrescribedTrajectory<'_, B, F, S, P>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    P: Provider<B, F, S> + ?Sized,
{
    fn validity(&self) -> Validity<S> {
        self.validity
    }
}

impl<B, F, S, P> crate::trajectory::Trajectory<AttitudeSample<B, F, S>, S>
    for PrescribedTrajectory<'_, B, F, S, P>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    P: Provider<B, F, S> + ?Sized,
{
    type Error = AttitudeError;
    fn evaluate(&self, epoch: Time<S>) -> Result<AttitudeSample<B, F, S>, Self::Error> {
        self.evaluate_on(epoch, EventSide::Right)
    }

    fn evaluate_on(
        &self,
        epoch: Time<S>,
        side: EventSide,
    ) -> Result<AttitudeSample<B, F, S>, AttitudeError> {
        require_coverage(self.validity, epoch)?;
        let state = evaluate(&AttitudeHandle::new(self.provider), epoch)?;
        AttitudeSample::new(AttitudeKind::Prescribed, side, &state)
    }
}

impl<B, F, S, P> Provider<B, F, S> for PrescribedTrajectory<'_, B, F, S, P>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    P: Provider<B, F, S> + ?Sized,
{
    fn sample(&self, epoch: Time<S>) -> Result<State<B, F, S>, PrincipiaError> {
        require_coverage(self.validity, epoch).map_err(principia_from_attitude)?;
        evaluate(&AttitudeHandle::new(self.provider), epoch)
    }
}

/// Apside switching program evaluated along an orbital trajectory.
///
/// The trajectory may be owned or borrowed. The same side selects the
/// orbital state and attitude law when one or both change at an epoch.
pub struct SwitchingTrajectory<'a, B, F, Traj>
where
    B: ReferenceFrame,
    F: InertialFrame,
{
    program: &'a Program<'a, TT, Geocentric, F, B>,
    trajectory: Traj,
    validity: Validity<TT>,
    side: EventSide,
}

impl<'a, B, F, Traj> SwitchingTrajectory<'a, B, F, Traj>
where
    B: ReferenceFrame,
    F: InertialFrame,
    Traj: StateTrajectory<F>,
{
    /// Bind a validated switching program, trajectory and coverage. `side` is
    /// used when a [`Provider`] query, which cannot name one, lands on a
    /// boundary.
    #[must_use]
    pub const fn new(
        program: &'a Program<'a, TT, Geocentric, F, B>,
        trajectory: Traj,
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
}

impl<B, F, Traj> FiniteTrajectory<TT> for SwitchingTrajectory<'_, B, F, Traj>
where
    B: ReferenceFrame,
    F: InertialFrame,
    Traj: StateTrajectory<F>,
{
    fn validity(&self) -> Validity<TT> {
        self.validity
    }
}

impl<B, F, Traj> crate::trajectory::Trajectory<AttitudeSample<B, F, TT>, TT>
    for SwitchingTrajectory<'_, B, F, Traj>
where
    B: ReferenceFrame,
    F: InertialFrame,
    Traj: StateTrajectory<F>,
{
    type Error = AttitudeError;
    fn evaluate(&self, epoch: Time<TT>) -> Result<AttitudeSample<B, F, TT>, Self::Error> {
        self.evaluate_on(epoch, EventSide::Right)
    }

    fn sample_boundaries(&self) -> Vec<Time<TT>> {
        let mut cuts: Vec<_> = self.program.boundaries().collect();
        cuts.extend(self.trajectory.boundaries());
        cuts.retain(|epoch| crate::trajectory::is_finite(*epoch) && self.validity.contains(*epoch));
        cuts.sort_by(|left, right| left.partial_cmp(right).expect("finite coverage"));
        cuts.dedup();
        cuts
    }

    fn evaluate_on(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<AttitudeSample<B, F, TT>, AttitudeError> {
        require_coverage(self.validity, epoch)?;
        let motion = self
            .trajectory
            .state_on(epoch, side)
            .map_err(|error| AttitudeError::Trajectory(TrajectoryError::new(error)))?;
        let state = self.program.sample(&motion, switching_side(side))?;
        AttitudeSample::new(AttitudeKind::Prescribed, side, &state)
    }
}

impl<B, F, Traj> PiecewiseTrajectory<AttitudeSample<B, F, TT>>
    for SwitchingTrajectory<'_, B, F, Traj>
where
    B: ReferenceFrame,
    F: InertialFrame,
    Traj: StateTrajectory<F>,
{
}

impl<B, F, Traj> Provider<B, F, TT> for SwitchingTrajectory<'_, B, F, Traj>
where
    B: ReferenceFrame,
    F: InertialFrame,
    Traj: StateTrajectory<F>,
{
    fn sample(&self, epoch: Time<TT>) -> Result<State<B, F, TT>, PrincipiaError> {
        Ok(self
            .attitude_at(epoch, self.side)
            .map_err(principia_from_attitude)?
            .state)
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
    validity: Validity<S>,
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
}

// Interior epochs re-integrate a shortened step from the previous accepted endpoint.
impl<B, F, S, T> FiniteTrajectory<S> for RigidBodyTrajectory<B, F, S, T>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    T: Fn(&State<B, F, S>) -> Result<Torque<B>, PrincipiaError>,
{
    fn validity(&self) -> Validity<S> {
        self.validity
    }
}

impl<B, F, S, T> crate::trajectory::Trajectory<AttitudeSample<B, F, S>, S>
    for RigidBodyTrajectory<B, F, S, T>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
    T: Fn(&State<B, F, S>) -> Result<Torque<B>, PrincipiaError>,
{
    type Error = AttitudeError;
    fn evaluate(&self, epoch: Time<S>) -> Result<AttitudeSample<B, F, S>, Self::Error> {
        self.evaluate_on(epoch, EventSide::Right)
    }

    fn evaluate_on(
        &self,
        epoch: Time<S>,
        side: EventSide,
    ) -> Result<AttitudeSample<B, F, S>, AttitudeError> {
        require_coverage(self.validity, epoch)?;
        let node = &self.samples[node_before(&self.samples, epoch, State::epoch)];
        if node.epoch() == epoch {
            return AttitudeSample::new(AttitudeKind::Dynamic, side, node);
        }
        let dt = epoch - node.epoch();
        let advanced = rigid::step(node, &self.inertia, dt, |state| (self.torque)(state))?;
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
        Ok(self
            .attitude_at(epoch, EventSide::Right)
            .map_err(principia_from_attitude)?
            .state)
    }
}

/// Integrate a rotational initial state to `end` with caller-supplied torque.
///
/// # Errors
///
/// Returns an error when the initial sample is orientation-only, the end
/// epoch is not after the start, the step budget is exhausted, or a step
/// fails.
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
    let mut samples = Vec::new();
    samples.push(copy_state(initial)?);
    let mut current = copy_state(initial)?;
    let validity = march(initial.epoch(), end, policy, &[], |dt, _| {
        current = rigid::step(&current, &inertia, dt, |state| torque(state))?;
        samples.push(copy_state(&current)?);
        Ok(current.epoch())
    })?;
    Ok(RigidBodyTrajectory {
        inertia,
        policy,
        samples,
        validity,
        torque,
    })
}

/// Orbit and attitude at one epoch.
pub struct CoupledSample<B: ReferenceFrame> {
    motion: OrbitState<Geocentric, ICRS>,
    attitude: AttitudeSample<B, ICRS, TT>,
}

impl<B: ReferenceFrame> CoupledSample<B> {
    fn new(
        kind: AttitudeKind,
        side: EventSide,
        motion: &OrbitState<Geocentric, ICRS>,
        attitude: &State<B, ICRS, TT>,
    ) -> Result<Self, AttitudeError> {
        if attitude.epoch() != motion.epoch {
            return Err(AttitudeError::EpochMismatch {
                offset: attitude.epoch() - motion.epoch,
            });
        }
        Ok(Self {
            motion: *motion,
            attitude: AttitudeSample::new(kind, side, attitude)?,
        })
    }

    /// Translational state.
    #[must_use]
    pub const fn motion(&self) -> &OrbitState<Geocentric, ICRS> {
        &self.motion
    }

    /// Attitude at the same epoch.
    #[must_use]
    pub const fn attitude(&self) -> &AttitudeSample<B, ICRS, TT> {
        &self.attitude
    }

    fn epoch(&self) -> Time<TT> {
        self.motion.epoch
    }
}

/// Orbital and attitude contracts of products that carry both states.
macro_rules! orbit_contracts {
    (impl[$($generic:ident),+] $product:ty $(, boundaries = $cuts:ident)? where { $($bounds:tt)+ }) => {
        impl<$($generic),+> crate::trajectory::Trajectory<CoupledSample<B>> for $product
        where
            $($bounds)+
        {
            type Error = AttitudeError;
            fn evaluate(&self, epoch: Time<TT>) -> Result<CoupledSample<B>, Self::Error> {
                self.sample_at(epoch, EventSide::Right)
            }
            fn evaluate_on(&self, epoch: Time<TT>, side: EventSide) -> Result<CoupledSample<B>, Self::Error> {
                self.sample_at(epoch, side)
            }
            fn sample_boundaries(&self) -> Vec<Time<TT>> {
                self.attitude_boundaries()
            }
        }

        impl<$($generic),+> crate::trajectory::Trajectory<Position<Geocentric, ICRS, Kilometer>> for $product
        where
            $($bounds)+
        {

            type Error = AttitudeError;

            fn evaluate(
                &self,
                epoch: Time<TT>,
            ) -> Result<Position<Geocentric, ICRS, Kilometer>, AttitudeError> {
                Ok(self.state_at(epoch)?.position)
            }
        }

        impl<$($generic),+> crate::trajectory::Trajectory<DynamicsState<TT, Geocentric, ICRS>> for $product
        where
            $($bounds)+
        {
    type Error = AttitudeError;
            fn evaluate(
                &self,
                epoch: Time<TT>,
            ) -> Result<DynamicsState<TT, Geocentric, ICRS>, AttitudeError> {
                Ok(self.sample_at(epoch, EventSide::Right)?.motion)
            }

            $(
                fn sample_boundaries(&self) -> Vec<Time<TT>> {
                    self.$cuts.clone()
                }
            )?
        }

        impl<$($generic),+> FiniteTrajectory for $product
        where
            $($bounds)+
        {
            fn validity(&self) -> Validity<TT> {
                self.validity
            }
        }

        impl<$($generic),+> crate::trajectory::Trajectory<AttitudeSample<B, ICRS, TT>> for $product
        where $($bounds)+ {
            type Error = AttitudeError;
            fn evaluate(&self, epoch: Time<TT>) -> Result<AttitudeSample<B, ICRS, TT>, Self::Error> {
                Ok(self.sample_at(epoch, EventSide::Right)?.attitude)
            }
            fn evaluate_on(
                &self,
                epoch: Time<TT>,
                side: EventSide,
            ) -> Result<AttitudeSample<B, ICRS, TT>, AttitudeError> {
                Ok(self.sample_at(epoch, side)?.attitude)
            }

            $(
                fn sample_boundaries(&self) -> Vec<Time<TT>> {
                    self.$cuts.clone()
                }
            )?
        }
    };
}

/// Coupled orbit-attitude trajectory with stored accepted endpoints.
pub struct CoupledTrajectory<B, L>
where
    B: ReferenceFrame,
{
    vehicle: Vehicle<B>,
    policy: IntegrationPolicy,
    samples: Vec<CoupledSample<B>>,
    validity: Validity<TT>,
    loads: L,
}

impl<B, L> CoupledTrajectory<B, L>
where
    B: ReferenceFrame,
    L: Fn(
        &OrbitState<Geocentric, ICRS>,
        &State<B, ICRS, TT>,
    ) -> Result<Loads<B, ICRS>, PrincipiaError>,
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

    /// Orbit and attitude at one epoch.
    ///
    /// Interior epochs re-integrate a shortened coupled step from the
    /// previous accepted endpoint.
    ///
    /// # Errors
    ///
    /// Returns a coverage or integration failure.
    pub fn sample_at(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<CoupledSample<B>, AttitudeError> {
        require_coverage(self.validity, epoch)?;
        let node = &self.samples[node_before(&self.samples, epoch, CoupledSample::epoch)];
        let attitude = node.attitude.state();
        if node.epoch() == epoch {
            return CoupledSample::new(AttitudeKind::Dynamic, side, &node.motion, attitude);
        }
        let start = Sample::new(node.motion, copy_state(attitude)?)?;
        let advanced = self
            .vehicle
            .step(&start, epoch - node.epoch(), |motion, attitude| {
                (self.loads)(motion, attitude)
            })?;
        CoupledSample::new(
            AttitudeKind::Dynamic,
            side,
            advanced.motion(),
            advanced.attitude(),
        )
    }
}

impl<B, L> Provider<B, ICRS, TT> for CoupledTrajectory<B, L>
where
    B: ReferenceFrame,
    L: Fn(
        &OrbitState<Geocentric, ICRS>,
        &State<B, ICRS, TT>,
    ) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    fn sample(&self, epoch: Time<TT>) -> Result<State<B, ICRS, TT>, PrincipiaError> {
        Ok(self
            .sample_at(epoch, EventSide::Right)
            .map_err(principia_from_attitude)?
            .attitude
            .state)
    }
}

orbit_contracts! {
    impl[B, L] CoupledTrajectory<B, L>
    where {
        B: ReferenceFrame,
        L: Fn(&OrbitState<Geocentric, ICRS>, &State<B, ICRS, TT>) -> Result<Loads<B, ICRS>, PrincipiaError>,
    }
}

/// Integrate coupled translation and rotation with fixed mass and inertia.
///
/// # Errors
///
/// Returns an error when the initial attitude is orientation-only, the
/// epochs disagree or do not advance, the step budget is exhausted, or a
/// step fails.
pub fn propagate_coupled<B, L>(
    initial_motion: &OrbitState<Geocentric, ICRS>,
    initial_attitude: &State<B, ICRS, TT>,
    end: Time<TT>,
    vehicle: Vehicle<B>,
    policy: IntegrationPolicy,
    loads: L,
) -> Result<CoupledTrajectory<B, L>, AttitudeError>
where
    B: ReferenceFrame,
    L: Fn(
        &OrbitState<Geocentric, ICRS>,
        &State<B, ICRS, TT>,
    ) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    require_rotational(initial_attitude)?;
    let record = |motion: &_, attitude: &_| {
        CoupledSample::new(AttitudeKind::Dynamic, EventSide::Right, motion, attitude)
    };
    let mut samples = Vec::new();
    samples.push(record(initial_motion, initial_attitude)?);
    let mut current = Sample::new(*initial_motion, copy_state(initial_attitude)?)?;
    let validity = march(initial_motion.epoch, end, policy, &[], |dt, _| {
        current = vehicle.step(&current, dt, |motion, attitude| loads(motion, attitude))?;
        samples.push(record(current.motion(), current.attitude())?);
        Ok(current.motion().epoch)
    })?;
    Ok(CoupledTrajectory {
        vehicle,
        policy,
        samples,
        validity,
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
    validity: Validity<TT>,
    boundaries: Vec<Time<TT>>,
    provider: P,
    loads: L,
}

impl<B, P, L> PrescribedOrbitTrajectory<B, P, L>
where
    B: ReferenceFrame,
    P: AttitudeTrajectory<B, ICRS, TT>,
    L: Fn(
        &OrbitState<Geocentric, ICRS>,
        &State<B, ICRS, TT>,
    ) -> Result<Loads<B, ICRS>, PrincipiaError>,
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

    /// Orbit and prescribed attitude at one epoch.
    ///
    /// Interior epochs re-integrate a shortened step from the previous
    /// accepted endpoint.
    ///
    /// # Errors
    ///
    /// Returns a coverage, attitude-law or integration failure.
    pub fn sample_at(
        &self,
        epoch: Time<TT>,
        side: EventSide,
    ) -> Result<CoupledSample<B>, AttitudeError> {
        require_coverage(self.validity, epoch)?;
        let node = &self.samples[node_before(&self.samples, epoch, CoupledSample::epoch)];
        if node.epoch() == epoch && side == EventSide::Right {
            return CoupledSample::new(
                AttitudeKind::Prescribed,
                side,
                &node.motion,
                node.attitude.state(),
            );
        }
        let motion = if node.epoch() == epoch {
            node.motion
        } else {
            prescribed_step(self.mass, &node.motion, &self.provider, epoch, &self.loads)?
        };
        let attitude = self.provider.attitude_at(epoch, side)?;
        CoupledSample::new(AttitudeKind::Prescribed, side, &motion, attitude.state())
    }
}

impl<B, P, L> Provider<B, ICRS, TT> for PrescribedOrbitTrajectory<B, P, L>
where
    B: ReferenceFrame,
    P: AttitudeTrajectory<B, ICRS, TT>,
    L: Fn(
        &OrbitState<Geocentric, ICRS>,
        &State<B, ICRS, TT>,
    ) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    fn sample(&self, epoch: Time<TT>) -> Result<State<B, ICRS, TT>, PrincipiaError> {
        require_coverage(self.validity, epoch).map_err(principia_from_attitude)?;
        Ok(self
            .provider
            .attitude_at(epoch, EventSide::Right)
            .map_err(principia_from_attitude)?
            .state)
    }
}

orbit_contracts! {
    impl[B, P, L] PrescribedOrbitTrajectory<B, P, L>, boundaries = boundaries
    where {
        B: ReferenceFrame,
        P: AttitudeTrajectory<B, ICRS, TT>,
        L: Fn(&OrbitState<Geocentric, ICRS>, &State<B, ICRS, TT>) -> Result<Loads<B, ICRS>, PrincipiaError>,
    }
}

impl<B, P, L> PiecewiseTrajectory<DynamicsState<TT, Geocentric, ICRS>>
    for PrescribedOrbitTrajectory<B, P, L>
where
    B: ReferenceFrame,
    P: AttitudeTrajectory<B, ICRS, TT>,
    L: Fn(
        &OrbitState<Geocentric, ICRS>,
        &State<B, ICRS, TT>,
    ) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
}

/// Integrate translation under a prescribed attitude law.
///
/// The prescription is externally enforced, so the load torque is unused.
/// Wrap a continuous Principia law in [`PrescribedTrajectory`]. A step
/// ends on the incoming side of each reported transition, then the
/// next step starts with the outgoing attitude. Accepted endpoint samples
/// select the outgoing attitude.
///
/// # Errors
///
/// Returns an error when the end epoch does not advance, the step budget is
/// exhausted, the attitude does not cover the span, its boundaries are
/// invalid, or a stage evaluation fails.
pub fn propagate_prescribed_orbit<B, P, L>(
    initial_motion: &OrbitState<Geocentric, ICRS>,
    end: Time<TT>,
    mass: Mass,
    provider: P,
    policy: IntegrationPolicy,
    loads: L,
) -> Result<PrescribedOrbitTrajectory<B, P, L>, AttitudeError>
where
    B: ReferenceFrame,
    P: AttitudeTrajectory<B, ICRS, TT>,
    L: Fn(
        &OrbitState<Geocentric, ICRS>,
        &State<B, ICRS, TT>,
    ) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    let record = |motion: &OrbitState<Geocentric, ICRS>| {
        let attitude = provider.attitude_at(motion.epoch, EventSide::Right)?;
        CoupledSample::new(
            AttitudeKind::Prescribed,
            EventSide::Right,
            motion,
            attitude.state(),
        )
    };
    let start = initial_motion.epoch;
    require_coverage(provider.validity(), start)?;
    require_coverage(provider.validity(), end)?;
    let mut boundaries = provider.attitude_boundaries();
    if boundaries
        .iter()
        .any(|epoch| !crate::trajectory::is_finite(*epoch))
        || boundaries.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return Err(AttitudeError::InvalidBoundaries);
    }
    boundaries.retain(|epoch| start < *epoch && *epoch < end);
    let mut samples = Vec::new();
    samples.push(record(initial_motion)?);
    let mut motion = *initial_motion;
    let validity = march(start, end, policy, &boundaries, |_, target| {
        motion = prescribed_step(mass, &motion, &provider, target, &loads)?;
        samples.push(record(&motion)?);
        Ok(motion.epoch)
    })?;
    Ok(PrescribedOrbitTrajectory {
        mass,
        policy,
        samples,
        validity,
        boundaries,
        provider,
        loads,
    })
}

/// Keep Principia's stage attitude and integration endpoint on the same
/// side of a transition. Preserve any typed provider failure across the
/// Principia error boundary.
fn prescribed_step<B, P, L>(
    mass: Mass,
    motion: &OrbitState<Geocentric, ICRS>,
    provider: &P,
    end: Time<TT>,
    loads: L,
) -> Result<OrbitState<Geocentric, ICRS>, AttitudeError>
where
    B: ReferenceFrame,
    P: AttitudeTrajectory<B, ICRS, TT>,
    L: Fn(
        &OrbitState<Geocentric, ICRS>,
        &State<B, ICRS, TT>,
    ) -> Result<Loads<B, ICRS>, PrincipiaError>,
{
    use core::cell::RefCell;

    struct StepAttitude<'a, P> {
        provider: &'a P,
        end: Time<TT>,
        stage_end: Time<TT>,
        failure: RefCell<Option<AttitudeError>>,
    }

    impl<B, P> Provider<B, ICRS, TT> for StepAttitude<'_, P>
    where
        B: ReferenceFrame,
        P: AttitudeTrajectory<B, ICRS, TT>,
    {
        fn sample(&self, epoch: Time<TT>) -> Result<State<B, ICRS, TT>, PrincipiaError> {
            let (at, side) = if epoch == self.stage_end {
                (self.end, EventSide::Left)
            } else {
                (epoch, EventSide::Right)
            };
            let sample = self.provider.attitude_at(at, side).map_err(|error| {
                self.failure.replace(Some(error));
                PrincipiaError::InvalidParameter {
                    reason: "prescribed attitude stage failed",
                }
            })?;
            let state = sample.state();
            if state.epoch() != at {
                self.failure.replace(Some(AttitudeError::EpochMismatch {
                    offset: state.epoch() - at,
                }));
                return Err(PrincipiaError::InvalidParameter {
                    reason: "stale attitude",
                });
            }
            // The interval is represented by an f64 duration inside Principia.
            // If that duration rounds, evaluate the attitude at the exact
            // boundary while keeping the stage's internally expected epoch.
            State::new(epoch, state.basis(), state.rate(), state.acceleration())
        }
    }

    let dt = end - motion.epoch;
    let stage = StepAttitude {
        provider,
        end,
        stage_end: motion.epoch + dt,
        failure: RefCell::new(None),
    };
    let result = Vehicle::<B>::prescribed(mass, motion, &stage, dt, loads);
    if let Some(error) = stage.failure.into_inner() {
        return Err(error);
    }
    let mut motion = result?;
    motion.epoch = end;
    Ok(motion)
}

/// Two-body gravity plus a caller-supplied body wrench.
///
/// # Errors
///
/// Returns a Principia failure when the gravitational acceleration cannot
/// be evaluated.
pub fn two_body_loads<B: ReferenceFrame>(
    model: &TwoBody,
    motion: &OrbitState<Geocentric, ICRS>,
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
    provider: &(impl Provider<B, F, S> + ?Sized),
) -> Result<PointedCone<F>, AttitudeError>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
{
    Ok(fov.point_with_attitude(mounting_axis, epoch, provider)?)
}

/// Communication-link sample from a body-mounted antenna and a target.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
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
/// Returns an error when the positions coincide or the attitude or beam is
/// invalid.
pub fn communication_coverage<B, F, S, C>(
    fov: CircularFov,
    mounting_axis: Direction<B>,
    epoch: Time<S>,
    provider: &(impl Provider<B, F, S> + ?Sized),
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
    let displacement = target - spacecraft;
    let line_of_sight = Direction::<F>::new(
        displacement.x().value(),
        displacement.y().value(),
        displacement.z().value(),
    )?;
    let covered = cone.contains(line_of_sight)?;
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
/// Returns [`AttitudeError::Geometry`] when the force cannot be rotated.
pub fn inertial_force<B, F, S>(
    state: &State<B, F, S>,
    force: Force<B>,
) -> Result<Force<F>, AttitudeError>
where
    B: ReferenceFrame,
    F: InertialFrame,
    S: ContinuousScale,
{
    Ok(state.basis().apply_vector(force)?)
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
    Ok(Direction::<F>::new(
        inertial.x().value(),
        inertial.y().value(),
        inertial.z().value(),
    )?)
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

fn require_coverage<S: ContinuousScale>(
    validity: Validity<S>,
    epoch: Time<S>,
) -> Result<(), AttitudeError> {
    if validity.contains(epoch) {
        return Ok(());
    }
    let nearest = if epoch < validity.start() {
        validity.start()
    } else {
        validity.end()
    };
    Err(AttitudeError::OutsideCoverage {
        offset: epoch - nearest,
    })
}

/// Advance from `start` to `end` in fixed steps with a shortened last one.
/// `advance` returns the epoch it reached.
fn march<S: ContinuousScale>(
    start: Time<S>,
    end: Time<S>,
    policy: IntegrationPolicy,
    boundaries: &[Time<S>],
    mut advance: impl FnMut(Seconds, Time<S>) -> Result<Time<S>, AttitudeError>,
) -> Result<Validity<S>, AttitudeError> {
    let validity = Validity::new(start, end).map_err(|error| match error {
        ValidityError::Reversed => AttitudeError::NotAdvancing,
        other => other.into(),
    })?;
    if end == start {
        return Err(AttitudeError::NotAdvancing);
    }
    let mut epoch = start;
    let mut steps = 0;
    for limit in boundaries.iter().copied().chain(core::iter::once(end)) {
        while epoch < limit {
            if steps == policy.max_steps {
                return Err(AttitudeError::StepBudgetExhausted {
                    max_steps: policy.max_steps,
                });
            }
            let remaining = limit - epoch;
            let dt = remaining.min(policy.step);
            let target = if dt == remaining { limit } else { epoch + dt };
            let reached = advance(dt, target)?;
            if reached <= epoch {
                return Err(AttitudeError::NotAdvancing);
            }
            epoch = reached;
            steps += 1;
        }
    }
    Ok(validity)
}

/// Index of the last node at or before `epoch`. Nodes are sorted and the
/// caller has checked coverage, so the first node is the lower limit.
fn node_before<N, S: ContinuousScale>(
    nodes: &[N],
    epoch: Time<S>,
    epoch_of: impl Fn(&N) -> Time<S>,
) -> usize {
    nodes
        .partition_point(|node| epoch_of(node) <= epoch)
        .saturating_sub(1)
}

fn switching_side(side: EventSide) -> Side {
    match side {
        EventSide::Left => Side::Before,
        EventSide::Right => Side::After,
    }
}

impl From<SensorError> for AttitudeError {
    fn from(error: SensorError) -> Self {
        Self::Sensor(error.into())
    }
}

/// [`Provider`] fixes its error type. Callers that need the typed cause use
/// [`AttitudeTrajectory::attitude_at`].
fn principia_from_attitude(error: AttitudeError) -> PrincipiaError {
    match error {
        AttitudeError::Principia(inner) => inner,
        AttitudeError::OutsideCoverage { .. } => PrincipiaError::InvalidParameter {
            reason: "outside attitude coverage",
        },
        _ => PrincipiaError::InvalidParameter {
            reason: "attitude trajectory unavailable",
        },
    }
}
