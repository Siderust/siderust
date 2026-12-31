// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! High-level propagator facade for astronomy callers.
//!
//! ## Scientific scope
//!
//! Wraps `principia`'s numerical integrators in an astronomy-typed facade:
//! accepts and returns [`OrbitState`] (TT, geocentric GCRS by default) so callers never
//! need to touch raw `principia` types for standard orbit propagation.
//!
//! ## Technical scope
//!
//! [`Propagator`] is generic over the integrator `I: AdaptiveStepper`.  Use
//! the provided type aliases [`Dop853Propagator`], [`Dopri5Propagator`], or
//! [`Rk4Propagator`] (wraps [`FixedRk4Adapter`]) to select the algorithm at
//! compile time, consistent with the codebase's type-level model-selection
//! convention.
//!
//! The integrator owns its tolerances. `PropagatorConfig` controls step
//! bounds and event sampling. Trajectory construction selects node spacing.
//!
//! [`Propagator::trajectory`] turns a propagation into a
//! [`StateTrajectory`](crate::trajectory::StateTrajectory) that visibility,
//! pointing, attitude and environment consumers accept directly.
//!
//! ## References
//!
//! * Hairer, Nørsett, Wanner, *Solving Ordinary Differential Equations I*.

#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar};
use alloc::boxed::Box;
use core::marker::PhantomData;

use principia::{
    self, propagate, rk4_step, AccelerationModel, AdaptiveStepper, Dop853, Dopri5, EventDetector,
    PropagationConfig, PropagationResult, StateTransitionMatrix,
};

use crate::astro::dynamics::context::DynamicsContext;
use crate::astro::dynamics::errors::DynamicsError;
use crate::astro::dynamics::state::OrbitState;
use crate::coordinates::centers::{Geocentric, ReferenceCenter};
use crate::coordinates::frames::{ReferenceFrame, GCRS};
use crate::qtty::Second;
use crate::time::{Time, TT};
use crate::trajectory::NonRotatingFrame;

// ─────────────────────────────────────────────────────────────────────────────
// FixedRk4Adapter
// ─────────────────────────────────────────────────────────────────────────────

/// Adapts the fixed-step [`principia::Rk4`] stepper to the [`AdaptiveStepper`]
/// interface expected by [`Propagator`].
///
/// Construct with the desired sub-step magnitude; the adapter caps each
/// requested `h_try` at `step` so the effective step never exceeds `step`.
///
/// Use [`Rk4Propagator`] as a convenience alias for
/// `Propagator<FixedRk4Adapter, …>`.
#[derive(Debug, Clone, Copy)]
pub struct FixedRk4Adapter {
    /// Fixed sub-step size used for every RK4 stage.
    pub step: Second,
}

impl FixedRk4Adapter {
    /// Create an adapter with the given sub-step magnitude.
    pub fn new(step: Second) -> Self {
        Self { step }
    }
}

impl<C, F> AdaptiveStepper<DynamicsContext, TT, C, F> for FixedRk4Adapter
where
    C: ReferenceCenter,
    F: ReferenceFrame,
{
    fn step<M: AccelerationModel<DynamicsContext, TT, C, F>>(
        &self,
        model: &M,
        state: &OrbitState<C, F>,
        h_try: Second,
        ctx: &DynamicsContext,
    ) -> Result<(OrbitState<C, F>, Second, Second, u32), principia::PrincipiaError> {
        if !h_try.value().is_finite() {
            return Err(principia::PrincipiaError::InvalidStepRequest {
                reason: "h_try must be finite",
            });
        }
        let max_h = self.step.value().abs();
        if !max_h.is_finite() || max_h == 0.0 {
            return Err(principia::PrincipiaError::InvalidStepRequest {
                reason: "FixedRk4Adapter.step must be finite and non-zero",
            });
        }
        let h = if h_try.value().abs() < max_h {
            h_try
        } else {
            Second::new(h_try.value().signum() * max_h)
        };
        let new_state = rk4_step(model, state, h, ctx)?;
        Ok((new_state, h, h, 0))
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// PropagatorConfig
// ─────────────────────────────────────────────────────────────────────────────

/// Step and output policy for [`Propagator`].
///
/// Defaults are a 30 s initial guess, step magnitudes between 1 μs and one
/// day, at most 1,000,000 accepted steps, and start and final output epochs.
/// These controls apply to interval propagation. The selected integrator
/// owns its tolerances and can impose tighter step bounds. The specialized
/// state-transition method uses Principia's separate variational solver.
#[derive(Debug, Clone)]
pub struct PropagatorConfig {
    initial_step: Second,
    min_step: Second,
    max_step: Second,
    max_steps: usize,
    event_dt: Option<Second>,
}

impl Default for PropagatorConfig {
    fn default() -> Self {
        Self {
            initial_step: Second::new(30.0),
            min_step: Second::new(1.0e-6),
            max_step: Second::new(86_400.0),
            max_steps: 1_000_000,
            event_dt: None,
        }
    }
}

impl PropagatorConfig {
    /// Initial integration step guess.
    pub const fn initial_step(&self) -> Second {
        self.initial_step
    }

    /// Minimum and maximum step magnitudes.
    pub const fn step_bounds(&self) -> (Second, Second) {
        (self.min_step, self.max_step)
    }

    /// Maximum number of accepted integration steps.
    pub const fn max_steps(&self) -> usize {
        self.max_steps
    }

    /// Regular output cadence for event-recording runs, when requested.
    pub const fn event_dt(&self) -> Option<Second> {
        self.event_dt
    }

    /// Set the initial step guess. Principia validates it at execution.
    #[must_use]
    pub const fn with_initial_step(mut self, step: Second) -> Self {
        self.initial_step = step;
        self
    }

    /// Set the positive ordered step bounds. Principia validates them at execution.
    #[must_use]
    pub const fn with_step_bounds(mut self, min: Second, max: Second) -> Self {
        self.min_step = min;
        self.max_step = max;
        self
    }

    /// Set the accepted-step budget. Principia validates it at execution.
    #[must_use]
    pub const fn with_max_steps(mut self, max_steps: usize) -> Self {
        self.max_steps = max_steps;
        self
    }

    /// Set or clear regular output spacing for event-recording runs.
    /// Principia validates the cadence at execution.
    #[must_use]
    pub const fn with_event_dt(mut self, event_dt: Option<Second>) -> Self {
        self.event_dt = event_dt;
        self
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Propagator
// ─────────────────────────────────────────────────────────────────────────────

/// Orbit propagator facade, typed over the integrator algorithm.
///
/// This facade integrates on non-rotating axes. A rotating-coordinate
/// formulation with explicit inertial forces can use Principia directly.
///
/// `I` must implement [`AdaptiveStepper`] for the
/// `(DynamicsContext, TT, C, F)` tuple. Use the provided type aliases to
/// select the algorithm at compile time:
///
/// ```rust
/// use siderust::astro::dynamics::propagation::{Dop853Propagator, PropagatorConfig};
/// use siderust::astro::dynamics::context::DynamicsContext;
/// use siderust::astro::dynamics::forces::TwoBody;
/// use siderust::astro::dynamics::GM_EARTH;
///
/// let _p: Dop853Propagator = Dop853Propagator::new(
///     principia::Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
///     TwoBody::new(GM_EARTH),
///     PropagatorConfig::default(),
///     DynamicsContext::empty(),
/// );
/// ```
pub struct Propagator<I, C = Geocentric, F = GCRS, FM = principia::TwoBody>
where
    I: AdaptiveStepper<DynamicsContext, TT, C, F>,
    C: ReferenceCenter,
    F: NonRotatingFrame,
    FM: AccelerationModel<DynamicsContext, TT, C, F>,
{
    integrator: I,
    model: FM,
    config: PropagatorConfig,
    ctx: DynamicsContext,
    _marker: PhantomData<(C, F)>,
}

impl<I, C, F, FM> super::PropagateTo<C, F> for Propagator<I, C, F, FM>
where
    I: AdaptiveStepper<DynamicsContext, TT, C, F>,
    C: ReferenceCenter,
    F: NonRotatingFrame,
    FM: AccelerationModel<DynamicsContext, TT, C, F>,
{
    type Error = DynamicsError;
    fn propagate_to(
        &self,
        initial: &OrbitState<C, F>,
        epoch: Time<TT>,
    ) -> Result<OrbitState<C, F>, Self::Error> {
        let mut state = self.propagate(initial.clone(), epoch - initial.epoch)?;
        state.epoch = epoch;
        Ok(state)
    }
}

impl<I, C, F, FM> Propagator<I, C, F, FM>
where
    I: AdaptiveStepper<DynamicsContext, TT, C, F>,
    C: ReferenceCenter,
    F: NonRotatingFrame,
    FM: AccelerationModel<DynamicsContext, TT, C, F>,
{
    /// Construct a propagator with the given integrator, force model,
    /// configuration, and runtime context.
    pub fn new(integrator: I, model: FM, config: PropagatorConfig, ctx: DynamicsContext) -> Self {
        Self {
            integrator,
            model,
            config,
            ctx,
            _marker: PhantomData,
        }
    }
}

impl<I, C, F, FM> Propagator<I, C, F, FM>
where
    I: AdaptiveStepper<DynamicsContext, TT, C, F>,
    C: ReferenceCenter,
    F: NonRotatingFrame,
    FM: AccelerationModel<DynamicsContext, TT, C, F>,
{
    fn interval_config(
        &self,
        start: Time<TT>,
        dt: Second,
    ) -> PropagationConfig<DynamicsContext, TT, C, F> {
        PropagationConfig::new(start, start + dt)
            .with_initial_step(self.config.initial_step())
            .with_min_step(self.config.min_step)
            .with_max_step(self.config.max_step)
            .with_max_steps(self.config.max_steps())
    }

    /// Propagate `state` by `dt` and return the final state.
    pub fn propagate(
        &self,
        state: OrbitState<C, F>,
        dt: Second,
    ) -> Result<OrbitState<C, F>, DynamicsError> {
        let cfg = self.interval_config(state.epoch, dt);
        let result = propagate(
            &self.integrator,
            &self.model,
            state.clone(),
            &cfg,
            &self.ctx,
        )?;
        // The final state is always the last sample; the initial state is the
        // answer when there is nothing to integrate.
        Ok(result.samples.into_iter().last().unwrap_or(state))
    }

    /// Propagate `state` forward by `dt` seconds, recording crossings of `event`.
    pub fn propagate_with_events<E>(
        &self,
        state: OrbitState<C, F>,
        dt: Second,
        event: E,
    ) -> Result<PropagationResult<TT, C, F>, DynamicsError>
    where
        E: EventDetector<DynamicsContext, TT, C, F> + 'static,
    {
        let mut cfg = self
            .interval_config(state.epoch, dt)
            .with_event(Box::new(event));
        if let Some(dt_ev) = self.config.event_dt() {
            cfg = cfg.with_output_every(dt_ev);
        }
        propagate(&self.integrator, &self.model, state, &cfg, &self.ctx).map_err(Into::into)
    }

    /// Propagate `state` forward by `dt` seconds and return the final state
    /// together with its State Transition Matrix.
    pub fn propagate_with_stm(
        &self,
        state: OrbitState<C, F>,
        dt: Second,
    ) -> Result<(OrbitState<C, F>, StateTransitionMatrix<F>), DynamicsError> {
        principia::propagate_stm(&self.model, state, dt, &self.ctx).map_err(Into::into)
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Convenience type aliases
// ─────────────────────────────────────────────────────────────────────────────

/// [`Propagator`] using the DOP853 adaptive integrator.
pub type Dop853Propagator<C = Geocentric, F = GCRS, FM = principia::TwoBody> =
    Propagator<Dop853, C, F, FM>;

/// [`Propagator`] using the Dormand–Prince DOPRI5 adaptive integrator.
pub type Dopri5Propagator<C = Geocentric, F = GCRS, FM = principia::TwoBody> =
    Propagator<Dopri5, C, F, FM>;

/// [`Propagator`] using the fixed-step classical RK4 integrator via
/// [`FixedRk4Adapter`].
pub type Rk4Propagator<C = Geocentric, F = GCRS, FM = principia::TwoBody> =
    Propagator<FixedRk4Adapter, C, F, FM>;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astro::dynamics::context::DynamicsContext;
    use crate::astro::dynamics::forces::{TwoBody, GM_EARTH};
    use crate::astro::dynamics::{Position, Velocity};
    use crate::qtty::{Kilometers, Second};
    use crate::time::JulianDate;

    const R: f64 = 7_000.0;

    fn circular_state() -> (OrbitState, f64) {
        let v = (GM_EARTH.value() / R).sqrt();
        let s0 = OrbitState::new(
            JulianDate::new(2_451_545.0).to_j2000s(),
            Position::<GCRS>::new(R, 0.0, 0.0),
            Velocity::<GCRS>::new(0.0, v, 0.0),
        );
        let period = 2.0 * core::f64::consts::PI * (R.powi(3) / GM_EARTH.value()).sqrt();
        (s0, period)
    }

    fn eccentric_state() -> OrbitState {
        let rp = 7_000.0;
        let ra = 8_000.0;
        let a = 0.5 * (rp + ra);
        let vp = (GM_EARTH.value() * (2.0 / rp - 1.0 / a)).sqrt();
        OrbitState::new(
            JulianDate::new(2_451_545.0).to_j2000s(),
            Position::<GCRS>::new(rp, 0.0, 0.0),
            Velocity::<GCRS>::new(0.0, vp, 0.0),
        )
    }

    #[test]
    fn propagator_dop853_orbit_closes() {
        let (s0, period) = circular_state();
        let p = Dop853Propagator::new(
            Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
            TwoBody::new(GM_EARTH),
            PropagatorConfig::default(),
            DynamicsContext::empty(),
        );
        let s = p.propagate(s0, Second::new(period)).unwrap();
        let dr = ((s.position.x().value() - R).powi(2) + s.position.y().value().powi(2)).sqrt();
        assert!(dr < 1e-3);
    }

    #[test]
    fn interval_policy_controls_steps_including_event_runs() {
        use core::cell::RefCell;

        struct RecordedRk4<'a>(&'a RefCell<alloc::vec::Vec<Second>>);

        impl AdaptiveStepper<DynamicsContext, TT, Geocentric, GCRS> for RecordedRk4<'_> {
            fn step<M: AccelerationModel<DynamicsContext, TT, Geocentric, GCRS>>(
                &self,
                model: &M,
                state: &OrbitState,
                step: Second,
                ctx: &DynamicsContext,
            ) -> Result<(OrbitState, Second, Second, u32), principia::PrincipiaError> {
                self.0.borrow_mut().push(step);
                Ok((
                    rk4_step(model, state, step, ctx)?,
                    step,
                    Second::new(1.0),
                    0,
                ))
            }
        }

        let config = PropagatorConfig::default()
            .with_initial_step(Second::new(0.25))
            .with_step_bounds(Second::new(0.01), Second::new(0.5))
            .with_max_steps(10);
        let requests = RefCell::new(alloc::vec::Vec::new());
        let propagator = Propagator::new(
            RecordedRk4(&requests),
            TwoBody::new(GM_EARTH),
            config,
            DynamicsContext::empty(),
        );
        let (initial, _) = circular_state();
        let event = principia::RadialThresholdEvent::new(Kilometers::new(8_000.0));
        let result = propagator
            .propagate_with_events(initial, Second::new(2.0), event)
            .unwrap();
        let event_steps = requests.take();
        assert_eq!(event_steps, [0.25, 0.5, 0.5, 0.5, 0.25].map(Second::new));
        let direct = propagator.propagate(initial, Second::new(2.0)).unwrap();
        assert_eq!(requests.take(), event_steps);
        assert_eq!(result.samples.last(), Some(&direct));
    }

    #[test]
    fn propagator_with_events_records_crossing() {
        let cfg = PropagatorConfig::default().with_event_dt(Some(Second::new(10.0)));
        let p = Dop853Propagator::new(
            Dop853::new(principia::IntegratorTolerances::uniform(1e-9, 1e-6, 1e-9)),
            TwoBody::new(GM_EARTH),
            cfg,
            DynamicsContext::empty(),
        );
        let event = principia::RadialThresholdEvent::new(Kilometers::new(7_500.0));
        let result = p
            .propagate_with_events(eccentric_state(), Second::new(4_000.0), event)
            .unwrap();
        assert!(!result.events.is_empty());
    }
}
