// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Runtime context threaded through every dynamics call.
//!
//! ## Design
//!
//! [`DynamicsContext`] is passed *by reference* at every `acceleration()` /
//! `partials()` call site.  **Force models hold no providers**; they hold only
//! their tunable physical parameters (Cd, Cr, A/m, gravity truncation degree,
//! empirical coefficients, …).  The context is the single location where
//! providers are resolved.
//!
//! This separation means a force model can be constructed once and re-used
//! across different provider configurations (e.g. a Vsop87 context in tests, a
//! DE440 context in production) without any code duplication.
//!
//! Every slot starts empty. A calculation that needs an absent provider fails
//! with [`DynamicsError::MissingProvider`]; no model is substituted.
//!
//! ## Usage
//!
//! ```rust
//! use std::sync::Arc;
//! use siderust::astro::dynamics::{DynamicsContext, DynamicsError, LowDegreeEarth, ProviderKind};
//! use siderust::astro::eop::NullEop;
//!
//! // Two-body propagation needs no provider.
//! let empty = DynamicsContext::empty();
//! assert!(matches!(
//!     empty.require_gravity_field(),
//!     Err(DynamicsError::MissingProvider(ProviderKind::Gravity))
//! ));
//!
//! // Providers are shared, so one configuration serves many calculations.
//! let context = DynamicsContext::builder()
//!     .with_gravity(Arc::new(LowDegreeEarth))
//!     .with_eop(Arc::new(NullEop))
//!     .build();
//! assert!(context.require_gravity_field().is_ok());
//! assert!(context.require_eop().is_ok());
//! ```

use alloc::sync::Arc;
use core::fmt;

use crate::astro::eop::EopProvider;
use crate::ephemeris::DynEphemeris;

use super::density::DensityProvider;
use super::errors::{DynamicsError, ProviderKind};
use super::gravity::GravityFieldProvider;

/// Shared ephemeris provider.
pub type SharedEphemeris = Arc<dyn DynEphemeris + Send + Sync>;
/// Shared atmospheric density provider.
pub type SharedAtmosphere = Arc<dyn DensityProvider + Send + Sync>;
/// Shared gravity-field provider.
pub type SharedGravity = Arc<dyn GravityFieldProvider + Send + Sync>;
/// Shared Earth-orientation provider.
pub type SharedEop = Arc<dyn EopProvider + Send + Sync>;

/// Runtime context passed by reference to every force-model call.
///
/// All provider slots are optional.  Use [`DynamicsContext::empty()`] when no
/// provider is needed (e.g. pure two-body propagation) or
/// [`DynamicsContext::builder()`] to configure them. Cloning shares the
/// providers.
///
/// `ephemeris()`, `atmosphere()`, `gravity()` and `eop()` report whether a
/// provider is present. The `require_*` accessors turn an absent provider into
/// [`DynamicsError::MissingProvider`].
#[derive(Clone, Default)]
pub struct DynamicsContext {
    ephemeris: Option<SharedEphemeris>,
    atmosphere: Option<SharedAtmosphere>,
    gravity: Option<SharedGravity>,
    eop: Option<SharedEop>,
}

impl fmt::Debug for DynamicsContext {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("DynamicsContext")
            .field("ephemeris", &self.ephemeris.is_some())
            .field("atmosphere", &self.atmosphere.as_ref().map(|a| a.name()))
            .field("gravity", &self.gravity.is_some())
            .field("eop", &self.eop.is_some())
            .finish()
    }
}

macro_rules! provider_accessors {
    ($($slot:ident, $require:ident, $provider:ty, $kind:ident, $what:literal;)+) => {$(
        #[doc = concat!("Configured ", $what, " provider, if any.")]
        #[must_use]
        pub const fn $slot(&self) -> Option<&$provider> {
            self.$slot.as_ref()
        }

        #[doc = concat!("Configured ", $what, " provider.")]
        ///
        /// # Errors
        ///
        #[doc = concat!("[`DynamicsError::MissingProvider`] with [`ProviderKind::", stringify!($kind), "`] when")]
        /// the slot is empty.
        pub fn $require(&self) -> Result<&$provider, DynamicsError> {
            self.$slot
                .as_ref()
                .ok_or(DynamicsError::MissingProvider(ProviderKind::$kind))
        }
    )+};
}

impl DynamicsContext {
    /// Construct an empty context with no providers.
    ///
    /// Useful for two-body propagation or unit tests that do not need real
    /// provider data.
    #[must_use]
    pub fn empty() -> Self {
        Self::default()
    }

    /// Start building a [`DynamicsContext`] with an explicit provider set.
    #[must_use]
    pub fn builder() -> DynamicsContextBuilder {
        DynamicsContextBuilder::new()
    }

    /// Continue building from this context, keeping its providers.
    #[must_use]
    pub fn into_builder(self) -> DynamicsContextBuilder {
        DynamicsContextBuilder { context: self }
    }

    provider_accessors! {
        ephemeris, require_ephemeris, SharedEphemeris, Ephemeris, "ephemeris";
        atmosphere, require_atmosphere, SharedAtmosphere, Atmosphere, "atmospheric density";
        gravity, require_gravity_field, SharedGravity, Gravity, "gravity-field";
        eop, require_eop, SharedEop, EarthOrientation, "Earth-orientation";
    }
}

/// Builder for [`DynamicsContext`].
///
/// Construct via [`DynamicsContext::builder()`] or [`DynamicsContextBuilder::new()`].
/// Call the `with_*` methods to set providers, then call [`build`][Self::build]
/// to obtain the finished context.
#[derive(Debug, Clone, Default)]
pub struct DynamicsContextBuilder {
    context: DynamicsContext,
}

impl DynamicsContextBuilder {
    /// Create a builder with no providers.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Set the ephemeris provider.
    #[must_use]
    pub fn with_ephemeris(mut self, ephemeris: SharedEphemeris) -> Self {
        self.context.ephemeris = Some(ephemeris);
        self
    }

    /// Set the atmosphere density provider.
    #[must_use]
    pub fn with_atmosphere(mut self, atmosphere: SharedAtmosphere) -> Self {
        self.context.atmosphere = Some(atmosphere);
        self
    }

    /// Set the gravity field provider.
    #[must_use]
    pub fn with_gravity(mut self, gravity: SharedGravity) -> Self {
        self.context.gravity = Some(gravity);
        self
    }

    /// Set the Earth Orientation Parameters provider.
    ///
    /// Any [`EopProvider`] is accepted, so the provider that configures an
    /// [`AstroContext`](crate::coordinates::transform::AstroContext) can be
    /// shared here.
    #[must_use]
    pub fn with_eop(mut self, eop: SharedEop) -> Self {
        self.context.eop = Some(eop);
        self
    }

    /// Consume the builder and produce a [`DynamicsContext`].
    #[must_use]
    pub fn build(self) -> DynamicsContext {
        self.context
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astro::dynamics::density::ExponentialAtmosphere;
    use crate::astro::dynamics::gravity::TwoBodyEarth;
    use crate::astro::eop::NullEop;
    use crate::coordinates::transform::context::DefaultEphemeris;

    #[test]
    fn empty_context_classifies_every_missing_provider() {
        let ctx = DynamicsContext::empty();
        assert!(ctx.ephemeris().is_none() && ctx.atmosphere().is_none());
        assert!(ctx.gravity().is_none() && ctx.eop().is_none());
        let kind = |error: Option<DynamicsError>| match error {
            Some(DynamicsError::MissingProvider(kind)) => kind,
            other => panic!("expected a missing provider, got {other:?}"),
        };
        assert_eq!(kind(ctx.require_ephemeris().err()), ProviderKind::Ephemeris);
        assert_eq!(
            kind(ctx.require_atmosphere().err()),
            ProviderKind::Atmosphere
        );
        assert_eq!(
            kind(ctx.require_gravity_field().err()),
            ProviderKind::Gravity
        );
        assert_eq!(
            kind(ctx.require_eop().err()),
            ProviderKind::EarthOrientation
        );
    }

    #[test]
    fn builder_sets_only_the_requested_slot() {
        let gravity = DynamicsContext::builder()
            .with_gravity(Arc::new(TwoBodyEarth))
            .build();
        assert!(gravity.require_gravity_field().is_ok());
        assert!(gravity.require_ephemeris().is_err());
        assert!(gravity.require_atmosphere().is_err());

        let atmosphere = DynamicsContext::builder()
            .with_atmosphere(Arc::new(ExponentialAtmosphere::LEO_500KM))
            .build();
        assert!(atmosphere.require_atmosphere().is_ok());
        assert!(atmosphere.require_gravity_field().is_err());
    }

    #[test]
    fn into_builder_keeps_and_shares_existing_providers() {
        let gravity: SharedGravity = Arc::new(TwoBodyEarth);
        let first = DynamicsContext::builder()
            .with_gravity(Arc::clone(&gravity))
            .build();
        let second = first
            .clone()
            .into_builder()
            .with_eop(Arc::new(NullEop))
            .with_ephemeris(Arc::new(DefaultEphemeris::default()))
            .build();
        assert!(Arc::ptr_eq(
            second.require_gravity_field().unwrap(),
            &gravity
        ));
        assert!(second.require_eop().is_ok() && second.require_ephemeris().is_ok());
        assert!(first.require_eop().is_err());
    }
}
