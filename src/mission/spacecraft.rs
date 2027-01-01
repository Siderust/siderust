// SPDX-License-Identifier: AGPL-3.0-only

//! Borrowed spacecraft inputs shared by sensor pointing and orbital maneuvers.
//!
//! Use a Principia attitude provider whose body-to-inertial map is valid at
//! the requested continuous epoch. The map acts on free vectors and
//! directions. The propagation state separately carries its Cartesian center
//! and the same inertial axes and time scale. Callers must supply compatible
//! inputs and an attitude law with coverage at the requested epoch.

use affn::{centers::ReferenceCenter, frames::ReferenceFrame};
use principia::{
    attitude::{Orientation, Provider, State},
    frames::{AttitudeProvider, InertialFrame, OrientationSample},
    mass::{Kg, Mass, MassiveState},
    DynamicsState, PrincipiaError,
};
use tempoch::{ContinuousScale, Time};

use crate::astro::dynamics::SpacecraftProperties;

/// Apside's typed impulse, event trigger and body-fixed increment.
pub use apside::impulsive;

type PropertySource<'a, S> = dyn Fn(Time<S>) -> Result<SpacecraftProperties, PrincipiaError> + 'a;

/// Attitude and physical properties for one spacecraft.
///
/// The two inputs are independent. Sensor pointing can use attitude alone.
/// Apside's [body-fixed increment](impulsive::Body) can use this same
/// context through Principia's orientation-only interface. For a maneuver
/// with its own attitude law, borrow the properties and replace the attitude
/// in a separate context using [`Self::with_attitude`].
///
/// A TAI epoch requires explicit conversion before using a TT context.
///
/// ```compile_fail,E0308
/// use siderust::affn::frames::ICRS;
/// use siderust::mission::spacecraft::SpacecraftContext;
/// use siderust::principia::{attitude::Provider, RTN};
/// use siderust::tempoch::{Time, TAI, TT};
///
/// fn wrong_epoch(context: &SpacecraftContext<RTN, ICRS, TT>, epoch: Time<TAI>) {
///     context.sample(epoch).unwrap();
/// }
/// ```
pub struct SpacecraftContext<'a, B: ReferenceFrame, F: InertialFrame, S: ContinuousScale> {
    attitude: Option<&'a dyn Provider<B, F, S>>,
    properties: Option<&'a PropertySource<'a, S>>,
}

impl<'a, B: ReferenceFrame, F: InertialFrame, S: ContinuousScale> SpacecraftContext<'a, B, F, S> {
    /// Start with neither attitude nor physical properties configured.
    pub const fn new() -> Self {
        Self {
            attitude: None,
            properties: None,
        }
    }

    /// Borrow a body-to-inertial attitude law, preserving the property source.
    ///
    /// Use the returned context with an individual maneuver to override its
    /// attitude. Lookup errors in the override are reported to the maneuver.
    #[must_use]
    pub fn with_attitude<'b>(
        &self,
        provider: &'b dyn Provider<B, F, S>,
    ) -> SpacecraftContext<'b, B, F, S>
    where
        'a: 'b,
    {
        SpacecraftContext {
            attitude: Some(provider),
            properties: self.properties,
        }
    }

    /// Supply properties in effect at the requested epoch on scale `S`.
    ///
    /// The source must report missing coverage as an error. For constant
    /// properties, use a closure that returns the same value at each epoch.
    #[must_use]
    pub fn with_properties(
        mut self,
        source: &'a impl Fn(Time<S>) -> Result<SpacecraftProperties, PrincipiaError>,
    ) -> Self {
        self.properties = Some(source);
        self
    }

    /// Attach initial wet mass to the incoming Cartesian state.
    ///
    /// Mass is taken from the properties at the state's epoch. The caller
    /// supplies the optional dry mass in kilograms. Keep the resulting
    /// [massive state](MassiveState) through subsequent maneuvers so the
    /// current fuel mass is carried forward.
    ///
    /// # Errors
    /// Returns an error for non-finite state or epoch, a missing property
    /// source, a provider failure, or invalid wet/dry mass.
    pub fn initial_maneuver_state<C: ReferenceCenter>(
        &self,
        motion: DynamicsState<S, C, F>,
        dry_mass: Option<Kg>,
    ) -> Result<MassiveState<S, C, F>, PrincipiaError> {
        let (hi, lo) = motion.epoch.raw_seconds_pair();
        if !motion.is_finite() || !hi.is_finite() || !lo.is_finite() {
            return Err(PrincipiaError::NonFiniteValue {
                context: "initial maneuver state",
            });
        }
        let source = self
            .properties
            .ok_or(PrincipiaError::ContextDataUnavailable {
                what: "spacecraft properties",
            })?;
        let mass = Mass::new(source(motion.epoch)?.mass(), dry_mass)?;
        Ok(MassiveState { motion, mass })
    }
}

impl<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale> Default
    for SpacecraftContext<'_, B, F, S>
{
    fn default() -> Self {
        Self::new()
    }
}

impl<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale> Provider<B, F, S>
    for SpacecraftContext<'_, B, F, S>
{
    fn sample(&self, epoch: Time<S>) -> Result<State<B, F, S>, PrincipiaError> {
        let provider = self
            .attitude
            .ok_or(PrincipiaError::ContextDataUnavailable {
                what: "spacecraft attitude",
            })?;
        provider.sample(epoch)
    }
}

impl<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale> AttitudeProvider<B, F, S>
    for SpacecraftContext<'_, B, F, S>
{
    type Error = PrincipiaError;

    fn orientation(&self, epoch: Time<S>) -> Result<OrientationSample<B, F, S>, Self::Error> {
        Orientation(self).orientation(epoch)
    }
}
