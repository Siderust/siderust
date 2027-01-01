// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Spacecraft state helpers layered on top of `principia`'s Cartesian state.
//!
//! `OrbitState<C, F>` is the astronomy-facing alias for
//! [`principia::DynamicsState<TT, C, F>`]. `siderust` fixes the propagated time
//! scale to [`TT`] while leaving center and frame typed.

use crate::coordinates::cartesian;
use crate::coordinates::centers::Geocentric;
use crate::coordinates::frames::GCRS;
use crate::qtty::force::Newton;
use crate::qtty::unit::Kilometer;
use crate::qtty::{
    AreaToMass, DragCoefficient, Kilograms, KmPerSecond, KmPerSecondSquared, SquareMeters,
    SrpCoefficient,
};
use crate::time::TT;
use principia::DynamicsState;

/// Geocentric inertial position alias used by most spacecraft APIs.
pub type Position<F = GCRS, U = Kilometer> = cartesian::Position<Geocentric, F, U>;
/// Inertial velocity vector, default `km/s` in [`GCRS`].
pub type Velocity<F = GCRS, U = KmPerSecond> = cartesian::Velocity<F, U>;
/// Inertial acceleration vector, default `km/s²` in [`GCRS`].
pub type Acceleration<F = GCRS, U = KmPerSecondSquared> = affn::cartesian::Acceleration<F, U>;
/// Frame-tagged force vector, default Newton in [`GCRS`].
pub type Force<F = GCRS, U = Newton> = affn::cartesian::Force<F, U>;
/// Default unit of [`Velocity`] used by the propagator (`km/s`).
pub type VelocityUnit = KmPerSecond;
/// Default unit of [`Acceleration`] used by the propagator (`km/s²`).
pub type AccelerationUnit = KmPerSecondSquared;

/// Astronomy-facing alias for the propagated Cartesian state.
pub type OrbitState<C = Geocentric, F = GCRS> = DynamicsState<TT, C, F>;

/// Rejected [`SpacecraftProperties`].
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum SpacecraftPropertiesError {
    /// The mass is not finite and positive.
    #[error("spacecraft mass must be finite and positive, got {0}")]
    Mass(Kilograms),
    /// The drag area is not finite and non-negative.
    #[error("drag area must be finite and non-negative, got {0}")]
    DragArea(SquareMeters),
    /// The radiation-pressure area is not finite and non-negative.
    #[error("radiation-pressure area must be finite and non-negative, got {0}")]
    SrpArea(SquareMeters),
    /// The drag coefficient is not finite and non-negative.
    #[error("drag coefficient must be finite and non-negative, got {}", .0.value())]
    DragCoefficient(DragCoefficient),
    /// The radiation-pressure coefficient is not finite and non-negative.
    #[error("radiation-pressure coefficient must be finite and non-negative, got {}", .0.value())]
    SrpCoefficient(SrpCoefficient),
}

/// Physical properties of a spacecraft, used by perturbation models.
///
/// The values are validated once and cannot change afterwards, so the
/// area-to-mass ratios always agree with the areas and the mass.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpacecraftProperties {
    mass: Kilograms,
    drag_area: SquareMeters,
    drag_coefficient: DragCoefficient,
    srp_area: SquareMeters,
    srp_coefficient: SrpCoefficient,
}

impl SpacecraftProperties {
    /// Validate and store the physical parameters.
    ///
    /// # Errors
    ///
    /// Returns the first [`SpacecraftPropertiesError`]: the mass must be
    /// finite and positive; areas and coefficients must be finite and
    /// non-negative.
    ///
    /// # Examples
    ///
    /// ```
    /// use siderust::astro::dynamics::{SpacecraftProperties, SpacecraftPropertiesError};
    /// use siderust::qtty::{DragCoefficient, Kilograms, SquareMeters, SrpCoefficient};
    ///
    /// let build = |mass| {
    ///     SpacecraftProperties::new(
    ///         mass,
    ///         SquareMeters::new(2.0),
    ///         DragCoefficient::new(2.2),
    ///         SquareMeters::new(2.0),
    ///         SrpCoefficient::new(1.3),
    ///     )
    /// };
    /// assert_eq!(build(Kilograms::new(500.0)).unwrap().drag_area_to_mass().value(), 0.004);
    /// assert!(matches!(
    ///     build(Kilograms::new(0.0)),
    ///     Err(SpacecraftPropertiesError::Mass(_))
    /// ));
    /// ```
    pub fn new(
        mass: Kilograms,
        drag_area: SquareMeters,
        drag_coefficient: DragCoefficient,
        srp_area: SquareMeters,
        srp_coefficient: SrpCoefficient,
    ) -> Result<Self, SpacecraftPropertiesError> {
        let non_negative = |value: f64| value.is_finite() && value >= 0.0;
        if !mass.is_finite() || mass.value() <= 0.0 {
            return Err(SpacecraftPropertiesError::Mass(mass));
        }
        if !non_negative(drag_area.value()) {
            return Err(SpacecraftPropertiesError::DragArea(drag_area));
        }
        if !non_negative(srp_area.value()) {
            return Err(SpacecraftPropertiesError::SrpArea(srp_area));
        }
        if !non_negative(drag_coefficient.value()) {
            return Err(SpacecraftPropertiesError::DragCoefficient(drag_coefficient));
        }
        if !non_negative(srp_coefficient.value()) {
            return Err(SpacecraftPropertiesError::SrpCoefficient(srp_coefficient));
        }
        Ok(Self {
            mass,
            drag_area,
            drag_coefficient,
            srp_area,
            srp_coefficient,
        })
    }

    /// Total wet mass.
    #[must_use]
    pub const fn mass(&self) -> Kilograms {
        self.mass
    }

    /// Drag cross-section.
    #[must_use]
    pub const fn drag_area(&self) -> SquareMeters {
        self.drag_area
    }

    /// Drag coefficient C_D.
    #[must_use]
    pub const fn drag_coefficient(&self) -> DragCoefficient {
        self.drag_coefficient
    }

    /// Radiation-pressure cross-section.
    #[must_use]
    pub const fn srp_area(&self) -> SquareMeters {
        self.srp_area
    }

    /// Radiation-pressure coefficient C_R.
    #[must_use]
    pub const fn srp_coefficient(&self) -> SrpCoefficient {
        self.srp_coefficient
    }

    /// Drag area divided by mass.
    #[must_use]
    pub fn drag_area_to_mass(&self) -> AreaToMass {
        AreaToMass::new(self.drag_area.value() / self.mass.value())
    }

    /// Radiation-pressure area divided by mass.
    #[must_use]
    pub fn srp_area_to_mass(&self) -> AreaToMass {
        AreaToMass::new(self.srp_area.value() / self.mass.value())
    }

    /// Illustrative values for a small LEO platform: 500 kg, 2 m², C_D 2.2
    /// and C_R 1.3. They describe no real spacecraft.
    #[must_use]
    pub fn demo_leo() -> Self {
        Self {
            mass: Kilograms::new(500.0),
            drag_area: SquareMeters::new(2.0),
            drag_coefficient: DragCoefficient::new(2.2),
            srp_area: SquareMeters::new(2.0),
            srp_coefficient: SrpCoefficient::new(1.3),
        }
    }
}

/// Combined spacecraft state used by higher-level estimators and adapters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpacecraftState {
    /// Inertial Cartesian orbit state.
    pub orbit: OrbitState,
    /// Spacecraft physical properties.
    pub properties: SpacecraftProperties,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordinates::frames::GCRS;
    use crate::qtty::{AreaToMass, Kilograms, SquareMeters};
    use crate::time::{JulianDate, JD};

    #[test]
    fn orbit_state_alias_carries_tt_epoch() {
        let state = OrbitState::new(
            JulianDate::new(2_451_545.0).to_j2000s(),
            Position::<GCRS>::new(7000.0, 0.0, 0.0),
            Velocity::<GCRS>::new(0.0, 7.5, 0.0),
        );
        assert!((state.epoch.to::<JD>().raw().value() - 2_451_545.0).abs() < 1e-9);
    }

    fn build(
        mass: f64,
        drag_area: f64,
        cd: f64,
        srp_area: f64,
        cr: f64,
    ) -> Result<SpacecraftProperties, SpacecraftPropertiesError> {
        SpacecraftProperties::new(
            Kilograms::new(mass),
            SquareMeters::new(drag_area),
            DragCoefficient::new(cd),
            SquareMeters::new(srp_area),
            SrpCoefficient::new(cr),
        )
    }

    #[test]
    fn spacecraft_properties_derive_area_to_mass() {
        let props = build(500.0, 2.0, 2.2, 3.0, 1.3).unwrap();
        assert_eq!(props.drag_area_to_mass(), AreaToMass::new(0.004));
        assert_eq!(props.srp_area_to_mass(), AreaToMass::new(0.006));
        assert_eq!(
            build(500.0, 2.0, 2.2, 2.0, 1.3).unwrap(),
            SpacecraftProperties::demo_leo()
        );
    }

    #[test]
    fn invalid_properties_are_classified() {
        use SpacecraftPropertiesError as E;
        for mass in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(matches!(build(mass, 2.0, 2.2, 2.0, 1.3), Err(E::Mass(_))));
        }
        assert!(matches!(
            build(500.0, -1.0, 2.2, 2.0, 1.3),
            Err(E::DragArea(_))
        ));
        assert!(matches!(
            build(500.0, 2.0, 2.2, f64::NAN, 1.3),
            Err(E::SrpArea(_))
        ));
        assert!(matches!(
            build(500.0, 2.0, -0.1, 2.0, 1.3),
            Err(E::DragCoefficient(_))
        ));
        assert!(matches!(
            build(500.0, 2.0, 2.2, 2.0, f64::NAN),
            Err(E::SrpCoefficient(_))
        ));
        assert!(build(500.0, 0.0, 0.0, 0.0, 0.0).is_ok());
    }
}
