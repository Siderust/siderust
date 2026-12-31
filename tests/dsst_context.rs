// SPDX-License-Identifier: AGPL-3.0-only

//! DSST adapter checks for missing context, truncation mismatch and coverage.

use siderust::{
    astro::{
        dsst::{
            air_sample, gravity_identity, moon_source, radiation_optics, solar_sample, sun_source,
            tesseral_spin, tesseral_terms, zonal_coefficients, ContextError, Illumination,
        },
        dynamics::{
            density::ConstantDensity, forces::OMEGA_EARTH_RAD_S, gravity::LowDegreeEarth,
            state::SpacecraftProperties, AltitudeModel, AtmosphereRotation, DynamicsContext,
            DynamicsContextBuilder, DynamicsError, ProviderKind,
        },
        eop::NullEop,
    },
    coordinates::{
        cartesian::{Position as CartPosition, Velocity as CartVelocity},
        centers::{Barycentric, Geocentric, Heliocentric},
        frames::{EclipticMeanJ2000, ICRS},
    },
    ephemeris::{AuPerDay, DynEphemeris, EphemerisError, Vsop87Ephemeris},
    principia::DynamicsState,
    qtty::{
        density::KilogramsPerCubicMeter, AstronomicalUnit, Kilograms, Kilometer, Kilometers,
        Pascals, SquareMeters,
    },
    tempoch::JulianDate as UtcJulianDate,
    time::{JulianDate, Time, TT, UTC},
};
use std::sync::Arc;

fn epoch() -> Time<TT> {
    JulianDate::new(2_451_545.0).into()
}

fn leo_state() -> DynamicsState<TT, Geocentric, ICRS> {
    DynamicsState::new(
        epoch(),
        siderust::affn::cartesian::Position::new(7000.0, 0.0, 0.0),
        siderust::affn::cartesian::Velocity::new(0.0, 7.5, 0.0),
    )
}

struct OutOfRangeEphemeris;

impl DynEphemeris for OutOfRangeEphemeris {
    fn try_sun_barycentric(
        &self,
        jd: JulianDate,
    ) -> Result<CartPosition<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError>
    {
        Err(EphemerisError::OutOfRange {
            jd: jd.raw().value(),
            start_jd: 0.0,
            end_jd: 0.0,
        })
    }

    fn sun_barycentric(
        &self,
        jd: JulianDate,
    ) -> CartPosition<Barycentric, EclipticMeanJ2000, AstronomicalUnit> {
        self.try_sun_barycentric(jd).unwrap()
    }

    fn try_earth_barycentric(
        &self,
        jd: JulianDate,
    ) -> Result<CartPosition<Barycentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError>
    {
        self.try_sun_barycentric(jd)
    }

    fn earth_barycentric(
        &self,
        jd: JulianDate,
    ) -> CartPosition<Barycentric, EclipticMeanJ2000, AstronomicalUnit> {
        self.try_earth_barycentric(jd).unwrap()
    }

    fn try_earth_heliocentric(
        &self,
        jd: JulianDate,
    ) -> Result<CartPosition<Heliocentric, EclipticMeanJ2000, AstronomicalUnit>, EphemerisError>
    {
        Err(EphemerisError::OutOfRange {
            jd: jd.raw().value(),
            start_jd: 0.0,
            end_jd: 0.0,
        })
    }

    fn earth_heliocentric(
        &self,
        jd: JulianDate,
    ) -> CartPosition<Heliocentric, EclipticMeanJ2000, AstronomicalUnit> {
        self.try_earth_heliocentric(jd).unwrap()
    }

    fn try_earth_barycentric_velocity(
        &self,
        jd: JulianDate,
    ) -> Result<CartVelocity<EclipticMeanJ2000, AuPerDay>, EphemerisError> {
        Err(EphemerisError::OutOfRange {
            jd: jd.raw().value(),
            start_jd: 0.0,
            end_jd: 0.0,
        })
    }

    fn earth_barycentric_velocity(
        &self,
        jd: JulianDate,
    ) -> CartVelocity<EclipticMeanJ2000, AuPerDay> {
        self.try_earth_barycentric_velocity(jd).unwrap()
    }

    fn try_moon_geocentric(
        &self,
        jd: JulianDate,
    ) -> Result<CartPosition<Geocentric, EclipticMeanJ2000, Kilometer>, EphemerisError> {
        Err(EphemerisError::OutOfRange {
            jd: jd.raw().value(),
            start_jd: 0.0,
            end_jd: 0.0,
        })
    }

    fn moon_geocentric(
        &self,
        jd: JulianDate,
    ) -> CartPosition<Geocentric, EclipticMeanJ2000, Kilometer> {
        self.try_moon_geocentric(jd).unwrap()
    }
}

struct FailingEop;

impl siderust::astro::eop::EopProvider for FailingEop {
    fn try_eop_at(
        &self,
        jd_utc: UtcJulianDate<UTC>,
    ) -> Result<siderust::astro::eop::EopValues, siderust::astro::eop::EopError> {
        Err(siderust::astro::eop::EopError::NoData { epoch: jd_utc })
    }

    fn eop_at(&self, jd_utc: UtcJulianDate<UTC>) -> siderust::astro::eop::EopValues {
        self.try_eop_at(jd_utc).unwrap()
    }
}

#[test]
fn empty_context_reports_each_missing_provider() {
    let context = DynamicsContext::empty();
    assert!(matches!(
        context.require_gravity_field(),
        Err(DynamicsError::MissingProvider(ProviderKind::Gravity))
    ));
    assert!(matches!(
        context.require_ephemeris(),
        Err(DynamicsError::MissingProvider(ProviderKind::Ephemeris))
    ));
    assert!(matches!(
        context.require_atmosphere(),
        Err(DynamicsError::MissingProvider(ProviderKind::Atmosphere))
    ));
}

#[test]
fn gravity_truncation_and_identity_are_checked() {
    let field = LowDegreeEarth;
    let identity = gravity_identity(&field, "EGM2008/low-degree-4").unwrap();
    assert_eq!(identity.max_degree, 4);
    assert!(matches!(
        gravity_identity(&field, "  "),
        Err(ContextError::EmptyGravityRevision)
    ));

    let zonal = zonal_coefficients(&field, 4).unwrap();
    assert!((zonal[0] - 1.082_626_68e-3).abs() / 1.082_626_68e-3 < 1e-7);
    assert!(matches!(
        zonal_coefficients(&field, 6),
        Err(ContextError::ZonalDegree {
            requested: 6,
            available: 4
        })
    ));
    assert!(matches!(
        tesseral_terms(&field, 6, 6),
        Err(ContextError::TesseralTruncation {
            degree: 6,
            order: 6,
            max_degree: 4,
            max_order: 4
        })
    ));
    let terms = tesseral_terms(&field, 4, 4).unwrap();
    assert!(!terms.is_empty());
    assert!(terms.iter().all(|term| term.order >= 1));
}

#[test]
fn tesseral_spin_requires_eop_coverage_and_valid_rates() {
    let speed = siderust::qtty::angular_rate::AngularRate::new(7.292_115_146_706_979e-5);
    let band = siderust::qtty::angular_rate::AngularRate::new(1.0e-6);
    let spin = tesseral_spin(epoch(), &NullEop, speed, band).unwrap();
    assert_eq!(spin.epoch, epoch());
    assert!(spin.phase.value().is_finite());

    assert!(matches!(
        tesseral_spin(epoch(), &FailingEop, speed, band),
        Err(ContextError::Eop(_))
    ));
    assert!(matches!(
        tesseral_spin(
            epoch(),
            &NullEop,
            siderust::qtty::angular_rate::AngularRate::new(0.0),
            band
        ),
        Err(ContextError::InvalidSpin { .. })
    ));
}

#[test]
fn ephemeris_adapters_preserve_epoch_and_reject_gaps() {
    let sun = sun_source(&Vsop87Ephemeris, epoch()).unwrap();
    let moon = moon_source(&Vsop87Ephemeris, epoch()).unwrap();
    assert_eq!(sun.epoch, epoch());
    assert_eq!(moon.epoch, epoch());
    assert!(sun.position.distance().value() > 1.0e8);
    assert!(moon.position.distance().value() > 3.0e5);

    assert!(matches!(
        sun_source(&OutOfRangeEphemeris, epoch()),
        Err(ContextError::Dynamics(
            DynamicsError::EphemerisUnavailable { .. }
        ))
    ));
    assert!(matches!(
        moon_source(&OutOfRangeEphemeris, epoch()),
        Err(ContextError::Dynamics(
            DynamicsError::EphemerisUnavailable { .. }
        ))
    ));
}

#[test]
fn atmosphere_and_illumination_require_explicit_models() {
    let atmosphere = ConstantDensity {
        rho: KilogramsPerCubicMeter::new(1.0e-12),
    };
    let air = air_sample(
        &atmosphere,
        &leo_state(),
        AltitudeModel::Spherical {
            radius: Kilometers::new(6378.137),
        },
        AtmosphereRotation::Corotating {
            omega: OMEGA_EARTH_RAD_S,
        },
    )
    .unwrap();
    assert_eq!(air.density.value(), 1.0e-12);
    assert!(air.relative.x().value().abs() < 1.0);

    let below = DynamicsState::new(
        epoch(),
        siderust::affn::cartesian::Position::new(1000.0, 0.0, 0.0),
        siderust::affn::cartesian::Velocity::new(0.0, 7.5, 0.0),
    );
    assert!(matches!(
        air_sample(
            &atmosphere,
            &below,
            AltitudeModel::Spherical {
                radius: Kilometers::new(6378.137),
            },
            AtmosphereRotation::Inertial,
        ),
        Err(ContextError::Dynamics(
            DynamicsError::AltitudeBelowSurface { .. }
        ))
    ));

    let sun = solar_sample::<siderust::astro::dynamics::forces::NoEclipse>(
        &Vsop87Ephemeris,
        epoch(),
        Illumination::FullSun,
    )
    .unwrap();
    assert_eq!(sun.exposure, 1.0);
    assert!(sun.distance.value() > 1.0e8);

    let eclipsed = solar_sample::<siderust::astro::dynamics::forces::Cylindrical>(
        &Vsop87Ephemeris,
        epoch(),
        Illumination::eclipse(leo_state().position),
    )
    .unwrap();
    assert!((0.0..=1.0).contains(&eclipsed.exposure));
}

#[test]
fn spacecraft_properties_reject_invalid_mass_and_keep_explicit_optics() {
    let properties = SpacecraftProperties::demo_leo();
    let rejected = |mass, area| {
        SpacecraftProperties::new(
            Kilograms::new(mass),
            SquareMeters::new(area),
            properties.drag_coefficient(),
            properties.srp_area(),
            properties.srp_coefficient(),
        )
        .is_err()
    };
    for (mass, area) in [(0.0, 1.0), (-1.0, 1.0), (f64::NAN, 1.0), (500.0, -1.0)] {
        assert!(rejected(mass, area), "{mass} kg, {area} m2");
    }
    assert!(!rejected(500.0, 1.0));

    let optics = radiation_optics(
        &properties,
        Pascals::new(4.56e-6),
        Kilometers::new(149_597_870.7),
    )
    .unwrap();
    assert_eq!(optics.cr, properties.srp_coefficient());
    assert_eq!(optics.area, properties.srp_area());
    assert_eq!(optics.mass, properties.mass());

    assert!(matches!(
        radiation_optics(&properties, Pascals::new(4.56e-6), Kilometers::new(0.0)),
        Err(ContextError::SolarPressure { .. })
    ));
}

#[test]
fn configured_context_exposes_the_same_providers() {
    let context = DynamicsContextBuilder::new()
        .with_gravity(Arc::new(LowDegreeEarth))
        .with_atmosphere(Arc::new(ConstantDensity {
            rho: KilogramsPerCubicMeter::new(1.0e-12),
        }))
        .with_ephemeris(Arc::new(Vsop87Ephemeris))
        .build();
    assert!(context.require_gravity_field().is_ok());
    assert!(context.require_atmosphere().is_ok());
    assert!(context.require_ephemeris().is_ok());
}
