// SPDX-License-Identifier: AGPL-3.0-only

//! Integration checks for shared sensor and maneuver inputs.

use siderust::{
    affn::{
        cartesian::{Direction, Position},
        frames::ICRS,
        transform::BasisChange,
        DeriveReferenceFrame, Rotation3,
    },
    astro::dynamics::SpacecraftProperties,
    coordinates::centers::Geocentric,
    mission::{
        geometry::{CircularFov, SensorPointingError},
        spacecraft::{
            impulsive::{Body, Error as ImpulseError, Impulse, Inertial, Mode, Trigger, Velocity},
            SpacecraftContext,
        },
    },
    principia::{
        attitude::{Provider, State},
        pointing::Fixed,
        DynamicsState, PrincipiaError,
    },
    qtty::{Kilograms, Radians, Seconds},
    tempoch::{Time, TT},
};

#[derive(Debug, Clone, Copy, DeriveReferenceFrame)]
struct Bus;

type Context<'a> = SpacecraftContext<'a, Bus, ICRS, TT>;
type Motion = DynamicsState<TT, Geocentric, ICRS>;

fn motion(epoch: Time<TT>) -> Motion {
    Motion::new(
        epoch,
        Position::new(7000., 0., 0.),
        Velocity::new(0., 7.5, 0.),
    )
}

fn quarter_turn() -> BasisChange<Bus, ICRS> {
    BasisChange::new(
        Rotation3::try_from_matrix([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]]).unwrap(),
    )
}

#[test]
fn shared_context_points_sensor_and_matches_an_equivalent_inertial_impulse() {
    let epoch = Time::new(7200.);
    let fixed = Fixed(quarter_turn());
    let properties = |at| {
        assert_eq!(at, epoch);
        Ok(SpacecraftProperties::demo_leo())
    };
    let context = Context::new()
        .with_attitude(&fixed)
        .with_properties(&properties);
    let aperture = CircularFov::new(Radians::new(0.1)).unwrap();
    let body_x = Direction::new(1., 0., 0.).unwrap();
    let cone = aperture
        .point_with_attitude(body_x, epoch, &context)
        .unwrap();

    // A +90° Z map sends body +X to inertial +Y exactly.
    let inertial_y = Direction::<ICRS>::new(0., 1., 0.).unwrap();
    assert_eq!(cone.boresight().as_array(), inertial_y.as_array());
    assert!(cone.contains(inertial_y).unwrap());
    assert!(!cone.contains(-inertial_y).unwrap());

    let before = context
        .initial_maneuver_state(motion(epoch), Some(Kilograms::new(400.)))
        .unwrap();
    let mut body = Impulse::new(
        Trigger::Date(epoch),
        Body(Velocity::new(0.05, 0., 0.), &context),
        None,
    );
    let mut inertial = Impulse::new(
        Trigger::Date(epoch),
        Inertial(Velocity::new(0., 0.05, 0.)),
        None,
    );
    let after = body.fire(&before, Mode::ForwardReset).unwrap();
    let reference = inertial.fire(&before, Mode::ForwardReset).unwrap();
    assert_eq!(after.motion.velocity, reference.motion.velocity);
    assert_eq!(after.motion.velocity, Velocity::new(0., 7.55, 0.));
    assert_eq!(after.motion.position, before.motion.position);
    assert_eq!(after.motion.epoch, epoch);
    assert_eq!(after.mass.total(), Kilograms::new(500.));
    assert_eq!(after.mass.dry(), Some(Kilograms::new(400.)));
}

struct Stale;

impl Provider<Bus, ICRS, TT> for Stale {
    fn sample(&self, epoch: Time<TT>) -> Result<State<Bus, ICRS, TT>, PrincipiaError> {
        State::new(epoch - Seconds::new(1e-10), quarter_turn(), None, None)
    }
}

#[test]
fn a_maneuver_override_is_local_and_no_fallback_is_applied() {
    // At this epoch 1e-10 s is below a scalar epoch's ulp. The split time
    // representation still distinguishes it from the requested event.
    let epoch = Time::new(1_000_000_000.);
    let nominal = Fixed(quarter_turn());
    let override_attitude = Fixed(BasisChange::new(Rotation3::IDENTITY));
    let properties = |_| Ok(SpacecraftProperties::demo_leo());
    let context = Context::new()
        .with_attitude(&nominal)
        .with_properties(&properties);
    let override_context = context.with_attitude(&override_attitude);
    let before = override_context
        .initial_maneuver_state(motion(epoch), None)
        .unwrap();

    let mut impulse = Impulse::new(
        Trigger::Date(epoch),
        Body(Velocity::new(0.05, 0., 0.), &override_context),
        None,
    );
    let after = impulse.fire(&before, Mode::ForwardReset).unwrap();
    assert_eq!(after.motion.velocity, Velocity::new(0.05, 7.5, 0.));

    let aperture = CircularFov::new(Radians::new(0.1)).unwrap();
    let body_x = Direction::new(1., 0., 0.).unwrap();
    let cone = aperture
        .point_with_attitude(body_x, epoch, &context)
        .unwrap();
    assert_eq!(cone.boresight().as_array(), [0., 1., 0.]);

    let stale = context.with_attitude(&Stale);
    assert!(matches!(
        aperture.point_with_attitude(body_x, epoch, &stale),
        Err(SensorPointingError::Attitude(
            PrincipiaError::InvalidParameter {
                reason: "stale attitude"
            }
        ))
    ));
    let mut rejected = Impulse::new(
        Trigger::Date(epoch),
        Body(Velocity::new(0.05, 0., 0.), &stale),
        None,
    );
    for _ in 0..2 {
        assert!(matches!(
            rejected.fire(&before, Mode::ForwardReset),
            Err(ImpulseError::Reset(PrincipiaError::InvalidParameter {
                reason: "attitude unavailable"
            }))
        ));
    }
}

#[test]
fn missing_inputs_and_unusable_mass_are_rejected() {
    let epoch = Time::new(0.);
    let aperture = CircularFov::new(Radians::new(0.1)).unwrap();
    let body_x = Direction::new(1., 0., 0.).unwrap();
    let context = Context::default();
    assert!(matches!(
        aperture.point_with_attitude(body_x, epoch, &context),
        Err(SensorPointingError::Attitude(
            PrincipiaError::ContextDataUnavailable {
                what: "spacecraft attitude"
            }
        ))
    ));
    assert!(matches!(
        context.initial_maneuver_state(motion(epoch), None),
        Err(PrincipiaError::ContextDataUnavailable {
            what: "spacecraft properties"
        })
    ));

    let only_at_epoch = |at| {
        if at == epoch {
            Ok(SpacecraftProperties::demo_leo())
        } else {
            Err(PrincipiaError::ContextDataUnavailable {
                what: "property coverage",
            })
        }
    };
    let context = context.with_properties(&only_at_epoch);
    assert!(matches!(
        context.initial_maneuver_state(motion(epoch + Seconds::new(1.)), None),
        Err(PrincipiaError::ContextDataUnavailable {
            what: "property coverage"
        })
    ));
    assert!(context
        .initial_maneuver_state(motion(epoch), Some(Kilograms::new(501.)))
        .is_err());
    let bad_motion = Motion::new(
        epoch,
        Position::new(f64::NAN, 0., 0.),
        Velocity::new(0., 7.5, 0.),
    );
    assert!(matches!(
        context.initial_maneuver_state(bad_motion, None),
        Err(PrincipiaError::NonFiniteValue {
            context: "initial maneuver state"
        })
    ));
}
