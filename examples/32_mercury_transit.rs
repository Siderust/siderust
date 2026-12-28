//! Geocentric Mercury transit on 2019-11-11 with bundled VSOP87E.
//! Run `cargo run --locked --example 32_mercury_transit`.
//! TT reception epochs, two light-time iterations per body, spherical
//! limbs. Differential aberration, deflection, refraction and observer
//! elevation are omitted. Use for approximate timings, not local visibility.
#![allow(clippy::print_stdout)]

use siderust::bodies::solar_system::{Earth, Mercury, Sun, MERCURY};
use siderust::event::occultation::{search, Error, Event, Geometry, Options};
use siderust::qtty::{
    unit::{Kilometer, Meter, Second},
    Meters, Radians, Seconds, SPEED_OF_LIGHT_KM_S,
};
use siderust::time::{ModifiedJulianDate as Mjd, JD};

fn transit() -> Result<Vec<Event>, Error> {
    let day = Mjd::new(58798.);
    let options = Options {
        step: Seconds::new(7200.),
        tolerance: Seconds::new(0.1),
        grazing: Radians::new(1e-10),
    };
    search(
        day + Seconds::new(11. * 3600.),
        day + Seconds::new(19. * 3600.),
        options,
        |t| {
            let jd = t.to::<JD>();
            let earth = Earth::vsop87e(jd);
            let mut sun = Sun::vsop87e(jd);
            let mut mercury = Mercury::vsop87e(jd);
            for _ in 0..2 {
                let solar_delay = (sun - earth).magnitude().to::<Kilometer>() / SPEED_OF_LIGHT_KM_S;
                let planet_delay =
                    (mercury - earth).magnitude().to::<Kilometer>() / SPEED_OF_LIGHT_KM_S;
                sun = Sun::vsop87e(jd - solar_delay);
                mercury = Mercury::vsop87e(jd - planet_delay);
            }
            // IAU 2015 nominal solar radius and Siderust's mean Mercury radius.
            Geometry::from_positions(
                &earth.to_unit(),
                &sun.to_unit(),
                Meters::new(695_700_000.),
                &mercury.to_unit(),
                MERCURY.radius.to::<Meter>(),
            )
        },
    )
}

fn seconds(t: Mjd) -> f64 {
    (t - Mjd::new(58798.)).to::<Second>().value()
}

fn main() -> Result<(), Error> {
    for event in transit()? {
        println!("2019-11-11 {:?}, seconds since midnight TT", event.kind);
        for t in event.external {
            println!("External contact {:.1}", seconds(t));
        }
        for t in event.internal {
            println!("Internal contact {:.1}", seconds(t));
        }
        println!(
            "Closest approach {:.1}, separation {:.2} arcsec",
            seconds(event.closest),
            event.geometry.separation.value().to_degrees() * 3600.
        );
        println!("Peak obscuration {:.6}%", 100. * event.obscured);
    }
    Ok(())
}

#[test]
fn geocentric_contacts() {
    use siderust::event::occultation::Kind;
    // Fred Espenak, DE430 geocentric prediction, ΔT = 69.3 s.
    // https://www.eclipsewise.com/oh/oh-figures/tm2019-Fig01.pdf
    // Allow 30 s for different solar limb, ephemeris and apparent-place
    // conventions (about 3 arcsec of motion at 0.1 arcsec/s).
    let events = transit().unwrap();
    assert_eq!(events.len(), 1);
    let e = &events[0];
    assert_eq!(e.kind, Kind::Annular);
    assert_eq!((e.external.len(), e.internal.len()), (2, 2));
    for (time, h, m, s) in [
        (e.external[0], 12, 35, 27.),
        (e.internal[0], 12, 37, 8.),
        (e.closest, 15, 19, 47.7),
        (e.internal[1], 18, 2, 33.),
        (e.external[1], 18, 4, 14.),
    ] {
        let expected = f64::from(h * 3600 + m * 60) + s + 69.3;
        assert!((seconds(time) - expected).abs() < 30.);
    }
}
