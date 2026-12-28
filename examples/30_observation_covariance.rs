//! Propagate a synthetic satellite's uncertainty at J2000 TT.
//! Run with `cargo run --locked --example 30_observation_covariance`.
//! Two independent snapshots illustrate the input frames. No Earth
//! orientation data, orbit propagation or frame conversion is implied.
#![allow(clippy::print_stdout)]

use siderust::astro::dynamics::{OrbitState, Position, StateCovariance, Velocity};
use siderust::coordinates::frames::ECEF;
use siderust::mission::geometry::{
    uncertainty::{equatorial, horizontal, Error},
    LocalFrame,
};
use siderust::qtty::{Kilometers, KmPerSeconds, Radians};
use siderust::JulianDate;

fn main() -> Result<(), Error> {
    let epoch = JulianDate::new(2451545.).to_j2000s();
    // Independent 10 m and 1 cm/s standard deviations per Cartesian axis.
    let position_sigma = [Kilometers::new(0.010); 3];
    let velocity_sigma = [KmPerSeconds::new(0.00001); 3];

    let observer = OrbitState::new(
        epoch,
        Position::new(6378., 0., 0.),
        Velocity::new(0., 0.46, 0.),
    );
    let satellite = OrbitState::new(
        epoch,
        Position::new(6900., 400., 150.),
        Velocity::new(-0.4, 7.5, 0.),
    );
    let gcrs = StateCovariance::diagonal_from_sigmas(position_sigma, velocity_sigma);
    let (direction, sky) = equatorial(&observer, &satellite, &gcrs)?;
    let [east, north] = sky.angular_sigmas();
    println!(
        "GCRS RA {:.4}°, Dec {:.4}°",
        direction.azimuth_angle().value(),
        direction.polar_angle().value()
    );
    println!(
        "Tangent 1σ (east, north) = ({:.3}, {:.3}) µrad",
        east.value() * 1e6,
        north.value() * 1e6
    );

    // Fixed equatorial station on the prime meridian, in rotating ECEF.
    let site = LocalFrame::new(Radians::new(0.), Radians::new(0.));
    let station = OrbitState::new(
        epoch,
        Position::<ECEF>::new(6378.137, 0., 0.),
        Velocity::new(0., 0., 0.),
    );
    let target = OrbitState::new(
        epoch,
        Position::new(7000., 600., 300.),
        Velocity::new(-0.6, 7., 0.1),
    );
    let ecef = StateCovariance::diagonal_from_sigmas(position_sigma, velocity_sigma);
    let (look, local) = horizontal(&station, &target, &ecef, site)?;
    let [az, el] = local.angular_sigmas();
    println!(
        "Tangent 1σ (azimuth, elevation) = ({:.3}, {:.3}) µrad",
        az.value() * 1e6,
        el.value() * 1e6
    );
    println!(
        "Range {:.2} ± {:.2} m",
        look.range.value(),
        local.range_sigma().value()
    );
    println!(
        "Range rate {:.3} ± {:.3} m/s",
        look.range_rate.value(),
        local.range_rate_sigma().value()
    );
    Ok(())
}
