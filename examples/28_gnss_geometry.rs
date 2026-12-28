// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! GNSS sky geometry at a fixed equatorial ground receiver.
//!
//! Run with `cargo run --features gnss --example 28_gnss_geometry`.
//! The input is a synthetic sequence of ECEF snapshots in metres. The
//! changing positions illustrate a satellite rising above the elevation
//! mask. They are not a broadcast ephemeris or a tracking prediction.

#![allow(clippy::print_stdout)]

use siderust::coordinates::{cartesian::Position, centers::Geodetic, frames::ECEF};
use siderust::mission::geometry::gnss::{analyze, Transmitter};
use siderust::qtty::{Degree, Radians, DEG, M};
use siderust::JulianDate;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let site = Geodetic::<ECEF>::new(0.0 * DEG, 0.0 * DEG, 0.0 * M).unwrap();
    let minimum = Radians::from(10.0 * DEG);
    for minutes in [0, 10, 20] {
        let epoch = JulianDate::new(2451545.0 + f64::from(minutes) / 1440.);
        let transmitters = [
            ("G01", [26., 2., 3.]),
            ("G02", [15., 21., 4.]),
            ("G03", [16., -18., 11.]),
            ("G04", [14., -4., -22.]),
            ("G05", [9. + 0.2 * f64::from(minutes), 0., 24.]),
        ]
        .map(|(id, [x, y, z])| Transmitter {
            id,
            position: Some(Position::new(x * 1e6 * M, y * 1e6 * M, z * 1e6 * M)),
        });
        let sky = analyze(epoch, &site, &transmitters, minimum, None)?;
        println!("J2000 TT + {minutes} min");
        for (id, observation) in sky.satellites {
            let ray = observation?;
            println!(
                "{id}  az {:.1}°  el {:.1}°  {:?}",
                ray.azimuth.to::<Degree>().value(),
                ray.elevation.to::<Degree>().value(),
                ray.visibility
            );
        }
        match sky.dop {
            Ok(d) => println!(
                "GDOP {:.3}, PDOP {:.3}, HDOP {:.3}, VDOP {:.3}, TDOP {:.3}",
                d.gdop, d.pdop, d.hdop, d.vdop, d.tdop
            ),
            Err(error) => println!("DOP unavailable: {error}"),
        }
    }
    Ok(())
}
