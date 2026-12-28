//! Inspect GPS phase continuity before assigning one POD ambiguity per arc.
//! Run `cargo run --locked --example 29_gnss_tracking` for a synthetic L1
//! step or pass a GPS-time RINEX 3 path after `--` to inspect a receiver.
#![allow(clippy::print_stdout)]

use siderust::formats::rinex::tracking::{read_gps, Policy, Reason};
use siderust::qtty::{Meters, Seconds};
use std::io::Read;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let source: Box<dyn Read> = match std::env::args_os().nth(1) {
        Some(path) => Box::new(std::fs::File::open(path)?),
        None => Box::new(
            concat!(
                "DEMO                                                        MARKER NAME\n",
                "G    4 C1C L1C C2W L2W                                      SYS / # / OBS TYPES\n",
                "                                                            END OF HEADER\n",
                "> 2025 01 01 00 00 00.0000000  0  1\n",
                "G01  20000000.000   105100709.000    20000000.000    81896656.000  \n",
                "> 2025 01 01 00 00 30.0000000  0  1\n",
                "G01  20000000.000   105100710.000    20000000.000    81896656.000  \n",
            )
            .as_bytes(),
        ),
    };
    // These illustrative gates assume 30 s cadence, centimetre-scale
    // phase changes after common motion cancels and low code noise.
    let report = read_gps(
        source,
        Policy {
            max_gap: Seconds::new(31.),
            geometry_free: Meters::new(0.05),
            melbourne_wubbena: Meters::new(0.5),
        },
    )?;
    println!(
        "{}: {} samples, {} arcs, {} events",
        report.marker,
        report.samples.len(),
        report.arcs.len(),
        report.events.len()
    );
    println!("Unsupported observables: {:?}", report.unsupported);
    for event in report.events {
        print!("GPS {:.3} s G{:02} ", event.time.raw().value(), event.prn);
        match event.reason {
            Reason::SuspectedSlip {
                geometry_free,
                melbourne_wubbena,
            } => {
                print!(
                    "suspected slip, geometry-free {:+.4} m",
                    geometry_free.value()
                );
                if let Some(mw) = melbourne_wubbena {
                    print!(", Melbourne–Wübbena {:+.4} m", mw.value());
                }
                println!();
            }
            reason => println!("{:?} {reason:?}", event.signal),
        }
    }
    Ok(())
}
