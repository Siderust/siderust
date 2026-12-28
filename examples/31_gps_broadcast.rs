//! Evaluate the bundled GPS LNAV example without network or UTC conversion.
//! Run with `cargo run --locked --example 31_gps_broadcast`.
//! The GPS transmit epoch is supplied directly. Receiver time, light time,
//! receiver clock and signal-specific delays are outside this calculation.
#![allow(clippy::print_stdout)]

use siderust::formats::rinex::nav::broadcast::{parse, select};
use siderust::time::qtty::u32::{Nanosecond, Second, Week};
use siderust::time::{GnssWeek, Time, GPST};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let messages = parse(include_str!("data/g02.rnx"))?;
    let week = GnssWeek::new(Week::new(1590), Second::new(346500), Nanosecond::new(0))?;
    let transmit = Time::<GPST>::from_gnss_week(week)?;
    let message = select(&messages, 2, transmit)?;
    let state = message.evaluate(transmit)?;
    let p = state.position;
    let v = state.velocity;
    println!("G02 at 2010-07-01 00:15 GPST, IODC {}", message.iodc());
    println!(
        "ECEF position (m) {:.3} {:.3} {:.3}",
        p.x().value(),
        p.y().value(),
        p.z().value()
    );
    println!(
        "ECEF velocity (m/s) {:.4} {:.4} {:.4}",
        v.x().value(),
        v.y().value(),
        v.z().value()
    );
    println!(
        "Clock bias {:.6} µs, drift {:.6e} s/s",
        state.clock.bias.value() * 1e6,
        state.clock.drift
    );
    println!(
        "TGD (excluded from bias) {:.3} ns",
        state.clock.tgd.value() * 1e9
    );
    Ok(())
}
