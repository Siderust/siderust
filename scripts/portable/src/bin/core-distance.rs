// SPDX-License-Identifier: AGPL-3.0-only
//! Bare-metal link probe. No board startup, memory map or global allocator.
#![cfg_attr(target_os = "none", no_std, no_main)]

use core::hint::black_box;
use portable_consumer::range_m;
use qtty::{unit::Kilometer, Quantity};

fn main() {
    black_box(range_m(black_box(Quantity::<Kilometer>::new(7000.0))));
}

// This standalone binary supplies the only entry symbol, with no CRT.
#[cfg(target_os = "none")]
#[no_mangle]
pub extern "C" fn _start() -> ! {
    main();
    halt()
}

#[cfg(target_os = "none")]
#[panic_handler]
fn panic(_: &core::panic::PanicInfo<'_>) -> ! {
    halt()
}

#[cfg(target_os = "none")]
fn halt() -> ! {
    loop {
        core::hint::spin_loop();
    }
}
