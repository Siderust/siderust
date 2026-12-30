// SPDX-License-Identifier: AGPL-3.0-only
//! Allocation-free bare-metal quantity conversion.
#![no_std]
#![no_main]

mod support;

use core::hint::black_box;
use portable_consumer::range_m;
use qtty::{unit::Kilometer, Quantity};

#[cfg_attr(target_arch = "arm", cortex_m_rt::entry)]
#[cfg_attr(all(target_arch = "riscv32", not(esp32c3)), riscv_rt::entry)]
#[cfg_attr(esp32c3, esp_hal::main)]
fn main() -> ! {
    #[cfg(esp32c3)]
    let _peripherals = esp_hal::init(esp_hal::Config::default());

    let range = range_m(black_box(Quantity::<Kilometer>::new(7000.0)));
    assert_eq!(range.value(), 7_000_000.0);
    support::finish("PASS core-distance: 7000000 m")
}
