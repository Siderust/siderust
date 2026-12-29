// SPDX-License-Identifier: AGPL-3.0-only
//! Standalone portable consumer. Only the offline profile uses Siderust.
#![no_std]
#![forbid(unsafe_code)]

use qtty::{
    unit::{Kilometer, Meter},
    Quantity,
};

/// Convert an orbital range to metres without allocating.
pub fn range_m(range: Quantity<Kilometer>) -> Quantity<Meter> {
    range.to::<Meter>()
}

#[cfg(feature = "offline")]
pub mod offline;

#[test]
fn metric_range() {
    assert_eq!(range_m(Quantity::new(7000.)).value(), 7_000_000.);
}
