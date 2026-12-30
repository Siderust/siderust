// SPDX-License-Identifier: AGPL-3.0-only
//! Offline Siderust on the Cortex-M and RISC-V QEMU boards.
#![no_std]
#![no_main]

mod support;

use core::{mem::MaybeUninit, ptr::addr_of_mut};
use linked_list_allocator::LockedHeap;
use portable_consumer::offline::checks;

const HEAP_BYTES: usize = 64 * 1024;
static mut HEAP: MaybeUninit<[u8; HEAP_BYTES]> = MaybeUninit::uninit();

#[global_allocator]
static ALLOCATOR: LockedHeap = LockedHeap::empty();

#[cfg_attr(target_arch = "arm", cortex_m_rt::entry)]
#[cfg_attr(target_arch = "riscv32", riscv_rt::entry)]
fn main() -> ! {
    // SAFETY: the single-core runtime calls main once before any allocation.
    // The allocator exclusively owns this static storage for the rest of the run.
    unsafe {
        ALLOCATOR.lock().init(addr_of_mut!(HEAP).cast(), HEAP_BYTES);
    }

    checks::supplied_offset_changes_rotation_and_missing_data_fails();
    checks::compact_range_and_exclusive_upper_limit();
    checks::near_and_deep_space_vallado_positions();
    support::finish("PASS offline-astronomy: EOP, compact Moon, SGP4 and SDP4")
}
