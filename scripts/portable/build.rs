// SPDX-License-Identifier: AGPL-3.0-only
use std::path::PathBuf;

fn main() {
    println!("cargo:rustc-check-cfg=cfg(esp32c3)");
    if std::env::var_os("CARGO_FEATURE_FIRMWARE").is_none() {
        return;
    }

    let target = std::env::var("TARGET").unwrap();
    let script = match target.as_str() {
        "thumbv7em-none-eabihf" => "memory.x",
        "riscv32imac-unknown-none-elf" => "riscv-virt.x",
        "riscv32imc-unknown-none-elf" => {
            println!("cargo:rustc-cfg=esp32c3");
            println!("cargo:rustc-link-arg-bin=core-distance=-Tlinkall.x");
            return;
        }
        _ => return, // Host library tests do not link firmware.
    };

    let path = PathBuf::from(std::env::var_os("CARGO_MANIFEST_DIR").unwrap())
        .join("link")
        .join(script);
    println!("cargo:rerun-if-changed={}", path.display());
    if script == "memory.x" {
        println!(
            "cargo:rustc-link-search={}",
            path.parent().unwrap().display()
        );
    } else {
        println!("cargo:rustc-link-arg-bins=-T{}", path.display());
    }
    println!("cargo:rustc-link-arg-bins=-Tlink.x");
}
