// SPDX-License-Identifier: AGPL-3.0-only
//! Report smoke-test status through the emulator or the ESP32-C3 serial port.

#[cfg(esp32c3)]
esp_bootloader_esp_idf::esp_app_desc!();

pub fn finish(message: &str) -> ! {
    #[cfg(not(esp32c3))]
    {
        semihosting::println!("{message}");
        semihosting::process::exit(0);
    }
    #[cfg(esp32c3)]
    {
        esp_println::println!("{message}");
        halt()
    }
}

#[panic_handler]
fn panic(info: &core::panic::PanicInfo<'_>) -> ! {
    #[cfg(not(esp32c3))]
    {
        semihosting::eprintln!("{info}");
        semihosting::process::exit(1);
    }
    #[cfg(esp32c3)]
    {
        esp_println::println!("{info}");
        halt()
    }
}

#[cfg(esp32c3)]
fn halt() -> ! {
    loop {
        core::hint::spin_loop();
    }
}
