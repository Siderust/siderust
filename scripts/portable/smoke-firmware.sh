#!/usr/bin/env bash
# Build the standalone firmware and check its result on the selected QEMU machine.
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."
manifest=scripts/portable/Cargo.toml
target_dir=${CARGO_TARGET_DIR:-scripts/portable/target}
target=${1:-}

case "$target" in
    thumbv7em-none-eabihf)
        emulator=(qemu-system-arm -machine mps2-an386)
        ;;
    riscv32imac-unknown-none-elf)
        emulator=(qemu-system-riscv32 -machine virt -cpu rv32 -bios none -smp 1 -m 32M)
        ;;
    riscv32imc-unknown-none-elf)
        bash scripts/check-compact-features.sh "$target" core
        cargo build --locked --manifest-path "$manifest" --target-dir "$target_dir" \
            --target "$target" --release --features firmware --bin core-distance
        echo "Linked ESP32-C3 ELF at $target_dir/$target/release/core-distance"
        exit 0
        ;;
    *)
        echo "Usage: $0 {thumbv7em-none-eabihf|riscv32imac-unknown-none-elf|riscv32imc-unknown-none-elf}" >&2
        exit 2
        ;;
esac

run_firmware() {
    local profile=$1 features=$2 binary=$3 expected=$4 output
    bash scripts/check-compact-features.sh "$target" "$profile"
    cargo build --locked --manifest-path "$manifest" --target-dir "$target_dir" \
        --target "$target" --release --features "$features" --bin "$binary"

    # Timeout catches startup and trap failures that cannot reach the panic handler.
    if ! output=$(timeout 30s "${emulator[@]}" -nographic -monitor none -serial none \
        -semihosting-config enable=on,target=native \
        -kernel "$target_dir/$target/release/$binary" 2>&1); then
        printf '%s\n' "$output" >&2
        echo "$binary failed on $target" >&2
        return 1
    fi
    printf '%s\n' "$output"
    grep -Fxq -- "$expected" <<< "$output"
}

run_firmware core firmware core-distance 'PASS core-distance: 7000000 m'
run_firmware offline offline-firmware offline-astronomy 'PASS offline-astronomy: EOP, compact Moon, SGP4 and SDP4'
