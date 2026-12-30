#!/usr/bin/env bash
# Check the target graph independently of build scripts, proc macros and tests.
set -euo pipefail

target=${1:-thumbv7em-none-eabihf}
profile=${2:-library}
case "$profile" in
    library) args=(-p siderust --features embedded-compact) ;;
    offline) args=(--manifest-path scripts/portable/Cargo.toml --features offline-firmware) ;;
    core) args=(--manifest-path scripts/portable/Cargo.toml --features firmware) ;;
    *) echo "Expected library, offline or core" >&2; exit 2 ;;
esac
cargo tree --color never --locked --target "$target" --no-default-features \
    "${args[@]}" --edges normal,no-proc-macro --prefix none \
    --format '{p}|{f}' |
    awk -F'|' -v profile="$profile" '
        { print; sub(/ \(\*\)$/, "", $2); features = "," $2 "," }
        features ~ /,std,/ { print "Unexpected target std: " $1 > "/dev/stderr"; failed = 1 }
        profile == "core" && features ~ /,alloc,/ {
            print "Unexpected target alloc: " $1 > "/dev/stderr"; failed = 1
        }
        /^siderust / && features != ",embedded-compact," {
            print "Unexpected Siderust features: " $2 > "/dev/stderr"; failed = 1
        }
        /^(cheby|rayon|siderust-ffi|reqwest|ureq) / || features ~ /,(clock|parallel|rayon),/ {
            print "Unexpected target dependency or feature: " $0 > "/dev/stderr"; failed = 1
        }
        /^siderust-archive / {
            if (features ~ /,(vsop|elp|fetch),/) {
                print "Unexpected Archive features: " $2 > "/dev/stderr"
                failed = 1
            }
            if (features ~ /,vsop-compact,/ && features ~ /,elp-compact,/) compact = 1
        }
        END {
            if (profile == "core") exit (failed || compact)
            if (!compact) print "Missing compact Archive series" > "/dev/stderr"
            exit (failed || !compact)
        }
    '
