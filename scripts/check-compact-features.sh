#!/usr/bin/env bash
# Check the target graph independently of build scripts, proc macros and tests.
set -euo pipefail

target=${1:-thumbv7em-none-eabihf}
cargo tree --color never --locked -p siderust --target "$target" --no-default-features \
    --features embedded-compact --edges normal,no-proc-macro --prefix none \
    --format '{p}|{f}' |
    awk -F'|' '
        { print; sub(/ \(\*\)$/, "", $2); features = "," $2 "," }
        features ~ /,std,/ { print "Unexpected target std: " $1 > "/dev/stderr"; failed = 1 }
        /^siderust-archive / {
            if (features ~ /,(vsop|elp|fetch),/) {
                print "Unexpected Archive features: " $2 > "/dev/stderr"
                failed = 1
            }
            if (features ~ /,vsop-compact,/ && features ~ /,elp-compact,/) compact = 1
        }
        END {
            if (!compact) print "Missing compact Archive series" > "/dev/stderr"
            exit (failed || !compact)
        }
    '
