#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

clean_python() {
    env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS "$@"
}

(
    cd inputs/r556-depth129
    sha256sum -c --quiet SHA256SUMS
    clean_python verify_depth129.py | cmp - captures/depth129.stdout
)
clean_python verify_ratio130.py | cmp - captures/ratio130.stdout
clean_python verify_signed130_fast.py 130 | cmp - captures/signed130.stdout
clean_python verify_partition.py | cmp - captures/verification.stdout
