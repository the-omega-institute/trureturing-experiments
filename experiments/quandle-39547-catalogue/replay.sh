#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 1 ]]; then
    printf 'Usage: bash replay.sh /absolute/path/to/catalogue.zip\n' >&2
    exit 2
fi
source_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
archive="$(cd -- "$(dirname -- "$1")" && pwd -P)/$(basename -- "$1")"
scratch="$(mktemp -d)"
trap 'rm -rf -- "$scratch"' EXIT
cd -- "$scratch"
ln -s -- "$archive" catalogue.zip
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export LC_ALL=C
gtimeout 600s bash -euo pipefail -c '
    source_dir="$1"
    clang++ -std=c++20 -O3 -Wall -Wextra -Werror "$source_dir/screen.cpp" -lz -o screen
    clang++ -std=c++20 -O3 -Wall -Wextra -Werror "$source_dir/orbit_census.cpp" -lz -o orbit_census
    python3 "$source_dir/control.py" > control.json
    cmp "$source_dir/control.json" control.json
    cat control.json
    python3 "$source_dir/probe.py"
    python3 "$source_dir/verify_census.py"
    python3 "$source_dir/verify_witnesses.py"
    python3 "$source_dir/verify_catalogue_rows.py"
    shasum -a 256 -c "$source_dir/SHA256SUMS"
    for order in 9 10 11 12 13; do
        cmp "$source_dir/order-$order.txt" "order-$order.txt"
    done
' replay "$source_dir"
