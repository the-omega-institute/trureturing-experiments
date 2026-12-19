#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
src=$(cd "$(dirname "$0")" && pwd)
fixture=${2:-"$src/../oblique-sampled-winding-check.py"}
: "${OMP_NUM_THREADS:=8}"
export OMP_NUM_THREADS
mkdir -- "$1"
work=$(cd "$1" && pwd)
export TMPDIR="$work"
python3 -B "$src/verify.py" charges "$fixture" "$work"
g++ -std=c++20 -O3 -march=native -fopenmp -ffp-contract=off \
    "$src/oscillator.cpp" -l:libmpfr.so.6 -o "$work/oscillator"
g++ -std=c++20 -O3 -ffp-contract=off "$src/target.cpp" -l:libmpfr.so.6 -o "$work/target"
gcc -std=gnu11 -O3 -march=native -fopenmp -ffp-contract=off \
    "$src/arb-oscillator.c" -lm -o "$work/arb-oscillator"
g++ -std=c++20 -O2 -ffp-contract=off "$src/aggregate.cpp" -l:libmpfr.so.6 -o "$work/aggregate"
g++ -std=c++20 -O3 -march=native -fopenmp -ffp-contract=off "$src/frozen.cpp" -o "$work/frozen"
"$work/target" > "$work/target.txt"
"$work/oscillator" 64 "$work/charges.txt" - > "$work/directed.tsv"
python3 -B "$src/arb_inputs.py" "$fixture" "$work" "$OMP_NUM_THREADS"
"$work/arb-oscillator" "$work/uniform60" 60 "$work/arb-balls.bin"
"$work/aggregate" "$work/arb-balls.bin" > "$work/arb.tsv"
"$work/frozen" 0.7 24 64 "$work/midpoints.txt" > "$work/frozen-high.tsv"
"$work/frozen" 0.25 24 2 "$work/midpoints.txt" > "$work/frozen-low.tsv"
python3 -B "$src/verify.py" verify "$work" > "$work/enclosure.json"
if test -f "$src/enclosure.json"; then
    cmp "$src/enclosure.json" "$work/enclosure.json"
fi
cat "$work/enclosure.json"
