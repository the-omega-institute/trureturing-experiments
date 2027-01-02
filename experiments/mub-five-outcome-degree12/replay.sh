#!/usr/bin/env bash
set -euo pipefail
S="$(cd "$(dirname "$0")" && pwd)"
W="$(mktemp -d "${TMPDIR:-/tmp}/mub5-degree12-replay.XXXXXX")"
echo "Replay directory $W"
cp "$S"/*.py "$S"/sectorgram.cpp "$S"/candidate_coeffs12.json "$S"/pd12_*.npz "$W"
cd "$W"
export OPENBLAS_NUM_THREADS=1
python verify_candidate_sources12.py 12
python wordquot12piv.py
for b in {0..4}; do python symmetry_sectors12.py 12 "$b"; done
python sector_quotient_basis.py
g++ -O3 -std=c++17 sectorgram.cpp -o sectorgram
for b in {0..4}; do
  python sector_input.py "$b"
  ./sectorgram "sectorin$b.txt" "secG${b}_" "seckeys$b.txt"
  python compress_sector.py "$b"
done
python candidate_moments_from_coeff12.py 12
python verify_sector_pd12.py
echo "PASS complete exact direct degree12 replay; work directory $W"
