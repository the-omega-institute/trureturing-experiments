#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

py="${CYCLE15_PYTHON:-/tmp/burnol-cycle8/venv/bin/python}"
lean="${CYCLE15_LEAN:-/Users/auricstudio/.elan/bin/lean}"
export ELAN_TOOLCHAIN=leanprover/lean4:v4.35.0 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
unset PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

for bits in 256 320; do
    "$py" -B suite1_commas_and_diophantine.py "$bits" .
    "$py" -B suite2_strobe_waiting_discrepancy.py "$bits" .
    "$py" -B suite3_euler_sieve_and_rh_strip.py "$bits" .
done

"$lean" --version > lean_audit.txt 2>&1
"$lean" omega_prime_sieve_check.lean >> lean_audit.txt 2>&1
"$py" -B verify_agreement.py . --manifest

shasum -a 256 analysis.md certification.py omega_prime_sieve_check.lean run.sh \
    suite1_commas_and_diophantine.py suite2_strobe_waiting_discrepancy.py \
    suite3_euler_sieve_and_rh_strip.py verification.md verify_agreement.py \
    suite[123]_*.csv agreement.json lean_audit.txt summary_manifest.json > SHA256SUMS
cat lean_audit.txt
cat agreement.json
