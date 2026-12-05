#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
export LC_ALL=C PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
PYTHON_BIN=${PYTHON_BIN:-/tmp/burnol-cycle8/venv/bin/python}
LEAN_BIN=${LEAN_BIN:-"$HOME/.elan/bin/lean"}
lean_toolchain=+leanprover/lean4:v4.35.0

"$PYTHON_BIN" - <<'PY'
import flint, mpmath, sympy
assert (flint.__version__,flint.__FLINT_VERSION__,sympy.__version__,mpmath.__version__) == (
    "0.9.0","3.6.0","1.14.0","1.3.0")
PY
case $("$LEAN_BIN" "$lean_toolchain" --version) in
    'Lean (version 4.35.0,'*'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc,'*) ;;
    *) printf 'Unexpected Lean toolchain\n' >&2; exit 1 ;;
esac
if LC_ALL=C grep -nE '^[[:space:]]*(public[[:space:]]+)?(meta[[:space:]]+)?import[[:space:]]' omega_math_extensions_check.lean; then
    printf 'Lean checker contains an explicit import\n' >&2
    exit 1
fi

for bits in 256 320; do
    "$PYTHON_BIN" suite1_spinor_rank_and_algebraic_rings.py "$bits"
    "$PYTHON_BIN" suite2_lps_norm5_ramanujan_hecke.py "$bits"
    "$PYTHON_BIN" suite3_dfinite_jets_and_machin.py "$bits"
done
"$LEAN_BIN" "$lean_toolchain" omega_math_extensions_check.lean > lean_audit.txt 2>&1
"$PYTHON_BIN" verify_agreement.py
