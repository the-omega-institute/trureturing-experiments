#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

python_bin=${CYCLE22_PYTHON:-/tmp/burnol-cycle8/venv/bin/python}
lean_bin=${CYCLE22_LEAN:-"$HOME/.elan/bin/lean"}
lean_version=$("$lean_bin" --version)
case "$lean_version" in
  'Lean (version 4.35.0,'*) ;;
  *) printf 'Expected Lean 4.35.0. Got %s\n' "$lean_version" >&2; exit 1 ;;
esac

"$python_bin" verify_cycle22_bell_states.py > PYTHON-OUTPUT.txt
"$lean_bin" bell_tetrahedron_pt_rank_check.lean > LEAN-OUTPUT.txt
grep -Fxq "'cycle22_bell_tetrahedron_pt_rank_check' does not depend on any axioms" LEAN-OUTPUT.txt

shasum -a 256 BIBLIOGRAPHY.md FROZEN-SIGNATURES.md LEAN-OUTPUT.txt \
  PYTHON-OUTPUT.txt RESULTS.md bell_tetrahedron_pt_rank_check.lean \
  replay.sh verify_cycle22_bell_states.py > SHA256SUMS
