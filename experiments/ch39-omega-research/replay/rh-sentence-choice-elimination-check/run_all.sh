#!/bin/sh
# Runs every check of the independent review of rh-sentence-choice-elimination.md.
# Most programs sample at random for a given number of seconds, so the case counts depend on the machine.
# Usage: sh run_all.sh [seconds per sampling program, default 60]
set -u
T="${1:-60}"
cd "$(dirname "$0")" || exit 2
fail=0
run() {
  echo "== $*"
  python3 -B "$@" || { echo "FAILED: $*"; fail=1; }
}
run pigeon_check.py
run fold_check_D.py "$T"
run fold_targeted.py "$T"
run words_check.py
run cond_search.py "$T" 1
run cond_design.py "$T" 11
run t5_check.py "$T" 31
run t5_targeted.py "$T" 2
run t5_designed.py
run phi_check.py
run layers_count.py
if [ "$fail" -eq 0 ]; then echo "ALL PROGRAMS EXITED WITH STATUS 0"; else echo "SOME PROGRAM FAILED"; fi
exit "$fail"
