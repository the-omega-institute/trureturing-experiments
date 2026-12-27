#!/bin/sh
# Reruns every finite check behind rh-sentence-long-tower-choice-elimination.md, one process at a time.
# Usage: sh run_all.sh        (6 to 7 minutes, nearly all of it in condense_toy.py)
# Python standard library only; every sample is drawn with a fixed seed, so the output is reproducible.
# Each program is run once as it stands and must succeed. It is then run once with one ingredient
# deliberately damaged and must fail, for the stated reason.
set -u
cd "$(dirname "$0")" || exit 2
T=$(mktemp -d) || exit 2
trap 'rm -rf "$T"' EXIT
trap 'exit 130' INT TERM
export PYTHONDONTWRITEBYTECODE=1
fail=0
expect() {                       # expect <last line> <status> <command ...>
  line=$1; status=$2; shift 2
  echo "== $*"
  "$@" > "$T/out" 2>&1; got=$?
  cat "$T/out"
  if [ "$got" -ne "$status" ] || [ "$(tail -n 1 "$T/out")" != "$line" ]; then
    echo "UNEXPECTED (exit status $got): $*"; fail=1
  fi
}
pass() { expect 'RESULT: as stated' 0 "$@"; }
refuse() {                       # refuse <text that must appear in the output> <command ...>
  why=$1; shift
  expect 'RESULT: FAILED' 1 "$@"
  if grep -q -F -e "$why" "$T/out"; then echo "   (a control: this failure is required)"
  else echo "UNEXPECTED: the output does not contain: $why"; fail=1; fi
}
pass python3 check_ext.py
refuse "N':ok  E1-E5:['E3 old below Lambda+j']" python3 check_ext.py wrong
pass python3 zermelo_toy.py
refuse "violations: ['V5']" python3 zermelo_toy.py wrong
pass python3 misc_check.py
refuse '4682 collisions' python3 misc_check.py wrong
pass python3 condense_toy.py
refuse 'full closure: 4 violations of D(z)' python3 condense_toy.py wrong
if [ "$fail" -eq 0 ]; then echo 'RESULT: as stated'; else echo 'RESULT: FAILED'; fi
exit "$fail"
