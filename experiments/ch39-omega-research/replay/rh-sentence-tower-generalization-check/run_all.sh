#!/bin/sh
# Reruns every check behind rh-sentence-tower-generalization.md, one process at a time.
# Usage: sh run_all.sh [core] [premise] [tower] [sets] [values]   (default: all five parts)
#   core     self-test, statement comparison, numeric checks, deliberately broken controls (Python only)
#   premise  end of section 7: derivations inside the theory that let the premise be the purely arithmetic sentence
#            (Python only; needs the unchanged directory ../rh-sentence-arithmetic-interface-check)
#   tower    type checking of sections 2-7 and 9.1 by kernel.py, then again by rc.rs
#   sets     the same for sections 9.2 and 9.3
#   values   closed-term values of the notation systems against independent ordinal arithmetic (needs rc.rs)
# Python: standard library only. rc.rs is compiled into a temporary directory that is removed at the end.
# Without rustc this is reported, the Python part still runs, and the last line names what was skipped.
set -u
cd "$(dirname "$0")" || exit 2
T=$(mktemp -d) || exit 2
trap 'rm -rf "$T"' EXIT
trap 'exit 130' INT TERM
export TMPDIR="$T" PYTHONDONTWRITEBYTECODE=1
fail=0; skipped=''; t0=$(date +%s)
expect() {                       # expect <last line> <status> <command ...>
  line=$1; status=$2; shift 2
  echo "== $*" | sed "s|$T/||g"
  "$@" > "$T/out" 2>&1; got=$?
  sed "s|$T/||g" "$T/out"
  if [ "$got" -ne "$status" ] || [ "$(tail -n 1 "$T/out")" != "$line" ]; then echo "UNEXPECTED (exit status $got): $*"; fail=1; fi
}
pass() { expect 'RESULT: as stated' 0 "$@"; }
refuse() { expect 'RESULT: FAILED' 1 "$@"; echo "   (a control: this failure is required)"; }
only() {                         # only <n> <pattern>: the last output has exactly n rejections, all matching
  if [ "$(grep -c '^拒绝 ' "$T/out")" -ne "$1" ] || [ "$(grep -c "^拒绝 $2" "$T/out")" -ne "$1" ]; then echo "UNEXPECTED: exactly $1 rejection(s) of the form '$2' required"; fail=1; fi
}
RC=''
if command -v rustc > /dev/null 2>&1; then
  if rustc -O -o "$T/rc" rc.rs 2> "$T/err"; then RC="$T/rc"; else cat "$T/err"; echo 'rc.rs DID NOT COMPILE'; fail=1; fi
else
  echo 'rustc NOT FOUND: rc.rs is not run'; skipped=' (Python part only, rc.rs was not run)'
fi
mode() {                         # mode <target> [extra rc.rs options for the first run]
  m=$1; shift
  if [ -z "$RC" ]; then pass python3 run.py "$m"; return; fi
  pass python3 run.py "$m" "$T/$m.txt"
  pass "$RC" "$T/$m.txt" "$@"
  pass "$RC" "$T/$m.txt" --lean --thm --k
}
options() {                      # the other six combinations of the three switches of rc.rs, on target $1
  if [ -z "$RC" ]; then return; fi
  for o in --k --thm '--thm --k' --lean '--lean --k' '--lean --thm'; do pass "$RC" "$T/$1.txt" $o; done
}
core() {
  pass python3 selftest.py
  pass python3 statements.py
  pass python3 rpsi.py
  pass python3 check_cnf.py
  pass python3 check_gam.py
  refuse python3 check_gam.py wrong
  pass python3 check_fs.py
  pass python3 mutate.py
}
premise() {                      # the reviewer's fol.py takes the place of the file of the same name in $I
  I=../rh-sentence-arithmetic-interface-check
  for f in t_side.py pa_lemmas.py hilbert.py; do
    if [ ! -f "$I/$f" ]; then echo "UNEXPECTED: $I/$f is missing, the part premise needs it"; fail=1; return; fi
  done
  mkdir "$T/premise" && cp "$I/t_side.py" "$I/pa_lemmas.py" "$I/hilbert.py" fol.py oneway.py hil_T.py neg.py cmp_code.py "$T/premise/" || { fail=1; return; }
  pass python3 "$T/premise/oneway.py"
  pass python3 "$T/premise/hil_T.py"
  pass python3 "$T/premise/neg.py"
  pass python3 "$T/premise/cmp_code.py" .
  rm -r "$T/premise"
}
tower() {
  for m in abstract omega eps0 eps1 gam0 logic trunc trees; do mode $m; done
  mode logicn --audit=MAIN0,ThmA,Con,ThmA2 --show=MAIN0,MAIN,ThmA,Con,ThmA2
  options logicn
  for m in logic0 logic1 logicg; do mode $m --audit=MAIN0,ThmA,Con,ThmA2; done
  for m in closure gamma jrec; do mode $m --nopi; done
  if [ -n "$RC" ]; then
    pass python3 run.py direct "$T/direct.txt"
    pass "$RC" "$T/direct.txt" --lean
    refuse "$RC" "$T/direct.txt" --lean --thm
    only 1 '定理 lay_direct'
  fi
}
sets() {
  for m in sets ztax zt; do mode $m; done
  mode ztn --audit=MAINZ0,ThmB,ConZ,ThmB2 --show=MAINZ0,MAINZ,ThmB,ConZ,ThmB2
  options ztn
  for m in zt0 zt1 ztg; do mode $m --audit=MAINZ0,ThmB,ConZ,ThmB2; done
  mode coll --nopi
}
values() {
  if [ -z "$RC" ]; then return; fi
  for x in 'eps0 1000 60 2000' 'eps1 1500 60 2000' 'gam0 3000 60 1500'; do
    set -- $x
    [ -f "$T/$1.txt" ] || pass python3 run.py "$1" "$T/$1.txt"
    pass python3 values.py "$1" "$T/$1.txt" "$T/values_$1.txt" "$2" "$3" "$4"
    pass "$RC" "$T/values_$1.txt"
  done
  pass python3 values.py gam0 "$T/gam0.txt" "$T/values_wrong.txt" 100 5 10 wrong
  refuse "$RC" "$T/values_wrong.txt"; only 3 '定理 chk'
}
if [ $# -eq 0 ]; then set -- core premise tower sets values; fi
for part in "$@"; do
  case $part in core|premise|tower|sets|values) echo "#### $part"; $part ;; *) echo "unknown part $part"; fail=1 ;; esac
done
echo "total time: $(( $(date +%s) - t0 )) s"
if [ "$fail" -eq 0 ]; then echo "RESULT: as stated$skipped"; else echo 'RESULT: FAILED'; fi
exit "$fail"
