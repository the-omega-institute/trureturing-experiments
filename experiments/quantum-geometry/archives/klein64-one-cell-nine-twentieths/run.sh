#!/bin/bash
# Rebuild and rerun the certificate of Appendix J.5.23, section 7, segments [21/50,11/25] and [11/25,9/20].
# Everything is copied to a work directory under /tmp; the files of this bundle are only read.
#
#   ./run.sh build          copy both implementations to $WORK and compile them
#   ./run.sh list           list the run IDs (one per archived run record)
#   ./run.sh run ID...      run the named runs in $WORK and compare each new record with the archived one
#   ./run.sh side           rerun the coverage scripts and the side-condition script, compare with the archived output
#   ./run.sh all            build, every run (about 4.3 hours single thread on the original machine), side
#
# WORK (default /tmp/klein64-one-cell-nine-twentieths) holds the copies, the programs and the new records.
# A record matches when it is identical to the archived one after the running time ("123s -> PASS") is masked.
set -u
PKG=$(cd "$(dirname "$0")" && pwd)
WORK=${WORK:-/tmp/klein64-one-cell-nine-twentieths}
# environment switches read by the programs; the proof runs set only what the wrappers set
unset CERT_MARGIN CERT_NU CERT_PART CERT_PROG CERT_TRIAL CERT_TRIALMAX
export PYTHONDONTWRITEBYTECODE=1

mask() { sed -E 's/ [0-9]+(\.[0-9]+)?s( ->|  )/ Ts\2/g' "$1"; }

build() {
  mkdir -p "$WORK" || exit 2
  rm -rf "$WORK/impl-1" "$WORK/impl-2"
  cp -R "$PKG/impl-1" "$PKG/impl-2" "$WORK/" || exit 2
  (cd "$WORK/impl-1" && gcc -O2 -frounding-math -ffp-contract=off -o cert12 cert12.c -lm) || exit 2
  (cd "$WORK/impl-2" && gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -o cert17 cert17.c -lm) || exit 2
  echo "built in $WORK"
}

list() {
  (cd "$PKG" && ls impl-1/cout/f_*.out impl-2/runs/*.out | sed 's/\.out$//')
}

run1() {   # one run ID, e.g. impl-1/cout/f_d1_R3_42-100_425-1000 or impl-2/runs/R3_d2_440-1000_445-1000_p0of2
  local id=$1 n
  [ -f "$PKG/$id.out" ] || { echo "unknown run $id"; return 2; }
  [ -x "$WORK/impl-1/cert12" ] && [ -x "$WORK/impl-2/cert17" ] || { echo "run ./run.sh build first (WORK=$WORK)"; return 2; }
  n=$(basename "$id")
  rm -f "$WORK/$id.out"
  case $id in
    impl-1/*)  # f_<design>_<region>_<cn>-<cd>_<hn>-<hd>[_<dim>.<k>.<n>]
      IFS=_ read -r _ d r c h p <<< "$n"
      "$WORK/impl-1/runseg.sh" "$r" "pool/$d.txt" "${c%-*}" "${c#*-}" "${h%-*}" "${h#*-}" ${p:+"${p//./ }"} ;;
    impl-2/*)  # R<region>_d<design>_<cn>-<cd>_<hn>-<hd>_p<K>of<N>
      IFS=_ read -r r d c h p <<< "$n"
      p=${p#p}
      "$WORK/impl-2/run1.sh" "${r#R}" "${d#d}" "${c%-*}" "${c#*-}" "${h%-*}" "${h#*-}" "${p%of*}" "${p#*of}" ;;
  esac
  if [ -f "$WORK/$id.out" ] && diff <(mask "$PKG/$id.out") <(mask "$WORK/$id.out") > /dev/null; then
    echo "MATCH $id"
  else
    echo "DIFFERS $id"; diff <(mask "$PKG/$id.out") <(mask "$WORK/$id.out" 2>/dev/null) | head -20; return 1
  fi
}

side() {   # the scripts read the archived run records, so they run on a fresh copy of the bundle
  local s="$WORK/side-copy" rc=0
  rm -rf "$s"; mkdir -p "$s"; cp -R "$PKG/impl-1" "$PKG/impl-2" "$PKG/side" "$s/" || exit 2
  check() { if cmp -s "$1" "$2"; then echo "MATCH $3"; else echo "DIFFERS $3"; diff "$1" "$2" | head -20; rc=1; fi; }
  (cd "$s/impl-1" && python3 covercheck.py > "$s/coverage.new")
  check "$PKG/impl-1/cout/coverage.txt" "$s/coverage.new" "impl-1/cout/coverage.txt (python3 covercheck.py)"
  (cd "$s/impl-2" && python3 cov17.py > "$s/cov17.new")
  check "$PKG/impl-2/cov17.out" "$s/cov17.new" "impl-2/cov17.out (python3 cov17.py)"
  (cd "$s/side" && python3 side17.py > "$s/side17.new")
  check "$PKG/side/side17.out" "$s/side17.new" "side/side17.out (python3 side17.py)"
  return $rc
}

cmd=${1:-}; [ $# -gt 0 ] && shift
case $cmd in
  build) build ;;
  list) list ;;
  run) rc=0; for id in "$@"; do run1 "${id%.out}" || rc=1; done; exit $rc ;;
  side) side ;;
  all) build; rc=0; for id in $(list); do run1 "$id" || rc=1; done; side || rc=1; exit $rc ;;
  *) sed -n '2,13p' "$0"; exit 2 ;;
esac
