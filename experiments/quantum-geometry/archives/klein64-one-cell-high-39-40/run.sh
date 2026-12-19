#!/bin/bash
# Rebuild and rerun the certificate of Appendix J.5.25, scheme 2 extended to c in [619/800, 39/40].
# Everything is copied to a work directory under /tmp; the files of this bundle are only read.
#
#   ./run.sh build          copy both implementations to $WORK and compile them
#   ./run.sh list           list the run IDs (one per archived run record: 303 for impl-1, 58 for impl-2)
#   ./run.sh run ID...      run the named runs in $WORK and compare each new record with the archived one
#   ./run.sh side           rerun the exact side-condition and coverage scripts, compare with the archived output
#   ./run.sh all            build, every run (about 65 minutes single thread on the original machine), side
#
# WORK (default /tmp/klein64-one-cell-high-39-40) holds the copies, the programs and the new records.
# A record matches when it is identical to the archived one after the running time ("73s -> PASS", "0.8s") is masked.
set -u
PKG=$(cd "$(dirname "$0")" && pwd)
WORK=${WORK:-/tmp/klein64-one-cell-high-39-40}
# environment switches read by cert15, by runone.sh (constant overrides, BIN) and by run17.sh (BIN, l range);
# the proof runs of impl-1 set SPLITMODE=1, and runone.sh itself sets CONTRACT=1 PPFINE=1
unset CEX CONTRACT DBGE GK LSPLIT NOALFINE NOGAP NOGAPAL NOGAPL NOMONO NOPP NOWIN PPFINE SPLITMODE STATS SUBBOX USIDE WORST
unset KN KD TN TD GN GD BIN NOW2 L0_n L0_d L1_n L1_d
export PYTHONDONTWRITEBYTECODE=1

mask() { sed -E 's/ [0-9]+(\.[0-9]+)?s( ->|  )/ Ts\2/g' "$1"; }

build() {
  mkdir -p "$WORK" || exit 2
  rm -rf "$WORK/impl-1" "$WORK/impl-2"
  cp -R "$PKG/impl-1" "$PKG/impl-2" "$WORK/" || exit 2
  (cd "$WORK/impl-1/src" && gcc -O2 -frounding-math -ffp-contract=off -o cert15 cert15.c -lm) || exit 2
  (cd "$WORK/impl-2/src" && g++ -O2 -frounding-math -ffp-contract=off -fno-math-errno -std=c++17 -o cert18 cert18.cpp) || exit 2
  echo "built in $WORK"
}

list() {
  (cd "$PKG" && ls impl-1/runs/cert/*.out impl-2/runs/final/Q*.out | sed 's/\.out$//')
}

run1() {   # one run ID, e.g. impl-1/runs/cert/Q043_6117o6400_97873o102400 or impl-2/runs/final/Q037
  local id=$1 n p
  [ -f "$PKG/$id.out" ] || { echo "unknown run $id"; return 2; }
  [ -x "$WORK/impl-1/src/cert15" ] && [ -x "$WORK/impl-2/src/cert18" ] || { echo "run ./run.sh build first (WORK=$WORK)"; return 2; }
  n=$(basename "$id")
  rm -f "$WORK/$id.out" "$WORK/$id.ckpt"
  case $id in
    impl-1/runs/cert/*)   # piece RECT_an o ad_bn o bd: constants from row RECT of params17_copy.txt, c in [an/ad, bn/bd], whole l range
      p=($(echo "$n" | sed -E 's/^(Q[0-9]{3})_([0-9]+)o([0-9]+)_([0-9]+)o([0-9]+)$/\1 \2 \3 \4 \5/'))
      [ ${#p[@]} -eq 5 ] || { echo "bad piece name $n"; return 2; }
      SPLITMODE=1 "$WORK/impl-1/runone.sh" "${p[@]}" 575 "$WORK/$id.out"
      echo "$n $(tail -n 1 "$WORK/$id.out")" ;;
    impl-2/runs/final/*)  # params17.txt row <ID>, whole l range, depth limit 60, 600 s, checkpoint next to the record
      "$WORK/impl-2/run17.sh" params17.txt "$n" 600 "final/$n" ;;
  esac
  if [ -f "$WORK/$id.out" ] && diff <(mask "$PKG/$id.out") <(mask "$WORK/$id.out") > /dev/null; then
    echo "MATCH $id"
  else
    echo "DIFFERS $id"; diff <(mask "$PKG/$id.out") <(mask "$WORK/$id.out" 2>/dev/null) | head -20; return 1
  fi
}

side() {   # the scripts read the archived run records, so they run on a fresh copy of the bundle
  local s="$WORK/side-copy" rc=0
  rm -rf "$s"; mkdir -p "$s"; cp -R "$PKG/impl-1" "$PKG/impl-2" "$s/" || exit 2
  check() { if cmp -s "$1" "$2"; then echo "MATCH $3"; else echo "DIFFERS $3"; diff "$1" "$2" | head -20; rc=1; fi; }
  (cd "$s/impl-1" && python3 -I side19.py params17_copy.txt > "$s/side19_params.new")
  check "$PKG/impl-1/runs/side19_params.out" "$s/side19_params.new" "impl-1/runs/side19_params.out (python3 -I side19.py params17_copy.txt)"
  (cd "$s/impl-1" && python3 -I side19.py params17_copy.txt runs/cert > "$s/side19.new")
  check "$PKG/impl-1/runs/side19.out" "$s/side19.new" "impl-1/runs/side19.out (python3 -I side19.py params17_copy.txt runs/cert)"
  (cd "$s/impl-1" && python3 -I cover15.py params17_copy.txt runs/cert > "$s/cover15.new")
  check "$PKG/impl-1/cover15.out" "$s/cover15.new" "impl-1/cover15.out (python3 -I cover15.py params17_copy.txt runs/cert)"
  (cd "$s/impl-2" && python3 -I sidecheck17.py params17.txt 619/800 39/40 > "$s/sidecheck17.new")
  check "$PKG/impl-2/runs/sidecheck17.out" "$s/sidecheck17.new" "impl-2/runs/sidecheck17.out (python3 -I sidecheck17.py params17.txt 619/800 39/40)"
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
