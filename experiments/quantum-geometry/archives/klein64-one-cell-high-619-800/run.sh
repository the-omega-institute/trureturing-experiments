#!/bin/bash
# Rebuild and rerun the certificate of Appendix J.5.25, scheme 2 extended to c in [7/10, 619/800].
# Everything is copied to a work directory under /tmp; the files of this bundle are only read.
#
#   ./run.sh build          copy both implementations to $WORK and compile them
#   ./run.sh list           list the run IDs (one per archived run record)
#   ./run.sh run ID...      run the named runs in $WORK and compare each new record with the archived one
#   ./run.sh side           rerun both side-condition scripts, compare with the archived output
#   ./run.sh all            build, every run (about 33 minutes single thread on the original machine), side
#
# WORK (default /tmp/klein64-one-cell-high-619-800) holds the copies, the programs and the new records.
# A record matches when it is identical to the archived one after the running time ("123s -> PASS", "0.6s") is masked.
set -u
PKG=$(cd "$(dirname "$0")" && pwd)
WORK=${WORK:-/tmp/klein64-one-cell-high-619-800}
# environment switches read by the first program; the proof runs set only CONTRACT and PPFINE
unset CEX CONTRACT DBGE GK LSPLIT NOALFINE NOGAP NOGAPAL NOGAPL NOMONO NOPP NOWIN PPFINE SPLITMODE STATS SUBBOX USIDE WORST
export PYTHONDONTWRITEBYTECODE=1

mask() { sed -E 's/ [0-9]+(\.[0-9]+)?s( ->|  )/ Ts\2/g' "$1"; }

# first implementation: arguments of each run as printed in its record (c range, k, xlo*256, W*64, LW*4096);
# TH = 33/64 and g = 1025/1024 for all.  run15.sh is the original wrapper that derived xlo, W and LW.
cert15_args() {
  case $1 in
    cert15_70000_71000_k15o4_T33o64) echo 280 400 284 400 15 4 168 724 23731 ;;
    cert15_71000_72000_k17o4_T33o64) echo 284 400 288 400 17 4 171 706 23589 ;;
    cert15_72000_73000_k17o4_T33o64) echo 288 400 292 400 17 4 174 688 23450 ;;
    cert15_73000_74000_k17o4_T33o64) echo 292 400 296 400 17 4 177 671 23313 ;;
    cert15_74000_74500_k17o4_T33o64) echo 296 400 298 400 17 4 180 653 23180 ;;
    cert15_74500_75000_k9o2_T33o64)  echo 298 400 300 400 9 2 182 643 23114 ;;
    cert15_75000_75500_k5o1_T33o64)  echo 300 400 302 400 5 1 183 636 23049 ;;
    cert15_75500_76000_k5o1_T33o64)  echo 302 400 304 400 5 1 185 626 22985 ;;
    cert15_76000_76500_k6o1_T33o64)  echo 304 400 306 400 6 1 186 619 22921 ;;
    cert15_76500_76625_k6o1_T33o64)  echo 612 800 613 800 6 1 188 609 22858 ;;
    cert15_76625_76750_k6o1_T33o64)  echo 613 800 614 800 6 1 188 608 22843 ;;
    cert15_76750_76875_k6o1_T33o64)  echo 614 800 615 800 6 1 188 607 22827 ;;
    cert15_76875_77125_k6o1_T33o64)  echo 615 800 617 800 6 1 189 603 22812 ;;
    cert15_77125_77250_k6o1_T33o64)  echo 617 800 618 800 6 1 189 601 22780 ;;
    cert15_77250_77375_k6o1_T33o64)  echo 618 800 619 800 6 1 190 597 22765 ;;
    *) return 1 ;;
  esac
}

build() {
  mkdir -p "$WORK" || exit 2
  rm -rf "$WORK/impl-1" "$WORK/impl-2"
  cp -R "$PKG/impl-1" "$PKG/impl-2" "$WORK/" || exit 2
  (cd "$WORK/impl-1" && gcc -O2 -frounding-math -ffp-contract=off -o cert15 cert15.c -lm) || exit 2
  (cd "$WORK/impl-2/src" && g++ -O2 -frounding-math -ffp-contract=off -fno-math-errno -std=c++17 -o cert18 cert18.cpp) || exit 2
  echo "built in $WORK"
}

list() {
  (cd "$PKG" && ls impl-1/cert15_*.out impl-2/runs/R*.out | sed 's/\.out$//')
}

run1() {   # one run ID, e.g. impl-1/cert15_72000_73000_k17o4_T33o64 or impl-2/runs/R03
  local id=$1 n a
  [ -f "$PKG/$id.out" ] || { echo "unknown run $id"; return 2; }
  [ -x "$WORK/impl-1/cert15" ] && [ -x "$WORK/impl-2/src/cert18" ] || { echo "run ./run.sh build first (WORK=$WORK)"; return 2; }
  n=$(basename "$id")
  rm -f "$WORK/$id.out" "$WORK/${id%.out}.ckpt"
  case $id in
    impl-1/*)
      a=($(cert15_args "$n")) || { echo "no arguments for $n"; return 2; }
      (cd "$WORK/impl-1" && CONTRACT=1 PPFINE=1 timeout 595 ./cert15 "${a[@]:0:6}" 33 64 1025 1024 \
         "${a[6]}" 256 "${a[7]}" 64 "${a[8]}" 4096 60 575 > "$n.out"; echo "$n exit $?") ;;
    impl-2/*)   # params.txt row <ID>, whole l range, depth limit 60, 600 s, checkpoint next to the record
      "$WORK/impl-2/run18.sh" "$n" 600 "$n" ;;
  esac
  if [ -f "$WORK/$id.out" ] && diff <(mask "$PKG/$id.out") <(mask "$WORK/$id.out") > /dev/null; then
    echo "MATCH $id"
  else
    echo "DIFFERS $id"; diff <(mask "$PKG/$id.out") <(mask "$WORK/$id.out" 2>/dev/null) | head -20; return 1
  fi
}

side() {   # sidecheck15.py reads the archived run records, so the scripts run on a fresh copy of the bundle
  local s="$WORK/side-copy" rc=0
  rm -rf "$s"; mkdir -p "$s"; cp -R "$PKG/impl-1" "$PKG/impl-2" "$s/" || exit 2
  check() { if cmp -s "$1" "$2"; then echo "MATCH $3"; else echo "DIFFERS $3"; diff "$1" "$2" | head -20; rc=1; fi; }
  (cd "$s/impl-1" && python3 sidecheck15.py 7/10 619/800 > "$s/sidecheck15.new")
  check "$PKG/impl-1/sidecheck15.out" "$s/sidecheck15.new" "impl-1/sidecheck15.out (python3 sidecheck15.py 7/10 619/800)"
  (cd "$s/impl-2" && python3 -I sidecheck18.py params.txt > "$s/sidecheck18.new")
  check "$PKG/impl-2/runs/sidecheck18.out" "$s/sidecheck18.new" "impl-2/runs/sidecheck18.out (python3 -I sidecheck18.py params.txt)"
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
