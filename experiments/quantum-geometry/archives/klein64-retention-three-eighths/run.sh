#!/bin/bash
# Rebuild and rerun the certificate of Appendix J.5.24, section 7, second constant group, segments G to J2
# (c in [139/400, 3/8]).  Everything is copied to a work directory under /tmp; the files of this bundle are only read.
#
#   ./run.sh build          copy both implementations to $WORK and compile them
#   ./run.sh list           list the run IDs (one per archived run record)
#   ./run.sh run ID...      run the named runs in $WORK and compare each new record with the archived one
#   ./run.sh side           rerun the side-condition and coverage scripts, compare with the archived output
#   ./run.sh all            build, every run (about 1.25 hours single thread on the original machine), side
#
# WORK (default /tmp/klein64-retention-three-eighths) holds the copies, the programs and the new records.
# A record matches when it is identical to the archived one after the running time ("123s -> PASS") is masked.
set -u
PKG=$(cd "$(dirname "$0")" && pwd)
WORK=${WORK:-/tmp/klein64-retention-three-eighths}
unset S14DEBUG
export PYTHONDONTWRITEBYTECODE=1

# segment, c range, b  (J is the wider c range [37/100,3/8] that the first implementation uses for J1, regions 2 and 3)
seg() {
  case $1 in
    G)  echo 139/400 7/20 23/32 ;;
    H1) echo 7/20 71/200 47/64 ;;
    H2) echo 71/200 9/25 47/64 ;;
    I1) echo 9/25 73/200 3/4 ;;
    I2) echo 73/200 37/100 3/4 ;;
    J1) echo 37/100 299/800 3/4 ;;
    J)  echo 37/100 3/8 3/4 ;;
    J2) echo 299/800 3/8 49/64 ;;
    *)  return 1 ;;
  esac
}

mask() { sed -E 's/ [0-9]+(\.[0-9]+)?s( ->|  )/ Ts\2/g' "$1"; }

build() {
  mkdir -p "$WORK" || exit 2
  rm -rf "$WORK/impl-1" "$WORK/impl-2"
  cp -R "$PKG/impl-1" "$PKG/impl-2" "$WORK/" || exit 2
  (cd "$WORK/impl-1/cert" && gcc -O2 -frounding-math -ffp-contract=off -o s14cert s14cert.c -lm) || exit 2
  (cd "$WORK/impl-2" && gcc -O2 -frounding-math -ffp-contract=off -o cert16 cert16.c -lm) || exit 2
  # small test that the round-upward mode is in effect with these flags (exit 0 = yes)
  (cd "$WORK/impl-2" && gcc -O2 -frounding-math -ffp-contract=off -o rtest rtest.c -lm && ./rtest) \
    || { echo "rtest failed: directed rounding is not in effect"; exit 2; }
  echo "built in $WORK"
}

list() {
  (cd "$PKG" && ls impl-1/out/*_G*.out impl-2/out/*.out | sed 's/\.out$//')
}

run1() {   # one run ID, e.g. impl-1/out/G_G2b or impl-2/out/J2_R1_p3
  local id=$1 n s r p
  [ -f "$PKG/$id.out" ] || { echo "unknown run $id"; return 2; }
  [ -x "$WORK/impl-1/cert/s14cert" ] && [ -x "$WORK/impl-2/cert16" ] || { echo "run ./run.sh build first (WORK=$WORK)"; return 2; }
  n=$(basename "$id")
  rm -f "$WORK/$id.out"
  case $id in
    impl-1/*)  # <segment>_<region>; J2q<i> is piece i of 4 of the nu_o range (variable 6)
      s=${n%_*}; r=${n##*_}; p=
      case $s in J2q?) p=part=6:4:${s#J2q}; s=J2 ;; esac
      "$WORK/impl-1/cert/run.sh" "${n%_*}" "$r" $(seg "$s") $p ;;
    impl-2/*)  # <segment>_<region>[_p<i>]; J1 region 1 is cut into 2 nu_o pieces, J2 region 1 into 8.
      # The piece runs also measure the nu_o width against the full range (nw0 = s_max(cbar) as printed in the
      # record).  nw0 only steers the choice of the bisection direction; it is not printed in the record.
      IFS=_ read -r s r p <<< "$n"
      case $s in J1) k=2 w=0.3251163627 ;; J2) k=8 w=0.3278978921 ;; *) k=1 w= ;; esac
      "$WORK/impl-2/run.sh" "$n" "$r" $(seg "$s") ${p:+part=$k:${p#p} nw0=$w} ;;
  esac
  if [ -f "$WORK/$id.out" ] && diff <(mask "$PKG/$id.out") <(mask "$WORK/$id.out") > /dev/null; then
    echo "MATCH $id"
  else
    echo "DIFFERS $id"; diff <(mask "$PKG/$id.out") <(mask "$WORK/$id.out" 2>/dev/null) | head -20; return 1
  fi
}

side() {   # the coverage script reads the archived run records, so the scripts run on a fresh copy of the bundle
  local s="$WORK/side-copy" rc=0
  rm -rf "$s"; mkdir -p "$s"; cp -R "$PKG/impl-1" "$PKG/impl-2" "$s/" || exit 2
  check() { if cmp -s "$1" "$2"; then echo "MATCH $3"; else echo "DIFFERS $3"; diff "$1" "$2" | head -20; rc=1; fi; }
  # first implementation: near-tie conditions and side conditions at the right end of each b segment
  (cd "$s/impl-1" && while read -r g c0 c1 b; do
     echo "=== segment $g c=[$c0,$c1] b=$b"
     python3 check/tie_iv.py "$c0" "$c1" "$b" 33/32 < /dev/null
     python3 check/sidecond.py "$c1" "$b" 5/16 19 33/32 1/8 4 1/4,1/2 25/16 < /dev/null
   done > "$s/tie_side.new") <<'EOF'
G 139/400 7/20 23/32
H 7/20 9/25 47/64
I 9/25 37/100 3/4
J1 37/100 299/800 3/4
J2 299/800 3/8 49/64
EOF
  check "$PKG/impl-1/out/tie_side.out" "$s/tie_side.new" "impl-1/out/tie_side.out (check/tie_iv.py, check/sidecond.py)"
  # second implementation: side conditions, then the exact check of the nu_o pieces (last 6 lines are archived)
  (cd "$s/impl-2" && python3 side/sidecond16.py > "$s/sidecond16.new")
  check "$PKG/impl-2/side/sidecond16.out" "$s/sidecond16.new" "impl-2/side/sidecond16.out (python3 side/sidecond16.py)"
  (cd "$s/impl-2" && python3 side/cover.py | tail -n 6 > "$s/cover.new")
  check "$PKG/impl-2/side/cover.out" "$s/cover.new" "impl-2/side/cover.out (python3 side/cover.py | tail -n 6)"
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
