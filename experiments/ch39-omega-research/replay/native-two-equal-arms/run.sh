#!/bin/sh
# Replay of the certificates described in README.md (four-point radial graph, two equal arms).
#
#   sh run.sh quick      a few minutes on one core: exact model and chart identities, Proposition F and the
#                        three feasible points with max|L_k| > 1/4, four certificate pieces (the three chart
#                        pieces each from an empty cell cache) compared with the recorded lines, two mutation
#                        controls that must fail, and the coverage check of the recorded results.
#   sh run.sh full OUT   the same model checks and points, then every certificate piece from an empty cell
#                        cache, one after the other on one core (README section 8: about 7-8 hours on the machine
#                        of the recorded runs).  The RESULT lines are written to OUT (which must not exist yet)
#                        and the coverage check reads OUT.
#
# Work files (model pickles, cell caches, logs) go to build/<mode>/ next to this script; that directory is
# deleted and recreated at every start.  The last line is "RESULT: as stated" on success; every failed check
# stops the script with a non-zero exit status.  Needs python3 with python-flint, sympy, numpy and scipy
# (README section 8).
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
MODE=${1:-}
case $MODE in
  quick) ;;
  full)
    [ $# -ge 2 ] || { echo "usage: sh run.sh full OUT" >&2; exit 2; }
    case $2 in /*) OUT=$2 ;; *) OUT=$(pwd)/$2 ;; esac
    [ ! -e "$OUT" ] || { echo "OUT already exists: $2" >&2; exit 2; } ;;
  *) echo "usage: sh run.sh quick | sh run.sh full OUT" >&2; exit 2 ;;
esac
WORK=$HERE/build/$MODE
rm -rf "$WORK"
mkdir -p "$WORK"
cp "$HERE"/src/*.py "$WORK"/
cd "$WORK"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
T0=$(date +%s)
fail() { echo "FAILED: $* (logs in build/$MODE/)" >&2; exit 1; }
# run NAME LOG CMD...: run CMD (stdin from /dev/null) with its output in LOG; stop on a non-zero exit status
run() {
  _n=$1; _l=$2; shift 2; _t=$(date +%s)
  "$@" > "$_l" 2>&1 < /dev/null || fail "$_n: exit status $?"
  echo "ok    $_n ($(( $(date +%s) - _t )) s)"
}
# need LOG PATTERN WHAT: LOG must contain a line matching PATTERN
need() { grep -q -- "$2" "$1" || fail "$3: '$2' not found in $1"; }
sha16() { python3 -c "import hashlib,sys; print(hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest()[:16])" "$1"; }
echo "run.sh $MODE: work directory build/$MODE/"

# 1. exact model and chart identities (README sections 2 and 3.4)
run "model and exact checks (gmodel.py)" gmodel.log python3 gmodel.py
need gmodel.log '^model checks: counts, total, constant arms, rank 7, CK rows: ok' "model"
for c in S1 S2 S1q S2q; do
  run "chart $c: exact division (desing.py $c)" desing_$c.log python3 desing.py $c
  run "chart $c: identities at 25 rational points (check_desing.py $c)" check_$c.log python3 check_desing.py $c
  need check_$c.log "^check_desing $c: 125 identities" "chart $c"
done
echo "info  sha256 prefixes: gmodel.pkl $(sha16 gmodel.pkl), desing_S1.pkl $(sha16 desing_S1.pkl), desing_S2.pkl $(sha16 desing_S2.pkl)"
echo "      (recorded runs: bd08c9a93ecf014f, 0b9f94ddc997ba42, 050f694e3ca7b329; README section 9)"

# 2. Proposition F and the three feasible points with max|L_k| > 1/4 (README sections 4.7 and 6.3)
run "Proposition F point (feaspt_cert.py)" propF.log python3 feaspt_cert.py 341/100 341/100 743/250 2227/5000 1 4341/5000
need propF.log '^feasible (all 9 cone inequalities certified): True' "Proposition F"
need propF.log '^q > q_tri certified: True' "Proposition F"
n=0
for pt in "29854797/10000000 17843695/10000000 17843695/10000000 799385/10000000 2156305/10000000 2156305/10000000" \
          "304/125 9/4 9/4 363/2000 1907/10000 1907/10000" \
          "2921/1250 2921/1250 2921/1250 1897/10000 1897/10000 1897/10000"; do
  n=$((n+1))
  # shellcheck disable=SC2086
  run "point P$n, feasible with max|L_k| > 1/4 (Lpoint_cert.py)" P$n.log python3 Lpoint_cert.py $pt
  need P$n.log '^feasible, all 9 cone inequalities strict: True' "point P$n"
  need P$n.log '^max_k|L_k| > 1/4 certified for k = \[[1-5]' "point P$n"
done

if [ "$MODE" = full ]; then
  # 3f. every piece from one empty cell cache, sequentially (README sections 6 and 8)
  XS="5/4:3/2 3/2:7/4 7/4:2 2:9/4 9/4:5/2 5/2:11/4 11/4:3 3:13/4 13/4:7/2 7/2:15/4"
  VS="0:1/16 1/16:1/8 1/8:1/4 1/4:1/2 1/2:4/5"
  {
    echo "S2q 0 3/8 0 1 0 1/4 0 1 --nofeas"
    echo "S1q 0 8/11 0 1/4 0 1 0 1 --nofeas"
    for xs in $XS; do
      echo "S2 0 11/4 0 1 ${xs%:*} ${xs#*:} 0 1"
      for vs in $VS; do echo "S1 ${vs%:*} ${vs#*:} ${xs%:*} ${xs#*:} 0 1 0 1"; done
    done
  } > pieces.txt
  NP=$(wc -l < pieces.txt); i=0
  while read -r p; do
    i=$((i+1)); _t=$(date +%s)
    # shellcheck disable=SC2086
    python3 cert_mid3.py $p --prog "progress_$i.txt" > "piece_$i.log" 2>&1 < /dev/null || fail "piece $i ($p): exit status $?"
    grep '^RESULT ' "piece_$i.log" >> "$OUT" || fail "piece $i ($p): no RESULT line"
    echo "piece $i/$NP  $p  $(grep -o 'ok=[A-Za-z]*' "piece_$i.log" | head -n 1)  $(( $(date +%s) - _t )) s"
  done < pieces.txt
  for s in "15 4 4 1" "4 1 17 4" "17 4 9 2"; do
    set -- $s
    run "outer slice x2 in [$1/$2,$3/$4] (cert_outer2.py)" "outer_$1_$2.log" python3 cert_outer2.py $s "progress_outer_$1_$2.txt"
    grep '^RESULT ' "outer_$1_$2.log" >> "$OUT" || fail "outer slice $s: no RESULT line"
  done
  for s in "1 2" "2 11"; do
    set -- $s
    run "far region x3 in [$1,$2] (cert_far.py)" "far_$1.log" python3 cert_far.py $s
    grep '^RESULT ' "far_$1.log" >> "$OUT" || fail "far region $s: no RESULT line"
  done
  python3 checkcover.py "$OUT" > checkcover.log 2>&1 || true
  cat checkcover.log
  need checkcover.log '^ALL COVERED$' "coverage of OUT"
  echo "total $(( $(date +%s) - T0 )) s"
  echo "RESULT: as stated"
  exit 0
fi

# 3q. four pieces, the three chart pieces each from its own empty cell cache, then the comparison with the
#     recorded lines (README section 8)
run "Theorem D piece S2, x in [5/4,3/2] (cert_mid3.py)" mid_s2.log \
    env CELLS_FILE=cells_s2.txt python3 cert_mid3.py S2 0 11/4 0 1 5/4 3/2 0 1
need mid_s2.log '^RESULT mid3 S2 .* ok=True ' "Theorem D piece S2"
run "Theorem D piece S1, v in [1/16,1/8], x in [5/2,11/4] (cert_mid3.py)" mid_s1.log \
    env CELLS_FILE=cells_s1.txt python3 cert_mid3.py S1 1/16 1/8 5/2 11/4 0 1 0 1
need mid_s1.log '^RESULT mid3 S1 .* ok=True ' "Theorem D piece S1"
run "Lemma 6 piece S2q, without feasibility (cert_mid3.py --nofeas)" short.log \
    env CELLS_FILE=cells_short.txt python3 cert_mid3.py S2q 0 3/8 0 1 0 1/4 0 1 --nofeas
need short.log "^RESULT mid3 S2q .* ok=True .*'I_K': 0, 'I_LP': 0," "Lemma 6 piece"
run "Lemma 7 piece, x2 >= 9/2 and x3 in [2,11] (cert_far.py)" far.log python3 cert_far.py 2 11
need far.log '^RESULT far .* ok=True ' "far piece"
cat mid_s2.log mid_s1.log short.log far.log > new.out
if python3 cmpresult.py new.out "$HERE/recorded/sym98_v3.out" "$HERE/recorded/new_runs.out" > cmp.log 2>&1; then
  echo "ok    comparison with the recorded lines: all counts agree (cmp.log)"
else
  cat cmp.log
  echo "NOTE  some counts differ from the recorded lines (README section 9); the certificates above passed"
fi

# 4. mutation controls on the S2 piece above (they reuse its cell cache): a wrong sign of rho0 must make the
#    certificate fail
for m in rhoB rhoA; do
  run "mutation --mut $m on S2, x in [5/4,3/2] (must end in FAIL)" mut_$m.log \
      env CELLS_FILE=cells_s2.txt python3 cert_mid3.py S2 0 11/4 0 1 5/4 3/2 0 1 --mut $m
  need mut_$m.log '^FAIL ' "mutation $m"
  need mut_$m.log '^RESULT mid3 S2 .* ok=False ' "mutation $m"
done

# 5. coverage check of the recorded results (README section 6)
python3 checkcover.py "$HERE/recorded/sym98_v3.out" "$HERE/recorded/new_runs.out" "$HERE/recorded/outer_earlier.out" > checkcover.log 2>&1 || true
cat checkcover.log
need checkcover.log '^ALL COVERED$' "coverage of the recorded results"
echo "total $(( $(date +%s) - T0 )) s"
echo "RESULT: as stated"
