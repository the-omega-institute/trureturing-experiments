# Excluding the doubled replay period at lag 717

For the fixed denominator-729 mismatch fractions, a length-1458 realization
would give a fold of mass 58 with correlation four at circular distances
12–364 and ordered near-pair total 540. These programs check the finite
cases of the width-twelve bound in the Books appendix on rational mismatch
data. The argument for maximum mass at most seven is analytic.

Build with Rust 1.95 and run from the same directory as the compiled
programs. The programs use integer arithmetic and the standard library.
The largest searches can take substantially longer than the local census.

```sh
sources=$(pwd)
scratch=$(mktemp -d)
for source in "$sources"/*.rs; do
  name=$(basename "$source" .rs)
  rustc --edition=2021 -O -C overflow-checks=yes -C debug-assertions=yes \
    -A dead_code "$source" -o "$scratch/$name" || exit
done
cd "$scratch"
```

## Census and separated mass-eight windows

```sh
./width12
./paired-lift > liftable-pairs.txt
./mass8-lifted717 liftable-pairs.txt > lifted-bound.txt
./third-lift lifted-bound.txt > third-lift.txt
./signed-lift-check717 liftable-pairs.txt lifted-bound.txt third-lift.txt
./pair-interval717 third-lift.txt > pair-interval717.txt
```

The census gives highest mass 16. The signed assignment calculation checks
all 3,444 folded-compatible pairs, reproduces the 2,090 joint-lift pairs,
and gives respectively 26 and 14 of the 40 surviving pairs with zero and
one compatible mass-seven third words. The final interval test closes all
40 at bounds 520 and 539 in the two gap cases.

## All mass-eight anchors

```sh
while read -r first last; do
  ./run717-mass8-range "$first" "$last" > "mass8-route-$first-$last.txt" || exit
done <<'RANGES'
1 1723
1724 4329
4330 5000
5001 7430
7431 8500
8501 8629
8630 10000
10001 11603
11604 12000
12001 12434
12435 13876
RANGES
python3 "$sources/verify717-mass8-routes.py"
```

Run the intervals independently if desired. The verifier regenerates the
one-based reversal order, checks the reported intervals and both branches
at each individually processed anchor, and reports
`coverage=13876 missing=0 duplicated=0`. The terminal summary is
`mass8-coverage.txt`. The largest final bound for the 176 individually
processed anchors is 539. The verifier checks coverage and recorded bounds.
The Rust search evaluates those bounds.

## Mass nine

A range specified by the start and limit environment variables skips the
first start-many representatives and includes the limit. The following
separate-index list contains all eight skipped representatives.

```sh
WAIST717_ANCHOR_LIMIT=1249 ./rank717-anchor-replay 9
WAIST717_ANCHOR_START=1249 WAIST717_ANCHOR_LIMIT=10363 \
  WAIST717_SEPARATE_ANCHORS=1262,1570,3602,4721,4722,9052,9055,10363 \
  ./rank717-anchor-replay 9
WAIST717_ANCHOR_START=10363 WAIST717_ANCHOR_LIMIT=19750 ./rank717-anchor-replay 9
WAIST717_ANCHOR_START=19750 WAIST717_ANCHOR_LIMIT=20140 ./rank717-lift-before-split 9
WAIST717_ANCHOR_START=1261 WAIST717_ANCHOR_LIMIT=1262 ./rank717-anchor-lift 9
while read -r representative occupied; do
  WAIST717_ANCHOR_START=$((representative - 1)) WAIST717_ANCHOR_LIMIT=$representative \
    ./rank717-anchor-cap6 9 || exit
  ./close717-two-twelve-windows "$occupied" 0 7 || exit
  ./close717-two-twelve-windows "$occupied" 0 8 || exit
done <<'ANCHORS'
1570 511
3602 767
4721 1021
4722 1022
9052 1531
9055 1534
10363 1789
ANCHORS
```

For the ordinary cases require zero final survivors. In the seven cases
with a covering pair of shifts, require bounds below 540 for a far cap of
six and for attained masses seven and eight. Across these seven cases
there are 631 and 21 second windows, respectively, in the attained cases.
The maximum of their final bounds is 539. The reviewed historical runs
partitioned the range 10,364–19,750 into smaller intervals.

## Mass ten and higher

```sh
WAIST717_ANCHOR_LIMIT=19499 ./rank717 10 > mass10-prefix.txt
./independent-lift-cap717 mass10-prefix.txt
WAIST717_ANCHOR_START=19499 WAIST717_ANCHOR_LIMIT=22000 \
  ./rank717-anchor-bound-mass10 10
WAIST717_ANCHOR_START=22000 WAIST717_ANCHOR_LIMIT=24680 \
  ./rank717-anchor-bound-mass10 10
./rank717-capped 11 12 13 14 15 16
```

The mass-ten prefix should yield 44 distinct residual blocks. The joint
refinement checks all 44, with zero survivors and maximum 536. The next
two ranges finish with zero survivors and split-test maxima 499 and 495.
At masses 11–15 the corresponding maxima are 512, 506, 510, 533 and 533.
At mass 16 no block reaches the split test. The preceding far-cap
refinement has maximum 521.
