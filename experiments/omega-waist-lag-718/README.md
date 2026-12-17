# Excluding the doubled replay period at lag 718

For the fixed denominator-729 mismatch profile, the fold of a putative
length-1458 binary word has mass 58, long correlations four and near total
532. These Rust programs evaluate the finite upper bounds in the Books
appendix “Exact Replay Periods for Rational Mismatch Data”.

Run from this directory with Rust 1.95 or later. The scripts use only the
standard library. The full checks can take several minutes.

```sh
scratch=$(mktemp -d)
compile() {
  rustc --edition=2021 -O -C overflow-checks=yes -C debug-assertions=yes \
    -A dead_code "$1.rs" -o "$scratch/$1"
}
for program in width11 upper-masses full-block rank-split9 mass8-pairs rank-no-two-eight two-anchor-midpoint; do
  compile "$program" || exit
done
"$scratch/width11"
"$scratch/upper-masses" 11 13 14 15 16
"$scratch/full-block" 10 12
"$scratch/rank-split9" 9
"$scratch/mass8-pairs"
"$scratch/rank-no-two-eight" 8 > "$scratch/rank-no-two-eight.txt"
"$scratch/two-anchor-midpoint" "$scratch/rank-no-two-eight.txt"
TARGET_DIR="$scratch" compile independent
"$scratch/independent"
```

The width-11 local census has greatest mass 16. The upper-mass check
excludes 11 and 13 through 16. The full-block bounds for 10 and 12 are
527 and 515. The mass-nine check has 2,311 split inputs, no survivors and
upper bound 512. The separated mass-eight check has 80 compatible pairs,
no survivors, and bounds 483 and 531 in the two gap cases.

The capped pass yields 21 residual blocks. The midpoint check yields
1,943 second-window branches, zero survivors and upper bound 531.
The independent implementation starts from the same 21 generated blocks
and uses a separate sparse search for the residual bounds.
