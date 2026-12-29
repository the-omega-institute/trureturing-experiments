# Excluding the doubled replay period at lag 716

The prescribed fractions are $2(14\min(j,1)+2\min(j,7))/729$ at lags $0$ through $716$. A realizing binary word of length $1458$ would fold to mass $58$ with correlation four at circular distances $13$ through $364$ and ordered near-pair total $548$. The mathematical reduction and the case of window mass at most seven are given in the Books appendix on exact rational replay periods. This directory supplies the integer searches and the records for the other cases.

## Check the retained enumeration

From this directory, build the coverage verifier with Rust 1.95 or later. Its input is the included `records.tar.gz`, which contains the case records and the ordered pair list. `ranges.tsv` lists the disjoint coverage of masses nine through eleven. A `prefix` row ends just before its first residual, a `scan` row includes both endpoints, a `route` row includes the enclosed individual branches, and an `anchor` row supplies a lower cap and every required attained higher mass.

```sh
sources=$PWD
scratch=$(mktemp -d)
mkdir "$scratch/records" "$scratch/bin"
tar -xzf records.tar.gz -C "$scratch/records"
rustc --edition=2021 -O -C overflow-checks=yes run-mass8-range-cover.rs \
  -o "$scratch/bin/run-mass8-range-cover"
"$scratch/bin/run-mass8-range-cover" --verify-records "$scratch/records"
```

The checker reconstructs the ternary reversal order and verifies all recorded range endpoints and split anchors. It matches the 152 outliers of the 48,410-pair calculation to their two refinement lists. It also checks the recorded high-mass residual counts and bounds. The expected coverage is 25,743, 40,682, 53,955 and 58,327 representatives at masses eight through eleven. The coverage run checks archived outputs. The search programs below recompute the quantitative bounds.

## Recompute the tight cases

```sh
for unit in paired-lift verify-separated-window-caps attained-seven-cover \
    check-mass-nine-attained-eight high-mass-lift two-window-delta two-window-two-spans
 do
  rustc --edition=2021 -O -C overflow-checks=yes -A dead_code \
    "$sources/$unit.rs" -o "$scratch/bin/$unit" || exit
done

"$scratch/bin/paired-lift" > "$scratch/liftable-pairs.txt"
cmp "$scratch/liftable-pairs.txt" "$scratch/records/liftable-pairs.txt"
"$scratch/bin/verify-separated-window-caps"

"$scratch/bin/attained-seven-cover" 7695,0 --refine 731,0 877,0 1453,0 \
  > "$scratch/anchor-24146-far7-refinement.txt"
cmp "$scratch/anchor-24146-far7-refinement.txt" \
  "$scratch/records/anchor-24146-far7-refinement.txt"
"$scratch/bin/attained-seven-cover" 6207,0
"$scratch/bin/check-mass-nine-attained-eight"

for mass in 12 13 14 15 16; do
  "$scratch/bin/high-mass-lift" "$scratch/records/mass-$mass.txt"
done
```

The paired-lift program reproduces 79,984 folded-compatible pairs and 48,410 liftable pairs. The separated caps test finds zero compatible nine-nine or eleven-eight pairs. The refinement at representative 24,146 checks the three survivors of the preserved 6,257-branch scan. Its long-gap bounds are 543, 543 and 541, and its short-gap bounds are all 547. The full check at representative 23,788 covers 1,363 second windows with bound 547. The three mass-nine attained-eight replays and each high-mass refinement also finish below 548.

For the two-anchor branches, `third-window.txt` contains the baseline far-window analysis for all pairs, `third-window-exact.txt` refines the single intervals, and `third-window-final.txt` also budgets the double intervals. Re-evaluate the changed rows with the same pair indices.

```sh
records=$scratch/records
"$scratch/bin/two-window-delta" \
  "$records/third-window-exact.txt" "$records/third-window.txt" 1 48410
"$scratch/bin/two-window-two-spans" \
  "$records/third-window-final.txt" "$records/third-window-exact.txt" 1 48410
```

## Search individual ranges

The full scans are much more expensive than checking coverage or replaying a residual. For a new run, work from the executable directory, with fresh output paths. The first argument of the range driver is a one-based inclusive index. A scan using earlier-representative reductions assumes the entire preceding prefix has already been excluded. An individual range check can emit a first residual, which must be resolved before continuing past it.

```sh
for unit in anchor-first attained-eight; do
  rustc --edition=2021 -O -C overflow-checks=yes -A dead_code \
    "$sources/$unit.rs" -o "$scratch/bin/$unit" || exit
done
cd "$scratch/bin"
WAIST716_CANONICAL_SUPPORT=1 WAIST716_RELAXED_END=1 \
  ./run-mass8-range-cover 9148 11000 anchor-first 9 attained-seven-cover
```

For maximum mass eight, the analogous split driver takes `--split-eight FIRST LAST`. It checks far cap six and the attained-seven cases, using the separated mass-eight pair exclusion. The original residual records at 23,788 and 24,146 remain in the archive alongside the replacements. The combined verifier uses the completed scan for 23,788 and the original 6,257-branch scan plus the exact three-row refinement for 24,146.
