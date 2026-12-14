# Book #8453 · Depth-101 native Pell exclusion

At the full accepted tail crossing `τ`, every physical root-0 native word of depth 101 ending at tag 10 has `H_w(τ) ≤ 196/25` under the assumptions below. The finite-100 replay counts zero physical tag-4 joins at depth 101 before and after the signed cut.

## Replay

Use Python 3.11 and a GNU C++20 compiler with signed 128-bit integers and UBSan. Run from the experiments repository root. Generate the #3794 and #3795 reports, or supply previously generated reports with the SHA-256 values in [provenance.json](provenance.json).

~~~sh
set -eu
replay=experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint
python3 -EBS "$replay/tight_gap.py" > tight-gap-report.json
python3 -EBS "$replay/finite-100/replay.py" tight-gap-report.json > finite-100-report.json
python3 -EBS "$replay/depth-101/replay.py" tight-gap-report.json finite-100-report.json > depth-101-report.json
~~~

The depth-101 replay checks the two reports against each other and uses the existing signed budget, interval arithmetic and native language. It recomputes all 58 combined signed bounds, the two physical tag counts before and after the signed cut, 120 context multiplier intervals and 1,160 context-conditioned suffix inlets. The original scan input and output hashes are pinned. Optimized and UBSan builds must emit identical bytes. An additional 448-bit chart replay checks each original terminal word separately.

## Assumptions

- The definite-sheet seed is `wwᵀ/10` for `w = (2,1,1,-2)`. Use all 64 J.5 addresses, chronological rows 1, 2, 3 and the same retention `1−τ` throughout a word. Each step pinches, squares and normalizes the trace. The sheet-blind readout is `ZZ+ZX+XZ−XX` and the rooted chart inlet is `(R,s,t,h) = (3/4,0,0,0)`.
- The eligible squared arm `H = 4(1+R)²(1−s²)/((1+R²)(1+t)²)` is attained and the other absolute forms are bounded by 2. The transverse invariant box is `|s| ≤ 1/4`, `0 ≤ t ≤ 137/10000`, `|h| ≤ 137/10000`.
- Use the inherited unique positive terminal matching, differentiable matched comparison, and admitted fixed-strength tail realization and finite approximation, including comparator E. The full accepted tail maximum equals `196/25` at `τ`. The exact closed strength bracket and closed ratio interval `J` come from the two reports and are echoed by the replay. [Tight-gap certificate](../tight-gap.md) · [Finite certificate](../finite-100/README.md)
- The inherited signed cover and ratio localization require any strict excess in scope to end in `J` and consist of a 27-row prefix followed by one of the 29 surviving 74-row suffixes. Canonical root 0 to tag 10 is the physical orientation. Canonical root 2 to tag 10 decodes to physical root 0 to tag 4 by swapping rows 1 and 2.

## Accounting

Seven backward and forward chart sweeps enclose each necessary suffix inlet. The scan pulls their closed union back through positive gain intervals indexed by the DFA tag and the last three prefix rows. At row 13, 88,686 of 1,594,323 prefixes overlap this cover. The scan charges discarded branches by their admitted join counts and reaches row 27 with 1,045 prefixes. Each individual inlet hit triggers full suffix propagation.

The scan accounts for 221,142,327,064,623 joins. All 1,047 terminal intervals miss `J`, with 402 below and 645 above. The minimum certified gap on the `2^48` grid is `7639677/281474976710656`. The 448-bit chart enclosure stays inside the coarse interval for each of the 1,047 words and also gives a strict terminal gap.

A signed upper of zero excludes strict excess because comparator E has score at most the threshold. Touching prefix or terminal intervals count as overlaps. The equality follow-up proves `H_w(τ) < 196/25` under the same native and matched comparison hypotheses. [Equality proof and replay](equality.md)
