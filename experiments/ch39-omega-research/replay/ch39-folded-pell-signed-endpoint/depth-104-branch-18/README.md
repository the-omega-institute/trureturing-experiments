# Book #8453 · Exact depth-104 replay of branch 18

At the R529 fixed-strength crossing, no word in zero-based R533 branch 18 attains strict squared-score excess over `196/25`. This replay covers physical root 0 to terminal tag 4. The branch consists of 23 free rows, with exactly 11 occurrences of row 3, followed by a fixed 81-row suffix. The full certificate covers all 243 groups indexed by the first five rows.

The definite sheet is `wwᵀ/10` for `w=(2,1,1,-2)`. The model uses all 64 native J.5 addresses, chronological rows 1, 2 and 3, fixed retention `1−τ`, pinching, trace-normalized squaring, and the sheet-blind `ZZ+ZX+XZ−XX` readout. The chart starts at `(R,k,t,h)=(3/4,0,0,0)` and uses `0 ≤ k ≤ 1/16`, `0 ≤ t ≤ 137/10000`, and `|h| ≤ 137/10000`. The exclusion inherits the R529 localization of strict excess to the closed terminal ratio interval `J`, the signed comparison, the admitted fixed-strength all-tag tails and finite approximation, and the positive matched trajectories. Exact brackets for τ, `J`, and the outward R533 target are printed in the replay receipt.

| Disposition | Words |
| --- | ---: |
| Original size of branch 18 | 5,538,111,488 |
| Inherited R534 ratio exclusions | 93,791,790 |
| Inherited R534 completed midpoint cells | 0 |
| R534 residual owned by branch 18 | **5,444,319,698** |
| Backward ratio union through row 18 | 2,579,358,216 |
| Backward ratio union after row 18 | 2,862,404,433 |
| Four-coordinate fixed-suffix cuts | 2,557,047 |
| Overlaps on the `2^48` terminal grid, resolved on `2^448` | 2 |
| Unresolved in branch 18 | **0** |

The replay uses the pinned R534 contextual preimages and ledger to rebuild the inherited backward ratio union. It regenerates all seven-sweep branch-18 cuts from the shared interval chart. The four-coordinate cuts are necessary enclosures along the fixed suffix for any trajectory ending in `J`. It checks disjoint word accounting and the inherited midpoint histogram group by group. Both terminal candidates pass the coarse ratio overlap test and then fail both exact tests. For each candidate, the ratio lower bound exceeds (sup J) by more than `2089/10^16` and the score upper bound lies more than `8616/10^29` below `196/25`. The receipt records both words, the enclosures and their exact rational margins.

Further branches of depth 104 remain open.

## Reproduce

Use Python 3.11 and a GNU C++20 compiler with 128-bit integer support.
Compact mode and the full `--ubsan` mode also require UBSan.
Run from the repository root with the exact gap and finite-exclusion reports.

~~~sh
replay=experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint/depth-104-branch-18/replay.py
python3 -EBS "$replay" gap.json finite.json --trace partition.out > replay.json
python3 -EBS "$replay" gap.json finite.json --compact --trace compact-partition.out > compact.json
~~~

The compact mode runs four groups with both optimized and UBSan builds. Groups 0 and 1 exercise backward and fixed-suffix cuts, and groups 177 and 196 exercise the two terminal candidates. The replay checks all 27 matched history contexts against the R536 cut digest, rejects a one-quantum change, and checks closed-interval contact and strict separation. Pass `--ubsan` for the two-build comparison across all 243 groups.

The exact report bytes come from the landed #3794 and #3795 replays. The code calls the depth-101 signed-frontier, outward projection and separation routines. The existing 16/17 port supplies the inherited ledger, midpoint list, cut generation and the single native scanner. The package also includes the contextual preimages from the shared, pinned R534 input so each replay can build the ratio union directly. The branch-18 driver selects the half-open range `[18,19)`. Its reference digests are projections of the R536 continuation and the independent R538 review and are verified against newly generated results. [#3794](https://github.com/the-omega-institute/trureturing-experiments/pull/3794), [#3795](https://github.com/the-omega-institute/trureturing-experiments/pull/3795), [depth-101 #3797](https://github.com/the-omega-institute/trureturing-experiments/pull/3797).
