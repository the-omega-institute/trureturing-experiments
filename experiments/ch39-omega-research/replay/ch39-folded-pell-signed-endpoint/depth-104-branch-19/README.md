# Book #8453 · Exact depth-104 replay of branch 19

At the R529 fixed-strength crossing, zero-based R533 branch 19 has no word with strict squared-score excess over `196/25`. Its scope is physical root 0 to terminal tag 4 at depth 104. The 104 rows consist of 23 free chronological rows over `123`, exactly ten of them row 3, and this fixed 81-row suffix.

~~~text
311111111113231132231132231132231132232311322311322311322311322311321321321231231
~~~

The definite sheet is `wwᵀ/10` for `w=(2,1,1,-2)`. The model uses all 64 native addresses, fixed retention `1−τ`, pinching, trace-normalized squaring, and the sheet-blind `ZZ+ZX+XZ−XX` readout. The proof uses the R529 localization of strict excess to the closed ratio interval `J`, the inherited signed and finite reductions, and the enclosing chart domain `0 ≤ k ≤ 1/16`, `0 ≤ t ≤ 137/10000`, and `|h| ≤ 137/10000`. The exact closed strength bracket, exact `J`, and its outward R533 ratio interval are in [reference.json](reference.json). [Book #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453), [gap report replay #3794](https://github.com/the-omega-institute/trureturing-experiments/pull/3794), [finite report replay #3795](https://github.com/the-omega-institute/trureturing-experiments/pull/3795).

| Disposition | Words |
| --- | ---: |
| Gross branch size | 9,372,188,672 |
| Inherited R534 ratio exclusions | 371,122,124 |
| Inherited R534 midpoint cell | 1 |
| R534 residual newly excluded | **9,001,066,547** |
| New backward ratio exclusions through row 18 | 5,013,992,107 |
| New backward ratio exclusions after row 18 | 3,986,985,064 |
| New four-coordinate fixed-suffix exclusions | 89,376 |
| Other new dispositions, including terminal overlaps | 0 |

The shared supplier regenerates 82 matched boxes for each of 27 three-row inlet histories. Starting with the broad chart domain, seven sweeps alternate backward division by enclosing positive gains and forward intersection with enclosing chart images. A trajectory ending in the outward interval for `J` stays in every box by induction. Outward projection from scale `2^448` to scale `2^48` preserves those inclusions. The same backward argument gives the ratio cover for the free rows, using unions indexed by depth, row-3 count and three-row history. Forward propagation starts from `(R,k,t,h)=(3/4,0,0,0)`. The branch-19 tests retain closed endpoint contact. The scanner counts the compatible words below the first rejecting node, so the new dispositions are disjoint.

All 243 five-row group histograms agree with the landed branch-18 trace. An inherited midpoint histogram bin with `b` occurrences of row 3 contributes `M(5,10−b)` continuations per prefix, where `M(n,k)=2^(n−k) binom(n,k)` for `0 ≤ k ≤ n` and zero otherwise. This gives an independent total for each group's residual before applying the sharper cuts. The single compatible inherited completed midpoint is in group 242 and is charged to the inherited cell. The branch-19 suffix is incomparable by suffix inclusion with every other ledger suffix, which establishes disjoint ownership. Reweighting the full midpoint histogram over subsequent ledger entries leaves 705,411,545,904,169 words in the R534 residual for branch IDs `[20,7068)`. [Shared replay #3802](https://github.com/the-omega-institute/trureturing-experiments/pull/3802), [landed branch-18 replay #3803](https://github.com/the-omega-institute/trureturing-experiments/pull/3803).

## Reproduce

Use Python 3.11 and GNU C++20 with 128-bit integers. Compact mode also requires UBSan. From the repository root, with the exact report bytes from [Experiments #3794](https://github.com/the-omega-institute/trureturing-experiments/pull/3794) and [Experiments #3795](https://github.com/the-omega-institute/trureturing-experiments/pull/3795), regenerate the pinned full branch-18 trace and replay branch 19.

~~~sh
set -eu
signed=experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint
python3 -IB "$signed/depth-104-branch-18/replay.py" gap.json finite.json \
    --trace branch18.trace > branch18-receipt.json
python3 -IB "$signed/depth-104-branch-19/replay.py" gap.json finite.json branch18.trace \
    --trace branch19.trace > branch19-receipt.json
python3 -IB "$signed/depth-104-branch-19/replay.py" gap.json finite.json branch18.trace \
    --compact --trace branch19-compact.trace > branch19-compact-receipt.json
~~~

The original R542 reference pins the full partition to SHA-256 `f00a3777db5a14fd6ab7831df32b156696a972d7fd6d2c8eaefb75d1c3c14ea2` and the cuts to `e1d6c5197fd30f31fe84f20658ba1e51c3880d4aad19d5ceafc48ffddf3722c8`. The optimized full run covers all 243 groups. The compact run compares the optimized and UBSan output byte for byte in seven groups. Both modes end with zero overlaps in their scanned groups. Pass `--inputs DIRECTORY` to emit the inherited scanner input and regenerated cuts to an existing directory.
