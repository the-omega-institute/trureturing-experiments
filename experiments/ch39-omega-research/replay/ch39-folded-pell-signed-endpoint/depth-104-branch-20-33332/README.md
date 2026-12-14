# Book #8453 · Depth 104, branch 20, prefix `33332`

At the R529 fixed-strength Pell crossing, the squared score satisfies `H ≤ 196/25` for all **206,389,248** words in zero-based branch 20, group 241. Their chronological form is `33332 u s`, where `u` has 19 rows on `123` and exactly seven threes. The fixed suffix `s` is

```text
21111111113231132231132231132231132232311322311322311322311322311321321321231231
```

The model uses physical root 0, the sheet `wwᵀ/10` with `w=(2,1,1,-2)`, all 64 native addresses, and the fixed readout `ZZ+ZX+XZ−XX` after pinching and trace-normalized squaring. Retention is `1−τ` within each word. The last 74 rows send all eight reachable depth-30 states to physical tag 4. The proof uses the inherited implication that strict excess forces the terminal ratio into the closed interval `J`. The receipt records the closed strength bracket, exact `J`, and the outward R533 enclosure of `J`. [Exact receipt](evidence/receipt.json)

## Disjoint accounting

The inherited R534 ratio gate owns 4,075,867 words. The closed row-18 midpoint `333321111111111111` has four threes and would require seven more in six rows, so it owns zero words. An exclusion at row `d` with `b` threes has multiplicity `M(24−d,11−b)`, where `M(n,k)=2^(n−k) binom(n,k)` for `0 ≤ k ≤ n` and zero otherwise. Weighting the surviving row-18 histogram by `M(6,11−b)` leaves 202,313,381 residual words.

| First exclusion of a residual word | Words |
| --- | ---: |
| Backward cover through row 18 | 54,869,493 |
| Backward cover after row 18 | 147,342,646 |
| Branch inlet | 0 |
| Fixed suffix | 101,242 |
| Terminal comparison | 0 |
| **Total** | **202,313,381** |

From the entire closed strength bracket, the landed supplier regenerates the 27 suffix paths. The backward cover uses positive contextual gains and outward interval arithmetic at scale `2^48`, as in group 242. Every trajectory with terminal ratio in `J` stays in its cover. The no-hull audit checks the first rejections independently of cover-hull clipping. All fixed-suffix failures are strict ratio separations before rows 26 through 32, with counts `86129, 12681, 2031, 332, 59, 8, 2`. The two archived branch-18 controls exercise the separate terminal score calculation at scale `2^448`. Both are strictly separated from `J` and below the threshold. [Landed interval argument](../depth-104-branch-20-33333/README.md) · [Terminal record](evidence/terminal.json)

The equal-length prefixes `33332` and `33333` give disjoint groups. Reversing and sorting all 7,068 ledger suffixes shows that no two are comparable by suffix inclusion. Together with group 242 as landed in #3816 at `056f6100ffcb33c921b6ca8aaf58a55e7a1c6532`, group 241 leaves **19,469,380,399** words in branch 20 and **705,411,125,578,625** in the pending R534 ledger. [Group 242 exact reference](../depth-104-branch-20-33333/reference.json)

## Reproduce

From the Experiments repository root, run the verifier with Python 3.11 or later.

```sh
cell=experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint/depth-104-branch-20-33332
python3 -IB "$cell/replay.py" > group241-receipt.json
cmp group241-receipt.json "$cell/evidence/receipt.json"
```

The verifier reads the original group-241 traces and the compressed #3794 gap and #3795 finite reports in the evidence directory. It checks the SHA-256 of each decompressed report against the landed supplier's pins, regenerates the scanner inputs, and checks the exact partition and terminal controls. It verifies the hashes of the two group-241 C++ translations by deriving them from the shared scanner and the landed group-242 audit. With GNU C++20 and UBSan, `--rerun-scanner` also reproduces and compares the three group-241 traces. Use `--base` to supply a separate Experiments source tree at #3816.
