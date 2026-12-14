# Exact depth 130 at the fixed-strength Pell crossing

At the full accepted fixed-strength depth-tail crossing τ, every accepted native root-0 word of exactly 130 chronological rows has squared Bell score strictly below `196/25`. The model uses the definite-sheet seed `qqᵀ/10` for `q=(2,1,1,-2)`, all 64 native J.5 addresses, chronological pinching followed by trace-normalized squaring, and fixed sheet-blind `ZZ+ZX+XZ-XX` readout. A single retention `c=1−η` applies throughout each word. The proof uses the inherited inclusive weak-hit localization, fixed-strength all-tags closure, and matched-score transfer. [R557 proof](approved/r557/PROOF.md) · [R558 independent approval](approved/r558-review.json)

After the 56-row prefix, all eight reachable cut tags are even. Across 1,856 actions, the canonical length-74 suffixes end in `132` and go to rejecting tag 14 from those cut tags. The exchanged suffixes end in `231` and go to accepting tag 4. The 58 admitted suffixes cover exactly `58 × 3^56 = 30354162715586911158383668218` rooted joins. The closed dyadic terminal window has the following numerators over `2^128`.

```text
340812054696626934419691248504601621552
340812054696626934419691248567679116636
```

| Physical terminal-ratio class | Classes | Joins |
| --- | ---: | ---: |
| Strictly above | 28,188 | 14,807,020,246,133,477,947,975,139,328 |
| Strictly below | 54,810 | 12,241,030,858,486,671,812,878,396,410 |
| Closed overlap | 1,566 | 3,306,111,610,966,761,397,530,132,480 |

Every overlapping class has 44 centers. The landed grouped-prefix solver reproduces the exact per-suffix classification and every physical overlap key and multiplicity. The landed arithmetic gives wider interval endpoints in general and encloses the original overlap intervals. The R557 ratio pass reproduces the original exact endpoints byte for byte. [Ratio receipt](approved/r557/captures/ratio130.stdout)

The archived direct and rebased log-score bounds against `E` apply on the closed `10^105` grid window. That window contains the exact weak-hit localization interval and lies strictly inside the closed dyadic window above. The largest negative upper is `−135800973864183049592/10^105`, and the 29 negative bounds remove `1653055805483380698765066240` joins from the overlap ceiling. The 29 remaining roots are checked on the full dyadic window. Their 323-node tree has 98 ternary splits, 9 strictly separated inlets, and 216 signed leaves. The signed leaves use an admitted exchanged comparison profile at the same terminal ratio and include one matched transfer error. The maximum signed upper is `−156181323209435744/10^160`, the pivot lower bound is `812898482373/10^12`, and the deepest leaf has 126 rows. The residual ceiling is zero, which excludes ties at depth 130. [Signed receipt](approved/r557/captures/signed130.stdout) · [Partition receipt](approved/r557/captures/verification.stdout)

## Replay

Place this directory under `experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint` in the experiments checkout. The parent supplies the solver from the depth-119 replay as extended through depth 126. The validated experiments commit is `16fff8b63943d28b1ff98e084b078bd20be220f3`. Standard-library Python 3.11 or newer suffices.

```sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint/depth-130/replay.py
```

To run from a detached package, pass `--source` with the path to the existing `ch39-folded-pell-signed-endpoint` directory in an experiments checkout. The entry point regenerates the native quotient, reuses the landed frontier and ratio routines, and runs the pinned R557 signed recurrence with exact outward integer division. It compares the ratio and signed standard output byte for byte and checks their empty standard error and zero exits. It compares every field of the partition receipt after accounting for the relocated absolute capture paths in memory. The original archive and both worker envelopes are preserved byte for byte. [R557 manifest](approved/r557/SHA256SUMS) · [R557 envelope](approved/r557-envelope.json)
