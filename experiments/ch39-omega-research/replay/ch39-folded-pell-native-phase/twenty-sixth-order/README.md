# Degree-26 Pell proof and replay

For the fixed Pell model, the signed and absolute finite-word loss infima both have the expansion
$$
P_{26}(\eta)+O(\eta^{27}),\qquad
P_{26}(\eta)=P_{25}(\eta)+\frac{381729128261329194155258345}{2^{75}}\eta^{26}.
$$

The model uses the seed `vv^T/10` with `v=(2,1,1,-2)^T`, reader `B=E02+E21+E20-E12`, 64 native gates at commit `33b070763fe518b562f133e8d4abe9b2ea54f734`, and common retention `1-eta` at every row. Each row conjugates, dephases in the lab basis, squares, and normalizes by trace. The losses are `1-S/(2 sqrt(2))` and `1-|S|/(2 sqrt(2))`.

The lower bound has a common remainder for both losses at every finite length, including the empty word. The upper bound uses a family of positive native words of length below `31/eta` for every sufficiently small positive real `eta`. Each of the four minimizing 25-row endings admits such a family through its listed attachment. The exact gaps at eligible endings are `0, 3/2^52, 4093/2^48, 65491/2^52`, with multiplicities `4, 2, 4, 2`. The older C25 attachment `[0]^3[8]^20[1,37]` has gap `4093/2^48`. Adding one address 8 gives the first C26 minimizing attachment.

## Eighth-bank phase

The seventh bank leaves an `O(eta^13)` one-sided deficit. The adjacent swap of seventh-bank tiles supplies an eighth stage with `0 <= Y13-y_end <= 6*c8*D8*eta^14`, for a sufficiently large fixed `D8` and sufficiently small `eta>0`. The uniform proof uses analytic transport and packing across the actual integer carries. Finite count and switch probes check the arithmetic. The combined numerical smallness cutoff is existential.

The critical matched phase is `Y13+O(eta^14)`. A bounded miss `a*eta^13` adds `a^2/8` to the degree-26 loss coefficient. Both signed probes `a=-1,1` give `1/8` on all twelve eligible endings. At a minimizing ending and compatible reader, an `O(eta^(27/2))` phase miss is exactly the tolerance for the `O(eta^27)` loss expansion. The eighth bank makes its pure phase cost `O(eta^28)`. The physical equal-phase transfer on the last 25 rows is bounded at order 27. Fixed-retention global crossing, finite attainment, and exact switches remain open.

## Replay

Run from the replay registry with CPython 3.11.2 and assertions enabled. Use the existing C25 dependency directory containing the pinned SymPy 1.14.0 and mpmath 1.3.0 source files.

```sh
python3 -B ch39-folded-pell-native-phase/twenty-sixth-order/replay.py \
  'degree 26 receipts' --dependency-dir /path/to/replay-dependencies
```

The launcher checks the hashes of all 1,648 pinned dependency source files. The exact predecessor summary and receipt come from the original C25 distribution. The archived polynomial and suffix comparison also match the released C25 replay.

| Evidence | Path in the replay output's originals directory |
| --- | --- |
| All-length lower proof | r620/c26-lower/PROOF.md |
| Eighth-bank upper proof | r620/c26-upper/PROOF.md |
| Independent lower review | r621/c26-lower-independent/REVIEW.md |
| Independent native upper review | r621/c26-upper-independent/REVIEW.md |
| Exact C25 summary and receipt | predecessor/c25/ |

The replay compares the producer and independent streams. It retains the original and fresh receipts for two preliminary failures. The degree-26 summary is written to the requested output directory.
