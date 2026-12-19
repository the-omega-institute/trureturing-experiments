# Degree-27 exact Pell replay

For the fixed Pell model, the signed and absolute finite-word loss infima are
$$
P_{27}(\eta)+O(\eta^{28}),\qquad
P_{27}(\eta)=P_{26}(\eta)+\frac{1373174357077153206768748539}{2^{76}}\eta^{27}.
$$

The model uses the seed `vv^T/10` with `v=(2,1,1,-2)^T`, the reader `B=E02+E21+E20-E12`, the 64 native gates at commit `33b070763fe518b562f133e8d4abe9b2ea54f734`, and common retention `1-eta`. Each row conjugates, dephases in the lab basis, squares, and normalizes by trace. The two losses are `1-S/(2 sqrt(2))` and `1-|S|/(2 sqrt(2))`.

The lower remainder is uniform over all finite words, including the empty word. For every sufficiently small positive real `eta`, the eighth-bank construction gives a positive addressed witness of length below `31/eta`. Among the twelve 26-row endings extending a minimizing C26 parent, the degree-27 gaps are `0, 3/2^54, 5117/2^50, 81875/2^54` with multiplicities `4, 2, 4, 2`. The selected attachment `[0]^3[8]^22[1,37]` has zero gap and a positive reader pullback. The first listed C26 attachment `[0]^3[8]^21[1,37]` has gap `5117/2^50`. The one-sided phase error at the selected attachment is `O(eta^14)`. Its phase cost and the physical equal-phase transfer are both `O(eta^28)`. The combined smallness cutoff is existential. Fixed-retention global crossing, finite attainment, and exact switches remain open.

## Replay

From the replay registry, run the two launchers with CPython 3.11.2 and assertions enabled. Supply the existing pinned SymPy 1.14.0 and mpmath 1.3.0 sources to the C26 launcher.

```sh
python3 -B ch39-folded-pell-native-phase/twenty-sixth-order/replay.py \
  'degree 26 receipts' --dependency-dir /path/to/replay-dependencies
python3 -B ch39-folded-pell-native-phase/twenty-seventh-order/replay.py \
  'degree 27 receipts' --c26-receipts 'degree 26 receipts'
```

The C27 launcher accepts an existing C26 result with the same pinned summary and original members. The C27 calculators use the Python standard library. The input index pins every original by content and reuses 41 byte-identical C26 members at 341 archived paths. The C27 archive supplies 76 additional distinct contents. Both replay output directories are created by their launchers.

The C27 output has the exact source documents and historical receipts under `originals/`, fresh command receipts under `runs/`, and the cross-checked values in `summary.json`. The producer proofs are `r622/c27-lower/PROOF.md` and `r622/c27-upper/PROOF.md` under `originals/`. The independent reviews are `r623/c27-lower-independent/REVIEW.md` and `r623/c27-upper-independent/REVIEW.md`.

The replay exercises twelve historical commands, including five preliminary failures. Successful streams match byte for byte. Comparisons of the expected failure stderr account for the relocated traceback paths and the interpreter and directory names in the initial missing `__main__` diagnostic. Each raw stream is preserved. The successful R622 packaging verifier remains in the archive with its invocation, streams and exit. The R623 lower checker validates that historical receipt while rerunning its three arithmetic commands.
