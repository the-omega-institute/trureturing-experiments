# Degree-25 Pell proof and replay

The R618 proofs and independent R619 reviews give the expansion of the signed and absolute finite-word infima as `eta = 1 - c` tends to zero from above.

```text
P25(eta) = P24(eta) + (6602135370126709463648755/2^70) eta^25
infimum loss = P25(eta) + O(eta^26)
```

The model uses the seed `vv^T/10` with `v = (2,1,1,-2)^T`, the reader `B = E02 + E21 + E20 - E12`, the 64 native gates at `33b070763fe518b562f133e8d4abe9b2ea54f734`, and common retention `c` in every row. Each row conjugates, dephases in the lab basis, squares, and normalizes by trace. The losses are `1 - S/(2 sqrt(2))` and `1 - |S|/(2 sqrt(2))`.

The independent lower review supplies a common one-sided remainder constant `9*3^24` for both losses and every finite length, including the empty word. It verifies all twelve eligible 24-row suffixes, four minimizing suffixes, and gaps `0, 3/2^50, 2557/2^46, 40915/2^50`. The independent native upper review supplies a positive word of length below `31/eta` for every sufficiently small real `eta > 0`, including simultaneous count changes. One minimizing attachment is `[0]^3[8]^20[1,37]`, with `+B` pullback and final rows `001010101010101010101021`. The seventh bank approaches `Y12` with phase error `O(eta^13)`, and the equal-terminal-phase transfer uses `18*3^24`. The upper review gives an explicit remainder constant subject to the inherited bracket and placement smallness conditions, whose combined numerical cutoff remains uninstantiated.

The R618 expanded upper count replay covers twelve attachments at `eta = 1/6327518887936 = 136^-6`. The R619 simultaneous-floor replay covers the four minimizing attachments at that value and one rational probe on each side. The uniform real-parameter conclusion uses the review's analytic bracket, transport and packing estimates. The fixed-retention global crossing, finite attainment at that crossing, and exact fixed-retention switches remain open.

## Distribution and replay

The registered chapter replay ZIP contains the experiment and its predecessors. The original R618 C24 distribution ZIP had SHA-256 11f28f78c01df2a7ef5b842888d8c21d0f86ce490bab45fcb28436d37e9bada0. The checker compares all 31 archived member hashes against the installed predecessor. It verifies the ten recorded updates from the released C21–C24 launchers, input indexes and guides against the pinned C24 merge. This experiment's originals.zip carries 409 files, including both producer proofs, both independent reviews, their original streams and exits, and the earlier draft receipt. The index records every archive member by size and SHA-256.

Extract the chapter replay ZIP in a fresh directory. Use CPython 3.11.2 with assertions enabled and a directory containing SymPy 1.14.0 and mpmath 1.3.0 for the independent upper jet checks.

```sh
python3 -B ch39-folded-pell-native-phase/twenty-fifth-order/replay.py \
  'degree 25 receipts' --dependency-dir /path/to/dependencies
```

Add the option below with CPython 3.13.18 to replay the complete predecessor chain.

```sh
--python313 /path/to/python3.13
```

The replay verifies the C24 predecessor, the C25 producer runs and eleven independent C25 runs. Five recorded failures retain both original and fresh streams and exit codes. Their comparisons normalize only the relocated traceback paths. Successful streams are compared byte for byte.

| Evidence | Path in the replay output's originals directory |
| --- | --- |
| All-length lower proof | `c25-lower/PROOF.md` |
| Seventh-bank upper proof | `c25-seventh-bank-upper/PROOF.md` |
| Independent lower review | `independent/lower/REVIEW.md` |
| Independent upper review and constants | `independent/native-upper/REVIEW.md`, `independent/native-upper/REMAINDER.md` |
| Earlier draft manifest and replay receipt | `r620/distribution/SHA256SUMS`, `r620/verification-final/replay/` |
