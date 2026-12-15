# Twenty-second-order loss in the fixed Pell model

Let `eta = 1 - c` tend to zero through positive values, with retention
`c` shared by every row of each finite word. The model fixes the seed
`vv^T/10` with `v = (2,1,1,-2)^T`, the matrix-unit reader
`B = E02 + E21 + E20 - E12`, and the 64 native gates at
`33b070763fe518b562f133e8d4abe9b2ea54f734`. Each row conjugates by its
gate, dephases in the lab basis, then squares and normalizes by trace.

For score `S = tr(B rho)`, the infima of `1 - S/(2 sqrt(2))` and
`1 - |S|/(2 sqrt(2))` over all finite addressed words, including the
empty word, both have expansion

```text
P21(eta) + (4414406098033311665169/4611686018427387904) eta^22 + O(eta^23).
```

R612 proves a lower bound with a uniform remainder over all word lengths.
R613 independently recomputes the lower bound and constructs a
positive-score family of length below `31/eta` with phase miss
`O(eta^12)` from the corrected target `Y11`. The first positive
degree-22 suffix gap is `3/2^44`. The degree-23 coefficient
`15846115126994045688679/9223372036854775808` belongs to this
constructed family. The degree-23 infimum coefficient, fixed-retention
global crossing, finite attainment and exact fixed-retention switches
remain open. Book validation uses hosted CI.

## Contents and replay

The four files in `twenty-second-order/` form the archive contribution.
The other 18 members reproduce the R614 C21 distribution member for
member. Its original ZIP has SHA-256
`8d57629f2df5f2f1af7e6a37e5b82392c69a6c3e09d0c41ed3d571f0d0adea94`.
The proof, independent review and matching witness proof are in
`originals.zip`, with their source paths and hashes in `inputs.json`.
The originals include the two failed R612 lower runs, the R613 matching
upper run that failed during JSON serialization, and all four successful
runs. Their frozen inputs, recorded commands, stdout, stderr and exit
files retain their original bytes.

Verify the ZIP and its extracted members with the accompanying
`SHA256SUMS` from the extraction directory, with the ZIP alongside the
extracted files. Use CPython 3.11.2 as the main interpreter, CPython
3.13.18 for the R612 lower and R613 upper runs, SymPy 1.14.0 and mpmath
1.3.0. Supply `--dependency-dir` if the Python packages live in a
separate directory.

```sh
python3 -B ch39-folded-pell-native-phase/twenty-second-order/replay.py \
  'degree 22 receipts' --python313 /path/to/python3.13 --replay-predecessor
```

Replay compares fresh stdout and exit byte for byte. It compares fresh
stderr after translating the script and standard-library path prefixes
in traceback frames. The comparison leaves both sets of stream files
intact. Replay checks the pinned R614 summary, the inherited polynomial,
the corrected target, the suffix rankings, the independent loss jets
and the native attachment. The `--replay-predecessor` flag also reruns
C21 and the inherited C20 and C19 checks.

The shipped C21 launcher is pinned to its corrected bytes at experiment commit `37543e06bd08a2d289cbd2cc988e1b587913f153`. Its replay produces the same historical C21 summary and terminal streams. The input manifest retains the original R614 distribution digests.
