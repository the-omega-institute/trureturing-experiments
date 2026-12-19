# Twenty-third-order loss in the fixed Pell model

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
P22(eta) + (15846115126991367625575/9223372036854775808) eta^23 + O(eta^24).
```

R615 verifies a lower bound with a uniform remainder over every word
length and matches it with a positive-score family of length below
`31/eta`. The 23-row attachment `00010101010101010101021` ends in
the minimizing 22-row suffix `0010101010101010101021`. The first
positive suffix gap is `3/2^46`. The sixth bank reaches within
`O(eta^12)` of the corrected phase `Y11`. The fixed-retention global
crossing, finite attainment, exact fixed-retention switches, and the
degree-24 infimum coefficient remain open. Book validation uses
hosted CI.

## Contents and replay

The four files in `twenty-third-order/` form the archive contribution.
The predecessor manifest preserves the 22 historical R616 member
digests. The installed replay verifies 18 identical members and four
updated files from experiment commit `5d982496620519f8c489470961f74e0de01b8057`. The changes
cover the C21 launcher and the C22 guide, inputs and launcher. The
C22 scientific output and recorded regression results match R616.
The original R616 archive has SHA-256
`aec5db16eabe04c03cd3682659548ba4d8509c40f7d3f5ef60d28978cba01f1b`.
The new `originals.zip` contains the R615 lower and upper reviews
and all six receipts, with their frozen inputs, commands, stdin,
stdout, stderr and exit files. It also contains the original R616
checksum manifest and successful full replay receipt. `inputs.json`
lists their source paths and hashes.

To check the distributed ZIP and extracted members, place the ZIP
and its accompanying `SHA256SUMS` alongside the extracted directory
and run `sha256sum -c SHA256SUMS`. From that directory, CPython 3.11.2
with assertions enabled replays the R615 cases using the standard
library. The output directory must be fresh.

```sh
python3 -B ch39-folded-pell-native-phase/twenty-third-order/replay.py \
  'degree 23 receipts'
```

Replay matches stdin, stdout and exit byte for byte. Both historical and
fresh stderr files retain their exact bytes. The comparison for the
failed upper run translates only the script path in its three traceback
frames. The upper receipt omitted its environment, so fresh runs use
the C.UTF-8 locale, UTC and a fixed Python hash seed. Replay verifies
the inherited polynomial and suffix cut, the phase target and slope,
and the exact agreement of the matching bounds.

To rerun the pinned R616 predecessor and its inherited checks as well,
use CPython 3.13.18, SymPy 1.14.0 and mpmath 1.3.0 for the inherited
replays. Both interpreters need access to the packages. Use
`--dependency-dir` when the packages live in a separate directory.

```sh
python3 -B ch39-folded-pell-native-phase/twenty-third-order/replay.py \
  'degree 23 and predecessor receipts' --replay-predecessor \
  --python313 /path/to/python3.13
```
