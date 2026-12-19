# Twenty-first-order loss in the fixed Pell model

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
P20(eta) + (616176452095844629867/1152921504606846976) eta^21 + O(eta^22).
```

The R610 proofs and R611 independent reviews give a uniform lower
remainder and a matching positive-score witness of length `O(eta^-1)`
with phase miss `O(eta^11)`. The first positive coefficient gap is
`3/2^42`. The positive coefficient excludes the exact twentieth-order
budget for sufficiently small positive `eta`. The fixed-retention global
crossing, finite attainment and exact fixed-retention switches remain open.
Book validation uses hosted CI.

## Replay

Verify the distribution ZIP and its extracted members with the accompanying
`SHA256SUMS` from the extraction directory, placing the ZIP alongside the
extracted files. Run with CPython 3.11.2, SymPy 1.14.0 and mpmath 1.3.0.
Supply `--dependency-dir` when the two packages live in a separate directory.

```sh
python3 -B ch39-folded-pell-native-phase/twenty-first-order/replay.py \
  'degree 21 receipts' --replay-predecessor
```

The optional `--lower-python /path/to/python3.13` reproduces the engine
version field byte for byte when the interpreter is CPython 3.13.18.
On CPython 3.11.2 the two R611 lower-review receipts use exact JSON
comparison with their Python version fields aligned. Stderr, exit codes
and all other captured inputs compare byte for byte. Native Git reads
in that review are served from its captured pin, commit object and
source snapshots.

The four files in `twenty-first-order/` form the C21 archive contribution.
The 14 companion members are byte-for-byte copies from the R612 C20
distribution with SHA-256
`99377cfdde8a9e3efe955d313fdd067feeb3a15730358b4e6093a97faa4a2a23`.
The replay checks both original inventories, the R612 polynomial and
phase, and all four C21 worker receipts. It runs the original R610 lower
and physical checkers and the R611 lower, address, phase jet and slot
checkers. It also reproduces the original R611 preservation exit 1 and
its repaired exit 0, and checks the repaired manifest and all 91 source
copies. The C20 archive retains its four historical failures and their
successful followups. With `--replay-predecessor`, the replay also
reruns the C20 and C19 checkers and compares the original R612 summary
and streams.
