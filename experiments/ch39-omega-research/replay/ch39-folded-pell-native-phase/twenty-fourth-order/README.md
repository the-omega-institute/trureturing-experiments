# Twenty-fourth-order loss in the fixed Pell model

Let `eta = 1 - c` tend to zero through positive values, with retention
`c` shared by every row of a finite addressed word. The model fixes the
seed `vv^T/10` for `v = (2,1,1,-2)^T`, the matrix-unit reader
`B = E02 + E21 + E20 - E12`, and the 64 native gates at
`33b070763fe518b562f133e8d4abe9b2ea54f734`. Each row conjugates by
its gate, dephases in the lab basis, then squares and normalizes by trace.

The infima of `1 - S/(2 sqrt(2))` and `1 - |S|/(2 sqrt(2))` over
all finite words, including the empty word, both have the expansion

```text
P23(eta) + (3653751445089615902873721/1180591620717411303424) eta^24 + O(eta^25).
```

Here `P23` is the original R617 degree-23 polynomial with
`C23 = 15846115126991367625575/9223372036854775808`. The lower proof
gives a word-uniform remainder for both losses. The upper proof uses
a positive witness of length below `31/eta` for sufficiently small
positive `eta`. Its attachment `[0]^3[8]^19[1,37]` ends in
`00101010101010101010120`, one of four minimizing 23-row suffixes.
The seventh bank reaches the corrected phase `Y12` within `O(eta^13)`.
That phase miss costs `O(eta^26)` in loss, and equal-terminal-phase
mass transfer contributes `O(eta^25)`. The fixed-retention global
crossing, finite attainment and exact fixed-retention switches remain
open. Book validation uses hosted CI.

## Distribution and replay

The five files in `twenty-fourth-order/` form the contribution. The
predecessor manifest retains 26 member digests from the historical R617
degree-23 archive. The archive SHA-256 is
`e2b36935a4c1e6110fa18fd209f8c9e3ac8c9495ab645a0d6897a8c5edb36e14`.
The new `originals.zip` holds the original R617 member manifest, C23
standalone and full replay receipts, R617 reviews and all eight
historical degree-24 receipts with frozen inputs, invocations and exact
process streams. `inputs.json` records provenance and content hashes.

From the extracted experiment archive, run the following with
CPython 3.11.2 and assertions enabled. The replay verifies the pinned
input digests. Choose a fresh output directory.

```sh
python3 -B ch39-folded-pell-native-phase/twenty-fourth-order/replay.py \
  'degree 24 receipts'
```

Replay verifies 19 unchanged predecessor members and seven updated
files pinned to experiment commit `9bfc52c809364825b2a3bd08ecec1a9ec034b8e2`. It runs the
delivered C23 checker and verifies its pinned output, the original error
and exit streams, and the R617 scientific results before running
the R617 slot, lower and native upper cases. The seam audit checks common
address counts of 8, 10 and 12, fifth-order jets and signed stencil
moments. The lower checker verifies all 12 suffix extensions and checks
the transfer constant. Two additional invocations independently select
the signed and absolute loss conventions for the same positive lift
and check the exact matched series through degree 24.

The historical slot failure used a 64-pair assertion at the cutoff
where 63 fit. The native upper failure assumed one center even for
candidate traces with a center predecessor. Replay expects exit 1
for both and exit 0 for their repairs. Original and freshly captured
streams retain their exact bytes. The failed-run comparison relocates
only the script paths in the traceback frames. Fresh degree-24 checks
use C.UTF-8, UTC and a fixed Python hash seed because the historical
invocations omit their environments.

To rerun the nested C22 and earlier evidence as well, pass
`--python313 /path/to/python3.13`. Those inherited checks use
CPython 3.13.18, SymPy 1.14.0 and mpmath 1.3.0. Pass `--dependency-dir`
if those packages live in a separate directory. The analytic estimates
that pass from exact arithmetic to the word-uniform lower bound and
the real-`eta` witness are recorded in the archived reviews.
