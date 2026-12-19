# Twentieth-order loss in the fixed Pell model

For both normalized losses, the infimum over all finite addressed words,
including the empty word, has expansion

```text
P19(eta) + (42991309999525928349/144115188075855872) eta^20 + O(eta^21).
```

Here `eta = 1 - c` tends to zero through positive real values, with the same
retention `c` on every row of a word. The real four-dimensional model fixes the
seed `vv^T/10` with `v = (2,1,1,-2)^T`, the matrix-unit reader
`B = E02 + E21 + E20 - E12`, and the 64 gates at
`33b070763fe518b562f133e8d4abe9b2ea54f734`. Each addressed step conjugates by its
gate, dephases in the lab basis, then squares and normalizes by trace. The
signed and absolute losses for score `S = tr(B rho)` are `1 - S/(2 sqrt(2))`
and `1 - |S|/(2 sqrt(2))`.

R608 supplies the uniform lower bound and the matching addressed upper
construction. R609 independently checks the exact lower bound and fifth
phase bank. The latter reaches each of four minimizing endings with positive
score, a one-sided phase miss of `O(eta^11)`, and length `O(eta^-1)`. The
first coefficient gap is `3/2^40`. See the archived R608 proofs and R609
reviews for the uniform estimates behind these finite checks.

The fixed-retention global crossing, finite attainment and exact
fixed-retention switches remain open in this certificate. The proof gives
asymptotic length and validity bounds. Book validation uses hosted CI.

## Replay

Unpack the certificate ZIP into a fresh directory. From that directory,
verify the extracted files with `sha256sum -c /path/to/SHA256SUMS` after
placing the original `degree20-certificate.zip` alongside them. Use CPython
3.11.2, SymPy 1.14.0 and mpmath 1.3.0. If the Python packages are installed
in a separate directory, pass it with `--dependency-dir`.

```sh
python3 -B ch39-folded-pell-native-phase/twentieth-order/replay.py \
  'degree 20 receipts' --replay-predecessor
```

The replay checks `inputs.json` against every file in `originals.zip`,
verifies carrier receipts, and compares the exact lower checker, physical
construction checker and independent phase checker against archived output.
It reruns both successful second checks and compares their stdout, stderr
and exit byte for byte. Four original exit-1 records remain archived with
their invocation, checker snapshot and both streams. The replay verifies
those preserved records against the manifest.

The companion files in the ZIP come byte for byte from the actual R611
order-19 proposed ZIP, SHA-256
`9285fef970c350c4921ea8fccdb2a4422a0ac0eed17c68d677ab0934a5531eae`,
source tree `320b596d7edce526b8f430481d8e439cfb38e430`. The optional
`--replay-predecessor` switch reruns that packet and compares its summary
and all three streams with the original R611 replay. The four files in
this directory form the order-20 contribution for archive integration.
