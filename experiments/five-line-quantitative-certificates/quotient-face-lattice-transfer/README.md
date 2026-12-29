# Quotient section, minimal-face lattice multiplier periods and persistent/transient observer holes

Companion to the exact group-quotient transfer theorem for literal (x,y,xy,yx) columns. Uniform real duplication works for every quotient, and the actual integer section (an,nb) works with odd kernel and no kernel element inverted by a conjugator, in particular any odd group. The theorem proves exact minimal-face identification and face-lattice order divisibility, along with the eventual numerical-semigroup multiplier criterion.

This script verifies the section by literal multiplication, including noncentral kernel and a failure of the explicit integer section when S3 kernel elements are inverted. It constructs actual signed certificates for three persistent parity-hole lifts from the order21 action family [source #1554](https://github.com/the-omega-institute/trureturing-source-theories/pull/1554), and checks the true minimal face rather than mere allowed support for the C9 base hole. Three concrete padded degree-seven holes have a true no-positive target but positive multiples 2 and3, hence every multiplier≥2 (transient). A central C_p sharp-loss example shows a genuine eligible prime-order hole can disappear under uniform lift, so transfer of arbitrary holes is not asserted.

Run Python 3, NumPy and SymPy:

```sh
python quotient-face-transfer-replay.py
```

Author and independent exact EXIT0: 456 coset inversion checks, 39,096 actual integer section representative choices, 2,186 real uniform quotient columns, 39,096 actual representative coverage checks; three persistent lifts (degree12,28,12) with exact signed preimage; 8,190 rejected transient-positive candidates, 204 sharp-loss Latin cells plus actual Jordan81 central-extension positive completion, 42 prior-family allowed parity cells. The universal cone-face, lattice and eventual multiplier claims are theorem-level proofs, not inferred from group panels.

No unscaled minimum lifting, arbitrary-hole transfer or native whole-theorem claim.
