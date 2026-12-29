# Fundamental principal-unit norm test (WSS conditional setting)

Companion to the [written theorem](https://github.com/the-omega-institute/trureturing-source-theories/blob/dev/docs/develop/theory/WSS_FUNDAMENTAL_UNIT_NORM_TEST.md). Run from the repository root:

```sh
node experiments/wss-fundamental-unit-norm-test/replay.js
```

No external dependencies. The exact integer modular replay compares the full §44.4 norm conductor resultant panel with the reduced set of λ+1 indices in 24 synthetic Eisenstein/cyclotomic profiles. 2,464 norm determinants and 800 reduced-index memberships are checked. Number arithmetic is exact at tested modulus ≤81; binomial coefficients use BigInt. The unperturbed cyclotomic controls are distinguished as type 3. Does not claim an actual golden exceptional prime, global WSS result, or Lean verification.
