# Golden minimal coefficient eigenfield and trace/norm controls

Exact arithmetic control replay for the conditional depth-one golden tame Iwasawa class branch. Prior written suppliers [source #1431](https://github.com/the-omega-institute/trureturing-source-theories/pull/1431) and [#1434](https://github.com/the-omega-institute/trureturing-source-theories/pull/1434) establish the actual cyclic class module and conditional Eisenstein classification. The new proof relates the minimal coefficient eigenfield, ramified scalar probe valuations, exact trace ideals and deep unit norms; it is conditional and not an actual WSS prime computation.

Run from the repository root with Python 3.8+ (standard library only):

```sh
python experiments/five-line-quantitative-certificates/dec29d-wss-eigenfield-norm/eigenfield-trace-norm-replay.py
```

Expected counts:

```text
{'threshold': 3600, 'tame_hist': 48, 'field_profiles': 24, 'wild_counterexample': 3, 'different': 54, 'trace_ideal': 696, 'norm_bound': 1776, 'norm_ratio': 140, 'finite_cutoff': 432}
```

The replay uses exact synthetic Eisenstein presentations, truncated residue enumeration, multiplication matrices, and fraction-free determinant arithmetic. All sampled coefficient-field profiles are synthetic test objects; no actual exceptional Fibonacci prime or unrestricted prime-existence conclusion is claimed.

## Independent controls (Node.js, BigInt)

```sh
node experiments/five-line-quantitative-certificates/dec29d-wss-eigenfield-norm/eigenfield-independent-replay.js
```

Separate reviewer checks use Newton sums and fraction-free determinants. Expected counts: 108 synthetic polynomials; 108 different and discriminant controls; 2,052 trace equalities; 1,820 deep norm valuations, including 1,353 equality witnesses.
