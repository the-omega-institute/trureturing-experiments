# CFMP: strict flat-boundary curvature and generalized fiber peeling

These exact arithmetic controls accompany the positive generalized hyperideal metric fiber analysis. They are standalone Python 3 programs using only the standard library.

Run from the repository root:

```sh
python3 experiments/five-line-quantitative-certificates/cfmp-boundary-peeling/author-replay.py
python3 experiments/five-line-quantitative-certificates/cfmp-boundary-peeling/independent-replay.py
```

## Contents and observed results

- `author-replay.py`: 1,200 exact opposite-coordinate determinant updates, 2,000 rational positive flat-boundary tangent curvature panels, 350 finite peeling versus exhaustive-support profiles with 260 certificate removals, and the literal eighteen-cell witness.
- `independent-replay.py`: independent determinant expansion and derivative calculation, 442 rational flat-boundary panels, 2,210 exact positive tangent principal minors, 2,652 normal checks, and 300 peeling profiles with 3,392 exhaustive support tests and 120 certificate removals. It independently reconstructs the literal face-pairing incidence.

Both scripts use exact rational arithmetic for the determinant and tangent Hessian checks, and exact linear elimination for the finite certificate controls. They share the mathematical input carrier but use different determinant implementations and different random seeds.

The actual orientable eighteen-tetrahedron witness has ten edge owners, minimum degree six, six ordinary cells, six boundary-flat cells, and six strict-flat cells at the prescribed positive shared cosh coordinates. The ordinary cells pin nine owners; the two boundary normal values on the remaining owner are 144 and -7056 and cancel with weights 49 and one. The witness is a unique positive generalized metric for its actual cone-angle target, by the accompanying mathematical proof. It is **not** a full-turn or unrestricted CFMP realization claim.

The geometric strict-curvature and generalized fiber classification arguments are separate mathematical proofs. These finite checks do not prove the analytic theorems by enumeration and are not Lean kernel evidence. The original protected Gram and stiffness suppliers are in [trureturing](https://github.com/the-omega-institute/trureturing), including [the exact stiffness determinant module](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Geometry/Hyperideal/ProjectiveVolume/CFMPSymmetricCongruence.lean).
