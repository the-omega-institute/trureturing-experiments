# CFMP: ordinary target closure and curved target cones

Exact arithmetic controls for the ordinary-target closure, boundary tangent geometry, and explicit degree-pattern realization results. Both programs are standalone Python 3 scripts using only the standard library.

From the repository root:

```sh
python3 experiments/five-line-quantitative-certificates/cfmp-target-cones/author-replay.py
python3 experiments/five-line-quantitative-certificates/cfmp-target-cones/independent-replay.py
```

- `author-replay.py`: 15,870 radial inequalities, 687 exact radial boundary normals, 132 quadratic compatibility witnesses, 1,000 monotone polynomial gaps, the literal 12- and 18-cell owner reconstructions, exact full-turn Gram/cosine checks in Q(sqrt(3)), and rational checks of conservative target radii.
- `independent-replay.py`: separately derived exact determinant expansion, 6,000 radial inequalities, 344 boundary normals, 1,000 cone monotonic gaps, 81 curved-boundary points, six exact full-turn cosines, literal 12/18 carrier and radius checks.

The rank-one actual 12-cell example and rank-three actual 18-cell example are positive generalized cone-target boundary metrics. In the latter, the four boundary row classes have multiplicities (2,3,2,2); the compatibility polynomial gives a genuinely curved, nonpolyhedral normal tangent cone. A different 18-cell generalized root yields an explicit forbidden ordinary-target neighborhood. Separately, the exact valence-six/twelve opposite-pair degree pattern has the ordinary full-turn cosh root (7/4, 3 sqrt(3)/4) and a conservative open target-ball estimate.

These finite exact controls accompany analytic and geometric proofs; they do not prove the continuous theorems by enumeration, are not Lean kernel evidence, and do not claim general minimum-six or unrestricted CFMP realization. The protected original Gram and stiffness suppliers are in [trureturing](https://github.com/the-omega-institute/trureturing), including [the exact stiffness determinant module](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Geometry/Hyperideal/ProjectiveVolume/CFMPSymmetricCongruence.lean).
