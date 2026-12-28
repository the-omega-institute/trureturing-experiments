# Exact sparse linear views and group marginal lattice controls

Run with Python 3 and SymPy installed:

```sh
python linear-code-lattice-replay.py
python three-view-group-lattice-replay.py
```

Integer/rational exact arithmetic, no floating estimates. Expected first replay:
```
{'fullPanels': 10, 'literalPanels': 6, 'coeffChecks': 10336, 'generatorPanels': 800, 'generatorValues': 51000, 'general': 400, 'lowrank': 306, 'rankChecks': 400, 'dyadicChecks': 2753, 'liftChecks': 6096, 'kernelPanels': 12, 'kernelVectors': 197940}
```
Second replay:
```
{'triplePanels': 53249, 'tripleSmith': 1359, 'defectCases': 14274, 'badRunningSaturated': 5068, 'badRunningTorsion': 14274}
{'groupPanels': 18, 'groupRows': 357, 'rectangleChecks': 14660}
{'arityPanels': 30, 'arityColumns': 12504, 'arityChecks': 890}
```
The second program also prints nonunit Smith invariants for each group, including A4 with factor 3 and S3 with factor 2.

The companion written proofs establish binary linear view compatibility away from 2; a uniform saturation exponent; the classical complete-simplex Smith theorem via Boolean zeta transforms; arbitrary rank-two exterior-square obstructions; nonnegative gluing under running intersection; literal finite group ordered-product marginal completion with exact H1 obstruction (signed, not nonnegative outside gluing hypotheses); and complete three-view Smith factors from subspace defect.

Actual observation supplier: protected trureturing #47796 AnchoredFacetMarginal. These finite replays are corroborating controls, not a substitute for general proof or native Lean kernel certification. Classical affine geometry incidence Smith results and canonical Latin-square group presentations are credited in the manuscript. Independent general mathematics review passed.
