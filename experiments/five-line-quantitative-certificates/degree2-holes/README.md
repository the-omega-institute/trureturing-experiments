# Complete degree-two holes and exact degree-three unrestricted dihedral examples

Run with Python 3, NumPy and SymPy:

```sh
python degree2-holes-replay.py
```

Enumerate every unordered distinct row pair and column pair in each literal group multiplication table. Test both product endpoint multiplicities for the unique integer midpoint cone failure, without first assuming an involution criterion. Independently check membership of every candidate in the actual paired-rectangle signed integer lattice using guarded unimodular unit pivots with simultaneous residual row operations, and exact Hermite basis inverse on the reduced lattice. Compare the result to the structural twisted-quotient involution eligibility from the written theorem.

Expected summaries:

```
{'groupPanels': 17, 'unorderedInputRectangles': 12655309, 'ambientMidpointCandidates': 17964, 'trueDegree2Holes': 8984, 'signedRectangleColumns': 15120}
degree3 S3 all matchings 6 distinct endpoints 3 rational denominator 3 literal signed membership True
degree3 D10 all matchings 6 distinct endpoints 6 rational denominator 2 literal signed membership True
```

The adjacent source theorem `docs/develop/theory/DEGREE_TWO_GROUP_OBSERVATION_HOLES.md` gives the exact classification and count of all minimum-possible-degree holes across arbitrary finite group four-face signed observation lattices, with complete explicit S3/D10 minimal degree-three examples. These are unrestricted group input support, not the distinct mixed-coset affine normality result. Independent proof and updated full replay PASS; no native closed-form or higher-degree normality assertion.
