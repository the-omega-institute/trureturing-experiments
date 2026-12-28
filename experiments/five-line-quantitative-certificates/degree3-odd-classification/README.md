# Odd-order degree-three four-slot observation holes

Companion exact replay for the source-theories theorem on the full signed four-slot observation lattice. All arithmetic is exact integer or rational (NumPy guarded integral unit pivots, SymPy HNF, Python Fraction).

Run `python degree3-odd-classification-replay.py` with Python 3, numpy, sympy. Expected final line: `ALL EXACT PASS CacheInfo(hits=526233, misses=4024, maxsize=None, currsize=4024)`.

- Exhaust all normalized input pairs of C3,C5,C7,C9,C3²,C7⋊C3 (426,888 pairs; actual observer-preserving transformations), and 20,000 random pairs each in Heisenberg27 and Jordan81.
- Independent convex hull enumeration over actual matching endpoint lists, using exact rational simplex coordinate projection and range-one coordinate partitioning. Every formula-generated ambient target's input support is checked, not merely a sample. Every generated ambient target is independently checked for signed membership via the actual paired rectangle lattice's integer HNF.
- Ambient/true counts: C3 18/0; C5 0/0; C7 0/0; C9 162/0; C3² 648/0; C7⋊C3 882/0; Heisenberg27 7,290/0; Jordan81 78,732/13,122. Jordan81 has γ3=C3 (one conjugacy class of order-three subgroups); all 78,732 ambient targets checked by exact signed HNF.
- Seven literal inverter witnesses D6,D10,D14,D18,Dic3,Dic5,C7⋊C6: exact hull and signed HNF verify each true degree-three hole, including inverter order4.

Mathematical classification and the earlier full simplex replay were independently reviewed. The theorem is complete for mass three and finite odd-order groups only, plus a separate arbitrary-group odd-order inverter family. Larger groups' random negative support checks are not exhaustive. No unrestricted higher-degree normality or even-group classification claim; no native Lean claim. Relative signed lattice is essential, not merely ambient integral points.
