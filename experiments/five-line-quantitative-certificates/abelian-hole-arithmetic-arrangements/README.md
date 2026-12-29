# Arithmetic arrangements of actual abelian group-observer holes

Companion to the source theorem giving the exact count of all degree-k true abelian observer holes as a finite sum of weighted equality-menu group-arrangement complements. This connects the actual generated-lattice moment and positive lift obstruction in [trureturing #47903](https://github.com/the-omega-institute/trureturing/pull/47903) to the established G-plexification framework (Liu–Tran–Yoshinaga arXiv:1707.04551). The abstract proof gives cyclic quasipolynomial counts, large-prime stability, and finite-exponent transfer, not a numerical enumeration of all abstract E.

The script checks five explicit weighted menu types (six seed panels, the C9 and C3² seeds isomorphic). It verifies the exact rational seed observations, full E and actual signed lattice by HNF, every possible positive permutation, anchored universal presentation isomorphisms by integer Smith factors and generator surjectivity, exact forbidden vectors, weighted automorphism orders, and a 30-term rank-two arithmetic arrangement count by coalescing integer HNF subgroup keys. The rank-two template transfers to all elementary p-subgroups of dimension at least two for p≥5, and its count evaluates to the explicit quartic family of actual targets for groups with prime divisors>19.

Run with Python 3, NumPy and SymPy:

```sh
python arithmetic-arrangement-replay.py
```

Author and independent full replay EXIT0: 2,544 positive permutations rejected, all six seed panels actual HNF true; 150 group/arrangement evaluations; 3,688 literal avoiding maps; 10,873 unordered target checks summed by seed panel, incorporating the duplicated isomorphic C9/C3² panel (five distinct-family panel sums: 7,579). These are family counts, not all holes at degree six.

The unique new contribution is the count/transfer theorem and explicit arrangements, not another normality claim or a full native proof. Prior abelian tripod bounds are credited in the source.
