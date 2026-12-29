# Complete finite abelian minimum degree through universal support templates

Exact structural proof companion: **every nonnormal odd-order finite abelian group has minimum true observation-hole degree six**, complementing the preceding normality list and even minimum four. The abstract proof uses true generated-lattice membership, a self-contained two-support marginal rounding theorem, and extreme fractional-support reduction. Every remaining support template is finite and group-independent, not a search over a bounded list of groups.

The C++17 program enumerates all weighted bipartite graph orbits and canonical third-slot colors, tests positive independent fractional support by exact integer Bareiss elimination, then tests the actual group-relation lattice's dyadic saturation by unimodular Euclidean row operations. Every candidate either forces a collision among distinct labels in any odd-order abelian group, or has an integer-positive matching using universally forced equality cells.

```sh
g++ -O3 -ftrapv -std=c++17 odd-abelian-min-six.cpp -o odd-abelian-min-six
./odd-abelian-min-six 3
./odd-abelian-min-six 4
./odd-abelian-min-six 5
```

Author and independent fresh compilation/execution both returned exit zero, matching totals (graphs / colorings / positive independent fractional / collisions / forced matches / survivors):

- k3: 2 / 8 / 5 / 5 / 0 / 0
- k4: 22 / 1,935 / 292 / 292 / 0 / 0
- k5: 312 / 2,097,008 / 75,879 / 75,786 / 93 / 0, maximum guarded integer 1066.

This is a universal finite-template computer-assisted proof using exact arithmetic, not sampled group enumeration or a full native Lean theorem. Prior upper-six witnesses [source #1541](https://github.com/the-omega-institute/trureturing-source-theories/pull/1541), arithmetic transfer [#1549](https://github.com/the-omega-institute/trureturing-source-theories/pull/1549), and all-group minimum≤3 [#1537](https://github.com/the-omega-institute/trureturing-source-theories/pull/1537) are credited. No claim is made for all odd nonabelian groups or the degrees of all holes.
