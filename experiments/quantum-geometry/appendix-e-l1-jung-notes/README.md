# Notes behind Appendix E.8.1.19.5

Section E.8.1.19.5 of *Geometric Intuition for Quantum Computing* bounds the radius of a point cloud of diameter one in ten-dimensional $\ell_1$ space by a finite classification of contact weights. Each note states the setting and the result with all definitions, gives the written proof and lists what its program checks. None of this is a Lean verification.

The shared setting is as follows. The center of a minimal enclosing ball of radius $R$ is the origin. The contact points $y_i$ have $\lVert y_i\rVert_1=R$ and pairwise distances at most one. They carry sign vectors $s_i\in\{\pm1\}^{10}$ with $s_{ik}y_{ik}\ge0$ and positive weights $\alpha_i$ with $\sum_i\alpha_i=1$ and $\sum_i\alpha_is_i=0$, and the number of labels is as small as possible. A *shore* is a five-label set of weight $1/2$. If $R>7/8$, every weight is below $1/8$, so each sign class of a coordinate has at least five labels. With eleven labels the smaller class is then a shore, called the shore selected by the coordinate. The ten selected shores and the all-ones row have rank eleven because the number of labels is minimal. The largest weight is $m$. Weights are written as integers over their sum, with exponents for repeated values.

| Note | Programs | Supports | Checks |
| --- | --- | --- | ---: |
| [Cross-group comparisons](contact-comparisons.md) | [contact-comparisons.py](contact-comparisons.py) | the types at $5/46$, the case $m\le3/28$, the bound $1291/1510$ for ten labels, covers by five shores | 52 |
| [Tests on every basis](contact-bases.md) | [contact-bases.cpp](contact-bases.cpp), [support-cases.py](support-cases.py) | the types at $4/37$, $5/46$, $7/64$, $9/82$ and the two types at $1/9$ that need the dimension | 26 and 42 |
| [Spanning trees](spanning-tree-bases.md) | [spanning-tree-bases.py](spanning-tree-bases.py) | $(5^4,4^5,1^2)/42$ with its $32{,}000$ spanning trees | 11 |
| [Determinant bounds](determinant-bounds.md) | [determinant-bounds.py](determinant-bounds.py) | $D\le315$ and $D\le312$ | 28 |
| [Weight types and cut certificates](cut-certificates.md) | [weight-types.cpp](weight-types.cpp), [cut-certificates.py](cut-certificates.py) | all weight types with $m<1/8$ and the cut bounds from $61/540$ to $15/124$ | 36 and 108 |
| [Types that need ten coordinates](coordinate-limits.md) | [coordinate-limits.py](coordinate-limits.py) | the weight types whose cut bound uses the number of coordinates | 146 |
| [The weights $(6^3,5^3,4^3,3,2)/50$](fixed-weights-50.md) | [fixed-weights-50.py](fixed-weights-50.py) | the optimal radius as a function of the number of coordinates | 25 |
| [The weights $(7^2,6^3,5^3,4^2,3)/58$](fixed-weights-58.md) | [fixed-weights-58.py](fixed-weights-58.py) | at least twelve, nineteen and twenty coordinates | 22 |

The Python programs use only the standard library and the module `layers.py`. The C++ programs need a compiler for C++20 with 128-bit integers. Each program stops with a nonzero exit status at the first failed check and otherwise ends with `PASS <number> checks`. The longest default run takes about a minute. `weight-types --all` repeats all nineteen enumerations and takes about half an hour on one core.

~~~sh
cd experiments/quantum-geometry/appendix-e-l1-jung-notes
for f in contact-comparisons coordinate-limits cut-certificates determinant-bounds \
         fixed-weights-50 fixed-weights-58 spanning-tree-bases support-cases; do
  python -B "$f.py" | tail -n 1
done
for f in contact-bases weight-types; do
  c++ -O3 -std=c++20 "$f.cpp" -o "/tmp/$f" && "/tmp/$f" | tail -n 1
done
~~~
