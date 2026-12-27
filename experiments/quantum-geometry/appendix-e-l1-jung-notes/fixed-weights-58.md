# The weights $(7^2,6^3,5^3,4^2,3)/58$ by number of coordinates

This note supports the passages of section E.8.1.19.5 of *Geometric Intuition for Quantum Computing* on these contact weights. The setting is that of the [README](README.md), with any number of coordinates and no rank condition. Cut certificates are defined in [cut-certificates.md](cut-certificates.md). The data are in `fixed-weights-58.json`, and the program is [fixed-weights-58.py](fixed-weights-58.py).

There are $44$ shores. By the numbers of labels of weight $7,6,5,4,3$ they have five patterns.

| Pattern | Shores |
| --- | ---: |
| $(1,2,2,0,0)$ | 18 |
| $(1,3,0,1,0)$ | 4 |
| $(2,0,3,0,0)$ | 1 |
| $(2,1,1,1,0)$ | 18 |
| $(2,2,0,0,1)$ | 3 |

**Result.** The largest radius with all shores is $\frac{51}{58}$. The selected shores contain at least the following numbers of different shores of the five patterns.

| Radius | Shores by pattern | Coordinates |
| --- | --- | ---: |
| $R>\frac{26555}{30798}$ | $(6,1,0,4,1)$ | at least 12 |
| $R\ge\frac78$ | $(6,4,1,6,2)$ | at least 19 |
| $R=\frac{51}{58}$ | $(6,4,1,6,3)$ | at least 20 |

A rational cloud in $20$ coordinates attains $\frac{51}{58}$.

*Upper bound with all shores.* A certificate on all $820$ layers and rational widths both have the value $\frac{51}{58}$.

*Missing choices.* A shore of the pattern $(1,2,2,0,0)$ chooses one label of weight $7$ and two of weight $6$, in six ways. If all shores with one such choice are absent, a certificate gives $R\le\frac{26555}{30798}$. A shore of the pattern $(2,1,1,1,0)$ chooses one label of weight $6$ and one of weight $4$, in six ways. If one choice is absent, $R\le\frac{8563}{9802}<\frac78$. The choices of one pattern are equivalent under permutations of labels of equal weight. Fewer than six shores of the pattern leave one choice absent.

*Few shores of one pattern.* For each pattern consider the selections of at most three of its shores, with all shores of the other patterns available. The $68$ representatives in the data have disjoint orbits, which contain all $2{,}001$ selections. Each has a certificate, and $48{,}017$ layer inequalities are checked in total. The largest bound for $k$ selected shores of a pattern applies to every cloud that uses exactly $k$ shores of it. For two shores of the pattern $(2,2,0,0,1)$ it is $\frac{33113}{37816}$, which lies between $\frac78$ and $\frac{51}{58}$.

These bounds give the second table above. For each pattern and radius, its entry is the least $k$ for which neither kind of bound excludes the radius. The sum of the entries is a lower bound for the number of coordinates, because each coordinate selects one shore.

*The cloud.* Its eleven points have norm $\frac{51}{58}$, distances between $\frac{424}{957}$ and $1$, and the signs of twenty different shores with the numbers $(6,4,1,6,3)$. For every center $c$, $\max_i\lVert y_i-c\rVert_1\ge\sum_i\alpha_is_i\cdot(y_i-c)=\frac{51}{58}$.

## What the program checks

The program checks every certificate on all layers, the orbits and their union, the widths, the thresholds of the second table, and the norms, distances and signs of the cloud. All arithmetic is exact. The reduction above is a written proof, not a Lean verification.
