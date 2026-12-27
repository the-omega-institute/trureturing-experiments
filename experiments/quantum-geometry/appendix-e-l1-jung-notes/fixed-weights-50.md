# The weights $(6^3,5^3,4^3,3,2)/50$ by number of coordinates

This note supports the passages of section E.8.1.19.5 of *Geometric Intuition for Quantum Computing* that ask how many coordinates a cloud with these contact weights needs. The setting is that of the [README](README.md), with $n$ coordinates in place of ten and no rank condition. Cut certificates are defined in [cut-certificates.md](cut-certificates.md). The data are in `fixed-weights-50.json.xz`, and the program is [fixed-weights-50.py](fixed-weights-50.py).

Let $R_n$ be the largest radius of eleven points of diameter one in $\ell_1^n$ with contact signs balanced by these weights, where each coordinate selects one of the $51$ shores.

| Coordinates | Result | Upper bound | Lower bound |
| --- | --- | --- | --- |
| $10$ | $\frac{5677}{7002}\le R_{10}\le\frac{587}{680}$ | 1,235 certificates, 216,103 allowed sets | cloud in 10 coordinates |
| $24,25$ | $R_{24}=R_{25}=\frac{481}{550}$ | 204 certificates, 36,457 allowed sets | cloud in 24 coordinates |
| $26,27,28$ | $R_n=\frac{2887}{3300}$ | 303 certificates, 54,997 allowed sets | cloud in 26 coordinates |
| $29$ | $R_{29}=\frac{3631}{4150}$ | 198 certificates, 34,389 allowed sets | cloud in 29 coordinates |
| $\ge30$ | $R_n=\frac78$ | certificate on all shores | cloud in 30 coordinates |

*Monotonicity.* Zero coordinates can be appended with an arbitrary selected shore, so $R_n$ is nondecreasing, and a set of fewer than $n$ different shores may be enlarged to $n$ shores.

*Lower bounds.* For a cloud whose points have norm $R$ and signs $s_i$ given by the selected shores, $\max_i\lVert y_i-c\rVert_1\ge\sum_i\alpha_is_i\cdot(y_i-c)=R$ for every $c$. The data list rational clouds. All points have the stated norm, and the largest distance is one. The smallest distances are $\frac{1316}{3501}$, $\frac8{11}$, $\frac8{11}$, $\frac{123}{166}$ and $\frac{19}{24}$ for $10,24,26,29,30$ coordinates. On the ten shores of the first cloud, a certificate on $485$ layers has the value $\frac{5677}{7002}$. The cloud is therefore optimal for these shores.

*Upper bound with all shores.* The certificate with value $\frac78$ on all $51$ shores is checked by [coordinate-limits.py](coordinate-limits.py).

## Upper bounds for $n=10,25,28,29$

Let $u_i,v_{ij}\ge0$ be integers with $\sum v_{ij}\le r\,(-\sum u_i)$ and $\sum u_i<0$. The *allowed set* consists of the shores for which the layer inequality holds on every nonempty subset of both sides. If all selected shores lie in one allowed set, then $R\le r$. The same holds for its images under permutations of labels of equal weight. It remains to show that every set of $n$ shores lies in an allowed set.

The $51$ shores consist of three shores that contain the label of weight $2$ and choose one label of weight $5$, three shores with the label of weight $3$ and one label of weight $4$ next to all labels of weight $6$, and three blocks of $15$. The block of a label $h$ of weight $6$ contains the shores in which $h$ is alone among the labels of weight $6$ on one side. Permutations of the labels of weights $5$ and $4$ act on the first two triples, so for a given number of selected shores in each triple the selection can be fixed. Permutations of the labels of weight $6$ permute the blocks, so their numbers of selected shores can be ordered. The program then goes through all selections in the first block that lie in no allowed set containing the other two blocks. For each of them it goes through the second block in the same way, and it confirms that every selection in the third block lies in a remaining allowed set.

## Thirty coordinates are needed for $\frac78$

Nine certificates on shore sets that omit a family of shores have values strictly below $\frac78$. With their images under permutations there are $45$ families. At $R\ge\frac78$ the selected shores must meet each of them. Six families are single shores, namely the two triples above. These six shores are selected.

*At least seven shores in each block.* Consider the selections of six, seven or eight shores in the first block that meet all families when all shores outside the block are available. Permutations that fix the labels of weight $6$ act on them. For six shores there are $17$ orbits, and each has a certificate below $\frac78$ on its shores together with all shores outside the block. For seven shores one of $57$ orbits has none, and for eight shores fourteen of $102$. A selection of fewer than six shores can be enlarged to six, so every block contains at least seven selected shores.

*Twenty-nine shores are not enough.* Suppose that at most $29$ coordinates suffice, and enlarge the selection to $29$ shores. Without the six forced shores the blocks contain $(7,7,9)$ or $(7,8,8)$ shores in some order. The first block contains a selection of seven that is not excluded, and after a permutation it is one fixed selection. For the second block the program lists all remaining selections of seven or eight up to the permutations that fix the first selection. All ten orbits with seven shores have a certificate below $\frac78$, with all shores of the third block available. This excludes $(7,7,9)$. Of the $209$ orbits with eight shores nine have none. For each of the nine, the selections of eight shores in the third block that meet all families form orbits, $832$ in total, and each has a certificate below $\frac78$. Hence $R\ge\frac78$ requires at least $30$ coordinates, and the cloud in $30$ coordinates attains this number.

## What the program checks

The program recomputes the allowed sets of all $1{,}940$ certificates and performs the covering search for $n=10,25,28,29$. It checks the five clouds and the $1{,}212$ strict certificates with $917{,}903$ layer inequalities, and it confirms that the listed orbits are disjoint and exhaust all selections. All arithmetic is exact. The reduction above is a written proof, not a Lean verification.
