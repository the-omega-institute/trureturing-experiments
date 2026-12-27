# Tests on every basis of ten shores

This note supports the passages of section E.8.1.19.5 of *Geometric Intuition for Quantum Computing* that exclude a weight type by testing every set of ten shores. They concern the types at maximum weight $4/37$, $5/46$, $7/64$ and $9/82$, and the types $(2^7,1^4)/18$ and $(4^5,3^4,2^2)/36$ at $1/9$. The setting is that of the [README](README.md). The programs are [contact-bases.cpp](contact-bases.cpp) and [support-cases.py](support-cases.py).

## Inverse columns

Fix a weight type and ten of its shores, and let $s_i\in\{\pm1\}^{10}$ be the signs of label $i$. If the matrix with rows $(1,s_i)$ is invertible, write $(\alpha_i,z_i)$ for the columns of its inverse. The first entries are the prescribed weights, because these solve the balance equations. For every label $j$ and every vector $x$,

$$x=\sum_i(s_i\cdot x)z_i,\qquad \sum_i\alpha_i(s_i\cdot x)=0. \qquad (1)$$

Let $m$ be the largest weight, $\alpha_j=m$, and $\delta=1-m-R$. Put $e_{ij}=1-s_i\cdot(y_i-y_j)\ge0$ for $i\ne j$ and $e_{jj}=0$. By equation (1) of [contact-comparisons.md](contact-comparisons.md), $\sum_i\alpha_ie_{ij}=\delta$. Since $s_i\cdot y_j=s_i\cdot y_i-1+e_{ij}=R-1+e_{ij}$ for $i\ne j$ and $s_j\cdot y_j=R$, equation (1) and $\sum_iz_i=0$ give

$$y_j=z_j+\sum_{i\ne j}e_{ij}z_i . \qquad (2)$$

*Norms and distances.* Let $C=\max_i\lVert z_i\rVert_1/\min_i\alpha_i$. The sum in (2) has norm at most $C\delta$. For two labels $j,l$ of weight $m$, the conditions $\lVert y_j\rVert_1=R$ and $\lVert y_j-y_l\rVert_1\le1$ imply

$$\lVert z_j\rVert_1\le1-m+(C-1)\delta,\qquad \lVert z_j-z_l\rVert_1\le1+2C\delta. \qquad (3)$$

*Directed projections.* For $x\in[-1,1]^{10}$ put $h_i=x\cdot z_i/\alpha_i$. Then $x\cdot(y_j-z_j)=\sum_{i\ne j}\alpha_ie_{ij}h_i$ lies between $\delta\min_{i\ne j}h_i$ and $\delta\max_{i\ne j}h_i$. With the coordinate signs $x$ of $z_j$, and of $z_j-z_l$, this gives

$$\lVert z_j\rVert_1+\delta\min_{i\ne j}h_i\le1-m-\delta,\qquad \lVert z_j-z_l\rVert_1+\delta\bigl(\min_{i\ne j}h_i-\max_{i\ne l}h_i\bigr)\le1. \qquad (4)$$

*A lighter label.* Let $a$ be a label of smaller weight. Assign to every coordinate at most one label $j$ of weight $m$ that has the same sign as $a$ there. Let $x_j$ have the sign of $s_a$ in the coordinates assigned to $j$ and zeros elsewhere. By inequality (3) of [contact-comparisons.md](contact-comparisons.md), $x_j\cdot y_j$ exceeds $x_j\cdot y_a$ by at most $\frac12e_{aj}$. Since the coordinates are disjoint and $x_j\cdot y_a$ is a sum of absolute values of coordinates of $y_a$,

$$R\ge\sum_jx_j\cdot y_a\ge\sum_jx_j\cdot z_j+\delta\sum_{j:x_j\ne0}\min_{i\ne j}\frac{x_j\cdot z_i-\frac12[i=a]}{\alpha_i}. \qquad (5)$$

Each of (3), (4), (5) is an inequality $E+F\delta\le0$ with rational $E,F$. If $E>0$, it excludes all $\delta\ge0$ when $F\ge0$ and gives $\delta\ge E/(-F)$ when $F<0$. A radius $R>r$ means $\delta<1-m-r$, so a basis is excluded as soon as one lower bound reaches this number.

## The types above $3/28$, tested at radius $8/9$

A label that lies in only one candidate shore forces this shore, because the selected shores cover all labels.

| Weights | Sets of ten shores | Full rank | Result |
| --- | ---: | ---: | --- |
| $(8^4,7^3,6,5^3)/74$ | 31,824 | 11,784 | (3) leaves 72, and (4) gives $\delta\ge6/629>1/333$ on them |
| $(10^3,9^2,8^2,7^4)/92$ | 3,003 | 384 | (4) gives $\delta\ge2/299>1/414$ |
| $(7^4,6^3,5^2,4^2)/64$ | 5,852,925 | 1,903,968 | (3) excludes all |
| $(9^3,8^2,7^3,6^3)/82$ | 43,758 | 5,184 | (3) and (4) leave 18, and (5) gives $\delta\ge5/328>1/738$ on them |

In (5) the assignment gives each coordinate to the label $j$ that maximizes $s_{ak}z_{jk}$, if the maximum is positive.

The eighteen bases of the last row form one orbit under permutations of labels of equal weight. Number the eighteen shores of this type lexicographically from one. A representative is $(1,2,4,6,7,8,9,10,13,16)$. In (5) take $a=7$, assign coordinates $5,7$ (sign $+$) and $10$ (sign $-$) to label $1$, coordinate $9$ (sign $-$) to label $2$ and coordinate $8$ (sign $-$) to label $3$. The result is $R\ge\frac{44}{41}-13\delta$, and with $R=\frac{73}{82}-\delta$ it gives $\delta\ge\frac5{328}$.

The other types of this range are checked by [jung-five-shore-weights.mjs](../replay/jung-five-shore-weights.mjs) with the argument `--eight-ninths`.

## Two types at maximum weight $1/9$, tested at radius $7/8$

A *cut certificate* on a set of shores consists of integers $u_i$ and $v_{ij}\ge0$ with $\sum_{i\in U}u_i+\sum_{\lvert U\cap\{i,j\}\rvert=1}v_{ij}\ge0$ for all nonempty subsets $U$ of the shores and of their complements. It gives $R\le\sum v_{ij}/(-\sum u_i)$ for clouds whose coordinates use these shores. See [cut-certificates.md](cut-certificates.md).

**Weights $(2^7,1^4)/18$.** Every shore has four heavy labels and one light label. The ten selected shores cover the four light labels.

- If some light label $a$ lies in only one selected shore, four heavy labels lie in every selected shore that contains $a$. The certificate gives $55/63$.
- Otherwise every light label lies in at least two shores, so at least two light labels lie in exactly two. Two shores miss at most six of the seven heavy labels, so for each of these light labels some heavy label lies in both of its shores. The two heavy labels are equal or different. The certificates give $13/15$ and $173/198$.

All three bounds are below $7/8$.

**Weights $(4^5,3^4,2^2)/36$.** A shore contains three heavy and two medium labels, or four heavy labels and one light one. Let $T_1$ and $T_2$ be the sets of heavy labels omitted by the shores with the first and the second light label. The shores of the second kind are determined by these sets. Let $a\le b$ be their sizes and $k$ the size of the intersection. Coverage gives $a\ge1$. The medium labels need at least two shores of the first kind, so $a+b\le8$. This leaves 26 triples with $\max(0,a+b-5)\le k\le a$. For fourteen of them, a certificate on all shores compatible with $T_1$ and $T_2$ gives a bound of at most $7/8$.

In the other twelve cases let the shores of the first kind be the edges of a graph on the four medium labels, one edge for the two medium labels of each shore. If a component is bipartite, give its two sides the values $1$ and $-1$ and all other labels the value $0$. This vector has sum zero on every selected shore. So has the vector $\alpha_i-\frac1{10}$, which is nonzero on the heavy labels. The two are independent, against the rank condition. Hence every component contains an odd cycle. On four vertices this requires a triangle joined to the fourth vertex, which has four edges. There are $10-a-b$ shores of the first kind, so $a+b\le6$, and six cases remain.

If $a+b=6$, the four edges are a triangle and a pendant edge. If $a+b=5$, the five edges are the complete graph without one edge, or a triangle and a pendant edge with one of the four edges doubled. Up to permutations of the medium labels it suffices to take one graph for each choice in this list. For every edge the shore also omits one of the ten pairs of heavy labels. If an edge is doubled, the two pairs differ.

| $(a,b,k)$ | Candidates | Full rank |
| --- | ---: | ---: |
| $(2,3,0)$ | 280,000 | 175,140 |
| $(2,3,1)$ | 280,000 | 157,440 |
| $(2,4,1)$ | 10,000 | 10,000 |
| $(2,4,2)$ | 10,000 | 0 |
| $(3,3,1)$ | 10,000 | 10,000 |
| $(3,3,2)$ | 10,000 | 0 |

A radius above $7/8$ means $\delta<\frac89-\frac78=\frac1{72}$. The bounds (3) exclude 330,196 of the 352,580 bases, and (4) excludes the other 22,384. In fact (4) alone excludes all of them. Hence $R\le7/8$ for this type.

## What the programs check

`contact-bases.cpp` lists the shores of each type and all candidate sets, computes every inverse by fraction-free elimination, multiplies it back, and compares the resulting bounds as fractions of 128-bit integers. It confirms the tables, the orbit of the eighteen bases, and the values for the representative. `support-cases.py` checks the three and fourteen certificates on all layers of the compatible shores, the list of 26 cases, and the classification of the graphs. This is an exact computation together with the written reduction above, not a Lean verification.
