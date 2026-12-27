# Weight types that need ten coordinates

This note supports the passages of section E.8.1.19.5 of *Geometric Intuition for Quantum Computing* that treat single weight types. For most of them the cut bound with all shores is not below $7/8$, and the argument uses that only ten shores are selected. The setting is that of the [README](README.md), and cut certificates are defined in [cut-certificates.md](cut-certificates.md). The data are in `coordinate-limits.json`, and the program is [coordinate-limits.py](coordinate-limits.py).

Four facts are used repeatedly.

1. The ten selected shores cover all labels and are different. Together with the all-ones row they have rank eleven.
2. If a certificate holds on all shores of a set $\mathcal S$, its bound applies whenever the selected shores lie in $\mathcal S$. Permuting labels of equal weight changes neither the weights nor the bound.
3. Nonnegative widths of layers, with total $R$ at every label and at most one across every pair, show that no certificate on the same shores gives less than $R$. The values below called optimal have such widths as well as a certificate.
4. *Star bound.* Let $c$ be a label and $p$ a probability distribution on the other labels. If every shore of $\mathcal S$ separates mass at least $t$ from $c$, then $R\le\frac1{2t}$. For the proof, let $w_{c\bar\jmath}$ be the total width of the layers containing $c$ and not $j$. The norms are equal, so $w_{c\bar\jmath}=w_{j\bar c}=\frac12\lVert y_c-y_j\rVert_1\le\frac12$. A layer containing $c$ lies on the side of $c$, so the mass outside it is at least $t$. Averaging over $p$ gives $tR\le\sum_jp_jw_{c\bar\jmath}\le\frac12$.

## Maximum weight up to $7/60$

**$(5^4,4^5,2^2)/44$.** The shores contain two heavy and three middle labels (60 shores), or four heavy labels and one light label (2 shores). The optimal value with all 62 shores is $289/330>7/8$, with 866 layers. The two shores of the second kind are selected because of coverage, so at most eight shores of the first kind are. Each omits one pair of middle labels. At least two of the ten pairs are not omitted. If two such pairs share a label, the 50 shores left give $R\le19/22$. If they are disjoint, the 50 shores left give $R\le6/7$. Each set has 784 layers.

**$(6^4,5^3,4^2,3,2)/52$.** The optimal value with all shores is $7/8$, with 866 layers.

**$(3^5,2^5,1)/26$.** The shores contain four heavy labels and the light one, or three heavy and two middle labels. The optimal value with all shores is $23/26$. Suppose first that at most two different shores of the first kind are selected. After a permutation their omitted heavy labels are among the first two, and the certificate on the corresponding shores gives $7/8$ (1,020 layers). Otherwise at most seven selected shores contain a pair of middle labels, so at least three of the ten pairs do not occur. Three edges of the complete graph on five vertices contain two disjoint edges, or form a triangle or a star. The bounds are $352/403$ (975 layers), $179/208$ (923 layers) and $7/8$ (939 layers).

**$(7^4,6^2,5^2,4,3^2)/60$.** The optimal value with all 42 shores is $7/8$. Eight shores contain three labels of weight $7$, one of weight $5$ and the label of weight $4$. Regard such a shore as the edge of $K_{4,2}$ that joins the omitted label of weight $7$ to the label of weight $5$. In a four-cycle the two pairs of opposite edges have the same sum of indicators, so four selected shores of this kind on a four-cycle contradict the rank condition. At least one of the eight shores is not selected. They are equivalent under permutations, and without one of them the bound is $13/15$ (813 layers).

## Maximum weight up to $9/76$

**$(24,23,22,21,20,19,18,16,15,14,12)/204$.** There are twelve shores. The distribution $\frac1{30}(0,2,5,1,6,0,5,4,0,3,4)$ and the heaviest label as center separate at least $\frac35$ on every shore, so $R\le\frac56$. For each label as center, the data contain nonnegative weights on the shores such that every other label is separated from the center by at most the weight fraction $\frac35$. Hence no star does better.

**$(4^4,3^4,2^3)/34$.** The 72 shores contain two heavy and three middle labels (24), or three heavy labels, one middle label and one light label (48). If some pair of heavy labels does not occur in a selected shore of the first kind, remove the four shores of the first kind with this pair. The bound is $175/204$ (899 layers). Otherwise at least six selected shores are of the first kind and at most four contain a light label. Some light label $l$ then lies in only one selected shore, by coverage. That shore omits one heavy label $h$. The 60 shores that do not contain $l$, or do not contain $h$, include all selected ones, and the bound is $538/629$ (884 layers).

**$(4^4,3^5,2,1)/34$.** The shores contain two heavy and three middle labels, or three heavy, one middle and the label of weight $2$, or four heavy labels and the label of weight $1$. Coverage of the two lightest labels uses at least two selected shores, so at most eight are of the first kind. Each omits one of the ten pairs of middle labels, so some pair is never omitted. The 75 shores left give $R\le59/68$ (951 layers).

**$(22,21,20,19,18,17,16,15,14,13,11)/186$.** There are twelve shores, numbered lexicographically from one. At least two are not selected, so one with a number other than eight is not. For each of these eleven omissions the data contain a center and a distribution that separate at least $\frac{26}{45}$ on all remaining shores. By the star bound $R\le\frac{45}{52}$.

## Maximum weight up to $5/42$

Nine types in $\frac9{76}<m\le\frac5{42}$ have an optimal value from a certificate and widths. Six values are below $\frac78$ and one equals $\frac78$. The other two are $\frac{37}{42}$ for $(5^3,4^4,3^3,2)/42$ and $\frac{3085}{3507}$ for $(5^4,4^3,3^2,2^2)/42$. In both let the four classes be ordered by weight. Call a shore mixed if it has the class counts $(2,2,1,0)$. The other shores have the counts $(3,1,0,1)$, $(3,0,2,0)$ or $(1,4,0,0)$. Only the counts $(3,1,0,1)$ involve a lightest label. The vector with values $1,-2,2,-1$ on the four classes has sum zero on all labels, on mixed shores and on shores with counts $(3,1,0,1)$.

**$(5^3,4^4,3^3,2)/42$.** A mixed shore chooses a pair of heavy labels and a label of weight $3$, in nine ways. If one choice does not occur, the bound is $3568/4095$ (870 layers). If all nine occur, the tenth selected shore contains the lightest label and has the counts $(3,1,0,1)$. The vector above then contradicts the rank condition.

**$(5^4,4^3,3^2,2^2)/42$.** A mixed shore chooses a pair of labels of weight $4$ and a label of weight $3$, in six ways. If one choice does not occur, the bound is $28661/32760$ (893 layers). If all six occur, the rank condition requires a selected shore that is not annihilated by the vector. Such a shore has the counts $(3,0,2,0)$ and contains no lightest label. At most three selected shores are left for the two lightest labels, and each contains only one of them. So one of these labels lies in exactly one selected shore. All shores with a lightest label are equivalent, so this shore can be fixed. The bound is $296/341$ (855 layers).

## Maximum weight up to $15/124$

**$(6^3,5^3,4^3,3,2)/50$.** The optimal value with all 51 shores is $\frac78$ (869 layers). A shore with two labels of weight $6$, one of weight $5$ and two of weight $4$ chooses its labels of weight $6$ and $5$ in nine ways. If one choice does not occur, the bound is $283/325$ (852 layers). A shore with three labels of weight $6$, one of weight $5$ and the label of weight $2$ has three choices. If one does not occur, the bound is $971/1120$ (859 layers). All twelve choices need twelve shores, so $R\le\frac{283}{325}$ in ten coordinates.

**$(21,21,20,19,18,16,14,13,12,11,9)/174$.** The optimal value with all 17 shores is $12509/15206<\frac78$ (608 layers).

**$(29,29,28,27,25,24,23,21,13,11,10)/240$.** There are eleven shores and 495 layers. The certificate gives $R\le\frac{49}{64}$. A rational cloud on ten of these shores has norms $\frac{49}{64}$, distances between $\frac{127}{256}$ and $1$, and the prescribed signs. The balance of the signs under the weights shows $\max_i\lVert y_i-c\rVert_1\ge\sum_i\alpha_is_i\cdot(y_i-c)=\frac{49}{64}$ for every center $c$. The value is therefore exact for these weights in ten coordinates.

## What the program checks

The program checks every certificate on all layers of its set of shores, all widths, the counts of shores by class, and the equivalence of the choices under permutations. It also checks the null vectors, the graph statement about three edges, the star bounds and the cloud. All arithmetic is exact. The case distinctions above are written proofs, not a Lean verification.
