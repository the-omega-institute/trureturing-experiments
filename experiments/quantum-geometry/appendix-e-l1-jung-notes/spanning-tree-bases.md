# Bases that correspond to spanning trees

This note supports the example $(5^4,4^5,1^2)/42$ in section E.8.1.19.5 of *Geometric Intuition for Quantum Computing*. It shows that the optimal radius over all choices of ten shores for these weights is $89/128$. The setting is that of the [README](README.md), and the program is [spanning-tree-bases.py](spanning-tree-bases.py).

## The bases

A shore has weight $21$. It contains the four heavy labels and one light label, or one heavy label and four of the five middle labels. The two light labels force the two shores of the first kind. A shore of the second kind is an edge of $K_{4,5}$ that joins its heavy label to the middle label it omits.

**Proposition.** Eight shores of the second kind, the two shores of the first kind and the all-ones row have rank eleven exactly when the eight edges form a spanning tree.

*Proof.* The alternating sum of the shores along an even cycle is zero, because each label enters and leaves equally often. Eight edges on nine vertices without a cycle form a spanning tree, so a full-rank choice is a tree. Conversely, let a vector on the labels have sum zero on all eleven rows. Write $x_h$ and $y_k$ for its values on heavy and middle labels, and $Y=\sum_ky_k$. An edge $hk$ gives $x_h+Y-y_k=0$. Two edges at the same heavy label give equal $y_k$, two edges at the same middle label give equal $x_h$. The tree is connected, so all $y_k$ have one value $y$ and all $x_h$ equal $y-5y=-4y$. The light labels then have the value $16y$, and the all-ones row gives $-16y+5y+32y=21y=0$. $\square$

## Radius for a given basis

A layer is a nonempty subset of a selected shore or of its complement. Give each layer $U$ a width $w_U\ge0$ such that the widths of the layers containing any given label add up to $R$, and those of the layers separating any two labels add up to at most one.

**Proposition.** Such widths exist exactly when there is a cloud of diameter at most one with norms $R$ and signs given by the selected shores.

*Proof.* The threshold layers of the coordinates of a cloud give the widths. Conversely, assign each layer to one coordinate and one side of its shore that contains it, and add the signed width in this coordinate to all points of the layer. The increments of a point in one coordinate have the same sign, so its norm is $R$. The distance of two points is at most the total width of the layers separating them. $\square$

The balance $\sum_i\alpha_is_i=0$ shows $\max_i\lVert y_i-c\rVert_1\ge\sum_i\alpha_is_i\cdot(y_i-c)=R$ for every $c$, so $R$ is the radius of the cloud. Multiplying the layer inequalities of a cut certificate $(u,v)$ by the widths and adding them gives $R\le\sum v_{ij}/(-\sum u_i)$.

**Result.** The $32{,}000$ spanning trees of $K_{4,5}$ form 28 classes under permutations of the heavy and of the middle labels. In each class the data file gives a cut certificate and widths with the same value. The largest value is $89/128$, and it occurs in exactly one class. For the double star, in which one heavy label is joined to all middle labels and one middle label to all heavy labels, the value is $13/19$.

## What the program checks

The program lists all sets of eight edges, counts the spanning trees and their classes, and computes the rank for one tree in each class. For each class it checks all $11{,}477$ layer inequalities in total, the widths, and the coordinates of the reconstructed cloud with its norms, distances and signs. This is an exact computation with the written proofs above, not a Lean verification.
