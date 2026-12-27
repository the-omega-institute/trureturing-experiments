# Determinant bounds for ten five-label shores

This note supports the bounds $D\le315$ and $D\le312$ in section E.8.1.19.5 of *Geometric Intuition for Quantum Computing*. The program is [determinant-bounds.py](determinant-bounds.py).

Let $D$ be the absolute determinant of the matrix whose rows are the all-ones row and the indicators of ten five-label shores on eleven labels. Doubling the shore rows and subtracting the first row gives a sign matrix $S$ with $\lvert\det S\rvert=2^{10}D$. The literature input is W. P. Orrick, *The maximal $\{-1,1\}$-determinant of order 15*, Metrika 62 (2005), 195–219, [doi:10.1007/s00184-005-0410-3](https://doi.org/10.1007/s00184-005-0410-3). For order eleven it gives the largest determinant $320\cdot2^{10}$ with its three possible Gram matrices in section 4.4, the complete list of values of $D$ in Table 2, and the number of Gram matrices for each large value in Table 3.

## $D\ne320$

Orrick normalizes the Gram matrix $SS^{\mathsf T}$, by changing signs and the order of rows, so that all entries off the diagonal are congruent to $-1$ modulo $4$. At $D=320$ these entries are $-1$ or $3$. The entries $3$ form a graph on the eleven rows. In all three cases it consists of three disjoint edges and a graph on five vertices, which is a complete graph, a path, or a triangle with a tail of two edges. No vertex is isolated.

In our matrix every shore row has five entries $+1$ and six entries $-1$, so its product with the all-ones row is $-1$. The product of two shore rows is $11-2\lvert S\mathbin\triangle S'\rvert$, and $\lvert S\mathbin\triangle S'\rvert$ is even, so it is congruent to $-1$ modulo $4$. The matrix is therefore already normalized. The only change of signs that keeps all entries congruent to $-1$ modulo $4$ is a common one, so the graph is the same as in Orrick's list, and the all-ones row is isolated in it. This is a contradiction. The next value in Table 2 is $315$.

## $D=315$ requires a weight above $1/8$

Table 3 lists one Gram matrix for $D=315$. Ten explicit shores in the program realize this value, so their Gram matrix is the one in the table. It is $G=12I-J+4A$, where $A$ is the adjacency matrix of a graph with two isolated vertices and three disjoint paths on three vertices. Let the all-ones row be the isolated vertex $0$ and $0'$ the other isolated vertex. This is the only possibility up to relabeling, because the all-ones row is isolated.

The weights solve $S\alpha=e_0$, so $\alpha=S^{\mathsf T}G^{-1}e_0$. The first column of $G^{-1}$ is $\frac1{300}$ times $32$ at $0$, $7$ at $0'$, $3$ at the centers of the paths and $6$ at the leaves. For a label $i$ let $s=1$ if it lies in the shore $0'$ and $s=0$ otherwise, and let $W$ be the number of center shores plus twice the number of leaf shores that contain it. Then

$$300\alpha=32+7(2s-1)+(6W-45)=-20+14s+6W,$$

because the center shores contribute $\pm3$ and the leaf shores $\pm6$, with total weight $3\cdot3+6\cdot6=45$.

*Sums of $W$.* Every center or leaf shore meets the shore $0'$ in $\frac{5+5-6}2=2$ labels, because the product of the two rows is $-1$. Hence $\sum W$ over the five labels with $s=1$ is $2(3+2\cdot6)=30$, and over the other six labels it is $3(3+12)=45$. For the sum of squares, two shores share two labels if their rows have product $-1$ and three labels if the product is $3$. With weights $c=1$ for centers and $c=2$ for leaves, $\sum W^2=\sum_{r,r'}c_rc_{r'}\lvert S_r\cap S_{r'}\rvert=5\cdot27+2(15^2-27)+2\cdot6\cdot2=555$. The last term counts the six edges, each with product of weights two and one additional common label.

*The caps.* Suppose all weights are at most $\frac18$, so $300\alpha\le37.5$. For $s=1$ this gives $W\le7$, for $s=0$ it gives $W\le9$, and in both cases $300\alpha\le36$. If a label with $s=0$ had $W\le4$, then the five numerators on a shore containing it would add up to at most $4+4\cdot36=148<150$. As every label lies in a shore, $W\ge5$ for $s=0$.

*The partitions.* The five numbers $7-W$ are nonnegative with sum $5$. The six numbers $9-W$ lie between $0$ and $4$ and have sum $9$. Their squares add up to $555-14\cdot30+5\cdot49-18\cdot45+6\cdot81=56$. For the second group the sum of squares is at most $33$, attained by $4,4,1,0,0,0$. If at most one of the six numbers is four, it is at most $16+9+4=29$. The first group must therefore contribute at least $23$. Partitions of five have sums of squares $25,17,13,11,9,7,5$, so it contributes $25$ and the second group $31$. This value does not occur, since two entries four force $33$ and otherwise the sum is at most $29$. Hence $D=315$ requires a weight above $\frac18$. A radius above $\frac78$ forces all weights below $\frac18$, so this case needs only $D\le312$.

## The first weight above $9/76$

Let $m=A/(2D)$ with an integer $A$. If $m>9/76$, then $k=38A-9D\ge1$ and $m-\frac9{76}=\frac k{76D}$. For $k=1$ we have $D\equiv21\pmod{38}$. The value $287$ is not in Table 2, so $D\le249$. The smallest $m$ above $\frac9{76}$ is therefore $\frac{59}{498}$, attained at $D=249$.

## What the program checks

The program computes the determinants of Orrick's three Gram matrices and confirms that no row is isolated. It checks the determinant, the Gram matrix, the inverse column, the weights and all three sums for the explicit shores. It enumerates the integer partitions and evaluates the last statement for all $D\le320$. The completeness of Orrick's lists is taken from the literature.
