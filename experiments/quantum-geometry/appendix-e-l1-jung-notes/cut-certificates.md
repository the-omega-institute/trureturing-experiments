# Weight types and cut certificates

This note supports the interval-by-interval classification in section E.8.1.19.5 of *Geometric Intuition for Quantum Computing*, from $61/540<m\le5/44$ to $18/149<m\le15/124$. The setting is that of the [README](README.md). [weight-types.cpp](weight-types.cpp) finds all weight types, and [cut-certificates.py](cut-certificates.py) checks a bound for each of them.

## Which weight types can occur

Let ten selected shores cover the eleven labels, let $B$ be the matrix with the all-ones row and the shore indicators, and $D=\lvert\det B\rvert>0$. By Cramer's rule the numbers $a_i=2D\alpha_i$ are positive integers with sum $2D$, and they add up to $D$ on every selected shore. Put $A=\max_ia_i=2Dm$, $b_i=A-a_i\ge0$ and $K=5A-D$. Then some $b_i$ is zero and

$$\sum_{i\in S}b_i=K\ \text{ for every selected shore }S,\qquad \sum_ib_i=11A-2D,\qquad 0\le b_i\le K. \qquad (1)$$

The last inequality holds because every label lies in a selected shore.

*Determinants.* The sign matrix obtained by doubling the shore rows and subtracting the all-ones row has determinant $\pm2^{10}D$. By [Orrick's classification](https://doi.org/10.1007/s00184-005-0410-3) (section 6, Table 2), $D\le320$ and $D$ belongs to the set

$$[1,268]\cup[270,276]\cup[278,280]\cup[282,286]\cup\{288,291\}\cup[294,297]\cup\{304,312,315,320\}.$$

*Projected volume.* Subtract $\frac5{11}$ of the first row from each shore row. The centered rows have squared norm $\frac{30}{11}$. Let $\bar b$ be the centered vector $b$ and $\Sigma=11\sum b_i^2-(\sum b_i)^2=11\lVert\bar b\rVert^2$. The product of a centered row with $\bar b$ is $K-\frac5{11}(11A-2D)=-\frac D{11}$, so its projection on the direction of $\bar b$ has squared length $h=\frac{D^2}{11\Sigma}$. In an orthonormal basis of the hyperplane that starts with this direction, the ten rows form a $10\times10$ matrix. Its determinant is $D/\sqrt{11}$ in absolute value. Its first column has squared norm $10h$ and the other nine have squared norms with sum $10(\frac{30}{11}-h)$. Hadamard's inequality and the inequality of the means give $D^2\le110h\bigl[\frac{10}9(\frac{30}{11}-h)\bigr]^9$. Multiplied out this is

$$\Sigma(99\Sigma)^9\le10\,[10(30\Sigma-D^2)]^9,\qquad 30\Sigma>D^2. \qquad (2)$$

*Rank.* All five-label sets with $\sum_{i\in S}b_i=K$, together with the all-ones row, have rank eleven, since the selected shores are among them.

For each interval the program runs through all pairs $(D,A)$ with $m=A/(2D)$ in the interval and lists every sorted vector $b$ with smallest entry zero that satisfies (1) and has an admissible square sum by (2). These are the *candidates* of the table. It keeps those with full rank, which are the *rows*. The *ranges* are the pairs $(D,A)$ for which (2) admits some square sum between $\frac1{11}(\sum b_i)^2$ and $K\sum b_i$. Dividing $a$ by its common factor gives the *weight type*, written as integers over their sum $2N$. Different rows can have the same type.

*How the rank is decided.* A nonzero determinant of the all-ones row and ten of the shores has absolute value at most $320$, so the rank modulo the prime $1009$ equals the rational rank. A row is discarded earlier in two cases. If there are fewer than ten shores, the rank is too small. For the second case, note that $a/\gcd(a)$ is the coprime integer solution of the balance equations, with shore sum $N$. By Cramer's rule every nonzero determinant of the all-ones row and ten shores is a multiple of $N$. If $g$ is a common divisor of $D$ and of some of the $a_i$, then $\gcd(a)$ divides $g$, so $N$ is a multiple of $D/g$. If the rank over the field with two elements is $11-d$, every such determinant is also a multiple of $2^d$. Hence $\operatorname{lcm}(D/g,2^d)\le320$ for a row of full rank, which bounds the number of shores that may depend on earlier ones modulo two. These two tests only save time.

## The bound for a weight type

For each coordinate of a cloud and each threshold on one side of zero, the layer is the set of labels beyond the threshold. Every layer is a nonempty subset of a shore or of its complement. Let $w_U$ be the total width of the thresholds with layer $U$. Then $\sum_{U\ni i}w_U=\lVert y_i\rVert_1=R$, and $\sum_{\lvert U\cap\{i,j\}\rvert=1}w_U=\lVert y_i-y_j\rVert_1\le1$.

Integers $u_i$ and $v_{ij}\ge0$ form a *cut certificate* if

$$\sum_{i\in U}u_i+\sum_{\lvert U\cap\{i,j\}\rvert=1}v_{ij}\ge0 \qquad (3)$$

for every nonempty subset $U$ of an allowed shore or of its complement. Multiplying by $w_U$ and adding gives $R\sum_iu_i+\sum_{i<j}v_{ij}\ge0$. If $\sum u_i<0$, then

$$R\le\frac{\sum_{i<j}v_{ij}}{-\sum_iu_i}. \qquad (4)$$

The certificates are constant on classes of labels of equal weight. A line of `cut-certificates.txt.xz` lists the sorted weights, one coefficient $u$ for each class from the heaviest to the lightest, and one coefficient $v$ for each pair of classes in lexicographic order. The pair of a class with itself is left out if the class has one label. A line without coefficients marks a type that is treated separately in [coordinate-limits.md](coordinate-limits.md) or [fixed-weights-58.md](fixed-weights-58.md).

## Result

The columns are the numbers found by the enumeration, followed by the number of types with a certificate, their layers, the largest bound (4) among them, and the number of other types.

| No. | Interval of $m$ | Ranges | Candidates | Rows | Types | Largest $N$ | Certified | Layers | Largest bound | Other |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | $(61/540,5/44]$ | 75 | 950,257,805 | 324 | 66 | 128 | 65 | 37,028 | $181/207$ | 1 |
| 2 | $(5/44,4/35]$ | 53 | 665,428,250 | 320 | 82 | 136 | 82 | 45,629 | $13401/15320$ | 0 |
| 3 | $(4/35,7/61]$ | 38 | 481,332,061 | 320 | 91 | 122 | 91 | 49,783 | $54655/62464$ | 0 |
| 4 | $(7/61,3/26]$ | 65 | 1,208,779,139 | 1,174 | 286 | 152 | 284 | 157,946 | $44799/51200$ | 2 |
| 5 | $(3/26,7/60]$ | 103 | 2,720,638,121 | 2,209 | 729 | 176 | 728 | 393,350 | $22399/25600$ | 1 |
| 6 | $(7/60,2/17]$ | 88 | 3,734,772,051 | 3,807 | 1,277 | 175 | 1,274 | 687,520 | $44799/51200$ | 3 |
| 7 | $(2/17,9/76]$ | 63 | 3,523,238,195 | 3,879 | 1,365 | 203 | 1,364 | 725,596 | $44799/51200$ | 1 |
| 8 | $(9/76,5/42]$ | 59 | 4,937,612,145 | 5,866 | 1,978 | 210 | 1,969 | 1,050,422 | $28097/32112$ | 9 |
| 9 | $(5/42,11/92]$ | 38 | 2,466,911,788 | 4,367 | 1,724 | 201 | 1,724 | 909,833 | $1786/2043$ | 0 |
| 10 | $(11/92,3/25]$ | 40 | 3,322,606,595 | 5,505 | 2,239 | 200 | 2,238 | 1,187,893 | $445/509$ | 1 |
| 11 | $(3/25,19/158]$ | 19 | 2,833,375,086 | 2,537 | 1,041 | 208 | 1,041 | 545,457 | $440/503$ | 0 |
| 12 | $(19/158,13/108]$ | 13 | 2,617,883,448 | 1,815 | 719 | 212 | 719 | 385,008 | $443/507$ | 0 |
| 13 | $(13/108,23/191]$ | 2 | 138,297,096 | 4 | 4 | 191 | 4 | 1,964 | $215/254$ | 0 |
| 14 | $(23/191,10/83]$ | 6 | 493,815,867 | 1,526 | 617 | 166 | 617 | 324,889 | $443/507$ | 0 |
| 15 | $(10/83,7/58]$ | 22 | 2,985,275,414 | 4,168 | 1,767 | 203 | 1,765 | 935,451 | $114625/131069$ | 2 |
| 16 | $(7/58,18/149]$ | 6 | 961,864,569 | 168 | 168 | 207 | 168 | 82,349 | $27/31$ | 0 |
| 17 | $(18/149,15/124]$ | 13 | 863,417,289 | 3,795 | 1,548 | 215 | 1,547 | 818,388 | $111/127$ | 1 |

The last column counts the types without a line of coefficients. The certificate for the one with maximum weight $29/240$ is in [coordinate-limits.md](coordinate-limits.md).

The interval $\frac{15}{124}<m<\frac18$ contains $54{,}152$ types, with largest $N=270$. The types with $m\le\frac3{28}$ are $(4^5,3^6)/38$, $(7^4,6^3,5^4)/66$, $(3^6,2^5)/28$ and $(6^4,5^4,4^3)/56$. If $m\le\frac1{11}$, all weights are equal and no five of them have sum $\frac12$, so there is no type.

## What the programs check

`weight-types.cpp` repeats the enumeration for the chosen intervals and compares the numbers of ranges, candidates, rows and types, the largest $N$, and a hash of the sorted list of types with the stored table. By default it treats a few short intervals and the types with $m\le\frac3{28}$. The option `--all` runs all nineteen intervals. `cut-certificates.py` reads all $15{,}701$ types, confirms with the same hashes that the list is the one found by the enumeration, and checks inequality (3) for every layer and every certificate in integers. Together with the derivation above this is a computer-assisted proof, not a Lean verification.
