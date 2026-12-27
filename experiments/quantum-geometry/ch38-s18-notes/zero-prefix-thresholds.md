# A threshold for equal and different attitude classes, for every prefix of the zeta zeros

This note supports the paragraph of [section 38.18.4](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md) of *Geometric Intuition for Quantum Computing* on the interval $[2609/24576,1991/16384)$ and on the prefixes from $18568$ to $32768$ zeros. The result is a finite computation for the first 32768 positive ordinates. It says nothing about longer lists. The program `zero-prefix-words.py` certifies the gate words with interval arithmetic. The program `zero-prefix-thresholds.py` does the exact comparison with integers and the standard library.

## The experiment

Choose one of the first $N$ ordinates $\gamma$ uniformly. The signs of $\cos(\gamma\log p)$ and $\cos(2\gamma\log p)$ for $p=2,3,5,7,11,13$ give two gates $(l_0,r_0)$ and $(l_1,r_1)$, with bits as in the [note on address bits](route-address-bits.md). With probability $\frac13$ only the first gate acts, with probability $\frac23$ both act, independently of $\gamma$. The input is a rotation $Q$ and the output is $lQr^{-1}$ with $(l,r)=(l_0,r_0)$ or $(l_1l_0,r_1r_0)$ in $T\times T$, where $T$ is the tetrahedral rotation group with 12 elements. Two non-parallel directed axes are read completely, so the output rotation is known.

Let $V\subset T$ be the group of the half turns about the axes. Let $A_N$ be the largest total variation of the outputs of two inputs in the same class $VQV$, and $B_N$ the smallest one for two inputs in different classes. The rule "same class if the distance is at most $t$" is right for all pairs of inputs if and only if $A_N\le t<B_N$.

## Reduction to finitely many comparisons

Give $(l,r)$ the integer weight $c_N(l,r)$: each ordinate adds $1$ to its first pair and $2$ to its product pair. The total is $3N$.

Inputs in different double cosets $TQT$ have disjoint outputs and distance $1$. So consider the inputs $Q$ and $h\cdot Q$, $h=(h_1,h_2)\in T\times T$, where $(l,r)\cdot Q=lQr^{-1}$. Let $S$ be the stabiliser of $Q$. The outputs correspond to the cosets $gS$, and

$$
6N\cdot d(Q,h\cdot Q)=\sum_{kS}\Bigl|\sum_{g\in kS}c_N(g)-\sum_{gh\in kS}c_N(g)\Bigr| .
$$

The two inputs have the same class if and only if $h\in(V\times V)S$.

**Stabilisers.** $S=\lbrace(l,Q^{-1}lQ)\rbrace$ with $l\in T\cap QTQ^{-1}$. The subgroups of $T$ have the orders $1,2,3,4,12$. If the intersection contains $V$, then $Q^{-1}VQ=V$, so $Q$ permutes the axes, normalises $T$, and $S$ has order 12. There remain at most: the trivial group, $3\cdot3=9$ groups of order 2, $8\cdot8/2=32$ groups of order 3 and 24 graphs of the automorphisms given by the rotations of the cube. All 66 occur. The program finds one $Q$ of each order and obtains the others by multiplying $Q$ on both sides with rotations of the cube.

**The largest same-class distance.** We may write $h=vs$ with $v\in V\times V$ and $s\in S$, and $h\cdot Q=v\cdot Q$. Passing from the trivial stabiliser to $S$ cannot increase the total variation. So $A_N$ is the maximum over the 16 elements $v$ for a free orbit.

**The smallest distance between classes.** $B_N$ is the minimum over the 66 stabilisers and all cosets $hS$ with $h\notin(V\times V)S$. Together there are 1936 comparisons, 16 of the first kind and 1920 of the second.

## All prefixes

Adding one ordinate changes each sum $6N\,d$ by at most $6$: the weight $3$ enters the first and the second inner sum. So the integer $6N(B_N-A_N)$ changes by at most $12$ per step. If its absolute value is $G$ at $N$, its sign stays the same for all further steps up to $\lceil G/12\rceil-1$. The program evaluates all 1936 comparisons at $N$, skips the steps covered by this bound, and continues. In the same way it checks a fixed threshold for all prefixes: for a rational number $t$ the numbers $6N(A_N-t)$ and $6N(B_N-t)$ change by at most $6+6t$ per step.

**Result.** For $N\le32768$ the sign of $B_N-A_N$ is

| sign | $N$ |
| --- | --- |
| negative | $1$ to $18567$, $18572$ to $18573$, $18581$ |
| zero | $18570$, $18580$ |
| positive | $18568$ to $18569$, $18571$, $18574$ to $18579$, $18582$ to $32768$ |

Selected values:

| $N$ | $A_N$ | $B_N$ |
| ---: | --- | --- |
| $4096$ | $959/6144$ | $685/6144$ |
| $18568$ | $3331/27852$ | $2221/18568$ |
| $32768$ | $2609/24576$ | $1991/16384$ |

At $N=18568$ the gap is $1/55704$. A single threshold works for all prefixes from $N_0$ to $32768$ if and only if $N_0\ge18605$. For $N_0=18605$ the common interval is $[2221/18605,668/5595)$. The left end is $A_{18605}$ and the right end is $B_{18650}$. For $N=18604$ the value $A_N=1111/9302$ is already larger than $668/5595$.

First posted as discussion comments on the book repository.
