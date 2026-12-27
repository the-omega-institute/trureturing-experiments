# Address bits that separate two routes with equal clocks

This note supports the three paragraphs of [section 38.18.3](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md) of *Geometric Intuition for Quantum Computing* that begin with the two address bits, the miscopied one-bit table, and the relative turn of the laboratory frame. The results are written proofs with finite computations. The program `route-address-bits.py` does the finite part with the standard library. The program `route-address-zero-window.py` certifies the counts from the first 2048 zeta zeros with interval arithmetic.

## 0. The experiment

The address is a divisor $N$ of $30030$. Put $x_p=1$ if $p\nmid N$ and $x_p=0$ otherwise, and number the addresses by $n=\sum_jx_{p_j}2^j$ for $p_j=2,3,5,7,11,13$. The bits $0,1,2$ select the left trigram and the bits $3,4,5$ the right one, bit $1$ for the sign $-$. The gate is $q\mapsto u_aq\bar u_b$. By the [note on the Hopf lifts](hopf-lifts-of-the-taiji-paths.md) the two routes end at $Q=(i-k)/\sqrt2$ (outer semicircle) and at $(1+j)/\sqrt2=Q(-i)$ (S arc). After the gate the images of $i$ and $j$ under the attitude are read, both directed. They form the *report*. Let $O(n),S(n)$ be the reports of the two routes at address $n$.

All reports are pairs of orthogonal signed coordinate axes. The program finds 12 different reports for each route, the same 12 for both, and exactly $384$ ordered pairs $(n,n')$ with $O(n)=S(n')$. Regard address $n$ as an edge from the report $O(n)$ to the report $S(n)$. The resulting graph on the 12 reports has no loops and is bipartite. It has four components with two reports and 8 addresses, where each report occurs 4 times on each route, and one component with four reports and 32 addresses, where each report occurs 8 times on each route.

## 1. Exact address bits

An exactly known function $f(n)$ of the address separates the routes if and only if $f(n)\ne f(n')$ for each of the 384 pairs. Regard two addresses as linked if they form such a pair. This graph has five connected components, all bipartite, so there are exactly $2^5=32$ such functions. The program writes all of them as polynomials modulo 2 in the variables $x_p$. The smallest degree is $3$, and the smallest number of non-constant monomials is $15$.

Two bits separate the routes if at least one of them differs on each of the 384 pairs. The quadratic functions

$$
x_2\oplus x_2x_5\oplus x_3x_5,\qquad x_2\oplus x_3\oplus x_7x_{11}\oplus x_{13}\oplus x_7x_{13}
$$

have this property. They have 8 non-constant monomials in total, and no pair of functions of degree at most two has fewer. For the search one writes a function without constant term as a vector $w\in\mathbb F_2^{21}$, one coordinate for each monomial of degree one or two. Each pair $(n,n')$ gives the vector $v$ of the differences of the monomials, and the condition is $w\cdot v=1$ or $h\cdot v=1$ for all $v$. One of the two functions has at most half of the monomials. The program takes every $w$ with at most four monomials and solves the linear equations $h\cdot v=1$ over all $v$ with $w\cdot v=0$ completely.

**The margin.** For the pair of functions above, two reports of different routes with equal bits have Euclidean distance at least $2$, as vectors with six coordinates. The value $2$ is already attained by the same address $N=7$ on both routes, so no further function of the address can increase it. If each report has a joint Euclidean error below $1$, the nearest possible report with the given bits determines the route. At error $1$ both routes can report the midpoint.

## 2. A miscopied one-bit table

Let $f$ be one of the 32 separating functions. The observer knows a table $g$ and receives the report and $g(n)$. Both routes have probability $\frac12$, and the hidden address is uniform. Let $h$ be the smallest number of addresses where $g$ differs from a separating function.

**Proposition.** For $h\le8$ the least error probability is exactly $h/64$.

*Proof.* Let $f$ be a nearest separating function and let $D$ be the set of the $h$ addresses where $g\ne f$. Let $v$ be a report that occurs $m_v$ times on each route. All addresses with $O(n)=v$ have the same value of $f$, say $t$, and all addresses with $S(n)=v$ have the value $1-t$, because each of the former is linked to each of the latter. If $D$ contains $d$ of the former and $d'$ of the latter, the best decision at the report $v$ makes

$$
\min(m_v-d,d')+\min(d,m_v-d')=\min(d+d',\,2m_v-d-d')
$$

errors out of 128 cases. In a component with 8 addresses $D$ has at most four of them, since $f$ is nearest and may be flipped on a whole component. There $m_v=4$. In the large component $m_v=8\ge h$. So $d+d'\le m_v$ in all cases, and the number of errors is $\sum_v(d+d')=2h$, since each address belongs to two reports. $\square$

At $h=9$ the least error is not a function of $h$ any more. Store a table as a 64-bit number with $g(n)$ in bit $n$. The tables $A=\mathtt{679be64f1fb9f8f0}$ and $B=\mathtt{479be64f1fb9f9f0}$ (hexadecimal) both have $h=9$ and both have 120 ordered pairs $(n,n')$ with equal report and equal label. Their least errors are $16/128$ and $18/128$.

**Addresses from zeta zeros.** Let the address be chosen by an ordinate $\gamma$ of the zeta zeros number $1$ to $2048$, with equal weights: $x_p=1$ if and only if $\cos(\gamma\log p)<0$. The second program encloses all these ordinates and all $6\cdot2048$ cosines in intervals that do not contain zero, and checks with the counting function that no zero is missing. The 64 resulting frequencies are stored in the first program. With them the least errors are $536/4096$ for $A$ and $452/4096$ for $B$, so the order is reversed.

**Mixtures.** With probability $t$ take the address from the zero window and otherwise uniformly. The least error is $\frac12-\frac12\sum_s|O_s(t)-S_s(t)|/2$, where $O_s(t),S_s(t)$ are the probabilities of the complete report $s$ on the two routes. They are affine in $t$. So each summand is piecewise affine with at most one change of sign. Adding the summands from the two end points gives

$$
4096\,(E_B-E_A)=64-156t+\max(0,40t-32)\qquad(0\le t\le1).
$$

This is zero only at $t=16/39$ and negative after it.

## 3. A relative turn of the frame

Keep the frame of the outer route and apply one rotation $G$ to every report of the S arc. We ask for the smallest total variation of the two report distributions over all $G\in SO(3)$. If $G$ maps one report of the S arc to a report of the outer route, it maps an ordered orthonormal pair of signed coordinate axes to another one. It then also maps their cross products to each other, so it is one of the 24 rotations of the cube. For every other $G$ the two distributions have disjoint supports and the total variation is $1$. So 24 cases are enough.

For uniform addresses the minimum is $0$ if only the two axes are recorded, and it is attained by $G=1$. If the label of table $A$ or of table $B$ is recorded too, the minimum is $7/32$ in both cases. For the addresses from the first 2048 zeros and the axes alone, the minimum is $3/256$.

First posted as discussion comments on the book repository.
