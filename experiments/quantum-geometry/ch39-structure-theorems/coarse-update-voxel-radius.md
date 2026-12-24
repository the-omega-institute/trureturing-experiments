# How far a cell must see: exact block updates in every dimension

Split a cube of side $2n$ into $2^d$ blocks of side $n$ and call a block lit if all its cells are lit. Prescribe a rule for blocks: in the next step a block is lit if it or one of its face neighbours is lit now. We look for a rule on single cells that produces exactly this block rule, for every pattern of lit cells, and that lets each cell look only as far as a fixed distance $r$. How large must $r$ be? This note treats the question in every dimension $d$. For odd $n$ the exact value is $\frac{(d+2)(n-1)}2+1$, and it is already forced by two unlit cells in two blocks next to the block under consideration. For even $n$ a correction appears that comes from balancing the rows of a matrix with entries $\pm1$. It is computed for $d\le9$ and $d=12$. In general it lies between two constant multiples of $\sqrt d$ for $d\ge4$. For even $n$ two unlit cells still decide the radius in dimensions 2, 3 and 5, and in no other dimension.

## 1. The question

[Section 39.16](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s46-discrete-infinitely-nested-unit-cell-universe-gr-qm-selfref-synthesis.md) of *Geometric Intuition for Quantum Computing* models space as a tile of $4\times4\times4$ voxels, divided into eight octants of side 2. An octant counts as occupied if all its eight voxels are. The coarse step $G$ lights every octant that is occupied or has an occupied face neighbour. The section asks for a rule on voxels that induces $G$ on every one of the $2^{64}$ inputs, and it proves that such a rule exists if and only if each voxel may read the voxels up to Manhattan distance 4. [Section 38.49](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s49-fractal-homoiconic-unit-cell-automaton-vs-classical-ca-and-rule110.md) extends this to eight blocks of any side $w$, with the least radius $\lceil(5w-3)/2\rceil$. The lower bound in both proofs uses two holes, that is, two unlit voxels in two different blocks that no single voxel can see at once.

Both results are for three dimensions. So one asks:

1. What is the least radius in dimension $d$? Is 4 a number of three-dimensional space, or a value of a general formula?
2. Do two holes always give the exact radius, or do configurations of three or more holes cost more?

## 2. Definitions

**The cube.** Let $n\ge1$ and $d\ge2$. Let $X=\lbrace0,\dots,2n-1\rbrace^d$, with the Manhattan distance $\lVert p-q\rVert=\sum_k\lvert p_k-q_k\rvert$. Elements of $X$ are *cells*. For $J\in\lbrace0,1\rbrace^d$ the *block* $B_J$ consists of the cells $q$ with $q_k\ge n$ exactly for the $k$ with $J_k=1$. So $B_J$ is a cube of side $n$, and the $2^d$ blocks partition $X$. Let $N[J]$ be the set consisting of $J$ and the $d$ indices that differ from $J$ in one entry.

**Readout and block update.** An *input* is a map $x:X\to\lbrace0,1\rbrace$. A cell with $x_q=1$ is lit. The block $B_J$ is *full* if all its cells are lit. Put

$$
U(x)_J=\bigwedge_{q\in B_J}x_q,\qquad G(b)_J=\bigvee_{I\in N[J]}b_I .
$$

**Rules of radius $r$.** Let $N_r(p)=\lbrace q\in X:\lVert p-q\rVert\le r\rbrace$. A map $T:\lbrace0,1\rbrace^X\to\lbrace0,1\rbrace^X$ is *$r$-local* if $T(x)_p$ depends only on the values $x_q$ with $q\in N_r(p)$. The rule may differ from cell to cell. It *induces* $G$ if

$$
U(T(x))=G(U(x))\qquad\text{for every input }x. \tag{1}
$$

Let $r(n,d)$ be the least $r$ for which some $r$-local $T$ induces $G$. It exists, because for large $r$ every cell sees everything.

**The two reference values.** Put

$$
L=\frac{(d+2)(n-1)}2+1,\qquad P=\Bigl\lceil\frac{(d+2)(n-1)}2\Bigr\rceil+1 .
$$

So $P=L$ if $n$ is odd or $d$ is even, and $P=L+\frac12$ if $n$ is even and $d$ is odd.

**Balancing numbers.** Let $n$ be even. Let $\Omega_n$ be the set of vectors $s\in\mathbb Z^d$ whose entries are odd with $\lvert s_k\rvert\le n-1$, so $\Omega_2=\lbrace1,-1\rbrace^d$. A *sign matrix* has all entries in $\lbrace1,-1\rbrace$. Define

$$
\delta_n(d)=\max_{A}\ \min_{s\in\Omega_n}\ \max_{1\le i\le d}(As)_i,
\qquad
\varepsilon_n(d)=\max_{A,\sigma}\ \min_{s\in\lbrace1,-1\rbrace^d}\ \max\Bigl\lbrace\max_{1\le i\le d}(As)_i,\ \langle\sigma,s\rangle-2n\Bigr\rbrace,
$$

where $A$ runs over the $d\times d$ sign matrices and $\sigma$ over $\lbrace1,-1\rbrace^d$. In words: $\delta_n(d)$ is the best guarantee an opponent gets who writes down $d$ rows of signs, after which we choose $s$ to keep all $d$ products small. The variable $s$ will be the position of a cell in its block, and the rows will be the positions of the holes.

For odd $s_k$ and signs $a_k$ the sum $\sum_ka_ks_k$ has the parity of $d$. So $\delta_n(d)$ and $\varepsilon_n(d)$ have the parity of $d$. Since $\Omega_2\subseteq\Omega_n$, $\delta_n(d)\le\delta_2(d)$. Leaving out $\sigma$ gives $\varepsilon_n(d)\ge\delta_2(d)$, and $\langle\sigma,s\rangle\le d$ gives $\varepsilon_n(d)\le\max\lbrace\delta_2(d),d-2n\rbrace$.

## 3. Results

**Theorem 1.** Let $n\ge1$ and $d\ge2$.

**(A)** $r(n,d)\ge P$, with equality for every odd $n$.

**(B)** For every even $n$

$$
L+\tfrac12\delta_n(d)\ \le\ r(n,d)\ \le\ L+\tfrac12\varepsilon_n(d)\ \le\ L+\tfrac12\max\lbrace\delta_2(d),\,d-2n\rbrace .
$$

So $r(n,d)=L+\frac12\delta_2(d)$ whenever $\delta_n(d)=\delta_2(d)$ and $d\le2n+\delta_2(d)$.

**(C)** For $d\in\lbrace2,\dots,9\rbrace\cup\lbrace12\rbrace$ the number $\delta_n(d)$ is the same for all even $n$, and $r(n,d)=L+\frac12\delta_n(d)$ for all even $n$. The values are

| $d$ | $\delta_n(d)$, $n$ even | $r(n,d)$, $n$ even | $r(n,d)$, $n$ odd | $r(2,d)$ | $r-P$, $n$ even |
| ---: | ---: | --- | --- | ---: | ---: |
| 2 | 0 | $2n-1$ | $2n-1$ | 3 | 0 |
| 3 | 1 | $(5n-2)/2$ | $(5n-3)/2$ | 4 | 0 |
| 4 | 2 | $3n-1$ | $3n-2$ | 5 | 1 |
| 5 | 1 | $(7n-4)/2$ | $(7n-5)/2$ | 5 | 0 |
| 6 | 2 | $4n-2$ | $4n-3$ | 6 | 1 |
| 7 | 3 | $(9n-4)/2$ | $(9n-7)/2$ | 7 | 1 |
| 8 | 2 | $5n-3$ | $5n-4$ | 7 | 1 |
| 9 | 3 | $(11n-6)/2$ | $(11n-9)/2$ | 8 | 1 |
| 12 | 4 | $7n-4$ | $7n-6$ | 10 | 2 |

**(D)** $r(n,d)=P$ if and only if $n$ is odd or $d\in\lbrace2,3,5\rbrace$. For even $n$,

$$
r(n,d)-P\ \ge\ \tfrac12\bigl(j-[d\text{ odd}]\bigr),
$$

where $j$ is the largest integer with $2^j\le d$ and $j\equiv d\pmod2$, and $[d\text{ odd}]$ is 1 for odd $d$ and 0 for even $d$.

For all $n$ and $d$, $P$ is the best lower bound that two holes can give: let $B_0$ be the block with index $(0,\dots,0)$, and take one cell in each of two different blocks among $B_0$ and its $d$ face neighbours. Then some cell of $B_0$ is within distance $P$ of both.

**(E)** For $n=2$ and every $d$, $r(2,d)=L+\frac12\varepsilon_2(d)=\frac d2+2+\frac12\varepsilon_2(d)$.

**(F)** For every even $n$ and every $d\ge3$

$$
\tfrac12\sqrt{d-3}\ \le\ \delta_n(d)\ \le\ 2\bigl(r(n,d)-L\bigr)\ \le\ 6\sqrt{d+1}+1 .
$$

Part (C) for $d=8$ rests on an exhaustive computer search (Lemma 9). The same conclusion follows from a published theorem on covering codes, see Section 8. The last inequality of (F) uses a theorem of Spencer. Everything else is proved below by hand.

**Reading the theorem.** The number 4 for the tile of Section 39.16 is the case $d=3$ of formula (E), which holds in all dimensions. The radius grows by $(d+2)/2$ for each unit of block width. For even $n$ there is a further cost, which stays below a bound independent of $n$ and is of order $\sqrt d$ in the dimension. Two holes give the bound $P$, by the triangle inequality, and never more. For odd $n$ this bound is always sharp. For even $n$ it is sharp in dimensions 2 and 3, fails in dimension 4, is sharp once more in dimension 5, and fails in every dimension from 6 on.

**Example ($n=2$, $d=4$).** Four holes, one in each neighbour of $B_0=\lbrace0,1\rbrace^4$:

$$
h_1=(3,0,1,0),\quad h_2=(1,3,0,1),\quad h_3=(0,0,3,0),\quad h_4=(0,1,0,3).
$$

No two of them are more than 8 apart, and for each pair some cell of $B_0$ is within distance 4 of both. For the four together this fails. For $p\in B_0$ put $s_k=2p_k-1\in\lbrace1,-1\rbrace$, $u=-s_1$ and $v=s_2-s_3+s_4$. Then the distances from $p$ to $h_1,h_2,h_3,h_4$ are $4+\frac12(u+v)$, $4+\frac12(u-v)$, $4-\frac12(u-v)$ and $4-\frac12(u+v)$. None exceeds 4 only if $u+v=u-v=0$, which is impossible because $u$ is odd. The largest of the four is $4+\frac12(\lvert u\rvert+\lvert v\rvert)\ge5$. So radius 4 does not suffice, and $r(2,4)=5$ by (C).

The mechanism is parity. For even $n$ a block has no central cell. All offsets $s_k$ from the centre are odd, and several signed sums of odd numbers cannot always be made zero or negative together.

## 4. Reduction to holes

**Lemma 1.** Fix $J$ and $r$. The following are equivalent.

1. There are functions $f_p$, $p\in B_J$, each depending only on the values of $x$ on $N_r(p)$, with $\bigwedge_{p\in B_J}f_p(x)=\bigvee_{I\in N[J]}\bigwedge_{q\in B_I}x_q$ for every input $x$.
2. For every choice of *holes* $h_I\in B_I$, one for each $I\in N[J]$, there is a cell $p\in B_J$ with $\lVert p-h_I\rVert\le r$ for all $I\in N[J]$.

If they hold, then one may take $f_p(x)=1$ exactly when some $I\in N[J]$ has $x\equiv1$ on $B_I\cap N_r(p)$.

*Proof.* 1 ⇒ 2. Let $x$ be $0$ at the cells $h_I$ and $1$ elsewhere. No block $B_I$ with $I\in N[J]$ is full, so $f_p(x)=0$ for some $p$. Suppose that $\lVert p-h_I\rVert>r$ for some $I$. Let $y$ agree with $x$ on $N_r(p)$ and be 1 elsewhere. The only zero of $x$ in $B_I$ is $h_I$, which lies outside $N_r(p)$. So $B_I$ is full in $y$, and $f_p(y)=1$. But $f_p(y)=f_p(x)=0$ because $f_p$ reads only $N_r(p)$. This is a contradiction.

2 ⇒ 1. Take the $f_p$ of the last sentence of the lemma. If some $B_I$ is full, then every $f_p(x)=1$. If none is full, choose a zero $h_I$ of $x$ in each $B_I$ and take $p$ from 2. Each $B_I\cap N_r(p)$ contains the zero $h_I$, so $f_p(x)=0$. $\square$

At index $J$, equation (1) involves only the outputs $T(x)_p$ with $p\in B_J$. The blocks partition $X$, so an $r$-local $T$ inducing $G$ exists if and only if statement 1 holds for every $J$. The reflection $q_k\mapsto2n-1-q_k$ preserves distances and maps $B_J$ to the block whose index differs from $J$ in entry $k$, and it maps neighbours to neighbours. So statement 2 for one $J$ implies it for all. Write $B_0$ for the block of $J=(0,\dots,0)$ and $B_i$ for its neighbour in direction $i$. This proves the following.

**Lemma 2.**

$$
r(n,d)=\max_{h_0\in B_0,\,h_1\in B_1,\dots,\,h_d\in B_d}\ \ \min_{p\in B_0}\ \ \max_{0\le i\le d}\lVert p-h_i\rVert . \tag{2}
$$

In words: an opponent places one hole in the target block and in each of its $d$ neighbours, and we look for the cell of the target block whose farthest hole is nearest.

The explicit rule in Lemma 1 does not change when the cube is reflected or its axes are permuted, and it never outputs less when more cells are lit. So the least radius is also attained by a monotone rule that commutes with all signed permutations of the axes.

## 5. Distances in centred coordinates

Put $m=(n-1)/2$. Then $L=(d+2)m+1$. For $p\in B_0=\lbrace0,\dots,n-1\rbrace^d$ put $s_k=2p_k-(n-1)$, so that $p_k=m+\frac12s_k$. For even $n$ the map $p\mapsto s$ is a bijection from $B_0$ to $\Omega_n$. The $2^d$ cells with $s\in\lbrace1,-1\rbrace^d$, that is $p_k\in\lbrace\frac n2-1,\frac n2\rbrace$, are the *central cells*. For every $p\in B_0$

$$
\lvert p_k-0\rvert=m+\tfrac12s_k,\qquad\lvert p_k-(n-1)\rvert=m-\tfrac12s_k,\qquad(2n-1)-p_k=3m+1-\tfrac12s_k. \tag{3}
$$

A hole $h_i\in B_i$ with $i\ge1$ has its $i$-th entry in $\lbrace n,\dots,2n-1\rbrace$ and all other entries in $\lbrace0,\dots,n-1\rbrace$. A hole $h_0\in B_0$ has all entries in $\lbrace0,\dots,n-1\rbrace$.

**Lemma 3.** Let $n$ be even.

(a) Let $A$ be a $d\times d$ sign matrix with $A_{ii}=-1$ for all $i$, and let $\sigma\in\lbrace1,-1\rbrace^d$. There are holes $h_0,\dots,h_d$ such that for every $p\in B_0$

$$
\lVert p-h_i\rVert=L+\tfrac12(As)_i\quad(1\le i\le d),\qquad\lVert p-h_0\rVert=L+\tfrac12\bigl(\langle\sigma,s\rangle-2n\bigr).
$$

(b) For all holes $h_0,\dots,h_d$ there are a sign matrix $A$ with $A_{ii}=-1$ and a vector $\sigma\in\lbrace1,-1\rbrace^d$ such that for every central cell $p$

$$
\lVert p-h_i\rVert\le L+\tfrac12(As)_i\quad(1\le i\le d),\qquad\lVert p-h_0\rVert\le L+\tfrac12\bigl(\langle\sigma,s\rangle-2n\bigr).
$$

*Proof.* (a) Let the $i$-th entry of $h_i$ be $2n-1$. For $k\ne i$ let the $k$-th entry of $h_i$ be $0$ if $A_{ik}=1$ and $n-1$ if $A_{ik}=-1$. Let the $k$-th entry of $h_0$ be $0$ if $\sigma_k=1$ and $n-1$ if $\sigma_k=-1$. By (3),

$$
\lVert p-h_i\rVert=3m+1-\tfrac12s_i+\sum_{k\ne i}\bigl(m+\tfrac12A_{ik}s_k\bigr)=(d+2)m+1+\tfrac12(As)_i,
$$

and $\lVert p-h_0\rVert=dm+\frac12\langle\sigma,s\rangle$, where $dm=L-2m-1=L-n$.

(b) Let $h$ be an entry of a hole that lies in $\lbrace0,\dots,n-1\rbrace$, in coordinate $k$. Attach to it the sign $\tau=1$ if $h\le\frac n2-1$ and $\tau=-1$ if $h\ge\frac n2$. For a central cell, $p_k\in\lbrace\frac n2-1,\frac n2\rbrace$. If $\tau=1$, then $h\le p_k$ and $\lvert p_k-h\rvert\le p_k=m+\frac12s_k$. If $\tau=-1$, then $h\ge p_k$ and $\lvert p_k-h\rvert\le n-1-p_k=m-\frac12s_k$. In both cases $\lvert p_k-h\rvert\le m+\frac12\tau s_k$. The $i$-th entry of $h_i$ is at distance at most $(2n-1)-p_i=3m+1-\frac12s_i$ from $p_i$. Let $A$ have the diagonal entries $-1$ and the attached signs elsewhere, let $\sigma$ consist of the signs attached to $h_0$, and add up as in (a). The signs depend on the holes only, so the same $A$ and $\sigma$ serve all central cells. $\square$

*The diagonal is no restriction.* Changing the sign of column $k$ of $A$ and of $\sigma_k$ has the same effect on $As$ and $\langle\sigma,s\rangle$ as changing the sign of $s_k$. This permutes $\Omega_n$ and also $\lbrace1,-1\rbrace^d$. So in the definitions of $\delta_n(d)$ and $\varepsilon_n(d)$ the maximum may be taken over matrices with $A_{ii}=-1$.

## 6. Proof of (A), (B) and (E)

**(A), lower bound.** Take $h_1=(2n-1,0,0,\dots,0)$ and $h_2=(0,2n-1,n-1,\dots,n-1)$, and $h_i$ arbitrary for the other $i$. Then $\lVert h_1-h_2\rVert=2(2n-1)+(d-2)(n-1)=(d+2)(n-1)+2$. By the triangle inequality every cell has distance at least $\frac12(d+2)(n-1)+1$ from $h_1$ or from $h_2$. Distances are integers, so (2) gives $r(n,d)\ge P$.

**(A), equality for odd $n$.** Now $m$ is an integer, and $c=(m,\dots,m)$ is a cell of $B_0$. For any holes, $\lVert c-h_0\rVert\le dm$, because $\lvert m-h\rvert\le m$ for $0\le h\le n-1$. For $i\ge1$, $\lVert c-h_i\rVert\le(2n-1-m)+(d-1)m=(d+2)m+1=L$. So $r(n,d)\le L=P$.

**(B), lower bound.** Choose $A$ with diagonal $-1$ attaining $\delta_n(d)$ and take the holes of Lemma 3(a), with any $\sigma$. Since $s$ runs through $\Omega_n$, (2) gives $r(n,d)\ge L+\frac12\min_{s\in\Omega_n}\max_i(As)_i=L+\frac12\delta_n(d)$.

**(B), upper bound.** Given holes, take $A$ and $\sigma$ from Lemma 3(b). By the definition of $\varepsilon_n(d)$ there is $s\in\lbrace1,-1\rbrace^d$ with $\max_i(As)_i\le\varepsilon_n(d)$ and $\langle\sigma,s\rangle-2n\le\varepsilon_n(d)$. The central cell with this $s$ is within $L+\frac12\varepsilon_n(d)$ of all holes. The last inequality of (B) was noted in Section 2. If $\delta_n(d)=\delta_2(d)$ and $d-2n\le\delta_2(d)$, then the two ends of (B) agree.

**(E).** For $n=2$, $\Omega_2=\lbrace1,-1\rbrace^d$ and all cells of $B_0$ are central. Choose $(A,\sigma)$ with diagonal $-1$ attaining $\varepsilon_2(d)$. The holes of Lemma 3(a) give $r(2,d)\ge L+\frac12\varepsilon_2(d)$, and (B) gives the opposite inequality. For $n=2$, $L=\frac d2+2$. $\square$

## 7. Sign matrices with large value

For the lower bounds we need rows of signs that force a large product for every vector of odd integers, however large its entries. Call a sign matrix $A$ with $D\ge1$ columns *$t$-strong* if $\max_i(Ax)_i\ge t$ for every $x\in\mathbb Z^D$ with all entries odd.

**Lemma 4.** Let $A$ be a $t$-strong sign matrix with $M$ rows and $D$ columns, $M\le d$, $D\le d$ and $D\equiv d\pmod2$. Then $\delta_n(d)\ge t$ for every even $n$.

*Proof.* Replace the last column by $d-D+1$ copies of itself, which is an odd number of copies. The new matrix applied to $s\in\Omega_n$ is $A$ applied to the vector $x$ with $x_k=s_k$ for $k<D$ and $x_D=s_D+s_{D+1}+\dots+s_d$. This $x_D$ is odd, as a sum of an odd number of odd integers. So some product is at least $t$. Adding $d-M$ copies of a row makes the matrix square and does not change the maximum. $\square$

**Lemma 5.** Let $2^j\le d$ and $j\equiv d\pmod2$, $j\ge0$. Then $\delta_n(d)\ge j$ for every even $n$. In particular $\delta_n(d)\ge1$ for odd $d$, and $\delta_n(d)\ge2$ for even $d\ge4$.

*Proof.* For $j\ge1$ take all $2^j$ sign vectors of length $j$ as rows. The largest product with $x$ is $\sum_k\lvert x_k\rvert\ge j$, so this matrix is $j$-strong. For $j=0$ and even $d$ use the two rows $(1,\dots,1)$ and $(-1,\dots,-1)$. The larger product is $\lvert\sum_ks_k\rvert\ge0$. $\square$

**Two codes.** Let $C_5$ and $C_6$ be the matrices with the following rows. The right-hand columns show the same rows as binary words, with $1$ for the sign $-$, cut into a head and a tail.

| row | $C_5$ | word | | row | $C_6$ | word |
| ---: | --- | --- | --- | ---: | --- | --- |
| 1 | `+++++` | `00 000` | | 1 | `++++++` | `000 000` |
| 2 | `-++++` | `10 000` | | 2 | `-+++++` | `100 000` |
| 3 | `+-+++` | `01 000` | | 3 | `++-+++` | `001 000` |
| 4 | `----+` | `11 110` | | 4 | `----++` | `111 100` |
| 5 | `---+-` | `11 101` | | 5 | `+-+--+` | `010 110` |
| 6 | `--+--` | `11 011` | | 6 | `-+---+` | `101 110` |
| 7 | `++---` | `00 111` | | 7 | `+-+-+-` | `010 101` |
| | | | | 8 | `-+--+-` | `101 101` |
| | | | | 9 | `--++--` | `110 011` |
| | | | | 10 | `+--+--` | `011 011` |
| | | | | 11 | `---+--` | `111 011` |
| | | | | 12 | `+++---` | `000 111` |

**Lemma 6.** $C_5$ is 3-strong and $C_6$ is 4-strong. Hence, for every even $n$, $\delta_n(d)\ge3$ for odd $d\ge7$ and $\delta_n(d)\ge4$ for even $d\ge12$.

*Proof.* The product of two sign vectors of length $D$ is $D-2\rho$, where $\rho$ is the number of places in which they differ.

*Step 1: covering.* Every binary word of length 5 differs in at most one place from a word of $C_5$. This is read off by the number of ones in the tail.

- Tail $000$: heads $00,10,01$ occur, and head $11$ differs from $10$ in one place.
- Tail with one $1$: for heads $00,10,01$ change this $1$ to $0$. For head $11$ change a $0$ of the tail to $1$.
- Tail with two $1$s: head $11$ occurs with this tail, which serves heads $11,10,01$. For head $00$ change the $0$ of the tail to $1$.
- Tail $111$: head $00$ occurs, which serves heads $00,10,01$. For head $11$ change a $1$ of the tail to $0$.

Every binary word of length 6 differs in at most one place from a word of $C_6$:

| tail | heads served by words with the same tail | remaining heads, served by words whose tail differs in one place |
| --- | --- | --- |
| `000` | all except `111` | `111` by `111 100` |
| `100` | `111`, `011`, `101`, `110` | `000`, `100`, `001` by tail `000`; `010` by `010 110` |
| `010` | none | `000`, `100`, `001` by tail `000`; `010`, `101` by tail `110`; `110`, `011`, `111` by tail `011` |
| `001` | none | `000`, `100`, `001` by tail `000`; `010`, `101` by tail `101`; `110`, `011`, `111` by tail `011` |
| `110`, `101` | all: each head differs from `010` or from `101` in at most one place | |
| `011` | all except `000` | `000` by `000 111` |
| `111` | `000`, `100`, `010`, `001` | `101` by `101 110`; `110`, `011`, `111` by tail `011` |

So for $x\in\lbrace1,-1\rbrace^5$ some product with a row of $C_5$ is at least $5-2=3$, and for $x\in\lbrace1,-1\rbrace^6$ some product with a row of $C_6$ is at least $6-2=4$.

*Step 2: large entries do not help.* Write $c_1,c_2,\dots$ for the rows and $e_k$ for the unit vectors. Direct addition gives, for $C_5$,

$$
c_3+c_7=2e_1,\quad 2c_2+c_4+c_5+c_6+c_7=-4e_1,\quad c_1+c_6=2e_3,\quad c_1+c_4+c_5+c_7=-2e_3,
$$

and for $C_6$

$$
\begin{aligned}
2c_3+c_5+c_7+c_{10}+c_{12}&=6e_1, & 2c_2+2c_3+c_6+c_8+c_{11}+3c_{12}&=8e_2,\\
c_2+c_{10}&=2e_4,\qquad c_6+c_7=-2e_4, & 2c_2+2c_3+c_4+3c_7+c_8+c_{11}&=8e_5.
\end{aligned}
$$

The set of rows of $C_5$ does not change when coordinates 1 and 2 are exchanged or coordinates 3, 4, 5 are permuted. So there are identities of the same shape, with the same coefficients, for all ten vectors $\pm e_k$. The set of rows of $C_6$ does not change when coordinates 1 and 3 are exchanged, when 5 and 6 are exchanged, or when the signs of all coordinates except the fourth are changed. (In words: the last operation complements the head and adds `011` to the tail.) These operations carry the five identities to all twelve vectors $\pm e_k$.

Let $x$ be a vector of odd integers and suppose that all products $\langle c_i,x\rangle$ are at most $b$, with $b=1$ for $C_5$ and $b=2$ for $C_6$. Divide the identity for $\pm e_k$ by the absolute value of its right-hand coefficient. It writes $\pm x_k$ as a combination of products with nonnegative weights of total $w$, so $\pm x_k\le bw$. For $C_5$ the totals are $1,\frac32,1,2$. For $C_6$ they are $1,\frac54,1,1,\frac54$. In all cases $bw<3$. Since $x_k$ is odd, $\lvert x_k\rvert=1$. So $x$ has entries $\pm1$, and Step 1 gives a product of at least $b+2$, a contradiction. So some product exceeds $b$. The products have the parity of the number of columns, so it is at least $b+2$, which is 3 for $C_5$ and 4 for $C_6$.

*Conclusion.* Apply Lemma 4 with $(M,D)=(7,5)$ and $(12,6)$. $\square$

**Lemma 7.** For every even $n$ and every $d\ge3$, $\delta_n(d)\ge\frac12\sqrt{d-3}$.

*Proof.* For $d=3$ the right side is 0 and Lemma 5 applies. Let $d\ge4$ and let $D\ge2$ be the largest power of 2 with $2D\le d$. Then $4D>d$. Let $H$ be a $D\times D$ sign matrix with orthogonal columns (Sylvester's construction: start from $(1)$ and pass from $H$ to $\begin{pmatrix}H&H\cr H&-H\end{pmatrix}$).

*Even $d$.* The columns of $H$ are orthogonal of squared length $D$, so for odd $x$ the sum of the squares of the $D$ entries of $Hx$ is $D\sum_kx_k^2\ge D^2$. Some entry has absolute value at least $\sqrt D$. So the matrix whose rows are the rows of $H$ and of $-H$ is $\sqrt D$-strong. It has $2D\le d$ rows and $D$ columns, and $D$ is even. By Lemma 4, $\delta_n(d)\ge\sqrt D>\frac12\sqrt d$.

*Odd $d$.* Delete one column of $H$. The same computation gives $D\sum_{k\le D-1}x_k^2\ge D(D-1)$, so some entry has absolute value at least $\sqrt{D-1}$. Now there are $D-1$ columns, an odd number. By Lemma 4, $\delta_n(d)\ge\sqrt{D-1}$. Since $4D>d$ and $d$ is odd, $4D\ge d+1$, so $D-1\ge\frac14(d-3)$. $\square$

## 8. Upper bounds from covering codes

Identify sign vectors of length $d$ with binary words in $\mathbb F_2^d$. A *ball* of radius $\rho$ about a word consists of the words that differ from it in at most $\rho$ places. It has $V(d,\rho)=\sum_{j\le\rho}\binom dj$ elements, and it is empty for $\rho<0$. The *covering number* $K(d,\rho)$ is the least number of balls of radius $\rho$ that cover $\mathbb F_2^d$.

**Lemma 8.** Let $t\equiv d\pmod2$ and $\rho=\frac12(d-t)$.

(a) $\delta_2(d)\ge t$ if and only if $\mathbb F_2^d$ is covered by $d$ balls of radius $\rho$, that is, $K(d,\rho)\le d$.

(b) For even $n$, $\varepsilon_n(d)\ge t$ if and only if $\mathbb F_2^d$ is covered by $d$ balls of radius $\rho$ and one further ball of radius $\rho-n$.

*Proof.* For sign vectors, $\langle a,s\rangle\ge t$ means that $a$ and $s$ differ in at most $\frac12(d-t)=\rho$ places, and $\langle\sigma,s\rangle-2n\ge t$ means that $\sigma$ and $s$ differ in at most $\rho-n$ places. $\delta_2(d)\ge t$ says that there are $d$ rows such that every $s$ satisfies the first condition for some row, and (b) is the same with $\sigma$ added. $\square$

*Counting.* A cover needs enough elements. For $t=\delta+2$ with the values $\delta$ of the table in (C), $\rho=\frac12(d-\delta)-1$ and

| $d$ | 2 | 3 | 4 | 5 | 6 | 7 | 9 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $\delta$ | 0 | 1 | 2 | 1 | 2 | 3 | 3 | 4 |
| $\rho$ | 0 | 0 | 0 | 1 | 1 | 1 | 2 | 3 |
| $d\,V(d,\rho)$ | 2 | 3 | 4 | 30 | 42 | 56 | 414 | 3588 |
| $2^d$ | 4 | 8 | 16 | 32 | 64 | 128 | 512 | 4096 |

So $\delta_2(d)<\delta+2$, and by parity $\delta_2(d)\le\delta$, for these eight dimensions. For $d=9$ and $d=12$ with $n=2$, part (b) needs an additional ball of radius $0$ and $1$. Then $414+1=415<512$ and $3588+13=3601<4096$. So $\varepsilon_2(9)\le3$ and $\varepsilon_2(12)\le4$.

For $d=8$ the count does not decide, because $8\,V(8,2)=296\ge256$.

**Lemma 9 (computer search).** Eight balls of radius 2 do not cover $\mathbb F_2^8\setminus\lbrace0\rbrace$.

Consequently $\delta_2(8)\le2$ and $\varepsilon_2(8)\le2$. If $\varepsilon_2(8)\ge4$, then by Lemma 8(b) eight balls of radius 2 and one ball of radius 0 cover $\mathbb F_2^8$. Translate the cover so that the ball of radius 0 is $\lbrace0\rbrace$. This contradicts Lemma 9. Since $\delta_2(8)\le\varepsilon_2(8)$, both claims follow.

*The search.* Suppose that words $w_1,\dots,w_j$ have been chosen as centres, that $U$ is the set of words other than 0 not yet covered, and that $k=8-j$ centres remain. Let $x$ be the least word of $U$ in the numerical order. Every completion contains a centre $y$ that differs from $x$ in at most 2 places, and the search tries these $y$.

- *Symmetry.* A permutation of the eight coordinates that fixes $x$ and $w_1,\dots,w_j$ preserves distances and fixes the word 0. So it maps $U$ to itself and maps completions containing $y$ to completions containing the image of $y$. It is enough to try one $y$ from each orbit of these permutations. Two coordinates can be exchanged if $x,w_1,\dots,w_j$ agree on them. So the orbit of $y$ is given by the number of ones of $y$ in each class of such coordinates.
- *Cutting.* Let the gain of a word be the number of elements of $U$ in its ball. Gains only shrink as further centres are chosen. So if the $k$ largest gains add up to less than $\lvert U\rvert$, there is no completion. In the same way a candidate $y$ is dropped if its gain plus the $k-1$ largest gains is less than $\lvert U\rvert$.

The search ends without a cover. The program runs it twice, with the symmetry reduction at every level and with the reduction for the first two centres only, so that the second run depends much less on the symmetry argument. The same routine finds covers with $K(5,1)=7$, $K(6,1)=12$ and $K(7,2)=7$ words and finds none with one word less.

*The same from the literature.* U. Blass and S. Litsyn proved $K(8,2)=12$. If eight balls of radius 2 covered all words except 0, then these and the ball of radius 2 about 0 would be nine balls covering $\mathbb F_2^8$, a contradiction. So Lemma 9 also follows from their theorem.

## 9. Proof of (C), (D) and (F)

**(C).** *Values.* $\delta_n(d)\le\delta_2(d)$, so the upper bounds of Section 8 hold for all even $n$. The lower bounds are Lemma 5 for $d=2,3,4,5,6,8$, with $j=0,1,2,1,2,2$, and Lemma 6 for $d=7,9,12$.

*Radii.* By (B) it suffices that $\varepsilon_n(d)=\delta_2(d)$. This holds if $d\le2n+\delta_2(d)$. For $d\le7$ this is true for every $n\ge2$, since $4+\delta_2(d)=4,5,6,5,6,7$ for $d=2,\dots,7$. For $d=8,9,12$ it is true for $n\ge4$, since $8+\delta_2(d)=10,11,12$. For $n=2$ and $d=8,9,12$, Section 8 gives $\varepsilon_2(d)\le\delta_2(d)$. Inserting $\delta$ in $L+\frac12\delta$ gives the table. For odd $n$ the table shows $L$.

**(D).** Odd $n$ is (A). Let $n$ be even, so that $P=L+\frac12[d\text{ odd}]$. For $d=2,3,5$, (C) gives $r=L+\frac12[d\text{ odd}]=P$. For even $d\ge4$, Lemma 5 gives $\delta_n(d)\ge2$ and $r\ge L+1=P+1$. For odd $d\ge7$, Lemma 6 gives $\delta_n(d)\ge3$ and $r\ge L+\frac32=P+1$. The bound with $j$ is (B) with Lemma 5.

*Two holes.* For odd $n$ the centre of $B_0$ is within $P$ of every hole, by (A). Let $n$ be even, let $a$ and $b$ be the sign vectors that Lemma 3(b) attaches to the two holes (rows of $A$, or $\sigma$ for a hole in $B_0$), and let $E$ be the set of coordinates in which $a$ and $b$ agree. For $s\in\lbrace1,-1\rbrace^d$ put $e=\sum_{k\in E}a_ks_k$ and $f=\sum_{k\notin E}a_ks_k$. Then $\langle a,s\rangle=e+f$ and $\langle b,s\rangle=e-f$. The two sums involve different entries of $s$, so they can be prescribed independently. Choose $e=0$ if $\lvert E\rvert$ is even and $e=-1$ if it is odd. Choose $f=0$ if $d-\lvert E\rvert$ is even and $f=1$ if it is odd. Then $e+\lvert f\rvert\le1$, with equality only if $\lvert E\rvert$ is even and $d-\lvert E\rvert$ is odd, so only for odd $d$. Hence both products are at most $[d\text{ odd}]$. By Lemma 3(b) the central cell with this $s$ is within $L+\frac12[d\text{ odd}]=P$ of both holes.

**(F).** The first inequality is Lemma 7 and the second is (B). For the third, let $A$ and $\sigma$ be given. Form the $(d+1)\times(d+1)$ sign matrix whose rows are the $d$ rows of $A$ and the row $\sigma$, each followed by a last entry 1. Spencer's theorem says that for any $N$ linear forms in $N$ variables with coefficients of absolute value at most 1 there is a sign vector at which all forms have absolute value at most $6\sqrt N$. With $N=d+1$ we get $s\in\lbrace1,-1\rbrace^d$ and a sign $s_{d+1}$ such that $\lvert\langle a,s\rangle+s_{d+1}\rvert\le6\sqrt{d+1}$ for every row $a$ of $A$ and for $a=\sigma$. So $\max_i(As)_i\le6\sqrt{d+1}+1$ and $\langle\sigma,s\rangle-2n\le6\sqrt{d+1}+1$. Hence $\varepsilon_n(d)\le6\sqrt{d+1}+1$, and (B) gives $2(r-L)\le\varepsilon_n(d)$. $\square$

**Remark (why $\Omega_n$ and $\lbrace1,-1\rbrace^d$ both occur).** In the lower bound the cell may lie anywhere in its block, and a wider block offers more cells. In the upper bound only the central cells are used, because Lemma 3(b) needs one sign per hole coordinate that works for all cells considered. For a single matrix the two minima can differ. The rows $(+,+,+),(+,+,-),(+,-,+),(+,-,-)$ have largest product $x_1+\lvert x_2\rvert+\lvert x_3\rvert$. Its minimum is $1$ over entries $\pm1$ and $-5$ over odd entries up to $7$. The strong matrices of Section 7 are chosen so that this does not happen. We do not know a dimension with $\delta_n(d)<\delta_2(d)$.

## 10. Further dimensions

Published covering numbers settle three more dimensions. These statements depend on computations in the cited sources that were not repeated here.

- **$d=10$.** G. Kéri and P. R. J. Östergård proved $K(10,3)=12$. If $\varepsilon_n(10)\ge4$, then Lemma 8(b) gives a cover of $\mathbb F_2^{10}$ by ten balls of radius 3 and one ball of radius $3-n\le1$, so by eleven balls of radius 3, a contradiction. With Lemma 5, $\delta_n(10)=\varepsilon_n(10)=2$ and $r(n,10)=6n-4$ for every even $n$.
- **$d=11$.** Deleting a coordinate turns a cover of $\mathbb F_2^{11}$ into one of $\mathbb F_2^{10}$ with the same radius and number of balls, so $K(11,3)\ge12$. For even $n\ge4$ the extra ball in Lemma 8(b) is empty, so $\varepsilon_n(11)<5$. For $n=2$ it has radius 1, and one needs $K(11,3)\ge13$. Kéri's tables give $K(11,3)\ge15$. With Lemma 6, $\delta_n(11)=\varepsilon_n(11)=3$ and $r(n,11)=(13n-8)/2$ for every even $n$.
- **$d=14$.** Kéri's tables give $K(14,4)\ge16$. If $\varepsilon_n(14)\ge6$, fifteen balls of radius 4 would cover $\mathbb F_2^{14}$. With Lemma 6, $\delta_n(14)=\varepsilon_n(14)=4$ and $r(n,14)=8n-5$ for every even $n$.

The first open case is $d=13$. There $\delta_2(13)$ is 3 or 5, because 7 is excluded by the count $13\,V(13,3)=4914<2^{13}$. By Lemma 8(a) it is 5 exactly if $K(13,4)\le13$. The tables give only $12\le K(13,4)\le16$. In general the following are open here:

- whether $\delta_n(d)=\delta_2(d)$ for all even $n$ and all $d$;
- the exact radius for $d=13$ and $d\ge15$ with even $n$; (B) and (F) give bounds;
- the best constants in (F).

## 11. Literature and what is new

- Lemma 1 is a special case of a theorem checked by the Lean kernel, [`NonlinearOctantLocality.realizes_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/ConceptDynamics/Sufficiency/NonlinearOctantLocality.lean#L105), which treats arbitrary families of input blocks and visible sets. The case $n=2$, $d=3$ is [`NonlinearOctantLocality.radius_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/ConceptDynamics/Sufficiency/NonlinearOctantLocality.lean#L269). The case $d=3$ for every width is [`WideOctantLocality.radius_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/ConceptDynamics/Sufficiency/WideOctantLocality.lean#L219), with radius $2w-1+\lfloor w/2\rfloor=\lceil(5w-3)/2\rceil$. Theorem 1 agrees with it at $d=3$. The other statements of this note are proved here on paper.
- Covering codes are treated in G. Cohen, I. Honkala, S. Litsyn and A. Lobstein, *Covering Codes*, North-Holland, 1997. The counting argument of Section 8 is the sphere-covering bound. Bounds for $K(n,R)$ with $n\le33$ are collected in G. Kéri, [*Tables for bounds on covering codes*](https://old.sztaki.hu/~keri/codes/index.htm), binary table of 2009. According to these tables $K(5,1)=7$ is due to O. Taussky and J. Todd, *Covering theorems for groups*, Annales de la Société Polonaise de Mathématique 21 (1948), 303–305, and $K(6,1)=12$ to R. G. Stanton and J. G. Kalbfleisch, *Covering problems for dichotomized matchings*, Aequationes Mathematicae 1 (1968), 94–103, [doi:10.1007/BF01817562](https://doi.org/10.1007/BF01817562), and *Intersection inequalities for the covering problem*, SIAM Journal on Applied Mathematics 17 (1969), 1311–1316. The code $C_5$ is an optimal code for $K(5,1)$ and $C_6$ one for $K(6,1)$.
- $K(8,2)=12$ is the theorem of U. Blass and S. Litsyn, *The smallest covering code of length 8 and radius 2 has 12 words*, Ars Combinatoria 52 (1999), 309–318. $K(10,3)=12$ is proved in G. Kéri and P. R. J. Östergård, *On the minimum size of binary codes with length $2R+4$ and covering radius $R$*, Designs, Codes and Cryptography 48 (2008), 165–169, [doi:10.1007/s10623-007-9156-4](https://doi.org/10.1007/s10623-007-9156-4). The bound $K(14,4)\ge16$ is attributed in Kéri's tables to M. C. Bhandari, K. K. P. Chanduka and A. K. Lal, *On lower bounds for covering codes*, Designs, Codes and Cryptography 15 (1998), 237–243, [doi:10.1023/A:1008364924033](https://doi.org/10.1023/A:1008364924033).
- $K(2R+3,R)=7$ for all $R\ge1$ is due to G. D. Cohen, A. C. Lobstein and N. J. A. Sloane, *Further results on the covering radius of codes*, IEEE Transactions on Information Theory 32 (1986), 680–694, [doi:10.1109/TIT.1986.1057227](https://doi.org/10.1109/TIT.1986.1057227). By Lemma 8(a) this says that for odd $d$ one has $\delta_2(d)\ge3$ exactly for $d\ge7$, in agreement with (D). Lemma 6 adds that the bound also holds for vectors with arbitrary odd entries.
- The upper bound in (F) is J. Spencer, *Six standard deviations suffice*, Transactions of the American Mathematical Society 289 (1985), 679–706, [doi:10.1090/S0002-9947-1985-0784009-0](https://doi.org/10.1090/S0002-9947-1985-0784009-0). A recent preprint replaces $6\sqrt N$ by $3\sqrt N+4$: V. Reis and Z. Song, *Three standard deviations suffice while one does not*, 2026, [arXiv:2609.34471](https://arxiv.org/abs/2609.34471). This would lower the constant in (F) accordingly. That a Hadamard matrix forces absolute value $\sqrt N$ on every sign vector is due to J. E. Olson and J. H. Spencer, *Balancing families of sets*, Journal of Combinatorial Theory, Series A 25 (1978), 29–37, [doi:10.1016/0097-3165(78)90028-6](https://doi.org/10.1016/0097-3165%2878%2990028-6). Lemma 7 adapts this to a one-sided maximum and to vectors with arbitrary odd entries.

New here are the reduction of the radius in dimension $d$ to the two balancing numbers (Lemma 3 and part (B)), the values of $\delta_n(d)$ for all even $n$ in nine dimensions and the resulting radii, the classification (D) of the dimensions in which two holes decide the radius, the exact formula (E) for blocks of side 2, and the order $\sqrt d$ of the correction in (F). We know of no earlier source for these statements. The search was limited, and no claim of priority is made.

## 12. Finite checks

The program [coarse-update-voxel-radius.py](coarse-update-voxel-radius.py) uses only the Python standard library (3.10 or later) and exact arithmetic, reads no files and uses one fixed random seed. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/coarse-update-voxel-radius.py
```

It prints one line per check and ends with `49 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 20 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| definition of $r(n,d)$ | least radius computed from (1) over all inputs on the target block and its neighbours, without Lemma 1, for $n=1$, $d\le6$ and for $n=d=2$. The explicit rule of Lemma 1 on all 65536 inputs of the $4\times4$ square: radius 3 works and radius 2 does not |
| formula (2) and Theorem 1(A), (C) | exhaustive search over all hole tuples, with no use of Lemma 3: $d=2$, $n\le8$; $d=3$, $n\le7$; $d=4$, $n\le5$; $d=5$ and $d=6$, $n\le3$; $d=7$, $n\le2$ |
| lower bound in (B) | the holes of Lemma 3(a) for the matrices of Section 7, with the largest distance minimised over all cells of $B_0$: $n=2$, $d\le14$; $n=4$, $d\le8$; $n=6$, $d\le6$; $n=8$, $d\le5$. The example of Section 3. The two holes of (A) |
| two holes in (D) | the greatest bound over all pairs of holes in different blocks equals $P$: $d=2$, $n\le7$; $d=3$, $n\le4$; $d=4$, $n\le3$; $d=5$ and $d=6$, $n\le2$ |
| Lemma 3 | formulas (3) and the one-coordinate inequality of (b) for even $n\le60$; the estimates of (b) for 400 random hole tuples at all central cells |
| Lemma 6 | Step 1 for all 32 and 64 sign vectors; the nine identities in exact fractions, the symmetries, and that they reach all $\pm e_k$; independently, the least maximum over all odd vectors with entries up to 9 for $C_5$ and up to 5 for $C_6$ |
| Lemma 7 | orthogonality for orders 2 to 64; least maxima for orders 4 and 8 on small boxes; the comparison of the bound with $\frac12\sqrt{d-3}$ and with the $j$ of (D) for $4\le d\le5000$ |
| $\delta_n(d)$ and $\varepsilon_2(d)$ | exhaustive search over all matrices: $\delta_2$ for $d\le7$, $\delta_4$ for $d\le6$, $\delta_6$ for $d\le5$, $\varepsilon_2$ for $d\le7$ |
| Section 8 | the counts; the search of Lemma 9 in both versions; the test cases $K(5,1)=7$, $K(6,1)=12$, $K(7,2)=7$ |
| closed formulas | the table of (C) against $L+\frac12\delta$ for even $n\le100$; the case $d=3$ against $2n-1+\lfloor n/2\rfloor$ for $n\le100$; the radii and the count used in Section 10 |

Lemma 9 is the only step whose proof is a computation. The other checks test statements that are proved above for all $n$ and $d$. Not covered by the program are the published covering numbers used in Section 10, Spencer's theorem, the values for $d=8,9,12$ by a direct search over hole tuples, and the general statements beyond the ranges listed.
