# Towers of tiles that obey the same scale law at every level

Nest cubes of $4\times4\times4$ cells inside each other without end, so that one $2\times2\times2$ window of each cube summarises the cube one level finer. Let light spread by one cell per tick on every level. The picture is the same on all levels if one tick on the coarser level always matches two ticks on the finer one. This note determines which towers have this property at every level and at all times. The condition is an exact relation between distances on neighbouring levels. The towers that satisfy it form a shift of finite type. They exist in abundance, with about 48.26 free bits per level, but the towers that are only compatible have 56, so a compatible tower whose free bits are chosen at random obeys the law with probability zero. Read from fine to coarse, a tower that obeys the law can stay completely full, or keep one of three single cells, up to some level or for ever. It leaves such a state at most once and, after two levels of transition, lives in one mixing class of 348 distance patterns. The criterion and a large explicit family hold for every zoom factor and every dimension. The towers with one lit cell per level are classified for zoom factor 2 in every dimension, and for larger zoom factors below a dimension that is determined exactly.

## 1. The question

[Section 39.16](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s46-discrete-infinitely-nested-unit-cell-universe-gr-qm-selfref-synthesis.md) of *Geometric Intuition for Quantum Computing* models space as a tile of $4\times4\times4$ cells, stored as a 64-bit word, nested in a larger tile without end. Cell $(x,y,z)$ is bit $x+4y+16z$. The eight cells of $\lbrace2,3\rbrace^3$ form the *window*. The tile also splits into eight blocks of $2\times2\times2$ cells, its *octants*. Number both by $J=J_x+2J_y+4J_z$ with $J_x,J_y,J_z\in\lbrace0,1\rbrace$: window cell $J$ is $(2+J_x,2+J_y,2+J_z)$, and octant $J$ has the lowest cell $(2J_x,2J_y,2J_z)$. $\mathsf{PEXT}_{42}(w)$ is the 8-bit word read in the window of $w$, and $\mathsf{Coarsen}_\forall(w)$ is the 8-bit word whose bit $J$ says that octant $J$ of $w$ is completely lit. Equation (39.16.1) defines the space $\Omega_\infty$ of two-sided towers $(w_k)_{k\in\mathbb Z}$ with $\mathsf{PEXT}_{42}(w_k)=\mathsf{Coarsen}_\forall(w_{k-1})$ for all $k$. So $w_{k-1}$ is one level finer than $w_k$.

Let $F$ be the step in which every lit cell also lights its at most six face neighbours in the tile. Equation (39.16.2) of the book states that one step on the coarser level matches two steps on the finer one, for 256 pairs of a special form, one for each 8-bit word $W$: the coarser word $\mathsf{PDEP}_{42}(W)$ shows $W$ in its window and is empty outside, and the finer word $\mathsf{Inflate}(W)$ consists of the full octants $J$ with bit $J$ of $W$ equal to 1. The book reads this as a signal speed that is the same on every level. It also shows a finer word for which the match fails. This leaves open what happens along a whole tower.

1. Which towers satisfy $\mathsf{PEXT}_{42}(F^tw_k)=\mathsf{Coarsen}_\forall(F^{2t}w_{k-1})$ for all $k\in\mathbb Z$ and all $t\ge0$?
2. How many are there, compared with $\Omega_\infty$? Which of them are the same on every level?
3. How does the answer depend on the number 2 and on the dimension 3?

The note on [towers of nested tiles](nested-tile-towers.md) describes $\Omega_\infty$ itself. Its Proposition 4 contains the criterion of Theorem 1(a) below for zoom factor 2 and shows that the special form cannot hold at every level of a nonzero tower. The remark after its proof contains Theorem 7 below for the tile of the book. The present note starts from there and describes the solutions.

## 2. Definitions

Fix integers $b\ge2$, the *zoom factor*, and $d\ge1$, the *dimension*. The book has $b=2$, $d=3$.

**Tile.** $n=b^2$, $o=b(b-1)$, $[b]=\lbrace0,\dots,b-1\rbrace$. The tile is $T=\lbrace0,\dots,n-1\rbrace^d$. Distances are Manhattan distances $\lvert p-q\rvert=\sum_a\lvert p_a-q_a\rvert$. The unit vectors are $e_1,\dots,e_d$, and $\mathbf 1=(1,\dots,1)$.

**Blocks and window.** For $J\in[b]^d$ the *block* $O_J=bJ+[b]^d$ and the *window cell* $v_J=o\mathbf 1+J$. The $b^d$ blocks partition $T$. Put $\tau=(b-1)\mathbf 1$. Since $b\tau=o\mathbf 1$, the block $O_\tau$ is the window $\lbrace v_J\rbrace$. The *corner* is $z=v_\tau=(n-1)\mathbf 1$.

**Step and distance.** $F(S)$ is $S\subseteq T$ together with all cells of $T$ at distance 1 from a cell of $S$. $\mathrm{dist}(S,p)=\min_{q\in S}\lvert p-q\rvert$, $\mathrm{dist}(\varnothing,p)=\infty$ and $\lceil\infty/b\rceil=\infty$.

**Profiles.** For $S\subseteq T$ and $J\in[b]^d$ let

$$
\alpha(S)_J=\mathrm{dist}(S,v_J),\qquad\beta(S)_J=\Bigl\lceil\frac1b\max_{p\in O_J}\mathrm{dist}(S,p)\Bigr\rceil .
$$

$\alpha(S)$ is the *window profile* and $\beta(S)$ the *block profile*. For $b=2$, $d=3$ a profile is written as the string of its eight values for $J_x+2J_y+4J_z=0,1,\dots,7$. The last digit belongs to the corner.

**Towers and the law.** A *tower* is a sequence $(S_k)_{k\in\mathbb Z}$ of subsets of $T$. $S_{k-1}$ is the level below $S_k$ and is finer. The tower *obeys the law* if

$$
v_J\in F^t(S_k)\iff O_J\subseteq F^{bt}(S_{k-1})\qquad\text{for all }k\in\mathbb Z,\ t\ge0,\ J\in[b]^d. \tag{L}
$$

For $b=2$, $d=3$ and $S_k$ the set of ones of $w_k$ this is the equation of question 1. For $t=0$ it is the condition that defines $\Omega_\infty$, so every tower that obeys the law lies in $\Omega_\infty$.

**The profile graph.** Let $A$ be the set of window profiles of nonempty sets. The directed graph $\Gamma$ has the vertex set $A$ and an edge $\alpha\to\alpha'$ if some $S$ has $\alpha(S)=\alpha$ and $\beta(S)=\alpha'$. $N(\alpha,\alpha')$ is the number of such $S$. A vertex or edge is *essential* if it lies on a bi-infinite walk of $\Gamma$.

**Growth rate.** For a set of bi-infinite sequences let $W_m$ be the number of different pieces of $m$ consecutive terms. The *entropy* is $\lim\frac1m\log W_m$. A *shift of finite type* is a set of bi-infinite sequences over a finite alphabet that is described by a list of allowed pairs of neighbours. (This is the one-step case, which is all that is needed.)

## 3. Results

**Theorem 1 (criterion).**

- (a) A tower obeys the law if and only if $\alpha(S_k)=\beta(S_{k-1})$ for all $k$, that is

$$
\mathrm{dist}(S_k,v_J)=\Bigl\lceil\frac1b\max_{p\in O_J}\mathrm{dist}(S_{k-1},p)\Bigr\rceil\qquad\text{for all }k\text{ and }J .
$$

- (b) If a tower obeys the law and one level is empty, all levels are empty.
- (c) Let $b=2$, $d=3$. It is enough to test (L) for $t=0,\dots,6$. For towers with some empty levels $t=0,\dots,5$ is not enough. For towers without empty levels $t=0,1,2,3$ is enough and $t=0,1,2$ is not. The sufficiency of $t=0,1,2,3$ is a finite computation.

**Theorem 2 (shift of finite type).**

- (a) The nonempty towers that obey the law form a shift of finite type. Their sequences of window profiles are exactly the bi-infinite walks of $\Gamma$. The towers over a walk $(\alpha^{(k)})$ arise by choosing, independently on each level, one of the $N(\alpha^{(k)},\alpha^{(k+1)})$ sets $S_k$.
- (b) The entropy of the walks is $\log\lambda$, and the entropy of the towers is $\log\lambda_w$. Here $\lambda$ is the spectral radius of the 0/1 matrix of the essential part of $\Gamma$, and $\lambda_w$ is that of the matrix of the numbers $N(\alpha,\alpha')$.
- (c) A constant tower $S_k=S$ obeys the law if and only if $\alpha(S)=\beta(S)$.
- (d) For $b=2$, $d=3$ the entropy of $\Omega_\infty$ is $56\log2$.

**Theorem 3 (the tile of the book; finite computation).** Let $b=2$, $d=3$.

1. Nonempty words have 917 window profiles and 205424 different pairs $(\alpha(S),\beta(S))$.
2. The essential part of $\Gamma$ has 584 profiles and 64536 edges.
   - The set $R$ of the 348 essential profiles with last entry 1 or 2 is strongly connected with 36047 edges and diameter 4, it contains loops, and no edge leaves it.
   - Four profiles have a loop and are entered by no other profile: $00000000$, the profile of the full tile, and $43325443$, $43543243$, $45343423$, the profiles of the single cells $(3,3,0)$, $(3,0,3)$, $(0,3,3)$, which are bits 15, 51 and 60.
   - The other 232 profiles last exactly one level. 152 of them have last entry 0 and are entered only from $00000000$. 80 have last entry 3 and are entered only from the three one-cell profiles. All edges from these 232 profiles lead into $R$.
3. $130.533592536<\lambda<130.533592537$. The entropy of the walks is $4.8716306$ nats or $7.0282773$ bits per level. $\lambda$ is an algebraic integer of degree 24, the largest root of the polynomial $P$ of Section 6.
4. $1.194440029\cdot2^{48}<\lambda_w<1.194440031\cdot2^{48}$. The entropy of the towers is $48.25633$ bits per level, compared with $56$ for $\Omega_\infty$. So among the pieces of $m$ levels that occur in $\Omega_\infty$, the fraction that occurs in towers obeying the law lies between two positive multiples of $2^{-cm}$ with $c=7.74366\ldots$
5. There are 237 constant profiles, that is loops of $\Gamma$, or 65 up to permutation of the axes. Section 7 lists them. They carry exactly $162257334741324$ nonempty constant towers.
6. Choose $w_{k-1}$ and the 56 bits of $w_k$ outside the window uniformly at random and the window as prescribed by $\Omega_\infty$. Then (L) holds between the two levels for all $t$ with probability between 0.3445 % and 0.3514 %.

**Theorem 4 (structure).** Let $(S_k)$ be a nonempty tower that obeys the law, and let $r_k=\mathrm{dist}(S_k,z)$.

- (a) If $z\in S_k$ for some $k$, then $S_{k-1}$ contains the window and $S_j=T$ for all $j\le k-2$. So either the corner is dark on every level, or all sufficiently fine levels are full.
- (b) $r_k\le d$ for all $k$.
- (c) For $b=2$, $d=3$ exactly one of three cases holds.
  - (i) $r_k\in\lbrace1,2\rbrace$ for all $k$.
  - (ii) There is $k_1\in\mathbb Z\cup\lbrace\infty\rbrace$ with $r_k=0$ for $k\le k_1$ and $r_k\in\lbrace1,2\rbrace$ for $k>k_1$. Then $S_k=T$ for $k\le k_1-2$.
  - (iii) There is $k_1\in\mathbb Z\cup\lbrace\infty\rbrace$ with $r_k=3$ for $k\le k_1$ and $r_k\in\lbrace1,2\rbrace$ for $k>k_1$. Then there is one cell $c\in\lbrace(0,3,3),(3,0,3),(3,3,0)\rbrace$ with $S_k=\lbrace c\rbrace$ for all $k\le k_1-2$.

**Theorem 5 (an explicit full shift).** Let $Y=Y_{b,d}$ be the set of $\alpha\in\lbrace0,1\rbrace^{[b]^d}$ with $\alpha_\tau=1$ such that every $J$ with $\alpha_J=1$ and all $J_a\ge1$ has a neighbour $J'=J\pm e_a\in[b]^d$ with $\alpha_{J'}=0$.

- (a) $Y\subseteq A$, and $\Gamma$ contains every edge $\alpha\to\alpha'$ with $\alpha,\alpha'\in Y$. So the entropy of the walks is at least $\log\lvert Y\rvert$, and every element of $Y$ is the profile of a constant tower that obeys the law.
- (b) $\lvert Y_{2,d}\rvert=2^{2^d-1}-2^{2^d-1-d}$, which is $112$ for $d=3$.
- (c) The entropy of the walks is positive if and only if $(b,d)\ne(2,1)$.

**Theorem 6 (one lit cell per level).** For $x\in[b]$ put $\omega(x)=\max(0,2x-b+1)$. For a cell $c$ let $P$ be the set of its *low* coordinates, those with $c_a\le b-1$, and put

$$
p=\lvert P\rvert,\qquad X=\sum_{a\in P}c_a,\qquad\Omega(c)=\sum_{a\in P}\omega(c_a),\qquad\nu=pb^2-d-X .
$$

- (a) The constant tower $S_k=\lbrace c\rbrace$ obeys the law if and only if every coordinate that is not low equals $b^2-1$, $\nu\in\lbrace0,1\rbrace$ and $\Omega(c)\le(b-1)\nu$. Call such a cell *admissible*.
- (b) Admissible cells with $p$ low coordinates exist if and only if $p\ge1$ and $pb^2-1-X_b(p)\le d\le pb^2$, where $X_b(p)=\frac{(p+1)(b-1)}2$ for odd $b$ and $X_b(p)=\frac{p(b-2)}2+\bigl\lfloor\frac{b-1+\min(p,b-1)}2\bigr\rfloor$ for even $b$. The smallest dimension with an admissible cell is $b^2-b$.
- (c) Let $b=2$ and $p=\lceil d/4\rceil$. The number of admissible cells is $\binom dp$, $\binom dp$, $p\binom dp$, $0$ for $d=4p$, $4p-1$, $4p-2$, $4p-3$. For $d=3$ they are $(0,3,3)$, $(3,0,3)$, $(3,3,0)$.
- (d) For $b\ge3$ let

$$
d^\ast(b)=\begin{cases}2b^3&b\text{ odd},\cr p_0b^2-\frac{p_0(b-2)}2-b\ \text{ with }p_0=\bigl\lceil\frac{2b(b-1)}{b-2}\bigr\rceil&b\text{ even}.\end{cases}
$$

  Let $b=2$, or $b\ge3$ and $d<d^\ast(b)$. The towers with exactly one lit cell on every level that obey the law are the following. Choose a set $P$ of coordinates and $\nu\in\lbrace0,1\rbrace$, let $Q$ be the set of admissible cells with these $P$ and $\nu$, and choose $c_k\in Q$ freely for every $k$. So they form a disjoint union of finitely many full shifts $Q^{\mathbb Z}$.
- (e) The bound in (d) is exact. For every $b\ge3$ there is in dimension $d^\ast(b)$ a tower that obeys the law and has one lit cell on every level, and in which a coordinate is low on all sufficiently fine levels but not on all levels.

The first values are $d^\ast(b)=54,176,250,504,686,1151$ for $b=3,\dots,8$. For $b=2$, $d=3$ only the three constant towers of (c) occur. For $b=2$, $d=6$ every level may choose freely between $(0,1,3,3,3,3)$ and $(1,0,3,3,3,3)$.

**Theorem 7 (the special pairs do not continue).** Call $(S_{k-1},S_k)$ a *clean pair* if $S_{k-1}=\bigcup_{J\in W}O_J$ and $S_k=\lbrace v_J:J\in W\rbrace$ for some $W\subseteq[b]^d$. For $b=2$, $d=3$ these are the 256 pairs of (39.16.2). If $(S_{k-2},S_{k-1})$ and $(S_{k-1},S_k)$ are both nonempty clean pairs, then $S_{k-2}=T$, $S_{k-1}$ is the window and $S_k=\lbrace z\rbrace$. Three consecutive nonempty clean pairs do not exist.

So the identity (39.16.2) never applies to all levels of a nonempty tower. What can hold on every level is the relation of Theorem 1, and the towers that satisfy it are those of Theorems 2 to 6.

## 4. Proof of Theorems 1 and 2

**Theorem 1(a).** First, $F^t(S)=\lbrace p\in T:\mathrm{dist}(S,p)\le t\rbrace$. The inclusion $\subseteq$ follows by induction from the triangle inequality. For $\supseteq$ let $q\in S$ and $\lvert p-q\rvert=s\le t$. Change the coordinates of $q$ one unit at a time towards those of $p$. This gives a path of $s$ steps. Every coordinate stays between $q_a$ and $p_a$, so the path stays in the box $T$. Hence $p\in F^s(S)\subseteq F^t(S)$.

So the left side of (L) says $\alpha(S_k)_J\le t$. The right side says $M\le bt$ with $M=\max_{p\in O_J}\mathrm{dist}(S_{k-1},p)$. For an integer $t$ this is $\lceil M/b\rceil\le t$, also for $M=\infty$. So (L) says that $\alpha(S_k)_J\le t\iff\beta(S_{k-1})_J\le t$ for all integers $t\ge0$. This is the equality of two elements of $\lbrace0,1,2,\dots,\infty\rbrace$.

**(b).** $\alpha(S)$ takes the value $\infty$ exactly for $S=\varnothing$, and so does $\beta(S)$. So under the law $S_k$ is empty if and only if $S_{k-1}$ is.

**(c), sufficiency of $t\le6$.** Suppose that the equivalence $\alpha(S_k)_J\le t\iff\beta(S_{k-1})_J\le t$ holds for $t=0,\dots,6$. Distances in $T$ are at most 9. If $S_{k-1}\ne\varnothing$, all $\beta(S_{k-1})_J$ are at most 5, and the equivalence for $t\le5$ gives equality. If $S_{k-1}=\varnothing$, then $\alpha(S_k)_{000}>6$. Every cell of $T$ is within distance 6 of $(2,2,2)$, so $S_k=\varnothing$.

**$t\le5$ is not enough.** Take $S_k=\varnothing$ for $k<0$ and

| $k$ | $S_k$ | $\alpha(S_k)$ | $\beta(S_k)$ |
| --- | --- | --- | --- |
| 0 | $(0,0,0)$ | `67787889` | `23343445` |
| 1 | $(2,2,0)$ | `23343445` | `32224333` |
| 2 | $(3,2,0),(2,3,0),(3,3,0)$ | `32224333` | `32214332` |
| $\ge3$ | $(3,1,0),(3,3,1)$ | `32214332` | `32214332` |

All pairs of neighbouring levels satisfy the criterion except $(S_{-1},S_0)$. For this pair the right side of (L) is always false. The left side is false for $t\le5$ and true for $t=6$, $J=(0,0,0)$.

**Towers without empty levels.** Suppose that such a tower passes the test for $t=0,\dots,\theta$. Let $c(\alpha)=\min(\alpha,\theta+1)$, taken in every entry. The test says $c(\alpha(S_k))=c(\beta(S_{k-1}))$ for all $k$. So the tower gives a bi-infinite walk with the edges $c(\alpha(S_k))\to c(\beta(S_k))$ in the graph that has one edge $c(\alpha)\to c(\beta)$ for each of the 205424 pairs of Theorem 3. For $\theta=3$ a finite check shows the following. At every vertex of this graph that lies on a bi-infinite walk, all pairs $(\alpha,\beta)$ of edges in the essential part that enter it have the same $\beta$, all those that leave it have the same $\alpha$, and the two agree. Hence $\alpha(S_k)=\beta(S_{k-1})$.

For $\theta=2$ take $S_k=\lbrace(3,1,0),(3,3,1)\rbrace$ for $k<0$, $S_0=\lbrace(3,3,0),(3,3,1),(3,0,2),(1,0,3)\rbrace$ and for $k>0$ the constant word $\mathtt{0x108C00088080C800}$. The pairs of profiles are $(32214332,32214332)$, $(32213332,32212122)$ and $(32212122,32212122)$. The only defect is $\beta(S_{-1})=32214332\ne32213332=\alpha(S_0)$. It shows only at $t=3$. $\square$

**Theorem 2.** (a) By Theorem 1 the law is a condition on pairs of neighbours over a finite alphabet. If it holds, $S_k$ gives the edge $\alpha(S_k)\to\beta(S_k)=\alpha(S_{k+1})$. Conversely let $(\alpha^{(k)})$ be a walk, and for every $k$ choose any $S_k$ with $\alpha(S_k)=\alpha^{(k)}$ and $\beta(S_k)=\alpha^{(k+1)}$. Then $\beta(S_k)=\alpha(S_{k+1})$ for all $k$, and the tower obeys the law. Every tower over the walk arises in this way exactly once.

(b) An edge between two essential vertices is essential. So the number of pieces of $m$ terms of walks is the sum of the entries of $M^{m-1}$, where $M$ is the 0/1 matrix of the essential part. The number of pieces of $m$ levels of towers is the sum of the entries of $N_0^m$, where $N_0$ is the matrix of the $N(\alpha,\alpha')$ on the essential part. For a nonnegative matrix the $m$-th root of the sum of the entries of the $m$-th power tends to the spectral radius.

(c) is Theorem 1(a) for a constant sequence.

(d) In $\Omega_\infty$ the word $w_{k-1}$ prescribes the 8 window bits of $w_k$ and leaves 56 bits free. Every 8-bit word is $\mathsf{Coarsen}_\forall$ of some word, so every finite piece that satisfies the condition continues in both directions. So there are $2^{64}\cdot2^{56(m-1)}$ pieces of $m$ levels. $\square$

## 5. Two lemmas for the finite computation

**Lemma 1.** Let $S\subseteq T$ be nonempty. Then $\alpha(S)$ and $\beta(S)$ change by at most 1 between neighbours $J$, $J+e_a$, and $\beta(S)_\tau=\lceil\max_J\alpha(S)_J/b\rceil$.

*Proof.* $\lvert v_J-v_{J+e_a}\rvert=1$ gives the statement for $\alpha$. Since $O_{J+e_a}=O_J+be_a$, the maximum of $\mathrm{dist}(S,\cdot)$ over the block changes by at most $b$, and after division by $b$ and rounding by at most 1. The last statement holds because $O_\tau$ is the window. $\square$

**Lemma 2.** Let $\alpha,\beta:[b]^d\to\lbrace0,1,2,\dots\rbrace$. Some nonempty $S$ has $\alpha(S)=\alpha$ and $\beta(S)=\beta$ if and only if there are cells $u_J\in O_J$, one for every $J$ with $\beta_J\ge1$, such that the set

$$
S^\ast=\bigl\lbrace q\in T:\ \lvert q-v_J\rvert\ge\alpha_J\text{ for all }J,\ \ \lvert q-u_J\rvert>b(\beta_J-1)\text{ for all }J\text{ with }\beta_J\ge1\bigr\rbrace
$$

contains for every $J$ a cell within distance $\alpha_J$ of $v_J$, and for every $J$ and every $p\in O_J$ a cell within distance $b\beta_J$ of $p$.

*Proof.* If such cells exist, take $S=S^\ast$. Then $\mathrm{dist}(S,v_J)=\alpha_J$. The maximum of $\mathrm{dist}(S,\cdot)$ over $O_J$ is at most $b\beta_J$, and for $\beta_J\ge1$ it is at least $\mathrm{dist}(S,u_J)>b(\beta_J-1)$. So $\beta(S)=\beta$. Conversely, given $S$, let $u_J$ be a cell of $O_J$ with the largest distance to $S$. For $\beta_J\ge1$ this distance exceeds $b(\beta_J-1)$. So $S\subseteq S^\ast$, and $S^\ast$ meets every ball that $S$ meets. $\square$

## 6. The computation behind Theorem 3

All steps are finite and exact. The [program](scale-law-towers.py) carries them out.

**Pairs.** By Lemma 1 a window profile is one of finitely many functions on the cube $[2]^3$ with values $0,\dots,9$. A function $\alpha$ is a window profile if and only if the largest set that keeps distance at least $\alpha_J$ from every $v_J$ comes within $\alpha_J$ of every $v_J$. This gives 917 profiles, 278 up to permutation of the axes. For each of the 278 the candidates for $\beta$ are the functions with values $0,\dots,5$ that satisfy Lemma 1. Lemma 2 decides each candidate by a finite search over the cells $u_J$. It confirms 60948 candidates and refutes the other 67224. Permuting the axes gives all 205424 pairs. There are 1105 block profiles, and 757 of them are window profiles.

**Graph.** 101685 of the pairs are edges of $\Gamma$. Removing vertices without predecessor or successor until none is left gives the essential part. The statements of part 2 are read off.

**The number $\lambda$.** If $M$ is a nonnegative matrix and $x$ a vector with positive entries, then $\min_i\frac{(Mx)_i}{x_i}\le\rho(M)\le\max_i\frac{(Mx)_i}{x_i}$ for the spectral radius $\rho(M)$. An integer vector $x$ close to an eigenvector gives the bounds of part 3. Outside $R$ the essential part has only the four loops, which contribute the eigenvalue 1. So $\lambda$ is the spectral radius of the matrix $M$ of $R$.

For the degree, divide $R$ into classes such that for any two classes $C,D$ every vertex of $C$ has the same number $q_{CD}$ of predecessors in $D$. The coarsest such partition has 38 classes. Let $Q=(q_{CD})$. For a function $f$ on the classes let $\hat f$ be the function on $R$ that is constant on each class. Then $M^{\mathsf T}\hat f=\widehat{Qf}$. So every eigenvalue of $Q$ is an eigenvalue of $M$. Moreover the sum of the entries of $M^m$ is at most $\lvert R\rvert$ times the largest entry of $Q^m(1,\dots,1)^{\mathsf T}$, so $\rho(M)\le\rho(Q)$. Hence $\lambda=\rho(Q)$, and by the theorem of Perron and Frobenius $\lambda$ is itself an eigenvalue, the largest real one. The characteristic polynomial of $Q$ is $x^{14}P(x)$ with

$$
\begin{aligned}
P={}&x^{24}-169x^{23}+5391x^{22}-48077x^{21}-39443x^{20}+1778935x^{19}-4401710x^{18}\cr
&-4845514x^{17}+51335187x^{16}+131286607x^{15}+50704235x^{14}-830651931x^{13}\cr
&+317682383x^{12}+987170941x^{11}-1009618956x^{10}-401220340x^9+626276864x^8\cr
&-212075336x^7-449789776x^6+38488600x^5+92707808x^4-15691744x^3\cr
&-13336448x^2+877568x+774144 .
\end{aligned}
$$

$P$ is irreducible modulo 191. As it is monic, it is irreducible over $\mathbb Q$, and $\lambda$ has degree 24.

**The numbers $N(\alpha,\beta)$.** For $\alpha\in A$ and $r\in\lbrace0,1,2,\dots\rbrace^{[2]^3}$ let $G(r)$ be the number of $S$ with $\alpha(S)=\alpha$ and $\beta(S)_J\le r_J$ for all $J\ne\tau$. The value $\beta(S)_\tau$ is determined by $\alpha$. Then $N(\alpha,\beta)=\sum_\delta(-1)^{\lvert\delta\rvert}G(\beta-\delta)$, where $\delta$ runs through the 0/1 vectors with $\delta_\tau=0$ and $\delta_J\le\beta_J$. $G(r)$ is the number of subsets of the set of allowed cells that meet each member of a list of balls. The program finds it by recursion: it splits the list into independent parts, and otherwise distinguishes whether $S$ contains a cell of one chosen type. For ten profiles $\alpha$ with few allowed cells the result is compared with a complete listing of the sets $S$, and for twenty further profiles the sum over all $\beta$ is compared with an independent count.

**The number $\lambda_w$.** Let $R'$ be the set of the 242 profiles of $R$ with all entries at most 2. For the 28448 edges of $R$ that start in $R'$ the weights are computed exactly. If $x\ge0$ is a nonzero vector with $N_0x\ge\mu x$, then $\lambda_w\ge\mu$. A vector supported on $R'$ gives the lower bound. If $y$ has positive entries and $N_0y\le\mu y$, then $\lambda_w\le\mu$. For $\alpha\in R\setminus R'$ the program uses an upper bound for $(N_0y)_\alpha$: the edges $\alpha\to\alpha'$ are grouped by the set $Z$ of zeros of $\alpha'$, and all sets $S$ that belong to one group have the profile $\alpha$ and contain the blocks $O_J$, $J\in Z$. Their number is at most the number of all sets with these two properties. This gives the upper bound. The four loops outside $R$ have weight 1.

The number of pieces of $m$ levels of towers obeying the law lies between two positive multiples of $\lambda_w^m$, because $R$ is strongly connected with loops and is the only class with a growth rate above 1. For $\Omega_\infty$ the number is $2^{56m+8}$. This is the last statement of part 4.

**Share of pairs.** There are $2^{64}\cdot2^{56}$ compatible pairs $(w_{k-1},w_k)$. By Theorem 1 the number of those that obey the law for all $t$ is

$$
1+\sum_{\gamma}\bigl\lvert\lbrace S:\beta(S)=\gamma\rbrace\bigr\rvert\cdot\bigl\lvert\lbrace S':\alpha(S')=\gamma\rbrace\bigr\rvert,
$$

where $\gamma$ runs through the 757 common profiles, and the 1 stands for the empty pair. For $\gamma_\tau\le1$ both factors are computed exactly. They give the lower bound. Let $\gamma_\tau\ge2$ and let $Z$ be the set of zeros of $\gamma$. A set $S$ with $\beta(S)=\gamma$ contains the blocks in $Z$ and misses the ball of radius 2 around some window cell $v$. So for given $Z$ all these $\gamma$ together belong to at most $\sum_v2^{64-\lvert B(v,2)\rvert-8\lvert Z\rvert}$ sets $S$, where $B(v,2)$ is this ball. Multiplying by the largest of the numbers $\lvert\lbrace S':\alpha(S')=\gamma\rbrace\rvert$ among these $\gamma$ and adding over $Z$ gives the upper bound.

**Smaller tiles.** For small $b,d$ all subsets of $T$ can be listed. The largest eigenvalues are roots of the stated polynomials, by the argument with classes used above.

| $(b,d)$ | pairs $(\alpha,\beta)$ | essential profiles, edges | constant profiles, constant towers | $\lambda$ | $\lambda_w$ |
| --- | ---: | --- | --- | --- | --- |
| $(2,1)$ | 10 | 3, 4 | 2, 2 | 1 | 1 |
| $(3,1)$ | 56 | 6, 14 | 3, 9 | 2 | 8 |
| $(4,1)$ | 284 | 12, 52 | 5, 249 | 4 | 248 |
| $(2,2)$ | 312 | 22, 138 | 11, 289 | $\frac{7+\sqrt{33}}2$ | $379.44642\ldots$, root of $x^4-390x^3+3976x^2+11040x-83072$ |

## 7. The constant towers for $b=2$, $d=3$

The table lists the 65 classes of loops of $\Gamma$ under permutation of the axes, each by its smallest string. *Orbit* is the number of profiles in the class. *Words* is the number of words $w$ with this profile $\alpha(w)=\beta(w)$, for each profile of the class. The last column shows one such word. The products of the two numbers add up to $162257334741324$. The 112 profiles with last entry 1 and largest entry 1 are exactly the set $Y$ of Theorem 5.

| Profile | Orbit | Words | One word |
| --- | ---: | ---: | --- |
| `00000000` | 1 | 1 | `0xFFFFFFFFFFFFFFFF` |
| `00000001` | 1 | 1 | `0x7FFFFFFFFFFFFFFF` |
| `00000011` | 3 | 255 | `0x3FFFFEFFFFFFFFFF` |
| `00000111` | 3 | 65025 | `0x37FFFEFBFFFFFFFF` |
| `00001001` | 3 | 255 | `0x7BFFFFFEFFFFFFFF` |
| `00001011` | 6 | 65025 | `0x3BFFFEFEFFFFFFFF` |
| `00001111` | 3 | 16581375 | `0x33FFFEFAFFFFFFFF` |
| `00011001` | 3 | 65025 | `0x7BFF7FFEFFFFFBFF` |
| `00011011` | 6 | 16581375 | `0x3BFF7EFEFFFFFBFF` |
| `00101001` | 3 | 65025 | `0x7BFFBFFEFFFFFEFF` |
| `00101011` | 3 | 8258175 | `0x3BFFBEFEFFFFFEFF` |
| `00101101` | 6 | 16581375 | `0x73FFBFFAFFFFFEFF` |
| `00101111` | 6 | 2105834625 | `0x33FFBEFAFFFFFEFF` |
| `00111101` | 3 | 4228250625 | `0x73FF3FFAFFFFFAFF` |
| `01101001` | 1 | 16581375 | `0x7BFFB7FEFFFFFEFB` |
| `01101011` | 3 | 2105834625 | `0x3BFFB6FEFFFFFEFB` |
| `01101111` | 3 | 267440997375 | `0x33FFB6FAFFFFFEFB` |
| `10000001` | 1 | 255 | `0x7FFFFBFFFFFFFFFE` |
| `10000011` | 3 | 65025 | `0x3FFFFAFFFFFFFFFE` |
| `10000111` | 3 | 16581375 | `0x37FFFAFBFFFFFFFE` |
| `10001001` | 3 | 65025 | `0x7BFFFBFEFFFFFFFE` |
| `10001011` | 6 | 16581375 | `0x3BFFFAFEFFFFFFFE` |
| `10001111` | 3 | 3159391233 | `0x33FFFAFAFFFFFFFE` |
| `10011001` | 3 | 16581375 | `0x7BFF7BFEFFFFFBFE` |
| `10011011` | 6 | 4228250625 | `0x3BFF7AFEFFFFFBFE` |
| `10101001` | 3 | 16581375 | `0x7BFFBBFEFFFFFEFE` |
| `10101011` | 3 | 2105801857 | `0x3BFFBAFEFFFFFEFE` |
| `10101101` | 6 | 4228250625 | `0x73FFBBFAFFFFFEFE` |
| `10101111` | 6 | 400701948031 | `0x33FFBAFAFFFFFEFE` |
| `10111101` | 3 | 1078203909375 | `0x73FF3BFAFFFFFAFE` |
| `11101001` | 1 | 4222704641 | `0x7BFFB3FEFFFFFEFA` |
| `11101011` | 3 | 536272368511 | `0x3BFFB2FEFFFFFEFA` |
| `11101111` | 3 | 50753757271297 | `0x33FFB2FAFFFFFEFA` |
| `00101021` | 3 | 66560 | `0x0AFF8CEECEFFEEFF` |
| `00101121` | 6 | 16972800 | `0x02FF8CEACEFFEEFF` |
| `01101021` | 3 | 16972800 | `0x0AFF84EECEFFEEFB` |
| `01101121` | 6 | 2155545600 | `0x02FF84EACEFFEEFB` |
| `01101221` | 3 | 21043200 | `0x02738420CE73EEF3` |
| `10002111` | 3 | 2101504 | `0x31ACFAC8FFECFFFE` |
| `10101021` | 3 | 16972800 | `0x08EF88CEECEFFEFE` |
| `10101121` | 6 | 2210925568 | `0x00EF88CAECEFFEFE` |
| `10102111` | 6 | 262246400 | `0x31ACBAC8FFECFEFE` |
| `10102121` | 6 | 32867328 | `0x00AC88C8ECECFEFE` |
| `11101021` | 3 | 4321971456 | `0x08EF80CEECEFFEFA` |
| `11101121` | 6 | 279342195424 | `0x00EF80CAECEFFEFA` |
| `11101221` | 3 | 261357928 | `0x02318000CEB1EEFA` |
| `11102111` | 3 | 33143440128 | `0x31ACB2C8FFECFEFA` |
| `11102121` | 6 | 3956659824 | `0x00AC80C8ECECFEFA` |
| `11102221` | 3 | 325448384 | `0x00208000ECA0FEFA` |
| `10212132` | 3 | 8388608 | `0x008C08C88CECC8CE` |
| `11212132` | 3 | 294810704 | `0x008C00C88CECC8CA` |
| `11212232` | 6 | 6972976 | `0x000000008CA0C8CA` |
| `12212132` | 3 | 171600 | `0x0080004884A1C800` |
| `12212332` | 3 | 3768 | `0x000000008421C800` |
| `21113222` | 3 | 4712087 | `0x00000000E880FAC8` |
| `21212132` | 3 | 1876624 | `0x008C008888ECC8C8` |
| `21213232` | 6 | 58827 | `0x000000008880C8C8` |
| `22212132` | 3 | 2104 | `0x008C00008060C000` |
| `22213332` | 3 | 240 | `0x000000008000C600` |
| `32212112` | 1 | 2816 | `0x31AC1008A080C800` |
| `32212122` | 3 | 149 | `0x108C00088080C800` |
| `32212132` | 3 | 163 | `0x008C00088080C800` |
| `32213232` | 6 | 39 | `0x000800008000C800` |
| `32214332` | 3 | 45 | `0x000000008000C800` |
| `43325443` | 3 | 1 | `0x0000000000008000` |

The profiles divide by last entry and largest entry as follows: $(0,0)$ once, $(1,1)$ 112 times, $(1,2)$ 69 times, $(2,3)$ 49 times, $(2,4)$ 3 times and $(3,5)$ 3 times.

## 8. Proof of Theorem 4

Let $m_k=\max_J\alpha(S_k)_J$. By Theorem 1 and Lemma 1,

$$
r_{k+1}=\Bigl\lceil\frac{m_k}b\Bigr\rceil,\qquad r_k\le m_k\le r_k+d(b-1). \tag{1}
$$

**(a)** If $r_{k}=0$, then $m_{k-1}=0$ by (1), so $S_{k-1}$ contains the window, and $r_{k-1}=0$. Repeating this gives $\alpha(S_j)=0$ for all $j\le k-1$. For $j\le k-2$ we get $\beta(S_j)=\alpha(S_{j+1})=0$, so every cell of every block lies in $S_j$.

**(b)** Let $\delta_k=r_k-d$. By (1), $r_{k+1}\le\lceil(r_k+d(b-1))/b\rceil=d+\lceil(r_k-d)/b\rceil$, so $\delta_{k+1}\le\lceil\delta_k/b\rceil$. The numbers $\delta_k$ have a common upper bound. Iterating $x\mapsto\lceil x/b\rceil$ from a positive integer reaches 1 and stays there, and it never leads from an integer $\le0$ to a positive one. Starting far enough on the fine side gives $\delta_k\le1$ for all $k$.

Suppose $\delta_{k+1}=1$. Then $\lceil m_k/b\rceil=d+1$, so $m_k\ge bd+1$. On the other hand $m_k\le r_k+d(b-1)\le d+1+d(b-1)=bd+1$. So $r_k=d+1$ and $m_k=bd+1$. Since $\alpha(S_k)_J\le r_k+\lvert J-\tau\rvert$, and $\lvert J-\tau\rvert=d(b-1)$ only for $J=0$, we get $\alpha(S_k)_0=bd+1$. Take $c\in S_k$ with $\lvert c-z\rvert=d+1$ and put $u_a=n-1-c_a\ge0$, so $\sum_au_a=d+1$. Then

$$
\lvert c-v_0\rvert=\sum_a\lvert b-1-u_a\rvert\le\sum_a(b-1+u_a)=bd+1,
$$

with equality only if all $u_a=0$, because $b-1>0$. But $\lvert c-v_0\rvert\ge\alpha(S_k)_0=bd+1$. So all $u_a$ vanish, which contradicts $\sum_au_a=d+1$.

**(c)** By (b), $r_k\in\lbrace0,1,2,3\rbrace$.

*Claim.* If $r_{k+1}=3$, then $r_k=3$, and there is $c\in S_k$, a permutation of $(0,3,3)$, with $\alpha(S_k)=\alpha(\lbrace c\rbrace)$.

By (1), $m_k\ge5$. Take $J$ with $\alpha(S_k)_J=m_k$ and $c\in S_k$ with $\lvert c-z\rvert=r_k$. Put $u=z-c$ and $i=\mathbf 1-J$. Then $u_a\ge0$, $\sum_au_a=r_k\le3$, $i_a\in\lbrace0,1\rbrace$ and $v_J=z-i$. So

$$
\lvert c-v_J\rvert=\sum_a\lvert u_a-i_a\rvert=r_k+\bigl\lvert\lbrace a:i_a=1,u_a=0\rbrace\bigr\rvert-\bigl\lvert\lbrace a:i_a=1,u_a\ge1\rbrace\bigr\rvert .
$$

This is at least $\alpha(S_k)_J\ge5$. If $r_k\le2$, the first count has to be 3. Then $u=0$ and $r_k=0$, and the sum is only 3. So $r_k=3$ and $u\ne0$. Then the first count is at most 2, hence it is exactly 2, the second count is 0, and $m_k=5$. The remaining axis has $u_a\ne0$, so $u_a=3$ and $i_a=0$ there. So $c$ is a permutation of $(0,3,3)$. By symmetry let $c=(0,3,3)$ and $J=(1,0,0)$. By Lemma 1 every $J'$ satisfies

$$
\alpha(S_k)_{J'}\ge5-\lvert J'-(1,0,0)\rvert=2+J'_x+(1-J'_y)+(1-J'_z)=\lvert c-v_{J'}\rvert=\alpha(\lbrace c\rbrace)_{J'} .
$$

The reverse inequality holds because $c\in S_k$. This proves the claim.

By the claim, if $r_k=3$, then $r_j=3$ for all $j\le k$. By (a), if $r_k=0$, then $r_j=0$ for all $j\le k$. Both cannot happen in one tower. So exactly one of the three cases holds, with $k_1$ the last level with $r_k=0$ or $r_k=3$. The addition in (ii) is (a).

For (iii) let $r_k=3$. The claim for the levels $k-1$ and $k-2$ gives $\alpha(S_{k-1})=\alpha(\lbrace c\rbrace)$ with $c\in S_{k-1}$ and $\alpha(S_{k-2})=\alpha(\lbrace c'\rbrace)$ with $c'\in S_{k-2}$. Both $c,c'$ are permutations of $(0,3,3)$. By Theorem 6(c), $\alpha(\lbrace c'\rbrace)=\beta(\lbrace c'\rbrace)$. Since $c'\in S_{k-2}$, we have $\beta(S_{k-2})\le\beta(\lbrace c'\rbrace)$ in every entry. So

$$
\alpha(\lbrace c\rbrace)=\alpha(S_{k-1})=\beta(S_{k-2})\le\beta(\lbrace c'\rbrace)=\alpha(\lbrace c'\rbrace).
$$

The two outer profiles are permutations of each other, so they have the same sum and are equal. The profile determines the cell, because the value 5 occurs only once, for $(0,3,3)$ at $J=(1,0,0)$. So $c'=c$. Let $c=(0,3,3)$. Then $\beta(S_{k-2})_{(1,0,0)}=5$, so some cell $p$ of $O_{(1,0,0)}$ has distance at least 9 to $S_{k-2}$. Only opposite corners of $T$ have distance 9, and the only corner of $T$ in this block is $(3,0,0)$. So every cell of $S_{k-2}$ is $(0,3,3)$. This holds for every $k\le k_1$. The cell is the same on all levels: the argument for $k-1$ gives $S_{k-3}=\lbrace c''\rbrace$ with $\alpha(\lbrace c''\rbrace)=\alpha(S_{k-2})=\alpha(\lbrace c\rbrace)$, so $c''=c$. $\square$

## 9. Proof of Theorem 5

**(a)** Let $\alpha,\alpha'\in Y$ and

$$
S=T\setminus\bigl(\lbrace v_J:\alpha_J=1\rbrace\cup\lbrace bJ:J\ne\tau,\ \alpha'_J=1\rbrace\bigr).
$$

The cell $bJ$ lies in $O_J$. For $J\ne\tau$ this block is disjoint from the window $O_\tau$. So the first removed set lies in the window, and every other block loses at most its lowest cell.

*Window profile.* If $\alpha_J=0$, then $v_J\in S$. Let $\alpha_J=1$. Then $v_J\notin S$, and we need a neighbour of $v_J$ in $S$. If $J_a=0$ for some $a$, take $v_J-e_a$. Its $a$-th coordinate is $b(b-1)-1\ge1$. This is smaller than $o$, so the cell lies outside the window. It is not a multiple of $b$, so the cell is not of the form $bJ'$. So it lies in $S$. If all $J_a\ge1$, there is a neighbour $J'$ with $\alpha_{J'}=0$, and $v_{J'}\in S$. Hence $\alpha(S)=\alpha$.

*Block profile.* For $J=\tau$, Lemma 1 gives $\beta(S)_\tau=\lceil1/b\rceil=1=\alpha'_\tau$. Let $J\ne\tau$. If $\alpha'_J=0$, then $O_J\subseteq S$ and $\beta(S)_J=0$. If $\alpha'_J=1$, only $bJ$ is missing from $O_J$, and its neighbour $bJ+e_1\in O_J$ lies in $S$. The largest distance on $O_J$ is 1, and $\beta(S)_J=1$. Hence $\beta(S)=\alpha'$.

So $\alpha\in A$, and $\alpha\to\alpha'$ is an edge. The case $\alpha'=\alpha$ gives the constant towers.

**(b)** For $b=2$ the only $J$ with all $J_a\ge1$ is $\tau$. So $\alpha_\tau=1$, and the other $2^d-1$ values are free except that the $d$ neighbours of $\tau$ must not all be 1.

**(c)** Let $(b,d)\ne(2,1)$. Then $\lvert\tau\rvert=d(b-1)\ge2$, so $0$ is neither $\tau$ nor a neighbour of $\tau$. The function that is 1 exactly at $\tau$ and the function that is 1 exactly at $0$ and $\tau$ both lie in $Y$, because the neighbour $\tau-e_1$ of $\tau$ has the value 0 and $0$ has a zero coordinate. So the entropy is at least $\log2$.

Let $(b,d)=(2,1)$. Then $T=\lbrace0,1,2,3\rbrace$ with the window $\lbrace2,3\rbrace$, and $r_k\le1$ by Theorem 4(b). If $r_k=1$, then $3\notin S_k$ and $2\in S_k$, so $\alpha(S_k)=(0,1)$. If $r_k=0$, then $\alpha(S_j)=(0,0)$ for all $j\le k-1$. So every walk is constant $(0,0)$, constant $(0,1)$, or has the form $\dots,(0,0),(0,0),x,(0,1),(0,1),\dots$ with one profile $x$ with last entry 0. The number of pieces of length $m$ is at most a constant times $m$, and the entropy is 0. $\square$

## 10. Proof of Theorem 6

**The law for two single cells.** For numbers $x,y\in\lbrace0,\dots,b^2-1\rbrace$ and $j\in[b]$ put

$$
h(y,j)=\lvert y-o-j\rvert,\qquad g(x,j)=\max(x-bj,\ bj+b-1-x).
$$

$g(x,j)$ is the distance from $x$ to the farthest point of $\lbrace bj,\dots,bj+b-1\rbrace$. Manhattan distances are sums over the coordinates, and the largest distance from $c$ to a cell of $O_J$ is attained in every coordinate separately. So by Theorem 1 the pair $S_{k-1}=\lbrace c\rbrace$, $S_k=\lbrace c'\rbrace$ obeys the law if and only if

$$
0\le\sum_a\bigl(b\,h(c'_a,J_a)-g(c_a,J_a)\bigr)\le b-1\qquad\text{for all }J\in[b]^d. \tag{2}
$$

**Coordinate rule.** *Let (2) hold, $x=c_a$, $y=c'_a$ and $x=bq+r$ with $0\le r<b$. If $q=0$, then $y\le o$. If $q\ge1$, then $y=o+q$.*

*Proof.* Compare (2) for two $J$ that differ only in the coordinate $a$, where they are $b-1$ and $0$. So $b\thinspace [h(y,b-1)-h(y,0)]-[g(x,b-1)-g(x,0)]$ has absolute value at most $b-1$. Next, $g(x,b-1)-g(x,0)=b(b-1-2q)+\rho$ with $\lvert\rho\rvert\le b-1$:

- For $1\le q\le b-2$ it is $(b^2-1-x)-x=b(b-1-2q)+(b-1-2r)$.
- For $q=0$ it is $(b^2-1-x)-\max(x,b-1-x)$. This is $b(b-1)+(b-1-2r)$ if $2r\ge b-1$, and $b(b-1)$ otherwise.
- For $q=b-1$ it is $\max(r,b-1-r)-x$. This is $-b(b-1)$ if $2r\ge b-1$, and $-b(b-1)+(b-1-2r)$ otherwise.

So $b\cdot\lvert h(y,b-1)-h(y,0)-(b-1-2q)\rvert\le2(b-1)<2b$, and $h(y,b-1)-h(y,0)$ differs from $b-1-2q$ by at most 1. But $h(y,b-1)-h(y,0)$ is $b-1$ if $y\le o$, and $b-1-2s$ if $y=o+s$ with $0\le s\le b-1$. This has the same parity as $b-1-2q$. So the two are equal, that is $s=q$, where $y\le o$ is possible only for $q=0$. $\square$

**Sum rule.** Let $P$ be a set of $p$ coordinates with $c_a\le b-1$ and $c'_a\le o$ for $a\in P$, and $c_a=c'_a=b^2-1$ for $a\notin P$. For $a\notin P$ the term in (2) is $b(b-1-j)-(b^2-1-bj)=-(b-1)$. For $a\in P$ we have $h=o+j-c'_a$ and $g=bj+b-1-c_a+[j=0]\thinspace \omega(c_a)$, and the term is

$$
(b-1)(b^2-1)-bc'_a+c_a-[j=0]\,\omega(c_a). \tag{3}
$$

Let $K=pb^2-d$, $X=\sum_{a\in P}c_a$ and $X'=\sum_{a\in P}c'_a$. Since $p(b^2-1)-(d-p)=K$, the sum in (2) is $(b-1)K-bX'+X-\sum_{a\in P,J_a=0}\omega(c_a)$. The last sum takes values from 0 to $\Omega(c)$, and both extremes occur. With the numbers $Y=X-K$ and $Y'=X'-K$ (not to be confused with the set $Y$ of Theorem 5), condition (2) is equivalent to

$$
\Omega(c)\le Y-bY'\le b-1. \tag{4}
$$

In particular $Y'=\lfloor Y/b\rfloor$, because $\Omega\ge0$.

**(a)** Let $\lbrace c\rbrace$ be a constant tower that obeys the law. By the coordinate rule with $y=x$ every coordinate has $q=0$, that is $x\le b-1$, or $x=b(b-1)+q$. In the second case $q=\lfloor x/b\rfloor=b-1$ and $x=b^2-1$. So the sum rule applies with the set $P$ of low coordinates, and $Y=Y'=-\nu$. Now (4) reads $\Omega(c)\le(b-1)\nu\le b-1$. Since $\Omega(c)\ge0$, this means $\nu\in\lbrace0,1\rbrace$ and $\Omega(c)\le(b-1)\nu$. Conversely these conditions give (4) and hence the law.

**(b)** Fix $p$. For $\nu=1$ the condition on the low coordinates is $\Omega\le b-1$. Lowering a coordinate does not increase $\Omega$, so $X$ takes all integer values from 0 to a maximum $X_b(p)$, and $d=pb^2-1-X$. For $\nu=0$ the condition is $\Omega=0$, and $d=pb^2-X$ with $0\le X\le X_b(p)$. So $d=pb^2$ occurs, and all values lie in the stated interval.

*The maximum for odd $b$.* Write $c_a=\frac{b-1}2+y_a$. Then $\Omega=2\sum_a\max(y_a,0)\le b-1$, so $X\le\frac{p(b-1)}2+\frac{b-1}2$. A single $y_a=\frac{b-1}2$ attains this.

*The maximum for even $b$.* Write $c_a=\frac{b-2}2+y_a$. Then $\omega(c_a)=2y_a-1$ if $y_a\ge1$, and 0 otherwise. If $s$ of the $y_a$ are positive, then $s\le\min(p,b-1)$, because each of them adds at least 1 to $\Omega$, and $2\sum_a\max(y_a,0)=\Omega+s\le b-1+s$. So $X\le\frac{p(b-2)}2+\lfloor\frac{b-1+s}2\rfloor$. The bound with $s=\min(p,b-1)$ is attained by $s-1$ values $y_a=1$ and one value $y_a=1+\lfloor\frac{b-1-s}2\rfloor\le\frac b2$.

Every $d$ in the interval occurs, because the number $d-p$ of the other coordinates is not negative: $X_b(p)\le p(b-1)$ gives $d\ge p(b^2-b+1)-1\ge p$. For $p=1$ both formulas give $X_b(1)=b-1$, so $d=b^2-b$ is reached. For $p\ge2$ we have $d\ge2(b^2-b+1)-1>b^2-b$. For $p=0$ we would have $\nu=-d<0$.

**(c)** For $b=2$ we have $\omega(0)=0$ and $\omega(1)=1$, so $\Omega=X$. So $(\nu,X)$ is $(0,0)$, $(1,0)$ or $(1,1)$, and $d=4p-\nu-X$. Counting the positions gives the numbers.

**(d)** Let $S_k=\lbrace c_k\rbrace$ be a tower that obeys the law. If $c_{k,a}\ge b$, then $c_{k+1,a}=o+q$ with $q\ge1$ by the coordinate rule. This number has the quotient $b-1$, so $c_{k+2,a}=o+b-1=b^2-1$, and the value stays $b^2-1$ from then on. So for each coordinate one of three statements holds: it is low on all levels; it is low up to some level $\ell$, at least $b$ on the levels $\ell+1$ and $\ell+2$, and equal to $b^2-1$ from level $\ell+3$ on; it equals $b^2-1$ on all levels. Let $P$ be the set of coordinates that are low on all sufficiently fine levels, and $p=\lvert P\rvert$. The others equal $b^2-1$ on all levels.

*The fine levels.* On all sufficiently fine levels the sum rule applies with $P$ and gives $Y_{k+1}=\lfloor Y_k/b\rfloor$. The numbers $Y_k$ are bounded. If $Y_{k+1}\ge1$, then $Y_k\ge bY_{k+1}$, and $Y$ would be unbounded towards the fine levels. If $Y_{k+1}\le-2$, then $Y_k+1\le b(Y_{k+1}+1)$, and $Y$ would be unbounded again. So $Y\in\lbrace0,-1\rbrace$. Since $\lfloor0/b\rfloor=0$ and $\lfloor-1/b\rfloor=-1$, it is constant, $Y=-\nu$ with $\nu\in\lbrace0,1\rbrace$. So $X=K-\nu$ on these levels, and $\Omega\le(b-1)\nu$ by (4). Also $P\ne\varnothing$, since otherwise $Y=-K=d\ge1$.

*If all coordinates in $P$ are low on all levels*, the same argument holds on all levels, and every $c_k$ is admissible with the same $P$ and $\nu$. Conversely, if all $c_k$ are such cells, then $Y=Y'=-\nu$ and (4) holds for every pair of levels.

*If some coordinate of $P$ is not low on all levels*, let first $b=2$. Let $k$ be the last level up to which all coordinates in $P$ are low. Then $Y_k=-\nu$, as on the finer levels. By the coordinate rule $c_{k+1,a}\le o$ for $a\in P$, so the sum rule applies to the pair of levels $k,k+1$. It gives $Y_{k+1}=Y_k$ and $\Omega(c_k)\le\nu\le1$. For $b=2$ we have $X_k=\Omega(c_k)$. Hence $X_{k+1}=X_k\le1$, and all coordinates in $P$ are still at most $1=b-1$ on level $k+1$. This contradicts the choice of $k$.

Let now $b\ge3$. Let $P_+\subsetneq P$ be the set of coordinates that are low on all levels, $p_+=\lvert P_+\rvert$ and $K_+=p_+b^2-d$. On all sufficiently coarse levels the other coordinates equal $b^2-1$. There the sum rule applies with $P_+$, and iterating $Y\mapsto\lfloor Y/b\rfloor$ reaches 0 or $-1$. So on some level $K_+$ is $X$ or $X+1$, where $X\ge0$ is the sum over $P_+$. In particular $K_+\ge0$, and therefore $K=pb^2-d\ge K_++b^2\ge b^2$. On the fine levels $K=X+\nu\le X_b(p)+1$ by the maximum computed in (b). For odd $b$ this gives

$$
b^2\le K\le\frac{(p+1)(b-1)}2+1,\quad\text{so }p\ge2b+1\quad\text{and}\quad d=pb^2-K\ge pb^2-\frac{(p+1)(b-1)}2-1 .
$$

The last expression increases with $p$, and for $p=2b+1$ it equals $2b^3$. For even $b$ we have $X_b(p)+1\le\frac{p(b-2)}2+b$. So $p\ge\frac{2b(b-1)}{b-2}$, that is $p\ge p_0$, and $d\ge pb^2-\frac{p(b-2)}2-b$. This increases with $p$, and for $p=p_0$ it equals $d^\ast(b)$. So $d\ge d^\ast(b)$ in both cases.

**(e)** Let $b\ge3$, $d=d^\ast(b)$, and put $p_0=2b+1$ for odd $b$. Let

$$
m=\Bigl\lfloor\frac{b-1}2\Bigr\rfloor,\qquad K=p_0b^2-d,\qquad\kappa=K-b^2 .
$$

For odd $b$ we have $K=b^2$ and $\kappa=0$. For even $b$ we have $K=\frac{p_0(b-2)}2+b$, and the choice of $p_0$ gives $0\le\kappa<\frac{b-2}2$. The tower has $d-p_0$ coordinates that equal $b^2-1$ on all levels. The other $p_0$ coordinates are:

| Level | Coordinates |
| --- | --- |
| $k\le0$ | for odd $b$: one $b-1$ and $p_0-1$ times $m$; for even $b$: $b-1$ times $m+1$ and otherwise $m$ |
| $k=1$ | $b^2-b-1$, and $p_0-1$ numbers in $\lbrace0,\dots,m\rbrace$ with sum $b+\kappa$ |
| $k=2$ | $b^2-2$, and $p_0-1$ numbers in $\lbrace0,\dots,m\rbrace$ with sum $\kappa+1$ |
| $k\ge3$ | $b^2-1$, and $p_0-1$ numbers in $\lbrace0,\dots,m\rbrace$ with sum $\kappa$ |

Such numbers exist because $(p_0-1)m\ge b+\kappa$. For odd $b$ the left side is $b(b-1)$. For even $b$ it is at least $b(b-1)-\frac{b-2}2$, and this is at least $b+\frac{b-2}2$ because $(b-1)(b-2)\ge0$. Numbers $x\le m$ have $\omega(x)=0$.

*Steps $0\to0$ and $0\to1$.* On level 0 the sum of the $p_0$ coordinates is $K-1$ and $\Omega=b-1$. For odd $b$ the sum is $b-1+2bm=b^2-1$. For even $b$ it is $p_0m+b-1$ with $m=\frac{b-2}2$, and each of the $b-1$ entries $m+1=\frac b2$ contributes 1 to $\Omega$. On level 1 the sum is $b^2-b-1+b+\kappa=K-1$, and all coordinates are at most $o$. So the sum rule applies with $Y=Y'=-1$, and (4) reads $b-1\le b-1\le b-1$.

*Steps with a moving coordinate.* Let $x=bq+r$ with $q\ge1$ move to $y=o+q$. Its term $b\thinspace h(y,j)-g(x,j)$ in (2) is $-r$ for $j<q$, $-\max(r,b-1-r)$ for $j=q$, and $-(b-1-r)$ for $j>q$. The remaining $p_0-1$ low coordinates have terms (3) with $\omega=0$. Together with the $d-p_0$ constant coordinates they contribute

$$
(b-1)\bigl[(p_0-1)(b^2-1)-(d-p_0)\bigr]-bX'+X=(b-1)(\kappa+1)-bX'+X,
$$

where $X$ and $X'$ are the sums of these $p_0-1$ coordinates on the finer and on the coarser level.

- *Step $1\to2$.* $x=b^2-b-1$ has $q=b-2$, $r=b-1$, and $y=b^2-2$. Its term lies between $-(b-1)$ and $0$. The rest is $(b-1)(\kappa+1)-b(\kappa+1)+b+\kappa=b-1$. The total lies between 0 and $b-1$.
- *Step $2\to3$.* $x=b^2-2$ has $q=b-1$, $r=b-2$, and $y=b^2-1$. Its term is $-(b-2)$ for all $j$, since $b\ge3$. The rest is $(b-1)(\kappa+1)-b\kappa+\kappa+1=b$. The total is $2\le b-1$.
- *Step $3\to3$.* There are $p_0-1$ low coordinates with the sum $\kappa$ and $\Omega=0$, and $\nu=(p_0-1)b^2-d-\kappa=0$. So the cell is admissible.

So (2) holds for all pairs of levels, and the first coordinate is low exactly for $k\le0$. $\square$

*Example.* For $b=3$, $d=54$, 47 coordinates equal 8 on all levels. The other seven are $(2,1,1,1,1,1,1)$ for $k\le0$, $(5,1,1,1,0,0,0)$ for $k=1$, $(7,1,0,0,0,0,0)$ for $k=2$ and $(8,0,0,0,0,0,0)$ for $k\ge3$.

## 11. Proof of Theorem 7

$S_{k-1}$ is a nonempty union of blocks and is contained in the window, which is itself a block. So $S_{k-1}=O_\tau$. As the first member of the second pair it equals $\bigcup_{J\in W}O_J$, so $W=\lbrace\tau\rbrace$ and $S_k=\lbrace z\rbrace$. As the second member of the first pair it equals $\lbrace v_J:J\in W'\rbrace$, so $W'=[b]^d$ and $S_{k-2}=T$. A further pair below would need $T$ to lie in the window, and a further pair above would need $\lbrace z\rbrace$ to be a union of blocks. Neither is possible, since a block has $b^d\ge2$ cells and there are $b^d\ge2$ blocks. $\square$

## 12. Literature and what is new

**Known tools.**

- The iterated six-neighbour step gives the balls of the Manhattan distance, called city-block distance in image processing. See A. Rosenfeld and J. L. Pfaltz, *Distance functions on digital pictures*, Pattern Recognition 1 (1968), 33–61, [doi:10.1016/0031-3203(68)90013-7](https://doi.org/10.1016/0031-3203%2868%2990013-7).
- Shifts of finite type, and the entropy of the walks in a finite graph as the logarithm of the spectral radius: D. Lind and B. Marcus, *An Introduction to Symbolic Dynamics and Coding*, second edition, Cambridge University Press, 2021, Chapters 2 and 4, [doi:10.1017/9781108899727](https://doi.org/10.1017/9781108899727).
- Bounds for the spectral radius by the quotients $\frac{(Mx)_i}{x_i}$ go back to L. Collatz and H. Wielandt. Passing to a quotient by classes with equal numbers of neighbours is the method of equitable partitions.
- Coarse descriptions of cellular automata by cellular automata: N. Israeli and N. Goldenfeld, *Coarse-graining of cellular automata, emergence, and the predictability of complex systems*, Physical Review E 73 (2006), 026203, [doi:10.1103/PhysRevE.73.026203](https://doi.org/10.1103/PhysRevE.73.026203). There one coarse-graining map is applied to all states of an automaton. Here the summary of one level fills only a window of the next, and the question is which states satisfy the law on all levels.
- Cellular automata on nested lattices, in which the cells of each finer lattice have half the size and are updated twice as often: M. Schaller and K. Svozil, *Scale-invariant cellular automata and self-similar Petri nets*, The European Physical Journal B 69 (2009), 297–311, [doi:10.1140/epjb/e2009-00147-x](https://doi.org/10.1140/epjb/e2009-00147-x). There the lattices are coupled by the local rule. Here every level runs on its own, and the law is a condition on the states.

**In this directory.** [Towers of nested tiles](nested-tile-towers.md) determines $\Omega_\infty$ and its entropy. Its Proposition 4 has Theorem 1(a) for $b=2$ and one pair of levels, the validity of the law for clean pairs, and the fact that a tower of clean pairs on all levels is the zero tower. The remark after its proof states Theorem 7 for $b=2$, $d=3$. [Local rules that look the same at every scale](exact-block-scale-laws.md) asks for step rules that satisfy a scale law for all patterns. Here the rule is fixed and the patterns are sought.

**What this note adds.** The criterion for all $b$ and $d$ and the number of steps that must be tested, the description of the solutions as a shift of finite type with its finite data for the tile of the book, the structure theorem, the explicit full shift $Y$, the classification of the towers with one lit cell per level with the exact threshold $d^\ast(b)$, and Theorem 7 for general $b$ and $d$. A short literature search found no source for these statements. No claim of priority is made.

**Machine-checked part.** The Lean kernel has checked the theorem [`coarsen_reached_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/Polycubes/OctantDilation.lean#L175). It describes when an octant is completely lit after $n$ steps from a union of full octants, in dimension 3 with octants of any side. This is the finer side of (39.16.2). The theorems of this note are written proofs, and Theorem 3 is a finite computation. They are not machine-checked in that repository.

**Open.** No description by hand is known here for the 348 profiles of $R$, or for the 121 constant profiles that lie outside $Y$ and do not belong to the full tile or a single cell. For $b\ge3$ and $d\ge d^\ast(b)$ the towers with one lit cell per level are not classified.

## 13. Finite checks

The program [scale-law-towers.py](scale-law-towers.py) uses only the Python standard library and reads no files. It needs Python 3.10 or later. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/scale-law-towers.py
```

It prints one line per check and ends with `56 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 30 seconds of processor time. All decisions are made with integers and fractions. Floating point numbers only serve to find trial vectors for the bounds of $\lambda$ and $\lambda_w$. Random samples have fixed seeds and are labelled as samples.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | for $b=2$, $d=3$: literal iteration of the step for $t=0,\dots,10$ against the criterion for 600 pairs of nonempty words (sample) and for all 256 clean pairs; the two towers of part (c), level by level; the sufficiency of $t\le3$ on the complete list of pairs |
| Theorem 3 | complete: the 917 profiles; the search for all 128172 candidate pairs; the graph and its classes; the bounds for $\lambda$; the 38 classes, the characteristic polynomial and its irreducibility; the table of Section 7 with all numbers of words; the exact weights of 28448 edges and the bounds for $\lambda_w$; the bounds for the share of pairs |
| Lemmas 1 and 2 | the pairs of 3000 random words (sample) occur in the list; the numbers $N(\alpha,\beta)$ against complete listings for 10 profiles and against independent sums for 20 further profiles |
| Table of Section 6 | complete: all nonempty subsets of $T$ for $(b,d)=(2,1),(3,1),(4,1),(2,2)$ |
| Theorem 4 | on the essential part for $b=2$, $d=3$, and $r_k\le d$ for the four small tiles |
| Theorem 5 | the set $S$ for all pairs in $Y$ with $d=1$, $b\le6$ and with $b=2$, $d\le3$, and for 150 pairs with $b=3$, $d=2$ (sample); $\lvert Y_{2,d}\rvert$ for $d\le3$ |
| Theorem 6 | (2) against the profiles, and the coordinate rule, for all pairs of cells with $(b,d)=(2,1),(2,2),(2,3),(3,1),(3,2),(4,1)$; part (a) for all cells up to order of the coordinates with $b=2$, $d\le13$, with $b=3$, $d\le8$ and with $b=4$, $d\le4$; the numbers of part (c) for $d\le13$; the intervals of part (b) for $b\le7$, $p\le4$; all towers with one lit cell per level for $b=2$, $d\le5$, for $b=3$, $d\le3$ and for $b=4$, $d\le2$; the towers of part (e) for $b\le16$; the lower bound for $d^\ast(b)$ by dynamic programming for $b\le9$ |
| Theorem 7 | $b=2$, $d=3$ |

The checks do not cover the following. The theorems for all $b$ and $d$ rest on the proofs. Theorem 3 and the sufficiency of $t\le3$ in Theorem 1(c) rest on the computation. That a finite list of pairs decides these statements rests on Theorems 1 and 2 and on Lemmas 1 and 2. The program does not compute $\lambda_w$ beyond nine digits, and it gives the share in Theorem 3, part 6, only as an interval. For $b=3$ and $b=4$ the range of the check of part (d) contains no admissible cell, so it only confirms that there are no such towers.
