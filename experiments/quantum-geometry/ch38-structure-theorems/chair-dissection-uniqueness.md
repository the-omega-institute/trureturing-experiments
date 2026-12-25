# Uniqueness of chair dissections

Remove one of the $2^d$ unit cubes from a $d$-dimensional cube of side 2. The remaining shape is a chair. The chair scaled by 2 can be cut into $2^d$ unit chairs, seven arms and one central keystone when $d=3$. This note proves that nothing else is possible. In every dimension $d\ge2$ the doubled chair has exactly one dissection into unit chairs. For $d\ge3$ the same holds for the chair scaled by any power of 2, for the cube of side $2^k$ without any one of its cells, and for the infinite orthant, with no hierarchy assumed. In the plane these three statements fail, and the L-tromino scaled by 4 already has more than one tiling.

## 1. The question

[Section 38.42](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s42-chair44-stereoscopic-tape-u64-telescoping-addressing-and-8-in-4096-binary-core.md) of *Geometric Intuition for Quantum Computing* builds a memory address from the three-dimensional chair. It cuts the 56 cells of the doubled chair into a keystone and seven arms (formulas 38.42.4 and 38.42.5), repeats the step on every scale, and records the position of the missing corner by the rule

$$
\mathrm{stepOrient}(o,e)=o\text{ if }e=o,\qquad \mathrm{stepOrient}(o,e)=7\oplus e\text{ if }e\ne o .\tag{38.42.6}
$$

The book presents this as a construction. Two questions remain. Could the doubled chair be cut in another way, so that the rule is a choice? Could the large chair be cut into unit chairs in a way that ignores the intermediate scales? Theorem 1 answers the first question for every $d\ge2$ and Theorem 3 the second for every $d\ge3$. Both answers are no.

## 2. Definitions and results

Let $d\ge 1$ and $Q=\lbrace 0,1\rbrace^d$. Write $\varepsilon_i$ for the $i$-th unit vector, $1_S=\sum_{i\in S}\varepsilon_i$ for $S\subseteq[d]=\lbrace1,\dots,d\rbrace$, and $\mathbf 1=(1,\dots,1)$.

- A *cell* is a point $x\in\mathbb Z^d$. It stands for the unit cube $x+[0,1]^d$.
- $\mathrm{box}(a)=a+Q$ for $a\in\mathbb Z^d$.
- A *unit chair* is $\mathrm{box}(a)\setminus\lbrace m\rbrace$ with $m\in\mathrm{box}(a)$. It has $2^d-1$ cells and *misses* the cell $m$. Its *notch* is $m-a\in Q$.
- $K_o=Q\setminus\lbrace o\rbrace$ for $o\in Q$, and $K=K_{\mathbf 1}$.
- A *tiling* of $R\subseteq\mathbb Z^d$ is a partition of $R$ into unit chairs.
- $B_z=2z+Q$ is the *even box* of $z\in\mathbb Z^d$. The even boxes partition $\mathbb Z^d$.
- For $F\subseteq\mathbb Z^d$ let $2F=\bigcup_{z\in F}B_z$, and let $2^kF$ be the $k$-fold iterate.

So $2K=\lbrace0,1,2,3\rbrace^d\setminus\lbrace2,3\rbrace^d$, and $2^kK$ is the cube $\lbrace0,\dots,2^{k+1}-1\rbrace^d$ without the octant $\lbrace2^k,\dots,2^{k+1}-1\rbrace^d$.

**Theorem 1.** Let $d\ge 2$ and $o\in Q$. The region $2K_o$ has exactly one tiling. It consists of

- the *arms* $B_e\setminus\lbrace\mathbf 1+e\rbrace$ for $e\in Q$, $e\ne o$, with notch $\mathbf 1-e$;
- the *keystone* $\mathbf 1+K_o$, with notch $o$.

**Corollary 1.** Let $d\ge2$ and $k\ge0$. A chair of scale $2^j$ is $2^jt$ with $t$ a unit chair. There is exactly one sequence $T_k,T_{k-1},\dots,T_0$ in which $T_k=\lbrace 2^kK\rbrace$, each $T_j$ is a partition of $2^kK$ into chairs of scale $2^j$, and each element of $T_j$ is a union of elements of $T_{j-1}$. A chair with notch $o$ is always split by the rule

> the central child has notch $o$, and the child in octant $e\ne o$ has notch $\mathbf 1-e$. (★)

For $d=3$ this is formula (38.42.6).

For a unit chair $t=w+K_u$ let $D(t)$ be the tiling of $2t$ given by Theorem 1. It consists of the *centre* $2w+\mathbf 1+K_u$ and the arms $B_{w+v}\setminus\lbrace2w+\mathbf 1+v\rbrace$ for $v\in Q$, $v\ne u$. For a tiling $\tau$ let $D(\tau)$ be the union of the families $D(t)$, $t\in\tau$. If $\tau$ tiles $F$, then $D(\tau)$ tiles $2F$.

For $z_0\in F$, a cell $y\in B_{z_0}$ and a tiling $\tau$ of $F\setminus\lbrace z_0\rbrace$ let $D_y(\tau)=D(\tau)\cup\lbrace B_{z_0}\setminus\lbrace y\rbrace\rbrace$. This is a tiling of $2F\setminus\lbrace y\rbrace$.

**Theorem 2.** Let $d\ge3$.

1. If $F$ is contained in a translate of $\mathbb N^d$, for example if $F$ is finite, then $D$ is a bijection from the tilings of $F$ to the tilings of $2F$.
2. If $F$ is finite, $z_0\in F$ and $y\in B_{z_0}$, then $D_y$ is a bijection from the tilings of $F\setminus\lbrace z_0\rbrace$ to the tilings of $2F\setminus\lbrace y\rbrace$.

**Theorem 3.** Let $d\ge3$ and $k\ge0$. No hierarchy is assumed.

- (a) $2^kK_o$ has exactly one tiling, the hierarchical tiling $D^k(\lbrace K_o\rbrace)$.
- (b) The cube $\lbrace0,\dots,2^k-1\rbrace^d$ without any one of its cells has exactly one tiling.
- (c) The orthant $\mathbb N^d$ has exactly one tiling, the increasing union of the tilings $D^k(\lbrace K\rbrace)$ of $2^kK$.
- (d) No box $\lbrace0,\dots,n_1-1\rbrace\times\dots\times\lbrace0,\dots,n_d-1\rbrace$ with integers $n_i\ge1$ has a tiling.
- (e) For finite $F$ the sets $F,2F,4F,\dots$ all have the same number of tilings.

**Corollary 2.** Let $d\ge3$, $L\ge1$ and $y=(2^L-1)\mathbf 1$. The only tiling of $\lbrace0,\dots,2^L-1\rbrace^d\setminus\lbrace y\rbrace$ is the union over $t=0,\dots,L-1$ of the hierarchical tilings of the shells $(2^L-2^{L-t})\mathbf 1+2^{L-t-1}K$.

For $d=3$ these are the shells of the telescoping address in (38.42.8). The last shell together with $y$ is the $2^3$ core. So the unit chairs, all coarser levels and the rule (★) are determined by the region alone. The naming of the $2^d$ children of a node remains a convention. The book names an arm by its octant $e\ne o$ and gives the free name $o$ to the centre.

**Theorem 4.** Let $d=2$, where unit chairs are L-trominoes.

- (a) The $3\times1$ strip has no tiling and its double, the $6\times2$ rectangle, has one. So $D$ is not surjective.
- (b) Let $N(k)$ be the number of tilings of $2^kK$. Then $N(0)=N(1)=1$, $N(2)\ge2$ and $N(k)\ge N(2)^{4^{k-2}}$ for $k\ge2$.
- (c) The square of side 8 without any one of its cells and the quadrant $\mathbb N^2$ have more than one tiling.

For $d=1$ a chair is a single cell and every set has exactly one tiling. Hence $2^kK$ has exactly one tiling for all $k$ if and only if $d\ne2$.

The last theorem removes the assumption that the pieces lie on the lattice. A *polycube* is a finite nonempty union of closed lattice cubes $x+[0,1]^d$, $x\in\mathbb Z^d$. A *dissection* of a closed set $R\subseteq\mathbb R^d$ is a family of sets $\varphi(P)$, where $P$ is a polycube that may depend on the piece and $\varphi$ is an isometry of $\mathbb R^d$, whose interiors are pairwise disjoint and whose union is $R$. Rotations, reflections and all real translations are allowed.

**Theorem 5.** Let $d\ge2$, and let $R$ be a union of closed lattice cubes that contains no complete straight line in any direction.

- (a) In every dissection of $R$ into isometric copies of polycubes, every piece is a union of lattice cubes.
- (b) Theorem 1, Corollary 1, Theorem 2, Theorem 3 and Corollary 2 hold for dissections into arbitrary congruent copies of the closed unit chair, with cells replaced by closed unit cubes.
- (c) For $d\ge3$ no box $[0,n_1]\times\dots\times[0,n_d]$ with real $n_i>0$ can be dissected into congruent copies of the closed unit chair.

Bounded sets and the orthant $[0,\infty)^d$ contain no line.

## 3. One step

Two facts are used throughout.

**(F1)** Let $d\ge2$ and let $T$ be a unit chair with box $\mathrm{box}(a)$. For each $i$ both values $a_i$ and $a_i+1$ occur as $i$-th coordinates of cells of $T$, because each occurs for $2^{d-1}\ge2$ cells of the box and one cell is missing. Hence $T$ determines $a$, and if $T$ lies in a product of intervals, so does $\mathrm{box}(a)$.

**(F2)** Two different chairs of a tiling are disjoint. So every common cell of their boxes is missed by at least one of them, and each chair misses exactly one cell of its box.

**Proof of Theorem 1.** *Existence.* For $e\ne o$ we have $\mathbf 1+e=2e+(\mathbf 1-e)\in B_e$. The arm is a unit chair and leaves the one cell $\mathbf 1+e$ of $B_e$ uncovered. The cells $\mathbf 1+e$, $e\ne o$, form the keystone.

*Uniqueness.* Let a tiling of $2K_o$ be given and let $e\ne o$. The cell $3e$ lies in $B_e$, hence in the region. Let $T$ be the chair that contains it, with box $\mathrm{box}(a)$. By (F1), $0\le a_i\le2$. As $3e\in\mathrm{box}(a)$, we get $a_i=0$ where $e_i=0$ and $a_i=2$ where $e_i=1$. So $\mathrm{box}(a)=B_e$ and $T=B_e\setminus\lbrace x_e\rbrace$ for some cell $x_e$.

These $2^d-1$ chairs are different and leave uncovered exactly the $2^d-1$ cells $x_e$. A chair has $2^d-1$ cells, so exactly one chair $T_\ast$ remains and $T_\ast=\lbrace x_e:e\ne o\rbrace$. Let $\mathrm{box}(a)$ be its box and fix $i$. Each value of the $i$-th coordinate is taken by $2^{d-1}\ge2$ elements of $Q$, so there are $e,e'\ne o$ with $e_i=0$ and $e'_i=1$. The $i$-th coordinate of $x_e\in B_e$ is at most 1, and that of $x_{e'}\in B_{e'}$ is at least 2. Both lie in $\lbrace a_i,a_i+1\rbrace$, so $a_i=1$. Hence $\mathrm{box}(a)=\mathbf 1+Q$. This box meets $B_e$ only in $\mathbf 1+e$, so $x_e=\mathbf 1+e$ for all $e\ne o$. ∎

**Proof of Corollary 1.** Go down from $j=k$. The elements of $T_{j-1}$ inside a given element of $T_j$ partition it into chairs of half its scale. Dividing coordinates by $2^{j-1}$ gives a tiling of an even translate of some $2K_o$. By Theorem 1 it exists, is unique and obeys (★). ∎

The level $T_0$ for $2^kK$ is $D^k(\lbrace K\rbrace)$, since $T_1$ for $2^kK$ is the doubled $T_0$ for $2^{k-1}K$ and $D$ splits each doubled chair.

## 4. The doubling theorem

Let $d\ge3$, and let $\tau$ be a tiling of $R$, where $R=2F$ or $R=2F\setminus\lbrace y\rbrace$ as in Theorem 2. Call an even box $B$ *saturated* if the chairs of $\tau$ that are not contained in $B$ cover together at most one cell of $B$. An even box is saturated in two situations:

- it contains a chair of $\tau$, because then only one of its cells is left;
- it is $B_z$ with $z\notin F$, because then it contains no cell of $R$.

The proof has two parts. Sections 4.1 to 4.3 show that every $B_z$, $z\in F$, contains a chair. Section 4.4 shows that the rest is then forced.

### 4.1 The step lemma

**Lemma 1.** Let $d\ge3$ and $\sigma\in\lbrace1,-1\rbrace^d$. Let $z\in F$ with $B_z\subseteq R$, and suppose that for every nonempty $S\subseteq[d]$ the box of $z-\sum_{i\in S}\sigma_i\varepsilon_i$ is saturated. Then $B_z$ contains a chair of $\tau$.

*Proof.* Translate by an even vector so that $z=0$. In the coordinates with $\sigma_i=-1$ apply $x_i\mapsto1-x_i$. This maps even boxes to even boxes, namely $B_z$ to the box of the vector with $z_i$ replaced by $-z_i$, and it maps chairs to chairs. So we may assume $\sigma=\mathbf 1$. Now $B_0=Q\subseteq R$, and $B_{-1_S}$ is saturated for every nonempty $S$. Suppose that $B_0$ contains no chair of $\tau$.

**(a) The shape of a chair that meets $B_0$.** Let $T\in\tau$ meet $B_0$ and let $\mathrm{box}(g)$ be its box. Then $g\in\lbrace-1,0,1\rbrace^d$ and $g\ne0$. Let $N,M,P$ be the sets of $i$ with $g_i=-1,0,1$, and let $n,m,p$ be their sizes. For $S\subseteq N$ the set $\mathrm{box}(g)\cap B_{-1_S}$ consists of $2^m$ cells: the $i$-th coordinate is $-1$ for $i\in S$, $0$ for $i\in N\setminus S$, $1$ for $i\in P$, and free in $\lbrace0,1\rbrace$ for $i\in M$. For $S\ne\emptyset$ the chair $T$ is not contained in $B_{-1_S}$, because it meets $B_0$. By saturation it covers at most one of these $2^m$ cells and misses at least $2^m-1$. The boxes $B_{-1_S}$ are disjoint, and $T$ misses one cell in all. Hence

$$
(2^n-1)(2^m-1)\le1,\quad\text{that is, }n=0\text{ or }m=0\text{ or }n=m=1. \tag{1}
$$

**(b) The chair $U$ that covers the cell $0$.** Its vector $g$ has entries in $\lbrace-1,0\rbrace$, so $p=0$ and $n+m=d\ge3$. As $g\ne0$, $n\ge1$. By (1), $m=0$. So $U$ has box $\mathrm{box}(-\mathbf 1)$.

**(c) The chair $V_i$ that covers $\varepsilon_i$.** Here $g_i\in\lbrace0,1\rbrace$ and $g_j\in\lbrace-1,0\rbrace$ for $j\ne i$. If $g_i=0$, then $p=0$, $m\ge1$, $n\ge1$ and $n+m=d\ge3$, against (1). So $g_i=1$, $P=\lbrace i\rbrace$ and $n+m=d-1$. By (1) one of the following holds:

- (c1) $g=\varepsilon_i$;
- (c2) $g=\varepsilon_i-1_{[d]\setminus\lbrace i\rbrace}$;
- (c3) $d=3$ and $g=\varepsilon_i-\varepsilon_j$ for some $j\ne i$.

Case (c2) is impossible. Let $S\subseteq[d]\setminus\lbrace i\rbrace$ be nonempty. The box $B_{-1_S}$ contains the cell $-1_S$ of the box of $U$ and the different cell $-1_S+\varepsilon_i$ of the box of $V_i$. Neither chair is contained in $B_{-1_S}$. By saturation $U$ or $V_i$ misses its cell there. Different $S$ give different cells, so $2^{d-1}-1\le2$, which is false for $d\ge3$.

**(d) End of the proof for $d\ge4$.** Only (c1) is left, so $V_1$ and $V_2$ have boxes $\mathrm{box}(\varepsilon_1)$ and $\mathrm{box}(\varepsilon_2)$ and are different. The boxes share the $2^{d-2}\ge4$ cells with first and second coordinate 1 and the others in $\lbrace0,1\rbrace$. By (F2) the two chairs together miss at least 4 cells. They miss only 2, a contradiction.

**(e) End of the proof for $d=3$.** Each $V_i$ has box $\mathrm{box}(\varepsilon_i)$ or $\mathrm{box}(\varepsilon_i-\varepsilon_j)$ with $j\ne i$. The boxes of $V_1,V_2,V_3$ are different, so these are three different chairs.

Suppose $V_i$ has box $\mathrm{box}(\varepsilon_i-\varepsilon_j)$ and let $l$ be the third index. This box has two cells in $B_{-\varepsilon_j}$, namely $-\varepsilon_j+\varepsilon_i$ and $-\varepsilon_j+\varepsilon_i+\varepsilon_l$. The chair $V_i$ misses at most one of them and, by saturation, covers at most one. So it covers exactly one, its missing cell lies in $B_{-\varepsilon_j}$, and no other chair that is not contained in $B_{-\varepsilon_j}$ covers a cell of $B_{-\varepsilon_j}$. In particular $U$ misses the cell $-\varepsilon_j$, which lies in $\mathrm{box}(-\mathbf 1)\cap B_{-\varepsilon_j}$. As $U$ misses only one cell, $j$ is the same for all chairs $V_i$ of this kind. Fix this $j$. Then $V_j$ is not of this kind and has box $\mathrm{box}(\varepsilon_j)$. Let $i,l$ be the other two indices.

- *Both $V_i$ and $V_l$ are of this kind.* Each covers a cell of $B_{-\varepsilon_j}$. That makes two cells, against saturation.
- *Only $V_i$ is of this kind.* Then $V_l$ has box $\mathrm{box}(\varepsilon_l)$. The missing cell of $V_i$ lies in $B_{-\varepsilon_j}$, so $V_i$ contains the cell $\varepsilon_i+\varepsilon_l$ of its box. This cell lies in $\mathrm{box}(\varepsilon_l)$, so $V_l$ misses it and contains the other cells $\varepsilon_l+\varepsilon_j$ and $\varepsilon_i+\varepsilon_l+\varepsilon_j$ of its box. Both lie in $\mathrm{box}(\varepsilon_j)$, so $V_j$ misses two cells, a contradiction.
- *None is of this kind.* The three boxes are $\mathrm{box}(\varepsilon_1),\mathrm{box}(\varepsilon_2),\mathrm{box}(\varepsilon_3)$, and $(1,1,1)$ lies in all of them. At most one of the three chairs contains it, so two of them, say $V_i$ and $V_l$, miss it. Both then contain every other cell of their boxes, in particular the common cell $\varepsilon_i+\varepsilon_l$, a contradiction. ∎

### 4.2 Every even box contains a chair: no cell removed

Let $R=2F$ with $F\subseteq c+\mathbb N^d$. We show by induction on $\sum_i(z_i-c_i)$ that $B_z$ contains a chair for every $z\in F$. For nonempty $S$ the box of $z-1_S$ is saturated. If $z-1_S\notin F$, it contains no cell of $R$. If $z-1_S\in F$, it contains a chair by induction. Lemma 1 with $\sigma=\mathbf 1$ applies.

### 4.3 Every even box contains a chair: one cell removed

Let $F$ be finite and $R=2F\setminus\lbrace y\rbrace$ with $y\in B_{z_0}$.

*Boxes $B_z$ with $z\in F$, $z\ne z_0$.* Write $z_{0,i}$ for the $i$-th coordinate of $z_0$, and choose $i$ with $z_i\ne z_{0,i}$. Let $\sigma_i=1$ if $z_i < z_{0,i}$ and $\sigma_i=-1$ if $z_i > z_{0,i}$, and choose the other signs arbitrarily. Let $Z$ be the set of all $z'\in F$ with $\sigma_jz'_j\le\sigma_jz_j$ for all $j$. Then $z_0\notin Z$. For $z'\in Z$ and nonempty $S$, the point $z'-\sum_{j\in S}\sigma_j\varepsilon_j$ either lies in $Z$ or does not lie in $F$. The set $Z$ is finite. Induction on $\sum_j\sigma_jz'_j$ with Lemma 1 shows that $B_{z'}$ contains a chair for every $z'\in Z$, in particular for $z'=z$.

*The box $B_{z_0}$.* Translate so that $z_0=0$, and suppose that $B_0$ contains no chair. All other even boxes are saturated. Let a chair $T$ meet $B_0$, with box $\mathrm{box}(g)$, $g\in\lbrace-1,0,1\rbrace^d$, $g\ne0$, and let $m$ be the number of zeros of $g$. The box meets $2^{d-m}$ even boxes in $2^m$ cells each. All of them except $B_0$ are saturated and do not contain $T$. So $(2^{d-m}-1)(2^m-1)\le1$ with $d-m\ge1$. As $d\ge3$, this forces $m=0$. Thus every cell $f\in B_0\setminus\lbrace y\rbrace$ is covered by a chair $W_f$ whose box meets $B_0$ only in $f$, and this box is $\mathrm{box}(2f-\mathbf 1)$.

Among the $2^{d-1}\ge2$ disjoint pairs $\lbrace f,f+\varepsilon_1\rbrace$ in $B_0$ choose one that avoids $y$, and let $f'=f+\varepsilon_1$. Put $g=2f-\mathbf 1$. For nonempty $S\subseteq\lbrace2,\dots,d\rbrace$ let $z_S=\sum_{i\in S}g_i\varepsilon_i$. The boxes of $W_f$ and $W_{f'}$ each meet $B_{z_S}$ in one cell, with first coordinate 0 and 1 respectively. By saturation one of the two chairs misses its cell. Hence $2^{d-1}-1\le2$, which is false. So $B_0$ contains a chair.

### 4.4 Everything else is forced

Now every $B_z$, $z\in F$, contains a chair of $\tau$. It contains only one, since $2(2^d-1)>2^d$. Write this chair as $B_z\setminus\lbrace x_z\rbrace$. When $y$ is removed, the chair in $B_{z_0}$ does not contain $y$, so $x_{z_0}=y$. Put $F_\ast=F$ in part 1 of Theorem 2 and $F_\ast=F\setminus\lbrace z_0\rbrace$ in part 2. The remaining chairs of $\tau$ partition the set $X=\lbrace x_z:z\in F_\ast\rbrace$, which has exactly one cell in each $B_z$, $z\in F_\ast$.

Let $T$ be one of the remaining chairs, with box $\mathrm{box}(a)$. Suppose some $a_i$ is even. Then the box is the union of $2^{d-1}\ge2$ pairs $\lbrace c,c+\varepsilon_i\rbrace$ with $c_i=a_i$, and each pair lies in one even box. As $T$ misses one cell, it contains one of the pairs, that is, two cells of one even box. This contradicts $T\subseteq X$. So $a=2w+\mathbf 1$ with $w\in\mathbb Z^d$, and $T=2w+\mathbf 1+K_u$ for some $u\in Q$. Since $2w+\mathbf 1+v\in B_{w+v}$, we get $w+v\in F_\ast$ and $x_{w+v}=2w+\mathbf 1+v$ for all $v\ne u$. Put $T'=w+K_u$. This is a unit chair in $F_\ast$, and $z\in T'$ if and only if $x_z\in T$. Each $x_z$ lies in exactly one $T$. So the chairs $T'$ form a tiling $c(\tau)$ of $F_\ast$.

The chairs $T$ are the centres for $c(\tau)$, and the chairs $B_z\setminus\lbrace x_z\rbrace$, $z\in F_\ast$, are its arms. So $\tau=D(c(\tau))$ in part 1 and $\tau=D_y(c(\tau))$ in part 2. Conversely, let $\tau=D(\tau')$. The chairs of $\tau$ contained in an even box are the arms and the others are the centres $2w+\mathbf 1+K_u$, so $c(\tau)=\tau'$. The same holds for $D_y$. Hence $c$ is the inverse of $D$ and of $D_y$ respectively. This proves Theorem 2. ∎

## 5. Consequences

**Proof of Theorem 3.** (e) is Theorem 2(1). For (a), $K_o$ has exactly one tiling, itself. Apply Theorem 2(1) $k$ times.

(b) Induct on $k$. For $k=0$ the set is empty and has exactly one tiling, the empty one. For $k\ge1$ let $F=\lbrace0,\dots,2^{k-1}-1\rbrace^d$, and let $y\in B_{z_0}$ be the removed cell. By Theorem 2(2) the tilings of $2F\setminus\lbrace y\rbrace$ correspond to those of $F\setminus\lbrace z_0\rbrace$, and there is one.

(c) In a tiling of $\mathbb N^d$ the chair that contains $0$ has box $\mathrm{box}(0)$ by (F1), so it is $K_u$ with $u\ne0$. Note $2\mathbb N^d=\mathbb N^d$. Let $\tau$ be a tiling of $\mathbb N^d$ and put $\tau_0=\tau$, $\tau_{j+1}=c(\tau_j)$. Then $\tau_j=D(\tau_{j+1})$. The chair of $\tau_{j+1}$ at $0$ is some $K_u$ with $u\ne0$, and the arm of $D(K_u)$ in $B_0$ is $B_0\setminus\lbrace\mathbf 1\rbrace=K$. So $K\in\tau_j$ for every $j\ge0$. Hence $D^j(\lbrace K\rbrace)\subseteq D^j(\tau_j)=\tau$ for every $j$. The family $D^j(\lbrace K\rbrace)$ tiles $2^jK$, which contains $\lbrace0,\dots,2^j-1\rbrace^d$. So the union over $j$ covers $\mathbb N^d$, and $\tau$ equals it. Conversely, $K\in D(\lbrace K\rbrace)$ gives $D^j(\lbrace K\rbrace)\subseteq D^{j+1}(\lbrace K\rbrace)$, so the union is a tiling.

(d) Suppose some box is tiled, and take one with the smallest $\sum n_i$. Consider the cells $2j\varepsilon_1$ with $0\le2j\le n_1-1$. We claim that the chair $T_j$ that covers $2j\varepsilon_1$ has box $\mathrm{box}(2j\varepsilon_1)$. By (F1) its box lies in the given box, so it is $\mathrm{box}(a\varepsilon_1)$ with $a\in\lbrace2j-1,2j\rbrace$ and $a\ge0$. For $j=0$ this gives $a=0$. For $j\ge1$ and $a=2j-1$ the box shares the $2^{d-1}\ge4$ cells with first coordinate $2j-1$ with the box $\mathrm{box}(2(j-1)\varepsilon_1)$ of $T_{j-1}\ne T_j$. The two chairs miss only two cells, against (F2). The claim follows by induction. If $n_1$ were odd, $j=(n_1-1)/2$ would give a box with cells of first coordinate $n_1$, against (F1). So $n_1$ is even, and likewise every $n_i$. By Theorem 2(1) the box with sides $n_i/2$ is tiled too, against minimality. ∎

**Proof of Corollary 2.** Shell number $t$ is the cube $\lbrace2^L-2^{L-t},\dots,2^L-1\rbrace^d$ without the cube $\lbrace2^L-2^{L-t-1},\dots,2^L-1\rbrace^d$. So the shells are disjoint and their union is the large cube without $y$. The hierarchical tilings of the shells give a tiling. By Theorem 3(b) it is the only one. ∎

## 6. Where the hypotheses are needed

**Proof of Theorem 4.** (a) The strip contains no L-tromino. The $3\times2$ rectangle is the union of two L-trominoes, and the $6\times2$ rectangle is the union of two such rectangles.

(b) $N(1)=1$ is Theorem 1. The following is a tiling of $4K$. Equal letters mark one tromino, and the bottom row has second coordinate 0.

```text
AABB....
CADB....
CCDD....
EEFF....
GEFHHIIJ
GGKKHIJJ
LLMKNOOP
LMMNNOPP
```

The pieces `L` and `M` fill the $3\times2$ rectangle in the lower left corner, and reflecting it gives a second tiling. So $N(2)\ge2$. For $k\ge2$ the level $T_2$ of Corollary 1 partitions $2^kK$ into $4^{k-2}$ copies of $4K$ up to symmetry. Each can be tiled independently in $N(2)$ ways, and different choices give different tilings.

(c) By reflections the missing cell can be moved into the quadrant $\lbrace4,\dots,7\rbrace^2$. That quadrant without the cell can be tiled by Golomb's theorem (section 8), and the rest of the square is $4K$, which has at least two tilings. The nested tilings $D^j(\lbrace K\rbrace)$ of the proof of Theorem 3(c) also exist for $d=2$ and give a tiling of $\mathbb N^2$. It contains a tiling of $4K$, which can be exchanged for another one. ∎

Exhaustive search gives $N(2)=409$. This number is computed and not proved by hand. The statements above need only $N(2)\ge2$.

**A boundary is needed in Theorem 2.** For $F=\mathbb Z^d$ the map $D$ is not surjective. Let $h(x)=\sum_i2^{i-1}x_i$. On $K$ the function $h$ takes each value $0,\dots,2^d-2$ once. So the translates of $K$ by the lattice $\lbrace x:h(x)\equiv0\pmod{2^d-1}\rbrace$ tile $\mathbb Z^d$, and all these chairs have the same notch. A tiling $D(\tau')$ contains, for each chair $w+K_u$ of $\tau'$, arms with the notches $\mathbf 1-v$ for all $v\ne u$, hence at least two different notches. So the lattice tiling is not in the image of $D$, and $\mathbb Z^d$ has more than one tiling.

**Not covered.** Theorem 2(2) assumes that $F$ is finite. The orthant $\mathbb N^d$ without one cell, and other infinite sets with a cell of $2F$ removed, are not treated.

## 7. Pieces in arbitrary position

**Proof of Theorem 5(a).** Only finitely many pieces meet a given ball of radius $r$. Indeed, each such piece has a unit cube that meets the ball, and this cube lies in the concentric ball of radius $r+\sqrt d$. Cubes of different pieces have disjoint interiors and volume 1. So the family of pieces is locally finite and countable.

For each piece fix $T=\varphi_T(P_T)$ with $\varphi_T(x)=A_Tx+t_T$. The lines spanned by $A_T\varepsilon_1,\dots,A_T\varepsilon_d$ are the *axes* of $T$. The boundary of $T$ lies in finitely many hyperplanes, each perpendicular to an axis of $T$. Let $E$ be the closure of $\mathbb R^d\setminus R$. It is the union of the lattice cubes not in $R$, its interior is disjoint from the interior of every piece, and its boundary lies in the hyperplanes $x_i=h$ with $h\in\mathbb Z$. Treat $E$ as one more piece, whose axes are the coordinate axes. All pieces are closures of their interiors, so two different pieces meet only in boundary points of both.

*General argument.* Let $n$ be a unit vector. Split the pieces, including $E$, into two classes with unions $U$ and $V$, such that $E$ belongs to the class of $V$. Both unions are closed by local finiteness, and $U\cup V=\mathbb R^d$. Assume

(2) the image of $U\cap V$ under the orthogonal projection $\pi$ along $n$ onto $n^\perp$ is a null set for $(d-1)$-dimensional measure.

Then the class of $U$ is empty. Otherwise let $T$ be a piece in it. The projection of the interior of $T$ is a nonempty open subset of $n^\perp$, so there is a line $\ell$ parallel to $n$ that meets $T$ and does not meet $U\cap V$. The line is the disjoint union of the closed sets $\ell\cap U\ne\emptyset$ and $\ell\cap V$. As $\ell$ is connected, $\ell\subseteq U\subseteq R$. But $R$ contains no line.

*Step 1: all axes are coordinate axes.* Suppose some piece has an axis $\mathbb Rn$ with $\lvert n\rvert=1$ that is not a coordinate axis. Let $U$ be the union of all pieces that have $\mathbb Rn$ as an axis, and $V$ the union of all others, including $E$. The set $U\cap V$ is contained in a countable union of sets $H\cap H'$, where the hyperplane $H$ is perpendicular to an axis of a piece in $U$ and $H'$ to an axis of a piece in $V$. The normal of $H'$ is not parallel to $n$. The normal of $H$ is perpendicular or parallel to $n$, because $\mathbb Rn$ is one of the mutually perpendicular axes of that piece. If it is perpendicular to $n$, then $H$ is invariant under translation along $n$, and $\pi(H)$ is a hyperplane of $n^\perp$, a null set. If it is parallel to $n$, then $H$ and $H'$ are not parallel, $H\cap H'$ has dimension $d-2$, and its projection to the $(d-1)$-dimensional space $n^\perp$ is a null set. So (2) holds and the class of $U$ is empty, a contradiction.

*Step 2: all offsets are integral.* By Step 1 every $A_T$ is a signed permutation matrix, so $T$ is a union of cubes $t_T+x+[0,1]^d$ with $x\in\mathbb Z^d$. Suppose some piece has an offset $(t_T)_i\notin\mathbb Z$. Let $\theta=(t_T)_i\bmod1$. Let $U$ be the union of all pieces whose $i$-th offset is $\theta$ modulo 1, and $V$ the union of the others, including $E$, whose offset is 0. Take $n=\varepsilon_i$. Again $U\cap V$ lies in a countable union of sets $H\cap H'$, and all normals are coordinate vectors. If the normal of $H$ or of $H'$ is $\varepsilon_j$ with $j\ne i$, that hyperplane is invariant along $\varepsilon_i$ and projects to a null set. If both normals are $\varepsilon_i$, then $H$ is $x_i=h$ and $H'$ is $x_i=h'$ with $h\equiv\theta$ and $h'\not\equiv\theta$ modulo 1, so $H\cap H'=\emptyset$. So (2) holds, a contradiction. All offsets are integral. ∎

**Proof of Theorem 5(b).** Let a piece be congruent to the closed unit chair. By (a), and by the form of $A_T$ and $t_T$ found in its proof, it is the image of the closed chair under a signed permutation followed by a lattice translation. So it is a unit chair in the sense of section 2. The regions in Theorem 1, Theorem 2(1) and (2), Theorem 3 and Corollary 2 are bounded or contained in a translate of the orthant, so they contain no line. For Corollary 1 apply Theorem 1 after scaling each chair to scale 2. ∎

**Proof of Theorem 5(c).** Let $R=[0,n_1]\times\dots\times[0,n_d]$ be dissected into congruent copies of the closed unit chair. There are finitely many pieces, because each has volume $2^d-1$. Let $E$ be the closure of the complement of $R$. Its boundary lies in hyperplanes with coordinate normals, and $R$ contains no line. Step 1 above uses only these two facts about $E$ and $R$. So the axes of all pieces are coordinate axes, and each piece $T$ is a union of cubes $t_T+x+[0,1]^d$ with $x\in\mathbb Z^d$.

Fix $i$. Choose a line $\ell$ parallel to $\varepsilon_i$ that meets the interior of $R$ and avoids the finitely many hyperplanes with normal $\varepsilon_j$, $j\ne i$, that contain facets of the unit cubes of the pieces. Then $\ell\cap T$ is a union of segments between $(t_T)_i+m$ and $(t_T)_i+m+1$ with integers $m$, and its length is an integer. The open segments consist of interior points of $T$, so different pieces share only finitely many points of $\ell$. Therefore $n_i$, the length of $\ell\cap R$, is a sum of integers. All $n_i$ are integers, and (b) with Theorem 3(d) finishes the proof. ∎

## 8. Literature and what is new

- The self-similarity of the chair is classical. S. W. Golomb, *Replicating figures in the plane*, The Mathematical Gazette 48 (1964), 403–412, treats rep-tiles. The dissection of the doubled $d$-dimensional chair with explicit coordinates is Theorem 5.1 of D. Kamenetsky, *Towards strongly aperiodic monotiles in higher dimensions*, [arXiv:2610.00916](https://arxiv.org/abs/2610.00916) (2026), which calls it classical. Existence in Theorem 1 is this dissection.
- The square of side $2^k$ without one cell can be tiled by L-trominoes: S. W. Golomb, *Checker boards and polyominoes*, American Mathematical Monthly 61 (1954), 675–682. The same induction gives existence in Theorem 3(b) in every dimension. Generalizations to three and higher dimensions are the subject of A. Befumo and J. Lenchner, *Extensions of Golomb's tromino theorem*, IBM Research Report RC25498 (2014). The full text of that report was not consulted for this note.
- The numbers of tilings of the scaled L-tromino by unit L-trominoes are sequence [A396671](https://oeis.org/A396671) of the OEIS (W. Trump, 2026). Its entry for scale 4 is 409, in agreement with $N(2)$. Its entry for scale 8 is $N(3)=19464993703121249$.
- Tilings of all of $\mathbb R^d$ by translates of a single notched box are treated in S. Stein, *The notched cube tiles $\mathbb R^n$*, Discrete Mathematics 80 (1990), 335–337, J. H. Schmerl, *Tiling space with notched cubes*, Discrete Mathematics 133 (1994), 225–235, M. N. Kolountzakis, *Lattice tilings by cubes: whole, notched and extended*, Electronic Journal of Combinatorics 5 (1998), R14, and S. Buzaglo and T. Etzion, *Tilings with $n$-dimensional chairs and their applications to asymmetric codes*, IEEE Transactions on Information Theory 59 (2013), 1573–1582. They allow one orientation and concern the whole space. The regions here have a boundary and all notches are allowed.
- I. Tsiokos, *A strongly aperiodic monotile in three dimensions*, [arXiv:2609.19214](https://arxiv.org/abs/2609.19214) (2026), forces the chair hierarchy in $\mathbb R^3$ by features on the faces of the chair. Theorem 2 concerns unmarked chairs and uses the boundary of the region in place of markings.
- For $d=3$ the Lean library [trureturing](https://github.com/the-omega-institute/trureturing) contains proofs that the subdivision covers every cell once ([`BareChair.subdivision`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/Polycubes/BareChair.lean#L259)), that $\mathbb Z^3$ has the lattice tiling of section 6 ([`BareChair.lattice_tiling`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/Polycubes/BareChair.lean#L323)), and that the address of section 38.42 is unique for the given subdivision ([`unique_address`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/Polycubes/ChairTelescopingAddresses.lean#L601)). These statements fix the subdivision in advance and do not exclude other partitions into chairs.

The content added here is the uniqueness in Theorem 1, the bijection of Theorem 2, and Theorem 3 with Corollary 2. Theorem 5 is written out for completeness and uses arguments that are standard for tilings by cubes. A short literature search found no source for the results in dimension $d\ge3$. They are elementary and may be known, and no claim of priority is made.

## 9. Finite checks

The program [chair-dissection-uniqueness.py](chair-dissection-uniqueness.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/chair-dissection-uniqueness.py
```

It prints one line per check and ends with `44 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 30 seconds of processor time.

The counts come from a complete search for partitions into unit chairs that assumes no hierarchy. The search removes a candidate chair when choosing it leads by propagation to a cell that nothing can cover, and branches when no such removal is left. For the two largest regions, with 3584 and 3840 cells, it reaches the hierarchical tiling without branching.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | all notches for $d=2,3,4$; one notch of each weight for $d=5$ (992 cells); the eight 64-bit masks of (38.42.4) and (38.42.5) |
| Lemma 1 | as a finite covering problem: no exception for $d=3,4,5$, 135 exceptional coverings for $d=2$ |
| Theorem 2(1) | $d=3$, 200 finite sets $F$ from a fixed generator, comparing the sets of tilings; one set with 2 tilings also at scale 4 |
| Theorem 2(2) | $d=3$, 150 sets with one removed cell |
| Theorem 3(a) | $d=3$: $4K_o$ for all notches and $8K$; $d=4$: $4K$ |
| Theorem 3(b) | $d=3$: side 4 with all 64 cells, side 8 with all 20 cells up to symmetry; $d=4$: side 4 with all 5 cells up to symmetry |
| Theorem 3(c) | nesting of the hierarchical tilings for $d=2,3,4$ at small scales |
| Theorem 3(d) | $d=3$: all boxes with sides at most 8, and $4\times4\times14$, $4\times6\times14$ |
| Corollary 2 | $d=3$, $L=3$ |
| Theorem 4 | the counts 0 and 4 for the strip and its double, $N(2)=409$, the displayed tiling and its variant, deficient squares of side 4 and 8 |
| Theorem 5 | translations only: $2K_o$ at positions in $\frac1s\mathbb Z^d$ for $d=2$, $s=2,3,4$ and $d=3$, $s=2$; seven boxes with a side $7/2$ at half-integer positions |

The theorems are proved above for all stated dimensions and scales, and the checks only test them. The search does not test rotated pieces at angles other than multiples of a right angle. No proof uses a computed value. The value $N(2)=409$ and the other tiling counts for $d=2$ in the table rest on computation, and $N(3)$ is quoted from the OEIS.
