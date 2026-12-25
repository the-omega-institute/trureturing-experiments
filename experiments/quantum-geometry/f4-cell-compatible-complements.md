# Compatible complements on the subspaces of one cell $\mathbb F_4^3$

The [note on orthocomplements of one cell](f4-cell-orthocomplement.md) finds the ten inclusion-reversing involutions of the lattice $L(\mathbb F_4^3)$ that extend the coordinate complement of $\mathcal B_8$, and gives a twelve-element family of subspaces with a complement that is not the restriction of any of them. This note classifies all complements of that kind. A *compatible family* is a set $\mathcal S$ of subspaces containing $\mathcal B_8$, together with an inclusion-reversing involution of $\mathcal S$ that equals the coordinate complement on $\mathcal B_8$ and satisfies $U\cap U'=0$ and $U+U'=\mathbb F_4^3$; Section 1 gives the precise definition.

- Compatible families are the cliques of an explicit graph $\Gamma$. Its 81 vertices are the pairs of a point and a line not through it that can be added to $\mathcal B_8$, and two pairs with different points and different lines are adjacent when each point lies on the other pair's line or neither does (Theorem 1 and Proposition 1; derivation, except the count of 1638 edges, which is an exhaustive computation; the replay also builds the graph directly from the definition).
- Permuting the axes, rescaling each axis by an element of $\mathbb F_4^\times$ and applying the Frobenius map induce a group $G$ of order 108 on the subspaces. It is the group of all automorphisms of $L(\mathbb F_4^3)$ that map $\mathcal B_8$ to itself, and it acts on compatible families (Theorem 2; derivation and exhaustive search).
- There are 155870 compatible families, $\mathcal B_8$ itself included, in 1704 orbits of $G$ (Theorem 4; exhaustive computation, by two independent counts and Burnside's lemma).
- Every compatible family is a lattice under inclusion, with its complement as an orthocomplement. It is orthomodular exactly when every two conjugate points of it lie in a frame, and its two-valued states are the assignments of 0 or 1 to its points with exactly one 1 in every frame (Theorem 3; derivation).
- There are 3079 maximal compatible families in 42 orbits, with 16, 18, 20, 22, 26 or 34 elements (Theorem 6 and Table 1; exhaustive computation). The 34-element lattices $\mathcal N(\perp)$ of the nine bilinear polarities and the 26-element lattice $\mathcal N(\perp)$ of the Hermitian polarity are maximal, and they are the only maximal families that are restrictions of a polarity (Theorem 5 and Corollary 1; derivation). The largest number of elements of a compatible family is 34, and only the nine bilinear lattices reach it. Besides the Hermitian lattice, 180 maximal families have 26 elements; none of them is orthomodular. No maximal family is closed under the sum and intersection of subspaces (Theorem 6; exhaustive computation).
- Every compatible family has a two-valued state, so no compatible family is of Kochen–Specker type. The least number of two-valued states is 3, and only $\mathcal B_8$ has three; the maximal families have between 12 and 640 (Theorem 7; exhaustive computation and derivation).
- There are 4148 orthomodular compatible families. The maximal ones among them are 532 families in 14 orbits (Theorem 8 and Table 2; exhaustive computation). Only ten of them, the lattices $\mathcal N(\perp)$ above, are restrictions of a polarity. So the statement that every maximal orthomodular compatible family is a subfamily of $\mathcal N(\perp)$ for some polarity $\perp$ is false. For 72 of them, two orbits of maximal compatible families with 20 elements, even the set of subspaces lies in $\mathcal N(\perp)$ for none of the 1288 polarities of $L(\mathbb F_4^3)$ (Theorem 8; exhaustive computation; Section 8 also shows by hand that one of them is not the restriction of a polarity).
- The twelve-element family of the earlier note is recovered. It lies in exactly three maximal orthomodular families, and the same twelve subspaces carry a second compatible complement (Section 9; exhaustive computation).

Evidence is stated with each result. *Derivation* means that the proof is written out here. *Exhaustive computation* means a finite search or count done by the replay. No result below depends on literature.

## Replay

From the repository root, run the [standard-library replay](replay/f4-cell-compatible-complements-certificate.py) with Python 3.10 or later.

~~~sh
python3 -B experiments/quantum-geometry/replay/f4-cell-compatible-complements-certificate.py
~~~

It takes about fifteen seconds, prints 105 checks, one line `[ok] ...` each, and ends with `RESULT: as stated` and exit status 0. Every count in this note is one of these checks, and Tables 1 and 2 are stored in the program and compared with the computation.

## 1. Setting

$\mathbb F_4=\{0,1,\omega,\omega^2\}$ with $\omega^2=\omega+1$ and $\bar x=x^2$. Let $V=\mathbb F_4^3$ and let $L(V)$ be the set of its linear subspaces, ordered by inclusion: $0$, 21 points, 21 lines and $V$. Every line is $\{x:a_1x_1+a_2x_2+a_3x_3=0\}$ for a non-zero vector $a$, unique up to a factor, its *normal vector*. The *support* of a vector is the set of its non-zero coordinates.

$e_1,e_2,e_3$ are the coordinate points and $H_i=\{x_i=0\}$ the coordinate lines. $\mathcal B_8$ is the set of the eight coordinate subspaces $U_T=\operatorname{span}\{e_i:i\in T\}$, $T\subseteq\{1,2,3\}$. The *coordinate complement* is $U_T\mapsto U_{\{1,2,3\}\setminus T}$; it sends $e_i$ to $H_i$.

A *compatible family* is a pair $(\mathcal S,{}')$ such that

1. $\mathcal B_8\subseteq\mathcal S\subseteq L(V)$;
2. $'$ is a map from $\mathcal S$ to itself with $U''=U$ and $U\le W\Rightarrow W'\le U'$;
3. $'$ equals the coordinate complement on $\mathcal B_8$;
4. $U\cap U'=0$ and $U+U'=V$ for every $U\in\mathcal S$.

A compatible family $(\mathcal T,{}'')$ *extends* $(\mathcal S,{}')$ when $\mathcal S\subseteq\mathcal T$ and $''$ restricts to $'$ on $\mathcal S$; *maximal* refers to this order. The points of $\mathcal S$ form its *point set* $P$. Two distinct points $p,q\in P$ are *conjugate* when $p\le q'$, and a *frame* is a set of three pairwise conjugate points of $P$. Following Section 4 of the earlier note, with $'$ and $\mathcal S$ in place of $\perp$ and $\mathcal N(\perp)$, a *two-valued state* is a map $s$ from $\mathcal S$ to $\{0,1\}$ with $s(V)=1$ and $s(U+W)=s(U)+s(W)$, the sum taken in the integers, whenever $U\le W'$ and $U,W,U+W\in\mathcal S$.

A *polarity* is an inclusion-reversing involution $\perp$ of $L(V)$. A point $p$ is *absolute* when $p\le p^\perp$, and $\mathcal N(\perp)=\{U\in L(V):U\cap U^\perp=0\}$. A compatible family is the *restriction* of $\perp$ when $\mathcal S\subseteq\mathcal N(\perp)$ and $U'=U^\perp$ for every $U\in\mathcal S$. By Theorem 2 of the earlier note, exactly ten polarities extend the coordinate complement: those of the nine forms $S_c(x,y)=\sum c_ix_iy_i$, $c\in(\mathbb F_4^\times)^3$ up to a common factor, and that of $H(x,y)=\sum x_i\bar y_i$. For each of them $(\mathcal N(\perp),\perp)$ is a compatible family, with 34 elements for $S_c$ and 26 for $H$. The replay finds the 1288 polarities of $L(V)$ and these ten again.

**Notation in the tables.** The digits 0, 1, 2, 3 stand for $0,1,\omega,\omega^2$. A point is written as its vector with first non-zero entry 1, a line as its normal vector normalised in the same way, and a pair formed by a point and a line as `p:a`. For example `111:111` is the point $(1,1,1)$ with the line $x_1+x_2+x_3=0$, and `133:121` is the point $(1,\omega^2,\omega^2)$ with the line $x_1+\omega x_2+x_3=0$. A family is given by its pairs outside $\mathcal B_8$.

## 2. Reduction to cliques

An *admissible pair* is a pair $(p,l)$ of a point $p\notin\mathcal B_8$ and a line $l\notin\mathcal B_8$ such that $p\not\le l$ and, for $i=1,2,3$,

$$
p\le H_i\iff e_i\le l .
$$

If $a$ is the normal vector of $l$, then $p\le H_i$ means $p_i=0$ and $e_i\le l$ means $a_i=0$, so the condition says that $p$ and $a$ have the same support. Let $\Gamma$ be the graph on the admissible pairs in which $(p,l)$ and $(q,m)$ are adjacent when

$$
p\ne q,\qquad l\ne m,\qquad \bigl(p\le m\iff q\le l\bigr).
$$

**Theorem 1 (derivation).** For a clique $X$ of $\Gamma$, the empty set included, let $\mathcal S_X=\mathcal B_8\cup\{p,l:(p,l)\in X\}$, and let $'$ be the coordinate complement on $\mathcal B_8$ and $p'=l$, $l'=p$ for $(p,l)\in X$. Then $X\mapsto(\mathcal S_X,{}')$ is a bijection from the cliques of $\Gamma$ onto the compatible families. Moreover $|\mathcal S_X|=8+2|X|$, and $(\mathcal S_Y,{}')$ extends $(\mathcal S_X,{}')$ exactly when $X\subseteq Y$.

*Proof.* Let $(\mathcal S,{}')$ be a compatible family. By condition 4, $\dim U+\dim U'=3$, so $'$ exchanges $0$ and $V$ and exchanges points with lines. By condition 3 it maps $\mathcal B_8$ onto itself, and since it is a bijection of $\mathcal S$ it maps $\mathcal S\setminus\mathcal B_8$ onto itself. The elements of $\mathcal S\setminus\mathcal B_8$ are points and lines, so they fall into pairs $\{p,p'\}$ with $p$ a point and $p'$ a line, both outside $\mathcal B_8$, and $p\not\le p'$ because $p\cap p'=0$. If $p\le H_i=e_i'$, then $e_i=e_i''\le p'$; if $e_i\le p'$, then $p=p''\le e_i'=H_i$. So each pair $(p,p')$ is admissible. For two such pairs with $p\ne q$ we have $p'\ne q'$, and $p\le q'$ implies $q=q''\le p'$, and conversely. So these pairs form a clique $X$, and $(\mathcal S,{}')=(\mathcal S_X,{}')$.

Conversely let $X$ be a clique. Its points are distinct, its lines are distinct, and none of them lies in $\mathcal B_8$, so $'$ is a well-defined involution of $\mathcal S_X$ that equals the coordinate complement on $\mathcal B_8$. Condition 4 holds on $\mathcal B_8$, and for $(p,l)\in X$ because $p\not\le l$ gives $p\cap l=0$ and then $p+l=V$ by dimension. For condition 2 let $U\le W$ in $\mathcal S_X$. If $U=0$, $W=V$ or $U=W$, then $W'\le U'$ is immediate. Otherwise $U$ is a point and $W$ is a line.

- If both lie in $\mathcal B_8$, the coordinate complement reverses inclusion.
- If $U=e_i$ and $W=l$ with $(p,l)\in X$, admissibility gives $p\le H_i$, that is, $W'\le U'$.
- If $U=p$ with $(p,l)\in X$ and $W=H_i$, admissibility gives $e_i\le l$, that is, $W'\le U'$.
- If $U=p$ and $W=m$ with $(p,l),(q,m)\in X$, the two pairs are different because $p\not\le l$, and adjacency gives $q\le l$, that is, $W'\le U'$.

The two constructions are inverse to each other, and the statements on sizes and extensions follow. $\square$

**Proposition 1.** $\Gamma$ has 81 vertices *(derivation)* and 1638 edges *(exhaustive computation)*.

*Proof of the vertex count.* A point outside $\mathcal B_8$ has one zero coordinate or none, and there are nine of each kind. Let $p=(0,1,c)$ with $c\ne0$. The admissible lines have normal vectors $(0,1,d)$ with $d\ne0$, and $p$ lies on such a line exactly when $1+cd=0$, that is, $d=c^{-1}$; two lines remain. Let $p=(1,u,v)$ with $u,v\ne0$. The admissible lines have normal vectors $(1,b,d)$ with $b,d\ne0$, nine of them, and $p$ lies on one exactly when $bu+dv=1$; this has one solution $d$ for each of the two values of $b$ with $bu\ne1$, so seven lines remain. The other positions of the zero coordinate are alike. Hence $9\cdot2+9\cdot7=81$. $\square$

The replay builds $\Gamma$ twice. The first construction uses only the definition. Among the 243 pairs $\{U,W\}$ of subspaces outside $\mathcal B_8$ with $U\cap W=0$ and $U+W=V$, computed from the vectors, it keeps the 81 for which $\mathcal B_8\cup\{U,W\}$ with $U\leftrightarrow W$ satisfies conditions 1 to 4, and it joins two of them when $\mathcal B_8$ together with both pairs, each exchanged, satisfies 1 to 4; in particular the two pairs share no subspace. By the first paragraph of the proof of Theorem 1, every compatible family is $\mathcal B_8$ together with disjoint pairs of this kind. Every instance of conditions 2 and 4 involves at most two elements of $\mathcal S$ and their images, so such a union is a compatible family exactly when $\mathcal B_8$ with any two of its pairs is one. Hence the cliques of this graph are exactly the compatible families. The second construction uses the criterion of Theorem 1. The two graphs are equal.

## 3. Symmetries

For a permutation $\sigma$ of $\{1,2,3\}$, a vector $d\in(\mathbb F_4^\times)^3$ and $\phi$ the identity or $x\mapsto x^2$, let $g_{\sigma,d,\phi}(x)=\bigl(d_1\phi(x_{\sigma(1)}),\,d_2\phi(x_{\sigma(2)}),\,d_3\phi(x_{\sigma(3)})\bigr)$.

**Theorem 2.**

1. *(exhaustive computation)* The 324 maps $g_{\sigma,d,\phi}$ induce 108 distinct permutations of $L(V)$. The maps among them that fix every subspace are the three scalar maps $x\mapsto cx$, so each permutation comes from exactly three maps. Let $G$ be the group of these 108 permutations.
2. *(exhaustive search)* The permutations of the 21 points that preserve collinearity and map $\{e_1,e_2,e_3\}$ to itself are exactly the 108 elements of $G$. Hence $G$ is the group of all automorphisms of the ordered set $L(V)$ that map $\mathcal B_8$ to itself.
3. *(derivation)* For $g\in G$ and a compatible family $(\mathcal S,{}')$, the pair $(g\mathcal S,\,g\circ{}'\circ g^{-1})$ is a compatible family. On cliques this is $(p,l)\mapsto(gp,gl)$, an automorphism of $\Gamma$.
4. *(derivation; exhaustive computation for the order)* Let $\delta$ be the polarity of $\sum x_iy_i$. For a compatible family, $(\delta\mathcal S,\,\delta\circ{}'\circ\delta^{-1})$ is again one; on cliques this is $(p,l)\mapsto(\delta l,\delta p)$. Together with $G$ it generates a group of order 216 of automorphisms of $\Gamma$.

*Proof of 2 to 4.* An automorphism of $L(V)$ preserves dimension, and a line is the set of its points, so it is determined by a permutation of the points that maps collinear triples to collinear triples and non-collinear triples to non-collinear triples; conversely every such permutation of the points defines an automorphism. It maps $\mathcal B_8$ to itself exactly when it permutes $e_1,e_2,e_3$. An automorphism preserves inclusion in both directions and therefore sums and intersections, and an element of $G$ maps $U_T$ to $U_{\tau(T)}$ for a permutation $\tau$ of $\{1,2,3\}$, so it commutes with the coordinate complement. Applying $g$ to conditions 1 to 4 for $(\mathcal S,{}')$ gives them for the image. The polarity $\delta$ is an inclusion-reversing bijection with $\delta(U\cap W)=\delta U+\delta W$ and $\delta(U+W)=\delta U\cap\delta W$, and it equals the coordinate complement on $\mathcal B_8$. Then $\delta\circ{}'\circ\delta^{-1}$ is an involution that reverses inclusion, being a composite of three inclusion-reversing maps, it equals the coordinate complement on $\mathcal B_8$, and $\delta U\cap\delta(U')=\delta(U+U')=0$ and $\delta U+\delta(U')=\delta(U\cap U')=V$. The point $p$ of a pair goes to the line $\delta p$ and the line $l$ to the point $\delta l$. $\square$

## 4. The structure of a compatible family

**Theorem 3 (derivation).** Let $(\mathcal S,{}')$ be a compatible family with point set $P$.

1. $\mathcal S$ is a lattice under inclusion. For distinct points $p,q$ the join $p\vee q$ is the line $p+q$ if it lies in $\mathcal S$ and $V$ otherwise; for distinct lines $l,m$ the meet $l\wedge m$ is the point $l\cap m$ if it lies in $\mathcal S$ and $0$ otherwise; for a point $p$ and a line $l$, $p\vee l=l$ and $p\wedge l=p$ if $p\le l$, and $p\vee l=V$ and $p\wedge l=0$ otherwise. The map $'$ is an orthocomplement on this lattice.
2. Conjugacy is symmetric: $p\le q'$ if and only if $q\le p'$. If $\{p,q,r\}$ is a frame, then $r=p'\cap q'$ and $r'=p+q$.
3. The lattice is orthomodular if and only if every two conjugate points of $P$ lie in a frame, that is, $p'\cap q'\in P$ for all conjugate $p,q\in P$.
4. $\mathcal S$ is closed under the sum and the intersection of $L(V)$ if and only if the line through any two points of $P$ lies in $\mathcal S$ and any two lines of $\mathcal S$ meet in a point of $P$.
5. The two-valued states correspond one to one to the maps $s:P\to\{0,1\}$ with exactly one 1 in every frame, through $s(p')=1-s(p)$, $s(0)=0$ and $s(V)=1$.
6. $(\mathcal S,{}')$ is the restriction of a polarity $\perp$ if and only if $p^\perp=p'$ for every $p\in P$. Such a polarity extends the coordinate complement, so it is one of the ten.
7. The properties in 1, 3, 4 and 6 and the number of two-valued states are the same for all families in one orbit of $G$.

*Proof.* 1. Two distinct points lie on exactly one line of $L(V)$, so their upper bounds in $\mathcal S$ are $V$ and possibly $p+q$, and a least one exists. In the same way two distinct lines meet in exactly one point. For a point $p$ and a line $l$ with $p\not\le l$, the only element of $\mathcal S$ above both is $V$ and the only one below both is $0$. Since $p\not\le p'$, this gives $p\vee p'=V$ and $p\wedge p'=0$, and in the same way for lines. Together with condition 2 of the definition, $'$ is an orthocomplement.

2. Apply $'$ to $p\le q'$. If $\{p,q,r\}$ is a frame, then $r\le p'$ and $r\le q'$, and $p'\ne q'$ are lines, so $r=p'\cap q'$. Also $p,q\le r'$ with $p\ne q$, so $r'=p+q$.

3. By 1, the orthomodular law $b=a\vee(b\wedge a')$ for $a\le b$ holds when $a=0$, $a=b$ or $b=V$. In the remaining case $a=p$ is a point and $b=q'$ a line with $p\le q'$, so $p$ and $q$ are conjugate. Then $b\wedge a'=q'\wedge p'$ is the point $r=p'\cap q'$ if $r\in P$ and $0$ otherwise. If $r\in P$, then $r\ne p$ because $p\not\le p'$, so $p\vee r=q'$ since $q'\in\mathcal S$ contains both; the law holds, and $\{p,q,r\}$ is a frame since $r\le p'$ and $r\le q'$. If $r\notin P$, then $p\vee0=p\ne q'$, and by 2 no frame contains $p$ and $q$.

4. Sums and intersections that involve $0$ or $V$, or a point and a line, lie in $\mathcal S$ automatically.

5. These are all the instances of $U\le W'$. $U=0$ gives $s(0)=0$, and $W=0$ gives the same. $U=V$ forces $W=0$. A point $U=p$ and a line $W$ with $p\le W'$ force $W=p'$ and give $s(p)+s(p')=s(V)=1$; a line $U$ and a point $W$ give the same. Two lines never satisfy $U\le W'$. Two points $U=p$ and $W=q$ satisfy it exactly when they are conjugate, and then the instance applies when $p+q\in\mathcal S$. In that case $p+q=r'$ for the point $r=(p+q)'$, the set $\{p,q,r\}$ is a frame because $p,q\le r'$, and the instance reads $1-s(r)=s(p)+s(q)$. Conversely, by 2, every frame $\{p,q,r\}$ gives this instance.

6. If $p^\perp=p'$ for every $p\in P$, then $l^\perp=l'$ for every line $l=p'$ of $\mathcal S$, because both maps are involutions; also $0^\perp=V=0'$, and $U\cap U^\perp=U\cap U'=0$ for every $U\in\mathcal S$. The converse is part of the definition. A polarity that restricts to $'$ equals the coordinate complement on $\mathcal B_8\subseteq\mathcal S$, so it is one of the ten of Theorem 2 of the earlier note.

7. By Theorem 2, an element $g$ of $G$ is an automorphism of $L(V)$ that maps $(\mathcal S,{}')$ onto its image family. It carries joins and meets, frames, states, sums and intersections along, and it conjugates a polarity to a polarity. $\square$

The replay also checks parts 1, 3 and 4 directly from the definition, by computing joins and meets in the ordered set and sums and intersections of vector sets, on one representative of each of the 1704 orbits.

## 5. How many compatible families

**Theorem 4 (exhaustive computation).** By the number $k$ of pairs outside $\mathcal B_8$, so that the family has $8+2k$ elements, the compatible families and their orbits under $G$ number

| $k$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | total |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| families | 1 | 81 | 1638 | 10974 | 29142 | 37332 | 31413 | 22059 | 13212 | 6616 | 2574 | 702 | 117 | 9 | 155870 |
| orbits | 1 | 3 | 24 | 127 | 310 | 390 | 336 | 239 | 147 | 79 | 33 | 11 | 3 | 1 | 1704 |

Of the 155870 families, 74168 are restrictions of a polarity. Exactly ten are closed under the sum and the intersection of subspaces: $\mathcal B_8$ and nine families with twelve elements. Each of the nine is the restriction of exactly three of the bilinear polarities and of no other polarity, and each bilinear $\mathcal N(\perp)$ contains three of them. This agrees with Theorem 6 of the earlier note, by which $\mathcal B_8$ lies in three twelve-element families closed under sum, intersection and $\perp$ for the form $\sum x_iy_i$ and cannot be enlarged in this way for the Hermitian form.

The replay counts the families by listing all cliques of the graph built from the definition. Independently, it builds one representative of each orbit by orderly generation on the graph built from the criterion: each representative with $k-1$ pairs is extended by every common neighbour, and the least image under $G$ is kept. It then computes every stabiliser and checks that the orbit lengths $108/|\mathrm{Stab}|$ add up to the first row. Burnside's lemma gives the second row again. A family fixed by $g$ is a union of cycles of $g$ on the 81 pairs; each of these cycles is a clique, and every pair of one cycle is adjacent to every pair of another. So the families fixed by $g$ are counted as the cliques of the graph whose vertices are the cycles of $g$ that are cliques, two cycles being adjacent when all their pairs are. The number of restrictions of a polarity is found both by testing every family and by inclusion and exclusion over the vertex sets of the ten cliques $\mathcal N(\perp)$.

## 6. Maximal families

**Lemma 1 (derivation).** Let $(\mathcal S,{}')$ be a compatible family and $\mathcal R\subseteq\mathcal S$ a subset that contains $\mathcal B_8$ and is closed under $'$.

1. $(\mathcal R,{}')$ is a compatible family.
2. $(\mathcal S,{}')$ is maximal if and only if its clique is a maximal clique of $\Gamma$, that is, no admissible pair is adjacent to all of its pairs.
3. A two-valued state of $(\mathcal S,{}')$ restricts to a two-valued state of $(\mathcal R,{}')$.

*Proof.* Every condition of the definition for $\mathcal R$, and every instance of additivity for $\mathcal R$, is one for $\mathcal S$. By Theorem 1, extensions correspond to larger cliques, and a clique that is not maximal can be enlarged by one vertex. $\square$

**Theorem 5 (derivation).** For each of the ten polarities $\perp$ that extend the coordinate complement, $(\mathcal N(\perp),\perp)$ is a maximal compatible family.

*Proof.* The points of $\mathcal N(\perp)$ are the non-absolute points, among them $e_1,e_2,e_3$. An admissible pair $(p,m)$ that could be added has $p\notin\mathcal N(\perp)$, so $p$ is absolute. Let $q$ be a non-absolute point on $p^\perp$. Then $p\le q^\perp$, by applying $\perp$ to $q\le p^\perp$, and adjacency of $(p,m)$ with the pair $(q,q^\perp)$, or admissibility when $q=e_i$, requires $q\le m$. So $m$ contains every non-absolute point of $p^\perp$.

The line $p^\perp$ contains four non-absolute points. For $H$, $H(x,x)=x_1^3+x_2^3+x_3^3$ and $x^3=1$ for $x\ne0$, so the absolute points are those with exactly two non-zero coordinates. For $p=(0,1,c)$ the line $p^\perp=\{x_2+\bar cx_3=0\}$ consists of $e_1$, of $p$ and of the three points $(t,\bar c,1)$ with $t\ne0$; four of them are non-absolute, and the other absolute points are obtained by permuting the coordinates. For $S_c$, $S_c(x,x)=(\sum d_ix_i)^2$ with $d_i^2=c_i$, so the absolute points form the line $\{\sum d_ix_i=0\}$. For an absolute $p$, the line $p^\perp=\{\sum c_ip_ix_i=0\}$ differs from it: otherwise $c_ip_i=\lambda d_i$ for some $\lambda\ne0$, so $p_i=\lambda/d_i$ and $\sum d_ip_i=3\lambda=\lambda\ne0$. So $p^\perp$ meets the absolute line only in $p$ and has four non-absolute points.

Two distinct points determine a line, so $m=p^\perp$. But $p\le p^\perp$, while an admissible pair has $p\not\le m$. So no pair can be added. $\square$

The replay confirms that every absolute point of each of the ten polarities has exactly four non-absolute points on its line.

**Corollary 1 (derivation).** A compatible family is the restriction of a polarity exactly when it is a subfamily of $(\mathcal N(\perp),\perp)$, in the sense of Lemma 1, for one of the ten polarities $\perp$ that extend the coordinate complement. The ten families $(\mathcal N(\perp),\perp)$ are the only maximal compatible families that are restrictions of a polarity.

*Proof.* If $(\mathcal S,{}')$ is the restriction of $\perp$, then $\perp$ is one of the ten by Theorem 3.6, and $(\mathcal N(\perp),\perp)$ extends $(\mathcal S,{}')$. Conversely a subfamily of $(\mathcal N(\perp),\perp)$ is a restriction of $\perp$. A maximal family that is a restriction of $\perp$ therefore equals $(\mathcal N(\perp),\perp)$, which is maximal by Theorem 5. $\square$

**Theorem 6 (exhaustive computation).** There are 3079 maximal compatible families, in 42 orbits of $G$. Table 1 lists one representative of each orbit with its invariants. In particular:

1. They have 16, 18, 20, 22, 26 or 34 elements, in 108, 1575, 828, 378, 181 and 9 families.
2. The largest number of elements of a compatible family is 34, and the families with 34 elements are exactly the nine $\mathcal N(\perp)$ of the bilinear forms (M1).
3. The 26-element lattice $\mathcal N(\perp)$ of the Hermitian form (M2) is maximal and fixed by $G$, but it does not have the largest number of elements. 180 other maximal families also have 26 elements (M3 to M6); none of them is orthomodular or a restriction of a polarity.
4. Every maximal family is a lattice by Theorem 3. Five orbits are orthomodular: M1, M2, M12, M15 and M23. The ten families of M1 and M2 are the only maximal families that are restrictions of a polarity. No maximal family is closed under sum and intersection.

The replay finds the maximal families twice, by filtering the list of all families and by the Bron–Kerbosch algorithm with pivoting, and counts their orbits once more by Burnside's lemma. For every representative in Table 1 it checks, directly from the definition and without the graph, that the family is compatible, that none of the 243 pairs of Section 2 extends it, whether it is a lattice and orthomodular, whether it is a restriction of one of the 1288 polarities, whether it is closed under sum and intersection, and how many two-valued states it has, by a search over the definition of a state. The table records the same values computed through Theorem 3. Frames are counted with the coordinate frame $\{e_1,e_2,e_3\}$.

Table 1. Maximal compatible families, one representative per orbit of $G$.

| | elements | orbit | frames | lattice | orthomodular | restriction of a polarity | closed under $+$ and $\cap$ | two-valued states | representative |
|---|---|---|---|---|---|---|---|---|---|
| M1 | 34 | 9 | 10 | yes | yes | yes | no | 12 | `011:012 013:011 101:102 103:101 111:112 112:113 113:111 120:120 122:123 123:121 130:130 131:132 132:133` |
| M2 | 26 | 1 | 4 | yes | yes | yes | no | 81 | `111:111 112:113 113:112 121:131 122:133 123:132 131:121 132:123 133:122` |
| M3 | 26 | 9 | 2 | yes | no | no | no | 576 | `111:111 112:112 113:113 121:121 122:122 123:132 131:131 132:123 133:133` |
| M4 | 26 | 9 | 2 | yes | no | no | no | 576 | `111:111 112:112 113:113 121:133 122:131 123:132 131:122 132:123 133:121` |
| M5 | 26 | 54 | 4 | yes | no | no | no | 100 | `011:012 013:011 101:102 112:132 113:111 122:123 123:121 130:130 131:113` |
| M6 | 26 | 108 | 2 | yes | no | no | no | 640 | `011:012 013:011 101:102 110:120 112:132 121:133 122:123 123:121 131:113` |
| M7 | 22 | 54 | 3 | yes | no | no | no | 64 | `011:012 013:011 101:102 103:101 110:120 122:123 123:121` |
| M8 | 22 | 54 | 3 | yes | no | no | no | 64 | `011:012 013:011 101:102 103:101 120:110 122:123 123:121` |
| M9 | 22 | 54 | 1 | yes | no | no | no | 384 | `011:012 101:102 111:112 112:113 113:111 122:132 131:123` |
| M10 | 22 | 108 | 3 | yes | no | no | no | 64 | `011:012 013:011 101:102 111:112 121:133 122:123 123:121` |
| M11 | 22 | 108 | 3 | yes | no | no | no | 64 | `011:012 013:011 101:102 111:112 122:123 123:121 132:122` |
| M12 | 20 | 18 | 4 | yes | yes | no | no | 12 | `011:012 013:011 101:102 103:101 110:120 130:110` |
| M13 | 20 | 18 | 1 | yes | no | no | no | 192 | `111:112 112:111 113:113 121:133 122:132 123:131` |
| M14 | 20 | 36 | 1 | yes | no | no | no | 192 | `111:112 112:121 113:131 121:111 131:123 132:113` |
| M15 | 20 | 54 | 4 | yes | yes | no | no | 12 | `011:012 013:011 111:112 113:122 121:133 122:123` |
| M16 | 20 | 54 | 1 | yes | no | no | no | 192 | `111:112 112:121 113:122 131:123 132:113 133:111` |
| M17 | 20 | 108 | 1 | yes | no | no | no | 192 | `011:012 101:102 111:112 121:133 122:132 123:131` |
| M18 | 20 | 108 | 1 | yes | no | no | no | 192 | `011:012 101:102 112:123 113:111 122:132 131:113` |
| M19 | 20 | 108 | 1 | yes | no | no | no | 192 | `011:012 101:103 111:112 112:121 113:122 131:123` |
| M20 | 20 | 108 | 2 | yes | no | no | no | 72 | `011:012 111:112 113:122 121:133 122:132 123:131` |
| M21 | 20 | 108 | 2 | yes | no | no | no | 72 | `011:012 111:112 121:111 131:123 132:122 133:121` |
| M22 | 20 | 108 | 1 | yes | no | no | no | 192 | `111:112 112:111 113:113 121:121 123:131 131:132` |
| M23 | 18 | 9 | 2 | yes | yes | no | no | 40 | `011:012 013:011 112:113 123:132 131:121` |
| M24 | 18 | 54 | 1 | yes | no | no | no | 96 | `011:012 101:102 111:112 121:133 133:121` |
| M25 | 18 | 54 | 1 | yes | no | no | no | 96 | `011:012 101:102 111:112 123:131 132:122` |
| M26 | 18 | 54 | 1 | yes | no | no | no | 96 | `011:012 101:102 111:113 123:131 132:122` |
| M27 | 18 | 54 | 1 | yes | no | no | no | 96 | `011:012 101:102 112:112 121:133 133:121` |
| M28 | 18 | 54 | 1 | yes | no | no | no | 96 | `111:112 112:111 113:113 121:133 133:121` |
| M29 | 18 | 108 | 1 | yes | no | no | no | 96 | `011:012 101:102 111:113 123:121 132:122` |
| M30 | 18 | 108 | 1 | yes | no | no | no | 96 | `011:012 101:102 112:112 121:133 123:121` |
| M31 | 18 | 108 | 1 | yes | no | no | no | 96 | `011:012 101:102 112:123 121:133 133:121` |
| M32 | 18 | 108 | 1 | yes | no | no | no | 96 | `011:012 101:102 122:113 123:131 132:122` |
| M33 | 18 | 108 | 1 | yes | no | no | no | 96 | `011:012 111:112 112:121 121:111 131:123` |
| M34 | 18 | 108 | 1 | yes | no | no | no | 96 | `011:012 111:112 113:122 122:132 123:113` |
| M35 | 18 | 108 | 1 | yes | no | no | no | 96 | `011:012 111:112 113:122 122:132 131:123` |
| M36 | 18 | 108 | 1 | yes | no | no | no | 96 | `011:012 111:112 113:122 123:131 131:132` |
| M37 | 18 | 108 | 1 | yes | no | no | no | 96 | `011:012 111:112 121:111 122:132 131:123` |
| M38 | 18 | 108 | 1 | yes | no | no | no | 96 | `011:012 111:112 121:111 131:132 133:121` |
| M39 | 18 | 108 | 1 | yes | no | no | no | 96 | `111:112 112:121 113:122 121:133 133:111` |
| M40 | 18 | 108 | 1 | yes | no | no | no | 96 | `111:112 112:121 113:131 121:111 133:133` |
| M41 | 16 | 54 | 1 | yes | no | no | no | 48 | `011:012 111:113 131:121 133:132` |
| M42 | 16 | 54 | 1 | yes | no | no | no | 48 | `011:012 112:112 123:132 131:131` |

## 7. Two-valued states

**Theorem 7.** Every compatible family has a two-valued state. The least number of two-valued states of a compatible family is 3, and $\mathcal B_8$ is the only family with three. *(exhaustive computation; derivation for the passage from maximal families to all families)*

*Proof.* Each representative in Table 1 has at least 12 two-valued states, counted once from the definition and once through Theorem 3.5. By Theorem 3.7 every maximal family has at least 12. Every compatible family lies in a maximal one, and by Lemma 1.3 states restrict. The replay also counts the states of one representative of each of the 1704 orbits through Theorem 3.5; the least number is 3, and only $\mathcal B_8$ attains it. $\square$

So no compatible family on one cell, whether it comes from a polarity or not, is of Kochen–Specker type. In the earlier note an obstruction of this kind appears for the two standard forms with four or more axes.

## 8. Orthomodular compatible families

A *maximal orthomodular family* is an orthomodular compatible family that no other orthomodular compatible family extends. Orthomodularity is not inherited by subfamilies or by extensions, so such a family need not be a maximal compatible family.

**Theorem 8 (exhaustive computation).**

1. 4148 compatible families are orthomodular, in 84 orbits of $G$. By the number of pairs $k=0,\dots,13$ they number 1, 63, 819, 1902, 747, 297, 147, 99, 54, 1, 0, 0, 9, 9.
2. There are 532 maximal orthomodular families, in 14 orbits; Table 2 lists them. They have 14, 16, 18, 20, 26 or 34 elements, in 36, 324, 54, 108, 1 and 9 families.
3. Exactly ten of them, those of O1 and O2, are restrictions of a polarity. For the 72 families of O3 and O6, which are maximal compatible families, the set of subspaces lies in $\mathcal N(\perp)$ for none of the 1288 polarities of $L(V)$. For the other 460, it lies in $\mathcal N(\perp)$ for some polarity.

Hence the statement that every maximal orthomodular compatible family is a subfamily of $\mathcal N(\perp)$ for some polarity $\perp$ is false: 522 of the 532 are not restrictions of a polarity, and for 72 even the set of subspaces lies in no $\mathcal N(\perp)$. That the ten lattices $\mathcal N(\perp)$ are the only restrictions of a polarity among them also follows from Corollary 1, because each $\mathcal N(\perp)$ is orthomodular (Theorem 3 of the earlier note).

For each representative in Table 2 the replay lists, from the definition, every compatible family that extends it, and checks that none of them is orthomodular; there are at most 99 such extensions.

Table 2. Maximal orthomodular compatible families, one representative per orbit of $G$. The fourth column names the orbit in Table 1 when the family is also a maximal compatible family.

| | elements | orbit | maximal compatible family | frames | restriction of a polarity | underlying set in some $\mathcal N(\perp)$ | two-valued states | representative |
|---|---|---|---|---|---|---|---|---|
| O1 | 34 | 9 | yes (M1) | 10 | yes | yes | 12 | `011:012 013:011 101:102 103:101 111:112 112:113 113:111 120:120 122:123 123:121 130:130 131:132 132:133` |
| O2 | 26 | 1 | yes (M2) | 4 | yes | yes | 81 | `111:111 112:113 113:112 121:131 122:133 123:132 131:121 132:123 133:122` |
| O3 | 20 | 18 | yes (M12) | 4 | no | no | 12 | `011:012 013:011 101:102 103:101 110:120 130:110` |
| O4 | 20 | 18 | no | 2 | no | yes | 72 | `111:111 112:112 121:121 123:132 132:123 133:133` |
| O5 | 20 | 18 | no | 2 | no | yes | 72 | `111:111 112:112 121:133 123:132 132:123 133:121` |
| O6 | 20 | 54 | yes (M15) | 4 | no | no | 12 | `011:012 013:011 111:112 113:122 121:133 122:123` |
| O7 | 18 | 9 | yes (M23) | 2 | no | yes | 40 | `011:012 013:011 112:113 123:132 131:121` |
| O8 | 18 | 18 | no | 2 | no | yes | 40 | `011:012 013:011 112:121 123:113 131:132` |
| O9 | 18 | 27 | no | 2 | no | yes | 36 | `111:111 112:112 113:113 123:132 132:123` |
| O10 | 16 | 54 | no | 1 | no | yes | 48 | `111:112 112:111 121:121 133:133` |
| O11 | 16 | 54 | no | 1 | no | yes | 48 | `111:112 112:111 121:133 133:121` |
| O12 | 16 | 108 | no | 1 | no | yes | 48 | `111:112 112:121 121:111 133:133` |
| O13 | 16 | 108 | no | 1 | no | yes | 48 | `111:112 112:121 121:133 133:111` |
| O14 | 14 | 36 | no | 1 | no | yes | 24 | `111:112 113:122 133:111` |

**One counterexample by hand (derivation).** The representative of O3, which is M12, consists of $\mathcal B_8$ and the pairs

$$
\begin{aligned}
(0,1,1)&\leftrightarrow\{x_2+\omega x_3=0\}, & (0,1,\omega^2)&\leftrightarrow\{x_2+x_3=0\},\\
(1,0,1)&\leftrightarrow\{x_1+\omega x_3=0\}, & (1,0,\omega^2)&\leftrightarrow\{x_1+x_3=0\},\\
(1,1,0)&\leftrightarrow\{x_1+\omega x_2=0\}, & (1,\omega^2,0)&\leftrightarrow\{x_1+x_2=0\}.
\end{aligned}
$$

Its frames are the coordinate frame and $\{e_1,(0,1,1),(0,1,\omega^2)\}$, $\{e_2,(1,0,1),(1,0,\omega^2)\}$, $\{e_3,(1,1,0),(1,\omega^2,0)\}$. It is not the restriction of a polarity that extends the coordinate complement. The polarity of $H$ sends $(0,1,1)$ to $x_2+x_3=0$. The polarity of $S_c$ sends $(0,1,1)$, $(1,0,1)$ and $(1,1,0)$ to the lines with normal vectors $(0,c_2,c_3)$, $(c_1,0,c_3)$ and $(c_1,c_2,0)$, so the pairs require $c_3/c_2=\omega$, $c_3/c_1=\omega$ and $c_2/c_1=\omega$; the first and third give $c_3/c_1=\omega^2$. Its two-valued states number $3\cdot2\cdot2=12$. Exactly one of $e_1,e_2,e_3$ takes the value 1, say $e_1$. Then $(0,1,1)$ and $(0,1,\omega^2)$ take 0, and each of the frames through $e_2$ and through $e_3$ other than the coordinate frame has its 1 at one of its two points off the axes.

## 9. The twelve-element example

The family $\mathcal B_8\cup\{p_1,l_1,p_2,l_2\}$ of Section 7 of the earlier note is the clique `111:111 133:121`. The replay confirms that it is compatible and orthomodular and that it is the restriction of none of the 1288 polarities. It lies in exactly three maximal orthomodular families, one in each of the orbits O4, O5 and O9. The same twelve subspaces with $p_1\leftrightarrow l_2$ and $p_2\leftrightarrow l_1$, the clique `111:121 133:111`, form another compatible family.

## 10. Underlying sets and the duality

*(exhaustive computation)* The 155870 compatible families have 133670 distinct underlying sets; 17188 of these sets carry more than one compatible complement, and one set carries up to 24. For 1035 of the 3079 maximal families, the underlying set lies properly inside the underlying set of another compatible family. So maximality for the inclusion of underlying sets alone is a different notion from the one used here.

Under the group of order 216 of Theorem 2.4 there are 1405 orbits of compatible families, 31 of maximal families and 14 of maximal orthomodular families. *(derivation)* The duality $\delta$ preserves extensions, orthomodularity and the number of two-valued states, because $U\mapsto\delta(U')$ is an isomorphism of orthocomplemented lattices from $(\mathcal S,{}')$ onto $(\delta\mathcal S,\,\delta\circ{}'\circ\delta^{-1})$ that maps points to points. So it permutes the maximal orthomodular families, and since their number of orbits stays 14, it maps each orbit of Table 2 to itself. On Table 1 it exchanges 11 pairs of orbits and maps the other 20 to themselves.

## 11. Scope

- Only the linear subspaces of $\mathbb F_4^3$ and the coordinate algebra $\mathcal B_8$ are treated. Affine subspaces, other Boolean subalgebras and four or more axes are not.
- Maximal refers to extension of the pair $(\mathcal S,{}')$. Section 10 shows that inclusion of underlying sets alone gives a different order; its maximal elements are not listed.
- Only two-valued states as defined in Section 1 are counted. States with other values are not treated.
- Which compatible family a model should use is not decided by these results.
- The other parts of the open question in §38.59 (coupled cells with more than three axes, a paraconsistent consequence relation, power objects in a realizability setting) are not touched.
