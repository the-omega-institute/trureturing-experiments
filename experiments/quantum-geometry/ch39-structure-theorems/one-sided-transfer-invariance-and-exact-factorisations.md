# Left invariance alone: the round three-sphere is forced, its multiplication is not

A set can carry a "compare and transfer" operation $[x,y,z]$ (apply to $z$ the step that leads from $y$ to $x$) together with a similarity reading $\kappa(x,y)\in[0,1]$. The standard example is the set of unit quaternions with $xy^{-1}z$ and $\frac{1+\langle x,y\rangle}2$. Among the usual axioms are two invariances. The reading does not change when both points are transferred from the left, $x\mapsto[u,v,x]$, and it does not change when both are transferred from the right, $x\mapsto[x,u,v]$. This note determines what remains when only the left invariance is assumed.

- **The space survives.** A connected, complete, noncommutative structure of finite feature rank has rank 5 or at least 7. In rank 5, if the readings come arbitrarily close to 0, the points with their readings are the round three-sphere, exactly as with both invariances.
- **The multiplication does not.** With the axiom of choice there are structures on the round $S^3$ that satisfy every other axiom and are not right invariant. They come from writing the rotation group $SO(3)$ as an exact product of two nontrivial subgroups.
- **Measurability restores it.** If the right transfers of a rank-5 structure are measurable maps, right invariance follows and the operation is the quaternion product. So no example of the second kind can be given by a formula that defines measurable maps.
- **Above rank 5 formulas do not help.** For every rank $r\ge7$ there are real-analytic structures that are left invariant and not right invariant.

Without completeness there are explicit examples already in ranks 3, 4 and 5. The one of rank 5 lives on the rational directions of $\mathbb R^4$.

## 1. The question

Chapter 39 of *Geometric Intuition for Quantum Computing* derives the unit three-sphere from an axiom on such structures. [Section 39.1](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch39-s24-axiom-omega-origin-free-ternary-comparison-closure.md) shows that a noncommutative, chain connected, reading complete structure of least feature rank whose readings come arbitrarily close to 0 is the unit-quaternion model. The proof uses both invariances. The remark on the rigidity of the heap in the same section asks whether one of them is enough:

> Under the other AXIOM-Ω reading and carrier conditions, whether left invariance implies right invariance for associative heaps of feature rank at most six remains open.

The remark treats left transfers of the special form $x\mapsto f(q)xq^{-1}$ with a homomorphism $f$ and finds restrictions on $f$. It also notes that right invariance follows in every rank if one adds a further axiom, the interference law $c(y,[x,w,x])=2c(w,x)c(y,x)-c(y,w)$ for $c=2\kappa-1$. The question here is what the axioms say without that law.

Theorems A, B, B′ and C answer the question. In feature rank at most six the rank must be 5 and the space must be the round $S^3$. Right invariance holds exactly when the group of left transfers is closed, and this is the case exactly when the transfers are measurable. In ZFC it can fail. Theorem E shows that nothing similar holds in higher rank, and Theorem D that completeness cannot be dropped.

## 2. Definitions

**Left comparison structures.** A *left comparison structure* is a nonempty set $M$ with maps $[\cdot,\cdot,\cdot]:M^3\to M$ (the *transfer*) and $\kappa:M^2\to\mathbb R$ (the *reading*) such that

- (I) $[x,x,z]=z$, $[x,z,z]=x$ and $[[x,y,z],u,v]=[x,y,[z,u,v]]$;
- (II) $\kappa(x,y)=\kappa(y,x)\ge0$, $\kappa(x,y)=1$ if and only if $x=y$, and every matrix $(\kappa(x_i,x_j))_{i,j}$ with finitely many $x_i\in M$ is positive semidefinite;
- (L) $\kappa([u,v,x],[u,v,y])=\kappa(x,y)$.

It is *right invariant* if also

- (R) $\kappa([x,u,v],[y,u,v])=\kappa(x,y)$.

The structures with (R) are the ternary comparison structures of Section 39.1. The maps $x\mapsto[u,v,x]$ are the *left transfers*, the maps $x\mapsto[x,u,v]$ the *right transfers*. An *isomorphism* is a bijection that preserves transfer and reading.

**Properties.** The structure is

- *noncommutative* if $[x,y,z]\ne[z,y,x]$ for some $x,y,z$;
- *touching zero* if $\inf\kappa=0$;
- *chain connected* if for every $\varepsilon>0$ any two points are joined by a finite chain in which consecutive readings exceed $1-\varepsilon$;
- *reading complete* if for every sequence with $\kappa(x_m,x_n)\to1$ $(m,n\to\infty)$ there is $x\in M$ with $\kappa(x_n,x)\to1$.

The *feature rank* is the least $r$ for which there is a map $\varphi:M\to\mathbb R^r$ with $\kappa(x,y)=\langle\varphi(x),\varphi(y)\rangle$. If $\varphi$ is such a map into any finite-dimensional space, the feature rank is $\dim\operatorname{span}\varphi(M)$, because this dimension is also the largest rank of a matrix $(\kappa(x_i,x_j))$. A *zero partner* of $x$ is a point $y$ with $\kappa(x,y)=0$.

**Quaternions.** $\mathbb H$ is the algebra of real quaternions with basis $1,i,j,k$, conjugation $x^\ast$, norm $N(x)=xx^\ast$ and real part $\operatorname{Re}x$. $S^3$ is the group of unit quaternions, and $\langle x,y\rangle=\operatorname{Re}(x^\ast y)$ is the Euclidean product of $\mathbb R^4=\mathbb H$. For $x\in S^3$ we have $x^{-1}=x^\ast$. Put

$$
\mathrm{Sp}(1)_L=\lbrace x\mapsto px:p\in S^3\rbrace,\qquad \mathrm{Sp}(1)_R=\lbrace x\mapsto xp^{-1}:p\in S^3\rbrace .
$$

These are subgroups of $SO(4)$. Every element of $SO(4)$ has the form $x\mapsto pxq^{-1}$ with $p,q\in S^3$, and $(p,q)$ is unique up to a common sign. For $p\in\mathbb H$, $p\ne0$, let $[p]\in SO(3)$ be the rotation $x\mapsto pxp^{-1}$ of the space $\mathbb R^3$ of quaternions with real part 0. Every rotation has this form, and $[p]=[p']$ if and only if $p'$ is a real multiple of $p$.

The *unit-quaternion model* is $S^3$ with $[x,y,z]=xy^{-1}z$ and $\kappa(x,y)=\frac{1+\langle x,y\rangle}2$.

**Simply transitive.** A group acts *simply transitively* on a set if for any two points exactly one element of the group sends the first to the second. If $H\le SO(4)$ acts simply transitively on $S^3$ and $e\in S^3$ is a base point, write $\sigma(x)$ for the element of $H$ with $\sigma(x)e=x$. For a number $a\in[\frac12,1)$ let $S(H,a)$ be the set $S^3$ with

$$
[x,y,z]=\sigma(x)\sigma(y)^{-1}z,\qquad \kappa(x,y)=a+(1-a)\langle x,y\rangle .\tag{1}
$$

The transfer does not depend on $e$. If $e'$ is another base point and $\sigma'$ the corresponding map, then $\sigma'(x)=\sigma(x)\sigma(e')^{-1}$, so $\sigma'(x)\sigma'(y)^{-1}=\sigma(x)\sigma(y)^{-1}$.

**Exact factorisation.** $G=B\cdot A$ is an *exact factorisation* of the group $G$ if $A$ and $B$ are subgroups with $G=BA$ and $B\cap A=1$. Then every $g\in G$ is $ba$ with unique $b\in B$, $a\in A$. It is *nontrivial* if $A\ne1\ne B$.

## 3. Results

**Theorem A (rank and space).** Let $M$ be a left comparison structure that is noncommutative, chain connected and reading complete and has finite feature rank $r$.

1. $r=5$ or $r\ge7$.
2. If $r=5$, there are a number $a\in[\frac12,1)$, a subgroup $H\le SO(4)$ that acts simply transitively on $S^3$, and an isomorphism of $M$ onto $S(H,a)$. The left transfers correspond exactly to the elements of $H$. The structure touches zero if and only if $a=\frac12$. In that case $\kappa(x,y)=\frac{1+\langle x,y\rangle}2$ on $S^3$, and the point $x$ has exactly one zero partner, namely $-x$.

**Theorem B (when right invariance holds).** Let $H\le SO(4)$ act simply transitively on $S^3$ and let $a\in[\frac12,1)$. Then $S(H,a)$ is a left comparison structure. It is noncommutative, chain connected and reading complete and has feature rank 5. For $a=\frac12$ it touches zero, and $-x$ is the only zero partner of $x$. The following are equivalent:

- (R) holds;
- $H$ is closed in $SO(4)$;
- $H=\mathrm{Sp}(1)_L$ or $H=\mathrm{Sp}(1)_R$.

In this case $S(H,\frac12)$ is isomorphic to the unit-quaternion model.

**Theorem B′ (exact factorisations, ZFC).**

1. Let $SO(3)=B\cdot A$ be an exact factorisation. Then $H_{B,A}=\lbrace x\mapsto pxq^{-1}:p,q\in S^3,\ [p]\in B,\ [q]\in A\rbrace$ is a subgroup of $SO(4)$ that contains $-1$ and acts simply transitively on $S^3$. If the factorisation is nontrivial, then $H_{B,A}$ is neither $\mathrm{Sp}(1)_L$ nor $\mathrm{Sp}(1)_R$, and (R) fails in $S(H_{B,A},a)$.
2. $SO(3)$ has a nontrivial exact factorisation. One can take $A=SO(3,\mathcal O)$, where $\mathcal O$ is the ring of a rank-one valuation of the field $\mathbb R$ whose residue field has characteristic 5 and the cardinality $\mathfrak c$ of the continuum. For every such valuation there is a complement $B$, and $B$ can be chosen free of rank $\mathfrak c$.
3. In a nontrivial exact factorisation of $SO(3)$ neither factor is closed.

So in ZFC there is a structure that satisfies every clause of the axiom of Section 39.1 except right invariance: (I), (II), (L), touching zero, chain connected, reading complete, noncommutative, feature rank 5. The number 5 is the least feature rank among the noncommutative, chain connected structures with both invariances (Section 39.1), and by Theorem A also the least one among the reading complete left comparison structures of this kind.

**Theorem C (measurable transfers).** In the situation of Theorem A.2 identify $M$ with $S^3$, and let $\nu$ be the rotation-invariant probability measure on $S^3$. Suppose that for one point $o$ the maps $x\mapsto[x,o,z]$, $z\in M$, are $\nu$-measurable. This is the case if they are Borel maps for the topology given by $\kappa$. Then (R) holds and $H$ is $\mathrm{Sp}(1)_L$ or $\mathrm{Sp}(1)_R$. If $M$ touches zero, it is isomorphic to the unit-quaternion model.

**Theorem D (explicit examples without completeness).** There are explicit left comparison structures that are noncommutative, chain connected and touching zero, not reading complete and not right invariant, of feature rank 3, 4 and 5. Their construction does not use the axiom of choice.

- *Rank 5.* $M$ is the set of rational directions $\alpha/\lvert\alpha\rvert$, $\alpha\in\mathbb Q^4\setminus\lbrace0\rbrace$, in $S^3$, with $\kappa=\frac{1+\langle x,y\rangle}2$. Every $m\in M$ has a unique factorisation $m=br$, where $b$ is the direction of a reduced word in the six quaternions $1\pm2i,1\pm2j,1\pm2k$ and $r$ is the direction of a primitive integral quaternion with norm prime to 5. The formula $m_1\circ m_2=b_1m_2r_1$ for $m_1=b_1r_1$ defines a group, and $[x,y,z]=x\circ y^{-1}\circ z$ with the inverse taken in this group. It comes from the exact factorisation $SO(3,\mathbb Q)=\Lambda\cdot SO(3,\mathbb Z_{(5)})$, where $\Lambda$ is free on $[1+2i],[1+2j],[1+2k]$ and $\mathbb Z_{(5)}$ is the ring of fractions with denominator prime to 5.
- *Rank 3.* $M$ is the orbit of the angle $1$ on the circle $\mathbb R/2\pi\mathbb Z$ under the maps $t\mapsto\pm t+2\pi s$, $s\in\mathbb Q$.
- *Rank 4.* $M$ is the orbit of $(1,\sqrt2,\sqrt3)/\sqrt6\in S^2$ under $SO(3,\mathbb Q)$.

**Theorem E (every rank from 7 on).** For every $r\ge7$ there is a left comparison structure of feature rank $r$ that is noncommutative, chain connected, reading complete, touching zero and not right invariant. One can take $M=SO(3)$ or $M=SU(2)$ with $[x,y,z]=xy^{-1}z$ and a real-analytic reading. For $r=7$ an example is $SO(3)$ with

$$
\kappa(R,S)=\tfrac12+\tfrac14\operatorname{tr}\bigl(\Pi R^{\mathsf T}S\bigr),\qquad \Pi=\operatorname{diag}(1,1,0).\tag{2}
$$

**What this says about the question.** Consider noncommutative, chain connected, reading complete left comparison structures of finite feature rank.

- In feature rank at most six the rank is 5, and the space with its readings is the round $S^3$ up to the constant $a$. If the structure touches zero, $a=\frac12$. This half of the conclusion of Section 39.1 needs only the left invariance.
- Right invariance does not follow in ZFC. In rank 5 it holds if and only if the group $H$ of left transfers is closed, and if and only if the maps $x\mapsto[x,o,z]$ are measurable.
- In rank $r\ge7$ closedness is not enough. In Theorem E the group of left transfers is a compact Lie group and the reading is analytic. In some of these ranks right invariant structures exist as well, for example $SO(3)$ with $\frac{1+\operatorname{tr}(R^{\mathsf T}S)}4$ in rank 10. So among the ranks that occur, $r=5$ is the only one for which every structure of rank $r$ with a closed group of left transfers is right invariant.
- In rank 8 right invariance never holds. By Theorem 1 of the note [Ranks of ternary comparison](ternary-comparison-rank-spectrum.md) the right invariant structures of this kind have rank 5, 7 or at least 9.

## 4. From a structure to an orbit

Let $M$ be a left comparison structure of finite feature rank $r$ with at least two points, and $\kappa(x,y)=\langle\varphi(x),\varphi(y)\rangle$ with $\varphi:M\to V=\mathbb R^r$. Since $r$ is minimal, $\varphi(M)$ spans $V$.

**4.1 The group.** Fix $o\in M$ and put $xy=[x,o,y]$. By (I) we have $(xy)z=[[x,o,y],o,z]=[x,o,[y,o,z]]=x(yz)$, $ox=x=xo$ and $x [o,x,o]=[[x,o,o],x,o]=[x,x,o]=o$. Similarly $[o,x,o]x=[[o,x,o],o,x]=[o,x,[o,o,x]]=[o,x,x]=o$. So $M$ is a group with unit $o$ and $x^{-1}=[o,x,o]$, and

$$
xy^{-1}=[x,o,[o,y,o]]=[[x,o,o],y,o]=[x,y,o],\qquad
xy^{-1}z=[[x,y,o],o,z]=[x,y,[o,o,z]]=[x,y,z].
$$

The left transfers are exactly the left translations by the elements $uv^{-1}$. The group is abelian if and only if $M$ is not noncommutative. Indeed $[x,o,y]\ne[y,o,x]$ for noncommuting $x,y$, and in an abelian group $xy^{-1}z=zy^{-1}x$.

**4.2 The linear action.** By (L), for all $x_i\in M$, $c_i\in\mathbb R$ and $g\in M$,

$$
\Bigl\lVert\sum_ic_i\varphi(gx_i)\Bigr\rVert^2=\sum_{i,j}c_ic_j\kappa(gx_i,gx_j)=\sum_{i,j}c_ic_j\kappa(x_i,x_j)=\Bigl\lVert\sum_ic_i\varphi(x_i)\Bigr\rVert^2 .
$$

So $\pi(g)\varphi(x)=\varphi(gx)$ defines a linear isometry $\pi(g)$ of $V$, and $\pi:M\to O(V)$ is a homomorphism.

**4.3 A fixed vector.** Let $C$ be the closed convex hull of $\varphi(M)$. By Carathéodory's theorem a point $p$ of the convex hull is $\sum_it_i\varphi(x_i)$ with at most $r+1$ terms, $t_i\ge0$ and $\sum t_i=1$. Since $\kappa\ge0$ and $\kappa(x,x)=1$,

$$
\lVert p\rVert^2=\sum_{i,j}t_it_j\kappa(x_i,x_j)\ge\sum_it_i^2\ge\frac1{r+1}.
$$

So $0\notin C$, and $C$ has a unique point $m\ne0$ of least norm. Every $\pi(g)$ maps $C$ to itself and therefore fixes $m$. Hence $\langle\varphi(x),m\rangle=\langle\pi(x)\varphi(o),\pi(x)m\rangle=\langle\varphi(o),m\rangle$ does not depend on $x$. As $m$ is a limit of convex combinations of the vectors $\varphi(x)$, this constant is $a:=\lVert m\rVert^2>0$. The vectors $\varphi(x)$ are unit vectors, so $a\le\lVert m\rVert$, that is $a\le1$. If $a=1$, then $\varphi(x)=m$ for all $x$, $\kappa=1$ everywhere, and $M$ has only one point. So $0<a<1$.

**4.4 Centred features.** Let $E=m^\perp$ and $d=\dim E=r-1$, and put $\theta(x)=(\varphi(x)-m)/\sqrt{1-a}$. Then $\theta(x)$ is a unit vector of $E$, and

$$
\kappa(x,y)=a+(1-a)\langle\theta(x),\theta(y)\rangle .\tag{3}
$$

$\theta(M)$ spans $E$, because a vector of $E$ orthogonal to $\theta(M)$ is orthogonal to $\varphi(M)$. Since $m\in C$, the point $0$ lies in the closed convex hull of $\theta(M)$. The restriction $\rho(g)$ of $\pi(g)$ to $E$ satisfies $\theta(gx)=\rho(g)\theta(x)$.

**4.5 A simply transitive group.** $\theta$ is injective, since $\theta(x)=\theta(y)$ gives $\kappa(x,y)=1$. If $\rho(g)\theta(x)=\theta(x)$, then $gx=x$ and $g=o$. So $\rho$ is injective, and the group $H:=\rho(M)$ acts simply transitively on $O:=\theta(M)$. The left transfers of $M$ correspond under $\theta$ to the elements of $H$. If $M$ is noncommutative, $H$ is nonabelian.

**4.6 Topology.** By (3), $\lVert\theta(x)-\theta(y)\rVert^2=2(1-\kappa(x,y))/(1-a)$. If $M$ is reading complete, $O$ is closed. Indeed, if $\theta(x_n)\to y$, then $\kappa(x_m,x_n)\to1$, there is $x$ with $\kappa(x_n,x)\to1$, and $y=\theta(x)$. So $O$ is a compact subset of the unit sphere. If $M$ is also chain connected, $O$ is connected, since two disjoint nonempty closed parts of $O$ would have a positive distance. A connected metric space with more than one point is uncountable. So $H$ is infinite.

**4.7 No fixed vectors.** If a vector $w\in E$ is fixed by a group of isometries of $E$ that is transitive on $O$, then $\langle y,w\rangle$ is constant for $y\in O$. The constant is 0 because $0$ lies in the closed convex hull of $O$. As $O$ spans $E$, $w=0$.

**4.8 The converse construction.** Let $H$ be a group of isometries of $\mathbb R^d$ that acts simply transitively on a set $O$ of unit vectors that spans $\mathbb R^d$, let $e\in O$, and let $\sigma(x)\in H$ be the element with $\sigma(x)e=x$. Let $0\le a<1$ with $a+(1-a)\langle x,y\rangle\ge0$ for all $x,y\in O$. Then $O$ with

$$
[x,y,z]=\sigma(x)\sigma(y)^{-1}z,\qquad\kappa(x,y)=a+(1-a)\langle x,y\rangle
$$

is a left comparison structure, and the left transfers are the elements of $H$. For (I), carry $gh^{-1}k$ from $H$ to $O$ by $h\mapsto he$. For (II), use the features $(\sqrt a,\sqrt{1-a}\thinspace x)$ and note that $\kappa(x,y)=1$ means $\langle x,y\rangle=1$. (L) holds because $\sigma(u)\sigma(v)^{-1}$ is an isometry. If $a>0$ and $0$ lies in the closed convex hull of $O$, the feature rank is $d+1$: the closed convex hull of the features contains $(\sqrt a,0)$, so they span $\mathbb R\oplus\mathbb R^d$.

Such a structure is right invariant if and only if the maps $x\mapsto\sigma(x)w$, $w\in O$, preserve the inner product on $O$. This is (R) for $u=e$, $v=w$, and the general case follows with $w=\sigma(u)^{-1}v$.

## 5. Proof of Theorem A

**Facts from Lie theory.** We use the following standard facts [BtD]. A torus is a compact connected abelian Lie group, and the rank of a compact connected Lie group is the dimension of its maximal tori.

- (F1) A closed subgroup of $O(d)$ is a compact Lie group with finitely many components. If it acts on $\mathbb R^d$, the orbit of $v$ is a compact embedded submanifold whose dimension is that of the group minus that of the stabiliser of $v$.
- (F2) In a compact connected Lie group every element lies in a maximal torus, and all maximal tori are conjugate. A group of rank 0 is trivial. A compact connected Lie group of dimension at most 2 is a torus. The rank of $SO(d)$ is $\lfloor d/2\rfloor$.
- (F3) A nonabelian compact connected Lie group of dimension 3 is a quotient of $SU(2)=S^3$ by a central subgroup.
- (F4) The real irreducible representations of $SU(2)$ have the dimensions $1,3,5,\dots$ and $4,8,12,\dots$, one for each of these dimensions. Those of odd dimension are representations of $SO(3)=SU(2)/\lbrace\pm1\rbrace$. The one of dimension 3 is the action on $\mathbb R^3$, the one of dimension 5 is $X\mapsto RXR^{\mathsf T}$ on symmetric $3\times3$ matrices of trace 0, and the one of dimension 4 is left multiplication on $\mathbb H$.
- (F5) Equivalent orthogonal representations of a compact group are equivalent by an orthogonal map.

Let $M$ be as in Theorem A. By Section 4 we have a compact connected set $O$ of unit vectors that spans $E\cong\mathbb R^d$, $d=r-1$, and an infinite nonabelian group $H\le O(E)$ that acts simply transitively on $O$. Let $\bar H$ be the closure of $H$ in $O(E)$, $K$ the identity component of $\bar H$, $v=\theta(o)$ and $L=\lbrace k\in K:kv=v\rbrace$.

**Lemma 1.** $K$ is transitive on $O$, and $H\cap K$ has finite index in $H$. No nonzero vector of $E$ is fixed by $K$.

*Proof.* $\bar Hv$ is contained in the closure of $Hv=O$, which is $O$, and contains $Hv$. So $\bar Hv=O$. Let $\bar H=Kh_1\cup\dots\cup Kh_n$ be the decomposition into cosets. Then $O$ is the union of the compact $K$-orbits $Kh_iv$, which are pairwise equal or disjoint. As $O$ is connected, there is only one. The index of $H\cap K$ in $H$ is at most $n$. The last claim is 4.7. $\square$

**Lemma 2.** The rank of the identity component $L^0$ is smaller than the rank of $K$.

*Proof.* Otherwise a maximal torus of $L^0$ is a maximal torus of $K$, and every $k\in K$ is conjugate in $K$ to an element of $L$. So every $k\in K$ fixes a point of $Kv=O$. An element of $H\cap K$ other than 1 has no fixed point on $O$. So $H\cap K=1$, and $H$ is finite by Lemma 1, a contradiction. $\square$

**Lemma 3.** If $L$ is finite, then $L=1$ and $H=K$.

*Proof.* Let $H=(H\cap K)h_1\cup\dots\cup(H\cap K)h_n$ and $h_iv=k_iv$ with $k_i\in K$. For $k\in K$ the point $kv$ is $hk_iv$ with some $i$ and $h\in H\cap K$, so $k\in(H\cap K)k_iL$. Hence $K$ is a finite union of cosets $(H\cap K)k'$, and $H\cap K$ has finite index in $K$. It contains a normal subgroup $N$ of $K$ of finite index $n'$. Every $k\in K$ has an $n'$-th root $s\in K$, because it lies in a torus. So $k=s^{n'}\in N$. This gives $K\subseteq H$. So $K$ acts freely on $O$, and $L=1$. For $h\in H$ there is $k\in K$ with $kv=hv$. Both lie in $H$, so $h=k$. $\square$

**Lemma 4.** If $\dim O=1$, then $H$ is abelian.

*Proof.* $O$ is a compact connected curve without boundary. Let $\gamma:\mathbb R/\ell\mathbb Z\to O$ be a parametrisation by arc length. For $h\in H$ the map $\gamma^{-1}\circ h\circ\gamma$ is a diffeomorphism with derivative $\pm1$, so it is $t\mapsto\pm t+c$. A map $t\mapsto-t+c$ has the fixed point $c/2$. This is impossible for $h\ne1$, and the identity does not have this form. So $h\mapsto\gamma^{-1}\circ h\circ\gamma$ is a homomorphism into the rotations of the circle. It is injective because $O$ spans $E$. $\square$

**The case $d\le3$ is impossible.** The rank of $K$ is at most 1 by (F2). By Lemma 2 the rank of $L^0$ is smaller, so it is 0, and $L$ is finite. By Lemma 3, $H=K$ is compact, connected and nonabelian, so $\dim K\ge3$. But $\dim K=\dim O\le d-1\le2$. So $d\ge4$ and $r\ge5$.

**The case $d=4$.** We show first that $O$ is the whole sphere $S^3$.

If $L$ is finite, then $H=K$ is compact, connected and nonabelian, and $3\le\dim K=\dim O\le3$. A compact submanifold of dimension 3 of the connected manifold $S^3$ is open and closed, so $O=S^3$.

If $L$ is infinite, $L^0$ has rank at least 1, and $K$ has rank 2 by Lemma 2. So $K$ contains a maximal torus of $SO(4)$. After an isometry of $E=\mathbb H$ it is the torus of the maps $x\mapsto e^{i\alpha}xe^{-i\beta}$. Write $\mathfrak{so}(4)=\mathfrak t\oplus C_L\oplus C_R$, where $\mathfrak t$ is spanned by the left multiplication $L_i$ and the right multiplication $R_i$ by $i$, $C_L$ by $L_j,L_k$ and $C_R$ by $R_j,R_k$. The operators $\operatorname{ad}(L_i)^2$ and $\operatorname{ad}(R_i)^2$ act on these three spaces by the scalars $(0,0)$, $(-4,0)$ and $(0,-4)$. The Lie algebra $\mathfrak k$ of $K$ contains $\mathfrak t$ and is invariant under both operators, so it is $\mathfrak t\oplus(\mathfrak k\cap C_L)\oplus(\mathfrak k\cap C_R)$. As $\operatorname{ad}(L_i)$ is a rotation of the plane $C_L$ up to a factor, $\mathfrak k\cap C_L$ is $0$ or $C_L$, and similarly for $C_R$. If one of them is not 0, then $K$ contains $\mathrm{Sp}(1)_L$ or $\mathrm{Sp}(1)_R$, and $O=S^3$ because both are transitive on $S^3$. If both are 0, then $K$ is the torus, and $\dim O=2-\dim L\le1$. As $O$ is connected and infinite, $\dim O=1$. This contradicts Lemma 4.

So $O=S^3$. An element of $O(4)$ with determinant $-1$ has the eigenvalues $1$ and $-1$, so it has a fixed point on $S^3$ and is not the identity. Hence $H\le SO(4)$. For $x\in M$ the point $-\theta(x)$ is in $O$, so (3) and $\kappa\ge0$ give $a-(1-a)\ge0$, that is $a\ge\frac12$. By 4.5, $\theta$ is an isomorphism of $M$ onto $S(H,a)$: we have $\theta([x,y,z])=\rho(xy^{-1})\theta(z)$, and $\rho(x)=\sigma(\theta(x))$ for the base point $e=\theta(o)$. By (3), $\inf\kappa=2a-1$. This is 0 if and only if $a=\frac12$, and then $\kappa(x,y)=0$ means $\theta(y)=-\theta(x)$. This proves Part 2.

**The case $d=5$ is impossible.** The rank of $K$ is at most 2.

*Let $L$ be finite.* Then $H=K$ acts freely on $O$, and $3\le\dim K=\dim O\le4$.

- If $\dim O=4$, then $O=S^4$. An element $k\ne1$ of $K\le SO(5)$ has the eigenvalue 1, since the dimension is odd. So it has a fixed point on $S^4$, a contradiction.
- If $\dim K=3$, then $E$ is an orthogonal representation of $SU(2)$ by (F3). By Lemma 1 it contains no trivial summand. By (F4) its dimension 5 is not a sum of smaller dimensions from $\lbrace3,4\rbrace$, so $E$ is the irreducible representation on symmetric matrices of trace 0. A matrix $X=R_0DR_0^{\mathsf T}$ with $D$ diagonal is fixed by the rotation $R_0\operatorname{diag}(-1,-1,1)R_0^{\mathsf T}\ne1$. So no orbit is free, a contradiction.

*Let $L$ be infinite.* Then the rank of $K$ is 2 by Lemma 2, and $K$ contains a maximal torus of $SO(5)$. It is $SO(P_1)\times SO(P_2)$ for an orthogonal decomposition $E=P_1\oplus P_2\oplus\mathbb Re_5$ with planes $P_1,P_2$. Let $X_1,X_2$ be generators of the two factors and $\mathfrak t$ their span. Identify $\mathfrak{so}(5)$ with $\Lambda^2E$. The operators $\operatorname{ad}(X_1)^2,\operatorname{ad}(X_2)^2$ act on

$$
\mathfrak t,\qquad W_1=P_1\wedge e_5,\qquad W_2=P_2\wedge e_5,\qquad P_1\wedge P_2
$$

by $(0,0)$, $(-1,0)$, $(0,-1)$ and $(-1,-1)$. So the Lie algebra $\mathfrak k$ of $K$ is the direct sum of $\mathfrak t$ and its intersections with the other three spaces, and $\mathfrak k\cap W_i$ is $0$ or $W_i$, because $\operatorname{ad}(X_i)$ rotates $W_i$. The elements of $\mathfrak t$ and of $P_1\wedge P_2$ annihilate $e_5$. By Lemma 1, $K$ does not fix $e_5$, so $\mathfrak k$ contains $W_1$ or $W_2$. Let it contain $W_1$. Put $Q=P_1\oplus\mathbb Re_5$. Then $\mathfrak t\oplus W_1=\mathfrak{so}(Q)\oplus\mathfrak{so}(P_2)\subseteq\mathfrak k$, and $\mathfrak{so}(5)=\mathfrak{so}(Q)\oplus\mathfrak{so}(P_2)\oplus(Q\wedge P_2)$. The space $Q\wedge P_2\cong Q\otimes P_2$ is irreducible under $\mathfrak{so}(Q)\oplus\mathfrak{so}(P_2)$. Indeed, the generator of $\mathfrak{so}(P_2)$ acts on it as a complex structure, so an invariant real subspace is a complex subspace of $Q\otimes\mathbb C=\mathbb C^3$ that is invariant under $\mathfrak{so}(3)$, and $\mathbb C^3$ is irreducible. So $\mathfrak k$ is $\mathfrak{so}(Q)\oplus\mathfrak{so}(P_2)$ or $\mathfrak{so}(5)$.

- If $K=SO(5)$, then $O=S^4$, and every element of $SO(5)$ has a fixed point on $S^4$. So $H\cap SO(5)=1$ and $H$ has at most two elements, a contradiction.
- If $K=SO(Q)\times SO(P_2)$, then $\bar H$ normalises $K$ and permutes the $K$-invariant subspaces of $E$. The only ones of dimension 3 and 2 are $Q$ and $P_2$. So every $h\in H$ is a pair $(h_Q,h_P)\in O(Q)\times O(P_2)$. Write $v=v_Q+v_P$. As $O$ spans $E$, both parts are nonzero, and $O=Kv$ is the product of the sphere of radius $\lvert v_Q\rvert$ in $Q$ with the circle of radius $\lvert v_P\rvert$ in $P_2$. Let $w$ be a point of the circle and $H_w=\lbrace h\in H:h_Pw=w\rbrace$. For two points $(x,w),(x',w)$ of $O$ the unique $h\in H$ that sends the first to the second lies in $H_w$. So $H_w$ acts simply transitively on the 2-sphere of the points $(x,w)$. If $h\in H_w$ and $h_Q$ has a fixed point $x$ on this sphere, then $h$ fixes $(x,w)$ and $h=1$. In particular $h\mapsto h_Q$ is injective on $H_w$, and the image contains no rotation other than 1, since a rotation fixes the points on its axis. So $H_w$ has at most two elements, but a 2-sphere is infinite, a contradiction.

So $d\ne5$ and $r\ne6$. $\square$

## 6. Proof of Theorem B

Let $H\le SO(4)$ act simply transitively on $S^3$.

*The clauses.* Since $a\ge\frac12$, $a+(1-a)\langle x,y\rangle\ge2a-1\ge0$. By 4.8, $S(H,a)$ is a left comparison structure of feature rank 5. For $a=\frac12$ the zero partner of $x$ is $-x$. As $S^3$ is compact and $\kappa$ is continuous with $\lVert x-y\rVert^2=2(1-\kappa(x,y))/(1-a)$, it is reading complete. It is chain connected, because the set of points that can be reached from $x$ by chains with consecutive readings above $1-\varepsilon$ is open and closed.

$H$ is not abelian. Otherwise its closure is a compact abelian group. The identity component of this closure is a torus of dimension at most 2 with finitely many cosets, so its orbits are finite unions of compact submanifolds of dimension at most 2. Such a set is not $S^3$. So $S(H,a)$ is noncommutative by 4.1.

*(R) implies that $H$ is closed.* By 4.8 and (R) the maps $x\mapsto\sigma(x)w$, $w\in S^3$, preserve the inner product on $S^3$. So each is the restriction of a linear isometry $\rho'(w)\in O(4)$, and $\rho'(w)e=\sigma(e)w=w$. For $g\in H$ and $x\in S^3$ we have $g\sigma(x)=\sigma(gx)$, since both send $e$ to $gx$. Hence

$$
g\rho'(w)x=g\sigma(x)w=\sigma(gx)w=\rho'(w)gx .
$$

So every $\rho'(w)$ commutes with $H$, and by continuity with the closure $\bar H$. Let $h\in\bar H$ have a fixed point $x$. Then $h\rho'(x)e=\rho'(x)e$ gives $\rho'(x)he=\rho'(x)e$ and $he=e$. Hence $hw=h\rho'(w)e=\rho'(w)he=\rho'(w)e=w$ for all $w$, and $h=1$. So $\bar H$ acts freely. For $h\in\bar H$ there is $h'\in H$ with $h'e=he$, and freeness gives $h=h'$. So $\bar H=H$.

*If $H$ is closed, it is $\mathrm{Sp}(1)_L$ or $\mathrm{Sp}(1)_R$.* $H$ is a compact Lie group, and $h\mapsto he$ is a continuous bijection of $H$ onto $S^3$, hence a homeomorphism. So $H$ is connected of dimension 3. It is not abelian, as shown above. By (F3), $\mathbb R^4$ is a representation of $SU(2)$ with image $H$. By (F4) it is irreducible or the sum of a trivial summand of dimension 1 and a summand of dimension 3, since a sum of four trivial summands has a trivial image. In the second case $H$ fixes a point of $S^3$, which is impossible. So $\mathbb R^4$ is the irreducible representation, and by (F5) $H=T\thinspace\mathrm{Sp}(1)_LT^{-1}$ with $T\in O(4)$. If $\det T=1$, then $H=\mathrm{Sp}(1)_L$, because $\mathrm{Sp}(1)_L$ is normal in $SO(4)$. If $\det T=-1$, then $T=T'c$ with $T'\in SO(4)$ and the conjugation $c(x)=x^\ast$. As $c(p\thinspace c(x))=xp^\ast$, $c$ exchanges $\mathrm{Sp}(1)_L$ and $\mathrm{Sp}(1)_R$, and $H=\mathrm{Sp}(1)_R$, which is also normal in $SO(4)$.

*These two groups give (R).* Take $e=1$. For $H=\mathrm{Sp}(1)_L$ we have $\sigma(x)z=xz$ and $[x,y,z]=xy^{-1}z$. For $H=\mathrm{Sp}(1)_R$ we have $\sigma(x)z=zx$ and $[x,y,z]=zy^{-1}x$. In both cases the right transfers are multiplications with unit quaternions and preserve $\langle\cdot,\cdot\rangle$. For $a=\frac12$ the first structure is the unit-quaternion model, and $x\mapsto x^\ast$ is an isomorphism from the second structure to the first. $\square$

## 7. Proof of Theorem B′

**7.1 From a factorisation to a group.** Let $SO(3)=B\cdot A$ be an exact factorisation, and let $\tilde B=\lbrace p\in S^3:[p]\in B\rbrace$, $\tilde A=\lbrace q\in S^3:[q]\in A\rbrace$. These are subgroups of $S^3$ that contain $-1$, and $H=H_{B,A}$ is the image of $\tilde B\times\tilde A$ in $SO(4)$. It contains $x\mapsto(-1)\cdot x\cdot1$.

*Transitivity.* Let $y\in S^3$ and $[y]=ba$ with $b\in B$, $a\in A$. Choose $p,q\in S^3$ with $b=[p]$ and $a^{-1}=[q]$. Then $[pq^{-1}]=[y]$, so $pq^{-1}=\pm y$. After replacing $p$ by $-p$ if necessary, $x\mapsto pxq^{-1}$ sends 1 to $y$.

*Freeness.* Let $pq^{-1}=1$ with $p\in\tilde B$, $q\in\tilde A$. Then $[p]=[q]\in B\cap A=1$, so $p=q=\pm1$, and $x\mapsto pxq^{-1}$ is the identity. A transitive action in which only the identity fixes one point is simply transitive.

*The two standard groups.* The map $x\mapsto pxq^{-1}$ determines the pair $([p],[q])$. For $\mathrm{Sp}(1)_L$ the second entry is always 1, and for $\mathrm{Sp}(1)_R$ the first. For $H_{B,A}$ the pairs are all of $B\times A$. So $H_{B,A}$ is one of the two groups only if $A=1$ or $B=1$. With Theorem B this proves Part 1.

**7.2 The valuation and the quaternions.** *Existence.* Let $T$ be a transcendence basis of $\mathbb R$ over $\mathbb Q$. It has cardinality $\mathfrak c$. The 5-adic valuation $v_5$ extends to $\mathbb Q(T)$ by $v(\sum_Ic_IT^I)=\min_Iv_5(c_I)$ on polynomials. This is the Gauss extension, and its residue field is the field $\mathbb F_5(\bar T)$ of rational functions in $\lvert T\rvert$ variables. By Chevalley's extension theorem $v$ extends to the field $\mathbb R$, which is algebraic over $\mathbb Q(T)$ [EP, Chapters 2 and 3]. The values of an algebraic extension lie in the divisible hull of $\mathbb Z$, so we have a map $v:\mathbb R\setminus\lbrace0\rbrace\to\mathbb Q$, that is a valuation of rank one. The residue field contains $\mathbb F_5(\bar T)$, so it has characteristic 5 and cardinality $\mathfrak c$.

From now on let $v:\mathbb R\setminus\lbrace0\rbrace\to\mathbb R$ be any valuation of the field $\mathbb R$ whose residue field has characteristic 5 and cardinality $\mathfrak c$, and put $v(0)=\infty$. Let $\mathcal O=\lbrace t:v(t)\ge0\rbrace$, $\mathfrak m=\lbrace t:v(t)>0\rbrace$ and $\mathfrak f=\mathcal O/\mathfrak m$. The integers prime to 5 are units of $\mathcal O$, and $v(5)>0$. For the valuation constructed above $v(5)=1$.

For a nonzero quaternion $q=q_0+q_1i+q_2j+q_3k$ put $\mu(q)=\min_\ell v(q_\ell)$, choose $\ell$ with $v(q_\ell)=\mu(q)$, and let $\bar q\in\mathbb H(\mathfrak f)$ be the residue of $q/q_\ell$. Here $\mathbb H(\mathfrak f)$ is the quaternion algebra with coordinates in $\mathfrak f$. The element $\bar q$ is not 0 and is determined up to a factor in $\mathfrak f\setminus\lbrace0\rbrace$.

- (Q1) $\mu(qq')\ge\mu(q)+\mu(q')$. If $\bar q\bar q'\ne0$, equality holds and $\overline{qq'}$ is proportional to $\bar q\bar q'$. Indeed, the product of the normalised quaternions has coordinates in $\mathcal O$ and residue $\bar q\bar q'$.
- (Q2) $v(\operatorname{Re}q)\ge\mu(q)$, with equality if and only if $\operatorname{Re}\bar q\ne0$.
- (Q3) Let $q\in S^3$. Then $\mu(q)\le0$, because $\sum_\ell q_\ell^2=1$. If $\mu(q)<0$, then $N(\bar q)=0$, because $\sum_\ell(q_\ell/q_{\ell_0})^2=q_{\ell_0}^{-2}$ has positive valuation when $q_{\ell_0}$ is a coordinate of least valuation.
- (Q4) The map

  $$
  \psi(w+xi+yj+zk)=\begin{pmatrix}w+2x&y+2z\\-y+2z&w-2x\end{pmatrix}\tag{4}
  $$

  is an isomorphism of $\mathbb H(\mathfrak f)$ onto the algebra of $2\times2$ matrices over $\mathfrak f$, because $2^2=-1$ in $\mathfrak f$. It satisfies $\det\psi=N$ and $\operatorname{tr}\psi=2\operatorname{Re}$, and $\psi(q^\ast)$ is the adjugate of $\psi(q)$.
- (Q5) Put $\tilde A=S^3\cap\mathcal O^4$, which is the set of $q\in S^3$ with $\mu(q)=0$. For every $X\in SL_2(\mathfrak f)$ there is $u\in\tilde A$ whose residue satisfies $\psi(\bar u)=\pm X$. To see this, lift the coordinates of $\psi^{-1}(X)$ to $u'\in\mathcal O^4$. The real number $N(u')\ge0$ has residue 1, so it is positive with valuation 0, and its square root lies in $\mathcal O$ and has residue $\pm1$. Take $u=u'/\sqrt{N(u')}$.

In (Q5) the residue of $u\in\tilde A$ is taken coordinatewise, without a normalising factor. We keep this convention for elements of $\tilde A$.

$\tilde A$ is a subgroup of $S^3$, and $A:=\lbrace[q]:q\in\tilde A\rbrace$ equals $SO(3,\mathcal O)$, the group of rotations with entries in $\mathcal O$. The entries of the matrix $g=[q]$ are integral quadratic polynomials in the $q_\ell$. Conversely $4q_0^2=1+\operatorname{tr}g$, $4q_1^2=1+g_{11}-g_{22}-g_{33}$ and similarly for $q_2,q_3$, and $4$ is a unit.

Call $q\in S^3$ *hyperbolic* if $v(\operatorname{Re}q)<0$. Hyperbolic elements are not in $\tilde A$. Conjugates in $S^3$ of hyperbolic elements are hyperbolic, because conjugation preserves the real part.

**7.3 The extension lemma.**

**Lemma 5.** *Let $F\le S^3$ be a subgroup with $-1\in F$ in which every element other than $\pm1$ is hyperbolic. Let $g\in S^3$ with $g\notin F\tilde A$. Let $K_0\subseteq\mathbb R$ be a subfield that contains the coordinates of all elements of $F$ and of $g$, and let $\mathfrak f_0\subseteq\mathfrak f$ be its residue field. If $\mathfrak f$ has transcendence degree at least 3 over $\mathfrak f_0$, there is $a\in\tilde A$ with the following property. For $b=ga$, every product*

$$
\gamma=b^{\varepsilon_1}f_1b^{\varepsilon_2}f_2\cdots b^{\varepsilon_n}f_n,\qquad n\ge1,\ \varepsilon_i=\pm1,\ f_i\in F,\tag{5}
$$

*with*

$$
f_i\ne\pm1\text{ whenever }\varepsilon_{i+1}=-\varepsilon_i\qquad(\text{indices modulo }n)\tag{6}
$$

*is hyperbolic. Consequently every element of the group $\langle F,b\rangle$ other than $\pm1$ is hyperbolic.*

*Proof of the consequence.* Let $\gamma\in\langle F,b\rangle$. Among all products $f_0b^{\varepsilon_1}f_1\cdots b^{\varepsilon_n}f_n$ that are conjugate to $\gamma$ in $\langle F,b\rangle$ choose one with $n$ minimal. If $n=0$, $\gamma$ is conjugate to an element of $F$, so it is hyperbolic or $\pm1$. If $n\ge1$, conjugate with $f_0$ and absorb $f_0$ into $f_n$. This gives a product (5). If (6) failed for some $i$, then after a cyclic permutation $b^{\varepsilon_i}f_ib^{-\varepsilon_i}=\pm1$ could be cancelled, and $n$ would not be minimal. So (6) holds and $\gamma$ is hyperbolic.

*Proof of the main claim.* Insert $b=ga$ and $b^{-1}=a^{-1}g^{-1}$ in (5) and permute cyclically so that the product begins with the first power of $a$. Then $\gamma$ is conjugate to

$$
a^{\varepsilon_1}c_1a^{\varepsilon_2}c_2\cdots a^{\varepsilon_n}c_n,\tag{7}
$$

where $c_i$ is determined by the two neighbouring signs:

| $(\varepsilon_i,\varepsilon_{i+1})$ | $(1,1)$ | $(-1,-1)$ | $(1,-1)$ | $(-1,1)$ |
| --- | --- | --- | --- | --- |
| $c_i$ | $f_ig$ | $g^{-1}f_i$ | $f_i$ | $g^{-1}f_ig$ |

No $c_i$ lies in $\tilde A$. If $f_ig\in\tilde A$ or $g^{-1}f_i\in\tilde A$, then $g\in F\tilde A$, which is excluded. In the last two columns $f_i\ne\pm1$ by (6), so $f_i$ and its conjugate are hyperbolic. Hence $\mu(c_i)<0$, and by (Q3) and (Q4) the matrix $\psi(\bar c_i)$ is nonzero with determinant 0. As $c_i$ has coordinates in $K_0$, we can choose $\bar c_i$ with coordinates in $\mathfrak f_0$ and write

$$
\psi(\bar c_i)=x_iy_i^{\mathsf T},\qquad x_i,y_i\in\mathfrak f_0^2\setminus\lbrace0\rbrace .
$$

Let $X=\psi(\bar a)$, a matrix of determinant 1. The residue of $a^{-1}=a^\ast$ is mapped by $\psi$ to $X^{-1}$. Divide each $c_i$ in (7) by a coordinate of least valuation. The product then has coordinates in $\mathcal O$, and the trace of the image of its residue is

$$
\operatorname{tr}\Bigl(\prod_{i=1}^nX^{\varepsilon_i}x_iy_i^{\mathsf T}\Bigr)=\prod_{i=1}^ny_{i-1}^{\mathsf T}X^{\varepsilon_i}x_i\qquad(y_0:=y_n).\tag{8}
$$

If (8) is not 0, the real part of the normalised product has valuation 0, so

$$
v(\operatorname{Re}\gamma)=\sum_{i=1}^n\mu(c_i)<0,\tag{9}
$$

and $\gamma$ is hyperbolic. It remains to choose $a$ so that no factor in (8) vanishes, for all products (5) at once. Let $\alpha,\beta,\delta\in\mathfrak f$ be algebraically independent over $\mathfrak f_0$ and let $a\in\tilde A$ be an element from (Q5) with

$$
\psi(\bar a)=\pm X_0,\qquad X_0=\begin{pmatrix}\alpha&\beta\\\delta&(1+\beta\delta)/\alpha\end{pmatrix}.
$$

For $x=(x_1,x_2)$ and $y=(y_1,y_2)$ in $\mathfrak f_0^2\setminus\lbrace0\rbrace$,

$$
y^{\mathsf T}X_0x=y_1x_1\alpha+y_1x_2\beta+y_2x_1\delta+y_2x_2\Bigl(\frac1\alpha+\frac{\beta\delta}\alpha\Bigr)
$$

is a Laurent polynomial in $\alpha,\beta,\delta$ over $\mathfrak f_0$ in which $\alpha,\beta,\delta,\alpha^{-1}$ have the coefficients $y_1x_1,y_1x_2,y_2x_1,y_2x_2$. These are not all 0, so the value is not 0. The inverse $X_0^{-1}$ has the same four entries in other places and up to signs, and the same argument applies. So all factors in (8) are nonzero, for every $n$ and all $\varepsilon_i,f_i$. The sign in $\psi(\bar a)=\pm X_0$ does not matter. $\square$

**7.4 The construction of $B$.** Well-order $S^3$ as $(g_\xi)_{\xi<\mathfrak c}$, where $\mathfrak c$ is regarded as an initial ordinal. Define subgroups $F_\xi$ of $S^3$ for $\xi\le\mathfrak c$ by recursion.

- $F_0=\lbrace\pm1\rbrace$, and $F_\xi=\bigcup_{\eta<\xi}F_\eta$ for limit ordinals $\xi$.
- If $g_\xi\in F_\xi\tilde A$, then $F_{\xi+1}=F_\xi$. Otherwise $F_{\xi+1}=\langle F_\xi,b_\xi\rangle$ with $b_\xi=g_\xi a$ and $a$ from Lemma 5 for $F=F_\xi$ and $g=g_\xi$.

By induction every element of $F_\xi$ other than $\pm1$ is hyperbolic, and $F_\xi$ has cardinality at most $\lvert\xi\rvert+\aleph_0<\mathfrak c$ for $\xi<\mathfrak c$. Lemma 5 applies at each step: the field $K_0$ generated by the coordinates of $F_\xi$ and $g_\xi$ has cardinality less than $\mathfrak c$, so its residue field $\mathfrak f_0$ also has, and since $\mathfrak f$ has cardinality $\mathfrak c$, its transcendence degree over $\mathfrak f_0$ is $\mathfrak c$.

Let $\tilde B=F_{\mathfrak c}$ and $B=\lbrace[p]:p\in\tilde B\rbrace$. Then $\tilde B\tilde A=S^3$, because $g_\xi\in F_{\xi+1}\tilde A$ for all $\xi$. Also $\tilde B\cap\tilde A=\lbrace\pm1\rbrace$, because hyperbolic elements are not in $\tilde A$. So $SO(3)=BA$ and $B\cap A=1$. The rotation $[i]\in A$ is not 1. And $B\ne1$, because $\tilde A\ne S^3$: the unit quaternion $\frac15+\frac{\sqrt{24}}5i$ has a coordinate of negative valuation. So the factorisation is nontrivial.

*$B$ is free.* Consider a step with a new generator $b=b_\xi$ and write $\bar F=F_\xi/\lbrace\pm1\rbrace$. We show that the group generated by $\bar F$ and $b$ modulo $\pm1$ is the free product of $\bar F$ and the infinite cyclic group $\langle b\rangle$. An element $\ne1$ of the free product is conjugate there to an element $\ne1$ of $\bar F$, to a power $b^n$ with $n\ne0$, or to a cyclically reduced word $b^{n_1}f_1\cdots b^{n_l}f_l$ with $n_i\ne0$ and $f_i\in\bar F$, $f_i\ne1$. In the first case its image in $S^3/\lbrace\pm1\rbrace$ is not 1. In the other two cases write the word letter by letter in the form (5), with $f_i=1$ inside a power of $b$. Then (6) holds, so the image is hyperbolic by Lemma 5 and not $\pm1$. This proves the claim. By transfinite induction $B$ is free on the generators $[b_\xi]$ that were added.

*The rank of $B$ is $\mathfrak c$.* It is enough to show that $B$ has cardinality $\mathfrak c$, and $B$ is in bijection with $S^3/\tilde A$. Fix $p\in S^3$ with $\mu(p)<0$. Then $\psi(\bar p)$ has rank one. Let $\ell\subset\mathfrak f^2$ be its image. For $u\in\tilde A$ the element $\bar p^\ast\bar u\bar p$ of $\mathbb H(\mathfrak f)$ is mapped by $\psi$ to $\operatorname{adj}(\psi(\bar p))\thinspace\psi(\bar u)\thinspace\psi(\bar p)$, and the kernel of the adjugate of a rank-one matrix is the image of this matrix. So $\bar p^\ast\bar u\bar p\ne0$ if $\psi(\bar u)\ell\ne\ell$. In this case $\mu(p^{-1}up)=2\mu(p)<0$ by (Q1), and $p^{-1}up\notin\tilde A$, that is $up\tilde A\ne p\tilde A$. Applied to $u^{-1}u'$ this shows that $up\tilde A\ne u'p\tilde A$ whenever $\psi(\bar u)\ell\ne\psi(\bar u')\ell$. By (Q5) and because $SL_2(\mathfrak f)$ is transitive on the lines of $\mathfrak f^2$, the lines $\psi(\bar u)\ell$, $u\in\tilde A$, are all $\mathfrak c$ lines of $\mathfrak f^2$. This proves Part 2.

**7.5 No factor is closed.** Let $SO(3)=B\cdot A$ be a nontrivial exact factorisation and suppose that $A$ is closed. $B$ acts simply transitively on the set $SO(3)/A$ of cosets. Since $B\ne1$, $A$ is a proper subgroup. A closed subgroup of $SO(3)$ other than $SO(3)$ is finite or conjugate to $SO(2)$ or to $O(2)$, the group of rotations that preserve an axis. If $A$ is finite, $B$ has finite index in $SO(3)$. By the argument with roots in the proof of Lemma 3, a compact connected Lie group has no proper subgroup of finite index, so $B=SO(3)$ and $A=1$, a contradiction. If $A$ is conjugate to $SO(2)$ or $O(2)$, then $SO(3)/A$ is the sphere $S^2$ or the projective plane of all axes. Every rotation fixes a point there, so $B=1$, a contradiction. Taking inverses gives $SO(3)=A\cdot B$, so $B$ is not closed either. This proves Part 3. $\square$

## 8. Proof of Theorem C

Identify $M$ with $S(H,a)$ and take $e=o$ as base point. Then $[x,o,z]=\sigma(x)z$. Choose $z_1,\dots,z_4\in S^3$ that form a basis of $\mathbb R^4$. The matrix $\sigma(x)$ is a fixed linear expression in the four vectors $\sigma(x)z_i$. So $\sigma:S^3\to SO(4)$ is $\nu$-measurable.

By Lusin's theorem there is a compact set $C\subseteq S^3$ with $\nu(C)>\frac12$ on which $\sigma$ is continuous. So $\sigma(C)$ is compact. Let $y\in S^3$. Since $\nu(\sigma(y)^{-1}C)=\nu(C)>\frac12$, the sets $C$ and $\sigma(y)^{-1}C$ have a common point $c_2$. Then $c_1:=\sigma(y)c_2\in C$, and $\sigma(c_1)=\sigma(y)\sigma(c_2)$, because both sides send $e$ to $c_1$. So $\sigma(y)=\sigma(c_1)\sigma(c_2)^{-1}$. Every element of $H$ is some $\sigma(y)$, hence

$$
H=\sigma(C)\thinspace\sigma(C)^{-1}
$$

is compact. By Theorem B, $H$ is $\mathrm{Sp}(1)_L$ or $\mathrm{Sp}(1)_R$, and (R) holds. If $M$ touches zero, $a=\frac12$, and Theorem B gives the isomorphism with the unit-quaternion model.

The topology given by $\kappa$ is the usual topology of $S^3$ by (3), and Borel maps are $\nu$-measurable. $\square$

The converse is immediate. If (R) holds, the maps $x\mapsto[x,o,z]$ preserve $\langle\cdot,\cdot\rangle$, so they are isometries of $S^3$ and in particular measurable.

**How much choice is needed.** By Theorem C the transfer in every rank-5 example without (R) contains nonmeasurable maps. The construction in Section 7 uses a transcendence basis of $\mathbb R$, an extension of a valuation and a well-ordering of $S^3$. Dependent choice alone does not give such an example, provided that the existence of an inaccessible cardinal is consistent with ZFC. R. M. Solovay constructed, from an inaccessible cardinal, a model of set theory with dependent choice in which every set of real numbers is Lebesgue measurable [So]. The arguments for Theorems A and C use compactness and separability but no well-ordering, and dependent choice suffices for them. So in that model every rank-5 structure of Theorem A is right invariant. This remark is not used in any proof.

## 9. Proof of Theorem D

**9.1 Rank 5.** An integral quaternion is an element of $\mathbb Z^4=\mathbb Z+\mathbb Zi+\mathbb Zj+\mathbb Zk$. It is *primitive* if its coordinates have no common prime divisor. Let $S_5=\lbrace1\pm2i,1\pm2j,1\pm2k\rbrace$. These six quaternions have norm 5, and $s\mapsto s^\ast$ permutes them. In this subsection $\psi$ is the map (4) modulo 5, from integral quaternions to $2\times2$ matrices over $\mathbb F_5$. It is multiplicative, $\det\psi(\alpha)=N(\alpha)$ modulo 5, and $\psi(\alpha)=0$ only if 5 divides $\alpha$.

*(a) Kernels.* The matrices of $1+2i$, $1-2i$, $1+2j$, $1-2j$, $1+2k$, $1-2k$ are

$$
\begin{pmatrix}0&0\\0&2\end{pmatrix},\quad
\begin{pmatrix}2&0\\0&0\end{pmatrix},\quad
\begin{pmatrix}1&2\\3&1\end{pmatrix},\quad
\begin{pmatrix}1&3\\2&1\end{pmatrix},\quad
\begin{pmatrix}1&4\\4&1\end{pmatrix},\quad
\begin{pmatrix}1&1\\1&1\end{pmatrix}.
$$

They have rank one, and their kernels are spanned by $(1,0)$, $(0,1)$, $(3,1)$, $(2,1)$, $(1,1)$, $(4,1)$. These are the six lines of $\mathbb F_5^2$, each once.

*(b) Descent.* Let $\alpha$ be primitive with $5\mid N(\alpha)$. Then exactly one $s\in S_5$ satisfies $\alpha=s\beta$ with integral $\beta$. This $\beta$ is primitive and $N(\beta)=N(\alpha)/5$. Indeed, $\alpha=s\beta$ with integral $\beta$ is equivalent to $s^\ast\alpha\equiv0$ modulo 5, because $ss^\ast=5$. This is equivalent to $\psi(s^\ast)\psi(\alpha)=0$. As $\psi(\alpha)$ has rank one, it means that the kernel of $\psi(s^\ast)$ is the image of $\psi(\alpha)$. By (a) this holds for exactly one $s$. A common divisor of the coordinates of $\beta$ divides $\alpha$.

*(c) Reduced words.* A *reduced word* is a product $\omega=s_1s_2\cdots s_n$, $n\ge0$, with $s_l\in S_5$ and $s_{l+1}\ne s_l^\ast$. Reduced words are primitive of norm $5^n$. Only the prime 5 can divide $\omega$, since the square of a common divisor divides $N(\omega)=5^n$. For $n\le1$ the claim is clear. Let $n\ge2$ and suppose that 5 divides $s_1\omega'$, where $\omega'=s_2\cdots s_n$ is primitive by induction. Then $\psi(\omega')$ has rank one, and its image is the kernel of $\psi(s_1)$. Also $s_2^\ast\omega'=5s_3\cdots s_n$, so its image is the kernel of $\psi(s_2^\ast)$. By (a) $s_1=s_2^\ast$, a contradiction.

*(d) Unique factorisation.* Every primitive $\alpha$ is $\omega\beta$ with a reduced word $\omega$ and a primitive $\beta$ with $5\nmid N(\beta)$. This follows by repeating (b). The word is reduced, because $s_{l+1}=s_l^\ast$ would make $\alpha$ divisible by 5. By (b) the first letter is determined by $\alpha$ as long as 5 divides the norm, so $\omega$ and $\beta$ are unique.

*(e) Integrality at 5.* For primitive $\alpha=w+xi+yj+zk$, the matrix of $[\alpha]$ has all entries in $\mathbb Z_{(5)}$ if and only if $5\nmid N(\alpha)$. The matrix is $\frac1{N(\alpha)}P$ with an integral matrix $P$ whose diagonal entries are $N(\alpha)-2(y^2+z^2)$, $N(\alpha)-2(x^2+z^2)$ and $N(\alpha)-2(x^2+y^2)$. If $5\mid N(\alpha)$ and the entries of $[\alpha]$ lie in $\mathbb Z_{(5)}$, then $P\equiv0$ modulo 5. So the sums $y^2+z^2$, $x^2+z^2$, $x^2+y^2$ are divisible by 5, hence $x,y,z$ are, and then also $w$, a contradiction. The other direction is clear.

*(f) The factorisation of $SO(3,\mathbb Q)$.* A rotation with rational entries is the identity or a product of two reflections in planes with rational normal vectors $n,n'$ (theorem of Cartan and Dieudonné over $\mathbb Q$). The reflection with normal $n$ is $-[n]$. So the rotation is $[nn']$, and every rational rotation is $[\alpha]$ with a primitive integral $\alpha$, which is unique up to sign. By (d) and (e), $SO(3,\mathbb Q)=\Lambda\cdot SO(3,\mathbb Z_{(5)})$, where $\Lambda$ is the group generated by the $[s]$, $s\in S_5$. The inverse of $[s]$ is $[s^\ast]$. A nonempty reduced word $\omega$ is primitive with $5\mid N(\omega)$, so $[\omega]$ is not in $SO(3,\mathbb Z_{(5)})$. So the factorisation is exact, and $\Lambda$ is free on $[1+2i],[1+2j],[1+2k]$.

*(g) The structure.* Every $m\in M$ is $\alpha/\lvert\alpha\rvert$ with a unique primitive integral $\alpha$. $M$ is a subgroup of $S^3$. Let $\hat\Lambda\subset M$ be the set of directions of reduced words and $\hat A\subset M$ the set of directions of primitive $\beta$ with $5\nmid N(\beta)$. Both are subgroups. For $\hat\Lambda$, a product of two reduced words is $5^l$ times a reduced word, because of $ss^\ast=5$, and the inverse of the direction of $\omega$ is the direction of $\omega^\ast$. For $\hat A$, a product of two such quaternions has norm prime to 5, and so has the primitive quaternion in its direction. By (d) every $m\in M$ is $br$ with $b\in\hat\Lambda$ and $r\in\hat A$. The factors are unique because $\hat\Lambda\cap\hat A=1$. Indeed, the primitive quaternion in a common direction is a reduced word of norm $5^n$, and $n=0$ because this norm is prime to 5. So the maps $x\mapsto bxr$ with $b\in\hat\Lambda$, $r\in\hat A$ form a group $H$ of isometries that acts simply transitively on $M$. Indeed, exactly one of them sends 1 to a given point of $M$. For $e=1$ we have $\sigma(m_1)m_2=b_1m_2r_1$. By 4.8 with $a=\frac12$, $M$ is a left comparison structure of feature rank 5 with the transfer in Theorem D.

*(h) Its properties.* It is noncommutative, since the maps $x\mapsto bx$, $b\in\hat\Lambda$, form a free group of rank 3 in $H$. It touches zero, since $\kappa(1,-1)=0$. $M$ is dense in $S^3$. So any two points of $M$ are joined by a chain in $M$ with small steps, and $M$ is chain connected. $M$ is countable, so it is not closed in $S^3$ and not reading complete. (R) fails: let

$$
x=\frac{1+2i}{\sqrt5}\in\hat\Lambda,\qquad y=i\in\hat A,\qquad w=j\in\hat A .
$$

Then $x\circ w=xj=\frac{j+2k}{\sqrt5}$ and $y\circ w=ji=-k$. So $\langle x\circ w,y\circ w\rangle=-\frac2{\sqrt5}$, while $\langle x,y\rangle=\frac2{\sqrt5}$. The right transfer $m\mapsto[m,1,w]=m\circ w$ changes the reading of $x$ and $y$ from $\frac12+\frac1{\sqrt5}$ to $\frac12-\frac1{\sqrt5}$.

**9.2 Rank 3.** Points of the circle are written as angles in $\mathbb R/2\pi\mathbb Z$. Let $H$ be the group of the maps $t\mapsto\varepsilon t+2\pi s$ with $\varepsilon=\pm1$ and $s\in\mathbb Q$. $M$ is the orbit of the angle 1, that is the set of all angles $\varepsilon+2\pi s$. $H$ is not abelian. It acts freely on $M$. A rotation by $2\pi s\notin2\pi\mathbb Z$ has no fixed point. If $t\mapsto-t+2\pi s$ fixes $\pm1+2\pi s'$, then $\pm2\in2\pi\mathbb Q$, which contradicts the irrationality of $\pi$. $M$ is dense in the circle and spans $\mathbb R^2$. By 4.8 with $a=\frac12$ it is a left comparison structure of feature rank 3 with $\kappa(t,t')=\cos^2\frac{t-t'}2$. It touches zero, because the opposite point $t+\pi$ of $t\in M$ is in $M$. It is chain connected, and as a countable dense subset it is not reading complete.

(R) fails. Take the angle $1$ as base point $e$, $y=-1$ and $w=1+\frac\pi2$. Then $\sigma(e)$ is the identity and $\sigma(y)$ is $t\mapsto-t$. The right transfer $x\mapsto[x,e,w]=\sigma(x)w$ sends $e$ to $w$ and $y$ to the angle $-w$. The reading changes from $\kappa(e,y)=\cos^21$ to $\kappa(w,-w)=\cos^2w=\sin^21$, and $\cos^21-\sin^21=\cos2\ne0$.

**9.3 Rank 4.** Let $H=SO(3,\mathbb Q)$, $v=(1,\sqrt2,\sqrt3)/\sqrt6$ and $M=Hv\subset S^2$. The axis of a rational rotation $R\ne1$ is the kernel of the rational matrix $R-1$, so it is spanned by a rational vector. $v$ is not proportional to a rational vector, so $H$ acts simply transitively on $M$. By (f) the rational rotations are the $[\alpha]$ with $\alpha\in\mathbb Q^4\setminus\lbrace0\rbrace$, so $H$ is dense in $SO(3)$ and $M$ is dense in $S^2$. By 4.8 with $a=\frac12$, $M$ is a left comparison structure of feature rank 4. It is noncommutative, chain connected and not reading complete, and $\inf\kappa=0$ by density.

(R) fails. Take $e=v$, $R=[1+2i]$ and $S=[1+2j]$. The right transfer $x\mapsto[x,v,Sv]=\sigma(x)Sv$ sends $v$ to $Sv$ and $Rv$ to $RSv$. A computation gives $\langle v,Rv\rangle=-\frac13$ and $\langle Sv,RSv\rangle=\frac{1-32\sqrt3}{125}$. $\square$

## 10. Proof of Theorem E

**The construction.** Let $K$ be $SO(3)$ or $SU(2)$ and let $W$ be an orthogonal representation of $K$ without nonzero fixed vectors. Let $w\in W$ be a unit vector whose stabiliser is trivial and whose orbit spans $W$. Then $K$ acts simply transitively on $Kw$, and this orbit spans $W$. Put $\Psi(g)=\langle w,gw\rangle$ and $m_0=\min_{g\in K}\Psi(g)$. The integral of $gw$ over $K$ is a fixed vector, hence 0. So the mean of $\Psi$ is 0, and since $\Psi(1)=1$, we have $-1\le m_0<0$. Put

$$
a=\frac{-m_0}{1-m_0}\in(0,\tfrac12],\qquad\kappa(x,y)=a+(1-a)\Psi(x^{-1}y),\qquad[x,y,z]=xy^{-1}z\qquad(x,y,z\in K).\tag{10}
$$

This is the structure of 4.8 for the orbit $Kw$, carried to $K$ by $g\mapsto gw$. The least value of $\kappa$ is $a+(1-a)m_0=0$, so $\kappa\ge0$ and the structure touches zero. Its feature rank is $1+\dim W$, because $0$ is the mean of the orbit. It is noncommutative. $K$ is compact and connected and $\kappa$ is continuous, so it is reading complete and chain connected by the arguments in Section 6. The function $\Psi$ is a polynomial in the entries of the representation matrices, so $\kappa$ is real-analytic.

**Right invariance.** The right transfers are the right translations, so (R) means $\Psi(h^{-1}gh)=\Psi(g)$ for all $g,h$. Suppose that this holds. Let $W=\bigoplus_\pi W_\pi$ be the decomposition into isotypic components and $w=\sum_\pi w_\pi$. Then $\Psi=\sum_\pi\Psi_\pi$ with $\Psi_\pi(g)=\langle w_\pi,gw_\pi\rangle$. The spaces of matrix coefficients of inequivalent irreducible representations are linearly independent, and each is invariant under $f\mapsto f(h^{-1}\cdot h)$. So each $\Psi_\pi$ is also invariant under conjugation.

Consider the component of the 3-dimensional representation $V_3=\mathbb R^3$. It is $V_3\otimes\mathbb R^m$, the space of real $3\times m$ matrices $U$ with the action $U\mapsto RU$. If $U$ is the component of $w$, then

$$
\Psi_{V_3}(R)=\operatorname{tr}(U^{\mathsf T}RU)=\operatorname{tr}(RX),\qquad X=UU^{\mathsf T}.
$$

Invariance under conjugation gives $\operatorname{tr}(R\thinspace SXS^{-1})=\operatorname{tr}(RX)$ for all $R,S\in SO(3)$. The matrices of $SO(3)$ span all $3\times3$ matrices: the diagonal ones among them span the diagonal matrices, and their products with the two cyclic permutation matrices span the matrices that vanish on the diagonal. So $SXS^{-1}=X$ for all $S\in SO(3)$, and $X$ is a multiple of the identity. This proves

(E1) if $UU^{\mathsf T}$ is not a multiple of the identity matrix, then (R) fails.

**The span.** The projection of $W$ onto $W_\pi$ is an average $\int_Kf(g)\thinspace g\thinspace dg$ with a continuous function $f$, so it maps the span of $Kw$ to itself. Hence

(E2) $\operatorname{span}Kw=\bigoplus_\pi\operatorname{span}Kw_\pi$.

For an irreducible $W_\pi$ the summand is $W_\pi$ as soon as $w_\pi\ne0$. For $W_\pi=V_3\otimes\mathbb R^m$ it is the set of all matrices $ZU$ with a $3\times3$ matrix $Z$. This is everything if the $m$ columns of $U$ are linearly independent.

**The examples.** Let $V_n$ be the $n$-dimensional real irreducible representation from (F4). For $n$ odd it is a representation of $SO(3)$. $V_4=\mathbb H$ with left multiplication is a representation of $SU(2)$ in which every nonzero vector has a trivial stabiliser. Below, $w$ is given up to a positive factor, $e_1,e_2,e_3$ is the standard basis of $\mathbb R^3$, and $X\ne0$ is any vector of the last summand unless something else is said.

| $\dim W$ | $K$ | $W$ | $w$ | why the stabiliser is trivial |
| --- | --- | --- | --- | --- |
| 6 | $SO(3)$ | $V_3\otimes\mathbb R^2$ | $U=(e_1\ e_2)$ | a rotation that fixes $e_1$ and $e_2$ is 1 |
| 7 | $SU(2)$ | $V_3\oplus V_4$ | $(e_1,1)$ | $V_4$ |
| 8 | $SO(3)$ | $V_3\oplus V_5$ | $(u,X)$, $X$ with three different eigenvalues, $u$ not an eigenvector of $X$ | see below |
| 9 | $SO(3)$ | $V_3\otimes\mathbb R^3$ | $U=\operatorname{diag}(1,1,2)$ | as for 6 |
| 10 | $SU(2)$ | $V_3\otimes\mathbb R^2\oplus V_4$ | $((e_1\ e_2),1)$ | $V_4$ |
| $n\ge11$ odd | $SO(3)$ | $V_3\otimes\mathbb R^2\oplus V_{n-6}$ | $((e_1\ e_2),X)$ | as for 6 |
| $n\ge12$ even | $SU(2)$ | $V_3\oplus V_4\oplus V_{n-7}$ | $(e_1,1,X)$ | $V_4$ |

For $\dim W=8$ the stabiliser of $X$ consists of 1 and the three half-turns about the eigenvectors of $X$. A half-turn fixes only the multiples of its axis, so none of the three fixes $u$. In the last two rows $n-6$ and $n-7$ are odd and at least 5, so the summands are pairwise inequivalent. In all rows $W$ has no fixed vector, and (E2) shows that the orbit of $w$ spans $W$. The matrix $UU^{\mathsf T}$ of the $V_3$-component has rank 1 or 2 or is a multiple of $\operatorname{diag}(1,1,4)$. By (E1), (R) fails. The feature ranks $1+\dim W$ are all numbers $r\ge7$. $\square$

**The first two examples in closed form.** For $\dim W=6$ we have $\Psi(R)=\frac12(R_{11}+R_{22})$. The minimum is $m_0=-1$, attained only at $\operatorname{diag}(-1,-1,1)$. So $a=\frac12$, and (10) is formula (2), a reading with exactly one zero partner for every point.

For $\dim W=7$ and $w=\frac1{\sqrt2}(e_1,1)$ let $g\in S^3$ have the coordinates $g_0,\dots,g_3$. Then

$$
\Psi(g)=\tfrac12\bigl(g_0^2+g_1^2-g_2^2-g_3^2\bigr)+\tfrac12g_0\ge\tfrac12(2g_0^2-1+g_0)=\bigl(g_0+\tfrac14\bigr)^2-\tfrac9{16}.
$$

Equality on the left holds for $g_1=0$. So $m_0=-\frac9{16}$ and $a=\frac9{25}$.

## 11. What is not decided

- *All simply transitive groups.* Theorem B reduces the structures of rank 5 to the subgroups of $SO(4)$ that act simply transitively on $S^3$. Theorem B′ gives those of the product form $\lbrace([p],[q])\rbrace=B\times A$. The note does not describe all of them.
- *Graphs.* Section 39.1 asks whether a group $\lbrace x\mapsto f(q)xq^{-1}:q\in Q\rbrace$ with a dense subgroup $Q\le SO(3)$ and a homomorphism $f$ of $Q$ onto $SO(3)$ can act simply transitively on $SO(3)$. The groups in Theorem B′ are not of this form, since the elements $(b,1)$ with $b\in B$ do not lie on a graph. The special question stays open. The question about right invariance no longer depends on it.
- *Further structures of rank at least 7.* Theorem E gives examples and no classification.

## 12. Relation to machine-checked results

The library [trureturing](https://github.com/the-omega-institute/trureturing/tree/5529badad6e3d832099e228b824b3e9f517ae448) contains Lean proofs of the corresponding statements for structures with both invariances.

- The group in 4.1: [`tri_eq_mul_inv_mul`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonGroup.lean#L83) and [`noncommutative_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonGroup.lean#L100).
- The linear isometry in 4.2, for any bijection that preserves a Gram matrix: [`existsUnique_linearIsometryEquiv_of_gram_preserving`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/GramIsometryExtension.lean#L81).
- With both invariances the feature rank of a noncommutative, chain connected structure is at least 5, also without completeness: [`five_le_of_hasFeatureRank`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonRankFive.lean#L576). The examples of rank 3 and 4 in Theorem D show that this bound needs (R).
- With both invariances the structure of rank 5 that is noncommutative, chain connected, reading complete and touching zero is the unit-quaternion model: [`exists_unitQuaternion_equiv`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonIsomorphism.lean#L111).
- The right invariant structure of rank 10 on $SO(3)$ that is mentioned in Section 3: [`projectiveModel_featureRank_ten`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/ProjectiveQuaternionModel.lean#L340).

Theorems A, B, B′, C, D and E concern structures with the left invariance only. They rest on the written proofs above, which no proof assistant has checked.

## 13. Literature and what is new

*Standard results that are used without proof.*

- [BtD] T. Bröcker, T. tom Dieck, *Representations of Compact Lie Groups*, Graduate Texts in Mathematics 98, Springer 1985, [doi:10.1007/978-3-662-12918-0](https://doi.org/10.1007/978-3-662-12918-0): the facts (F1) to (F5), the linear independence of matrix coefficients and the projections onto isotypic components.
- [EP] A. J. Engler, A. Prestel, *Valued Fields*, Springer 2005, [doi:10.1007/3-540-30035-X](https://doi.org/10.1007/3-540-30035-X): the Gauss extension of a valuation to rational functions and Chevalley's extension theorem.
- The theorems of Carathéodory (convex hulls), Lusin (measurable functions) and Cartan–Dieudonné (products of reflections).

*Classical relatives.*

- Transfers with law (I) are heaps: H. Prüfer, *Theorie der Abelschen Gruppen I*, Math. Z. 20 (1924), 165–187, [doi:10.1007/BF01188079](https://doi.org/10.1007/BF01188079); R. Baer, *Zur Einführung des Scharbegriffs*, J. reine angew. Math. 160 (1929), 199–207, [doi:10.1515/crll.1929.160.199](https://doi.org/10.1515/crll.1929.160.199).
- The factorisation of integral quaternions by those of norm $p$ and the free group they generate are classical. For the quaternions of norm $p\equiv1$ modulo 4 see A. Lubotzky, R. Phillips, P. Sarnak, *Ramanujan graphs*, Combinatorica 8 (1988), 261–277, [doi:10.1007/BF02126799](https://doi.org/10.1007/BF02126799), and G. Davidoff, P. Sarnak, A. Valette, *Elementary Number Theory, Group Theory and Ramanujan Graphs*, Cambridge University Press 2003, [doi:10.1017/CBO9780511615825](https://doi.org/10.1017/CBO9780511615825). Section 9.1 proves the case $p=5$ directly. The use of the resulting factorisation of $SO(3,\mathbb Q)$ for a comparison structure is new here.
- Free groups of rotations of infinite rank: J. de Groot, T. Dekker, *Free subgroups of the orthogonal group*, Compositio Math. 12 (1954–1956), 134–136, [numdam](https://www.numdam.org/item/CM_1954-1956__12__134_0/). In Theorem B′ the free group must in addition meet every coset of $SO(3,\mathcal O)$ in exactly one point.
- The step $H=\sigma(C)\sigma(C)^{-1}$ in Section 8 follows the argument of H. Steinhaus, *Sur les distances des points dans les ensembles de mesure positive*, Fund. Math. 1 (1920), 93–104, which is also behind the theorem that measurable homomorphisms between locally compact groups with a countable base are continuous.
- M. K. Kinyon, *Global left loop structures on spheres*, Comment. Math. Univ. Carolin. 41 (2000), 325–346, [arXiv:math/9910111](https://arxiv.org/abs/math/9910111): a product on the unit sphere of every real Hilbert space with isometric left translations. In dimension at least 3 some right translations are not injective, so the product is not a group operation, and the transfer built from it does not satisfy (I).
- [So] R. M. Solovay, *A model of set-theory in which every set of reals is Lebesgue measurable*, Ann. of Math. 92 (1970), 1–56, [doi:10.2307/1970696](https://doi.org/10.2307/1970696).
- The reading (2) appears in Section 6 of the note [Groups with exactly one zero partner](unique-zero-partner-groups.md) as an example of a reading on $SO(3)$ that is only left invariant. The ranks of the right invariant structures are determined in [Ranks of ternary comparison](ternary-comparison-rank-spectrum.md).

*New relative to the book, the library and those notes.* The determination of rank and space from the left invariance alone (Theorem A), the criterion in Theorem B, the exact factorisation $SO(3)=B\cdot SO(3,\mathcal O)$ with a free factor and the resulting negative answer to the question of Section 39.1 (Theorem B′), the positive answer for measurable transfers (Theorem C), and the examples in Theorems D and E. The ingredients of A, B, C and E are standard parts of the theory of compact Lie groups. No source was found that states Theorem A, B′ or C. The search was short, and no claim of priority is made.

## 14. Finite checks

The program [one-sided-transfer-invariance-and-exact-factorisations.py](one-sided-transfer-invariance-and-exact-factorisations.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/one-sided-transfer-invariance-and-exact-factorisations.py
```

It prints one line per check and ends with `68 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about four seconds of processor time. The label of a check begins with the theorem or section it belongs to. The labels D3 and D4 stand for the examples of rank 3 and 4 in Sections 9.2 and 9.3.

All arithmetic is exact: integers, fractions, residues modulo 5, polynomials with rational coefficients and the field $\mathbb Q(\sqrt2,\sqrt3)$. The sign of $\cos2$ is decided by a rational partial sum of its series with a bound for the remainder. Sample points come from a generator with a fixed seed.

| Statement | Range checked |
| --- | --- |
| Theorem A, the subalgebras in the cases $d=4$ and $d=5$ | the eigenvalues of $\operatorname{ad}(\cdot)^2$ on all basis elements; the dimensions generated by $\mathfrak t$ and further elements in $\mathfrak{so}(4)$ and $\mathfrak{so}(5)$, among them four elements of $Q\wedge P_2$ |
| Theorem B, feature rank 5 | the Gram matrix on $1,-1,i,j,k$ for $a=\frac12$ (determinant $\frac18$) and $a=\frac34$ (rank 5) |
| 7.2, the map $\psi$ | products of basis elements; determinant, trace, adjugate and injectivity on all 625 elements of $\mathbb H(\mathbb F_5)$ |
| 7.3, the rule (9) | 1500 random products over $\mathbb Q$ with the 5-adic valuation: equality in the 1117 cases in which (8) is not 0, and a larger valuation in the 383 others |
| Lemma 5 | one instance: $F$ generated by $-1$ and $\frac{3+4i}5$, $g=\frac{3+4j}5$, and $a$ with three free variables over $\mathbb Q$ with the Gauss valuation; 111 words with up to three syllables and four powers of $b$ |
| 7.4, the cosets | the statement on $\bar p^\ast\bar u\bar p$ for $p=1+2i$ and all primitive $u$ with coordinates between $-4$ and $4$ and norm prime to 5 |
| 9.1, (a) to (f) | (a) completely; (b) and (d) for all primitive quaternions with coordinates between $-7$ and $7$, 11040 of them with norm divisible by 5; (c) for all 4686 reduced words of length 1 to 5; (e) for coordinates between $-5$ and $5$; (f) for 300 products of two reflections |
| 9.1, the structure of rank 5 | associativity on 1500 triples, unit and inverses on 500 points, (I) on 300 quintuples, (L) on 1000 quadruples, recovery of $b$ and $r$ from $br$ on 238 pairs; the example against (R), and 84 of 200 random quadruples that violate (R) |
| 9.2 | the action on 500 samples, the example against (R), $\cos2<0$, the feature determinant |
| 9.3 | the two inner products of the example against (R), and four linearly independent features |
| Theorem E, ranks 7 and 8 | rank, (L), the example against (R) and the least value of $\kappa$ on rational rotations and quaternions |
| Theorem E, every $r$ with $7\le r\le17$ | the features of $r+3$ sample points span a space of dimension $r$, with $V_5,V_7,V_9$ realised by harmonic polynomials, and a pair of group elements shows that $\Psi$ is not invariant under conjugation |

The sampled feature ranks are lower bounds that agree with the upper bounds from the explicit features. The checks do not touch the general statements. In particular, no computation concerns the exact factorisation of $SO(3)$ over the real numbers in Theorem B′, which is not constructive, the classification in Theorem A, or Theorem C. These rest on the proofs above.
