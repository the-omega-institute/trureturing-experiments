# Folds of the rational three-sphere that survive a change of centre

The points of the unit three-sphere with rational coordinates are the rational quaternions of norm 1. Multiplying all of them on the left by a fixed one moves any chosen point to $(1,0,0,0)$, so every point can serve as the centre. Now glue the points together in classes of $k$ points each. Which gluings look the same from every centre? They exist exactly for $k=2,3,4,6,8,24$, and their classes are the cosets of a finite group of rational unit quaternions. For $k=2$ the only one glues each point $p$ to its antipode $-p$. A second requirement comes from the inversion $\mathbf u\mapsto\mathbf u/\lvert\mathbf u\rvert^2$ of rational space, which exchanges far and near. Among the gluings just listed, the antipodal one is the only one on which this inversion acts, and it does not glue $\mathbf u$ to $\mathbf u/\lvert\mathbf u\rvert^2$, but to $-\mathbf u/\lvert\mathbf u\rvert^2$. The gluing that does identify $\mathbf u$ with $\mathbf u/\lvert\mathbf u\rvert^2$ is a reflection fold. Its geometry has a centre: every distance-preserving map of the folded space fixes one point. So the two requirements, no privileged centre and far glued to near, cannot both hold for a gluing with finite classes.

## 1. The question

[Section 39.15.1](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch39-s45-orthogonal-klein-self-similar-spacetime-geometry-oksg.md#sec-ch39-45-1) of *Geometric Intuition for Quantum Computing* folds rational three-space into a rational three-sphere. Its Axiom 1.2 and formula (39.15.2) use the map

$$
\Phi(\mathbf u)=\Bigl(\frac{1-\lvert\mathbf u\rvert^2}{1+\lvert\mathbf u\rvert^2},\ \frac{2\mathbf u}{1+\lvert\mathbf u\rvert^2}\Bigr)\in S^3(\mathbb Q),\qquad \mathbf u\in\mathbb Q^3,
$$

the reflection $\mathcal J(w,\mathbf x)=(-w,\mathbf x)$ and the quotient $\mathfrak M_{\mathcal K}=S^3(\mathbb Q)/\langle\mathcal J\rangle$. The section makes two demands.

- **Far is near.** The inverse $\mathbf u^\ast=\mathbf u/\lvert\mathbf u\rvert^2$ satisfies $\Phi(\mathbf u^\ast)=\mathcal J(\Phi(\mathbf u))$. So $\mathbf u=(2,3,6)$, of squared length $49$, and $\mathbf u^\ast=(\frac2{49},\frac3{49},\frac6{49})$ are one point of $\mathfrak M_{\mathcal K}$. Section 39.16.3 uses the same pair as its infrared and ultraviolet point.
- **No privileged centre.** Every observer $a$ moves itself to the focus $[1:0:0:0]$ by the recentring $p\mapsto\bar a\cdot p$. This rule also appears in [Section 39.14.1](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch39-s44-indra-taiji-klein64-monad-complete-geometric-picture.md), Organ 0.

The section already observes that the two do not fit together on $\mathfrak M_{\mathcal K}$. The recentring by $a$ acts on the unfolded sphere and passes to $\mathfrak M_{\mathcal K}$ only for $a=\pm1$. The only two-to-one fold compatible with all recentrings is the antipodal one, $p\sim-p$. This leaves three questions.

1. Which folds with larger classes are compatible with all recentrings?
2. On which of them does the inversion $\mathbf u\mapsto\mathbf u^\ast$ still act, and what does it do there?
3. How privileged is the focus of $\mathfrak M_{\mathcal K}$? Is it a matter of coordinates, or can it be recognised from distances alone?

## 2. Definitions

**Quaternions.** $\mathbb H_{\mathbb Q}$ is the algebra of quaternions with rational coordinates. We write $p=(w,\mathbf x)=w+x_1i+x_2j+x_3k$ with $w\in\mathbb Q$ and $\mathbf x\in\mathbb Q^3$, and

$$
(w,\mathbf x)(w',\mathbf x')=(ww'-\mathbf x\cdot\mathbf x',\ w\mathbf x'+w'\mathbf x+\mathbf x\times\mathbf x'). \tag{2.1}
$$

$\operatorname{Re}p=w$ is the real part, $\bar p=(w,-\mathbf x)$ the conjugate, $p\cdot q=ww'+\mathbf x\cdot\mathbf x'$, and $\lvert p\rvert^2=p\bar p=p\cdot p$. Conjugation reverses products, so $\lvert pq\rvert=\lvert p\rvert\lvert q\rvert$. *Pure* means $w=0$, *real* means $\mathbf x=0$. A pure quaternion is identified with the vector $\mathbf x$, and $\mathbf e_1,\mathbf e_2,\mathbf e_3$ are $i,j,k$. The real quaternion $(1,\mathbf0)$ is written $1$. $\mathbb H_{\mathbb Q}^\times$ is the group of nonzero quaternions.

**The rational three-sphere.** $S=\lbrace p\in\mathbb H_{\mathbb Q}:\lvert p\rvert=1\rbrace$. It is a group with $p^{-1}=\bar p$. Its metric is $d(p,q)=\frac12\lvert p-q\rvert$, so $d(p,q)^2=\frac12(1-p\cdot q)$. This is the book's normalisation (Lemma 1(iv)).

**Recentring and reflection.** For $a\in S$ put $R_a(p)=\bar ap$. The reflection is $\mathcal J(w,\mathbf x)=(-w,\mathbf x)$, that is, $\mathcal J(p)=-\bar p$. $\Phi$ and $\mathbf u^\ast$ are as in Section 1; $\mathbf u^\ast$ is defined for $\mathbf u\ne\mathbf0$.

**Folds.** A *fold* is an equivalence relation $\sim$ on $S$. It has *degree* $k$ if every class has exactly $k$ elements. It is *compatible with recentring* if $p\sim q$ implies $R_ap\sim R_aq$ for all $a\in S$. For a subgroup $H\le S$, the *coset fold* $S/H$ has the left cosets $pH$ as classes, and $p\sim_Hq$ means $p^{-1}q\in H$. The *reflection fold* $\mathfrak M_{\mathcal K}$ has the classes $\lbrace p,\mathcal J(p)\rbrace$.

A map $f$ of $S$ *induces a map* of a fold, or *acts on* it, if $p\sim q$ implies $f(p)\sim f(q)$.

**Orbit metrics.** The classes of $S/H$, $H$ finite, and of $\mathfrak M_{\mathcal K}$ are the orbits of a finite group of isometries of $S$: the right multiplications by elements of $H$, and $\lbrace1,\mathcal J\rbrace$. For such a group $\Gamma$ the least distance between two orbits, $\bar d([p],[q])=\min_{\gamma\in\Gamma}d(p,\gamma q)$, is a metric on the set of orbits. It is symmetric because $d(p,\gamma q)=d(\gamma^{-1}p,q)$, it is positive for different orbits because the minimum is attained, and the triangle inequality follows from $d(p,\gamma\delta r)\le d(p,\gamma q)+d(\gamma q,\gamma\delta r)$.

**Seven groups.** Put $\omega=\frac12(-1+i+j+k)$ and

$$
G_1=\lbrace1\rbrace,\quad G_2=\lbrace\pm1\rbrace,\quad G_3=\langle\omega\rangle,\quad G_4=\langle i\rangle,\quad G_6=\langle-\omega\rangle,\quad G_8=\lbrace\pm1,\pm i,\pm j,\pm k\rbrace,
$$

$$
G_{24}=G_8\cup\lbrace\tfrac12(\pm1\pm i\pm j\pm k)\rbrace .
$$

The index is the order. $G_8$ is the quaternion group and $G_{24}$ consists of the 24 *Hurwitz units*. It is the binary tetrahedral group $2T$.

**Rational rotations.** $SO(3,\mathbb Q)$ and $O(3,\mathbb Q)$ are the groups of rational orthogonal $3\times3$ matrices, with determinant $1$ and with any determinant. For $R\in SO(3,\mathbb Q)$ put $\sigma_R(w,\mathbf x)=(w,R\mathbf x)$.

## 3. Results

**Theorem 1 (compatible folds are coset folds).** A fold is compatible with recentring if and only if it is $S/H$ for a subgroup $H\le S$. Then $H$ is the class of $1$, and all classes have the same size. So the compatible folds of finite degree $k$ correspond exactly to the subgroups of order $k$.

**Theorem 2 (the seven types).** Every finite subgroup of $S$ is $\sigma_R(G_m)$ for some $R\in SO(3,\mathbb Q)$ and exactly one $m\in\lbrace1,2,3,4,6,8,24\rbrace$. Equivalently, it is $\gamma G_m\gamma^{-1}$ for some nonzero rational quaternion $\gamma$. Hence:

1. Compatible folds of finite degree $k\ge2$ exist exactly for $k\in\lbrace2,3,4,6,8,24\rbrace$.
2. For $k=2$ there is one, the antipodal fold $p\sim-p$. For each $k\in\lbrace3,4,6,8,24\rbrace$ there are infinitely many.
3. $S$ has no subgroup of order $12$. The reason is arithmetic: such a group would yield a rational unit vector $\mathbf u$ orthogonal to a rational vector $\mathbf v$ with $\lvert\mathbf v\rvert^2=\frac34$, and then $7=\lvert\mathbf u+2\mathbf v+2\thinspace \mathbf u\times\mathbf v\rvert^2$ would be a sum of three rational squares.

The quaternion $\gamma$ in Theorem 2 cannot always be chosen in $S$. Two coset folds $S/H$ and $S/H'$ are *equivalent* if some bijection between them commutes with all recentrings. This holds if and only if $H'=pHp^{-1}$ for some $p\in S$ (Section 7). The next theorem counts the equivalence classes.

**Theorem 3 (coset folds up to equivalence).** Let $m\in\lbrace3,4,6,8,24\rbrace$. In the multiplicative group $\mathbb Q_{>0}$ consider the subgroups

$$
N_4=\lbrace a^2+b^2\rbrace,\qquad N_3=N_6=\lbrace2^\varepsilon(a^2+3b^2)\rbrace,\qquad N_8=N_{24}=\lbrace2^\varepsilon a^2\rbrace
$$

with $a,b\in\mathbb Q$ not both zero, $a\ne0$ in the last case, and $\varepsilon\in\lbrace0,1\rbrace$. Sending $\gamma G_m\gamma^{-1}$ to the class of $\lvert\gamma\rvert^2$ is a bijection from the $S$-conjugacy classes of subgroups of order $m$ onto the group $\mathbb Q_{>0}/N_m$, which is infinite. For $m=4$ and a rational unit vector $\mathbf u\ne\pm\mathbf e_1$, the groups $\langle\mathbf u\rangle$ and $\langle i\rangle$ are conjugate in $S$ if and only if $1+u_1$ is a sum of two rational squares.

For example $\langle i\rangle$ and $\langle(-\frac13,\frac23,\frac23)\rangle$ are not conjugate in $S$, because $\frac23=\frac69$ and $6$ is not a sum of two rational squares. A rational rotation carries one to the other.

**Theorem 4 (where the inversion acts).**

1. For any subgroup $H\le S$, the reflection $\mathcal J$ induces a map of $S/H$ if and only if $H$ is normal in $S$.
2. For finite $H$ this holds if and only if $H\subseteq\lbrace\pm1\rbrace$. The same is true for the inversion on $\mathbb Q^3\setminus\lbrace\mathbf0\rbrace$ alone: for finite $H$, the implication "if $\Phi(\mathbf u)\sim_H\Phi(\mathbf v)$, then $\Phi(\mathbf u^\ast)\sim_H\Phi(\mathbf v^\ast)$" holds for all nonzero $\mathbf u,\mathbf v$ if and only if $H\subseteq\lbrace\pm1\rbrace$.
3. So $S/\lbrace\pm1\rbrace$ is the only compatible fold of finite degree at least $2$ on which the inversion acts. There $\mathcal J$ induces an isometry of order $2$. For $\mathbf u\ne\mathbf0$ the class of $\Phi(\mathbf u)$ is $\lbrace\Phi(\mathbf u),\Phi(-\mathbf u^\ast)\rbrace$, and $\Phi(\mathbf u)\sim\Phi(\mathbf u^\ast)$ if and only if $\lvert\mathbf u\rvert=1$. In particular $(2,3,6)$ is glued to $-\frac1{49}(2,3,6)$ and not to $\frac1{49}(2,3,6)$.

**Proposition 1 (finiteness is needed).** Let $N$ be the set of all $p\in S$ whose reduced common denominator is odd. $N$ is a normal subgroup of $S$ of index $3$ with cosets $N,\omega N,\omega^2N$. The fold $S/N$ is compatible with recentring, and $\mathcal J$ acts on its three infinite classes: it fixes $N$ and exchanges the other two.

**Theorem 5 (how often a compatible fold glues $\mathbf u$ to $\mathbf u^\ast$).** Let $H\le S$ be finite, $\mathbf u\ne\mathbf0$ and $\lvert\mathbf u\rvert\ne1$. Then $\Phi(\mathbf u)\sim_H\Phi(\mathbf u^\ast)$ if and only if $\mathbf u=\frac23\mathbf z$ or $\mathbf u=2\mathbf z$ for an element $(\frac12,\mathbf z)$ of order $6$ of $H$. The number of such $\mathbf u$ is twice the number of elements of order $6$ in $H$:

| Type of $H$ | $G_1$ | $G_2$ | $G_3$ | $G_4$ | $G_6$ | $G_8$ | $G_{24}$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Number of $\mathbf u$ | 0 | 0 | 0 | 0 | 4 | 0 | 16 |

**Corollary 1.** No compatible fold of finite degree glues $\Phi(\mathbf u)$ to $\Phi(\mathbf u^\ast)$ for all $\mathbf u\ne\mathbf0$. Off the unit sphere $\lvert\mathbf u\rvert=1$, where $\mathbf u^\ast=\mathbf u$, it does so for at most $16$ vectors.

**Theorem 6 (the reflection fold has a centre).** Let $\mathfrak M_{\mathcal K}$ carry its orbit metric $\bar d$.

1. $\bar d([p],[q])^2=\frac12(1-\mathbf x_p\cdot\mathbf x_q-\lvert w_pw_q\rvert)$, and $[(w,\mathbf x)]\mapsto(\lvert w\rvert,\mathbf x)$ is an isometry of $\mathfrak M_{\mathcal K}$ onto the closed hemisphere $S_+=\lbrace(w,\mathbf x)\in S:w\ge0\rbrace$ with the metric $d$.
2. The distance-preserving maps $\mathfrak M_{\mathcal K}\to\mathfrak M_{\mathcal K}$ are exactly the maps $[(w,\mathbf x)]\mapsto[(w,A\mathbf x)]$ with $A\in O(3,\mathbb Q)$. They are all bijective and fix the focus $[1]$. The isometry group is isomorphic to $O(3,\mathbb Q)$.
3. The focus is the only point of least eccentricity: the supremum of $\bar d([p],\cdot)$ is $\frac1{\sqrt2}$ for $[p]=[1]$ and larger for every other point.

**Corollary 2.** For finite $H$ the recentrings act on $S/H$ as isometries, transitively. So $\mathfrak M_{\mathcal K}$ is not isometric to any $S/H$ with $H$ finite. The recentring $R_a$ acts on $\mathfrak M_{\mathcal K}$ if and only if $a=\pm1$, and $R_{-1}$ induces $[(w,\mathbf x)]\mapsto[(w,-\mathbf x)]$.

The relation of these statements to known results is described in Section 13. Theorem 2 in particular is known.

## 4. Tools

**Lemma 1 (the map $\Phi$).**

- (i) $\Phi$ is a bijection from $\mathbb Q^3$ onto $S\setminus\lbrace-1\rbrace$ with inverse $(w,\mathbf x)\mapsto\mathbf x/(1+w)$.
- (ii) $\Phi(\mathbf u)$ is pure if and only if $\lvert\mathbf u\rvert=1$, and real if and only if $\mathbf u=\mathbf0$.
- (iii) For $\mathbf u\ne\mathbf0$: $\Phi(\mathbf u^\ast)=\mathcal J(\Phi(\mathbf u))$ and $\Phi(-\mathbf u^\ast)=-\Phi(\mathbf u)$.
- (iv) $\dfrac{\lvert\mathbf u-\mathbf v\rvert^2}{(1+\lvert\mathbf u\rvert^2)(1+\lvert\mathbf v\rvert^2)}=d(\Phi(\mathbf u),\Phi(\mathbf v))^2$. The left side is the quantity $d_{\mathbb F}^2$ of the book.

*Proof.* Put $a=\lvert\mathbf u\rvert^2$. Then $\lvert\Phi(\mathbf u)\rvert^2=\frac{(1-a)^2+4a}{(1+a)^2}=1$, and the real part $\frac{1-a}{1+a}$ is not $-1$. The vector part divided by $1+\frac{1-a}{1+a}=\frac2{1+a}$ is $\mathbf u$. Conversely let $p=(w,\mathbf x)\in S$ with $w\ne-1$ and $\mathbf u=\mathbf x/(1+w)$. Then $\lvert\mathbf u\rvert^2=\frac{1-w^2}{(1+w)^2}=\frac{1-w}{1+w}$, which gives $\frac{1-\lvert\mathbf u\rvert^2}{1+\lvert\mathbf u\rvert^2}=w$ and $\frac{2\mathbf u}{1+\lvert\mathbf u\rvert^2}=\mathbf x$. This proves (i), and (ii) can be read off. For (iii), $\lvert\mathbf u^\ast\rvert^2=\frac1a$, so $\Phi(\mathbf u^\ast)=\bigl(\frac{a-1}{a+1},\frac{2\mathbf u}{a+1}\bigr)$. Replacing $\mathbf u^\ast$ by $-\mathbf u^\ast$ changes the sign of the vector part. For (iv) put $b=\lvert\mathbf v\rvert^2$. Then

$$
1-\Phi(\mathbf u)\cdot\Phi(\mathbf v)=\frac{(1+a)(1+b)-(1-a)(1-b)-4\,\mathbf u\cdot\mathbf v}{(1+a)(1+b)}=\frac{2\lvert\mathbf u-\mathbf v\rvert^2}{(1+a)(1+b)} .\qquad\square
$$

So through $\Phi$ the inversion $\mathbf u\mapsto\mathbf u^\ast$ on $\mathbb Q^3\setminus\lbrace\mathbf0\rbrace$ is $\mathcal J$ on $S\setminus\lbrace\pm1\rbrace$. The reflection $\mathcal J$ exchanges $1=\Phi(\mathbf0)$ and $-1$, which stands for the point at infinity.

**Lemma 2 (conjugation and rational rotations).**

- (i) Let $q=(w,\mathbf y)\ne0$ and let $\mathbf x$ be pure. Then $q(s,\mathbf x)q^{-1}=(s,q\mathbf xq^{-1})$ for $s\in\mathbb Q$, and $q\mathbf xq^{-1}$ is the pure quaternion

  $$
  q\mathbf xq^{-1}=\frac{(w^2-\lvert\mathbf y\rvert^2)\mathbf x+2w\,\mathbf y\times\mathbf x+2(\mathbf y\cdot\mathbf x)\mathbf y}{\lvert q\rvert^2} .
  $$

  In particular $\mathbf d\mathbf x\mathbf d^{-1}=\frac{2\thinspace \mathbf d\cdot\mathbf x}{\mathbf d\cdot\mathbf d}\mathbf d-\mathbf x$ for a pure $\mathbf d\ne\mathbf0$. This is $-\mathbf x$ if $\mathbf x\perp\mathbf d$.

- (ii) For $R\in SO(3,\mathbb Q)$ the map $\sigma_R$ is a ring automorphism of $\mathbb H_{\mathbb Q}$. It preserves $p\cdot q$, commutes with $\mathcal J$ and with $p\mapsto-p$, and $\sigma_R(\Phi(\mathbf u))=\Phi(R\mathbf u)$.
- (iii) If $\mathbf v,\mathbf v'\in\mathbb Q^3$ and $\lvert\mathbf v\rvert=\lvert\mathbf v'\rvert\ne0$, some $R\in SO(3,\mathbb Q)$ has $R\mathbf v=\mathbf v'$.
- (iv) The maps $\sigma_R$, $R\in SO(3,\mathbb Q)$, are exactly the maps $p\mapsto\gamma p\gamma^{-1}$, $\gamma\in\mathbb H_{\mathbb Q}^\times$.

*Proof.* (i) Real quaternions commute with everything, so the first claim follows from the second. By (2.1), $q\mathbf x=(-\mathbf y\cdot\mathbf x,\ w\mathbf x+\mathbf y\times\mathbf x)$. Multiply on the right by $\bar q=(w,-\mathbf y)$. The real part is $-w\thinspace \mathbf y\cdot\mathbf x+(w\mathbf x+\mathbf y\times\mathbf x)\cdot\mathbf y=0$. The vector part is $(\mathbf y\cdot\mathbf x)\mathbf y+w^2\mathbf x+2w\thinspace \mathbf y\times\mathbf x-(\mathbf y\times\mathbf x)\times\mathbf y$, and $(\mathbf y\times\mathbf x)\times\mathbf y=\lvert\mathbf y\rvert^2\mathbf x-(\mathbf y\cdot\mathbf x)\mathbf y$. Divide by $\lvert q\rvert^2$.

(ii) A rotation preserves dot products, and with determinant $1$ also cross products. So $\sigma_R$ respects (2.1). The other claims follow from the formulas.

(iii) For $\mathbf d\ne\mathbf0$ the reflection $s_{\mathbf d}(\mathbf y)=\mathbf y-\frac{2\thinspace \mathbf y\cdot\mathbf d}{\mathbf d\cdot\mathbf d}\mathbf d$ is a rational orthogonal map of determinant $-1$. If $\mathbf v=\mathbf v'$ take $R=1$. Otherwise put $\mathbf d=\mathbf v-\mathbf v'$. Because $\lvert\mathbf v\rvert=\lvert\mathbf v'\rvert$ we have $2\thinspace \mathbf v\cdot\mathbf d=\mathbf d\cdot\mathbf d$, so $s_{\mathbf d}\mathbf v=\mathbf v'$. Choose $\mathbf e\ne\mathbf0$ orthogonal to $\mathbf v'$. Then $R=s_{\mathbf e}s_{\mathbf d}$ is as required.

(iv) Conjugation by $\gamma$ is a ring automorphism that fixes real parts by (i). For pure $\mathbf x,\mathbf y$ we have $\mathbf x\mathbf y=(-\mathbf x\cdot\mathbf y,\mathbf x\times\mathbf y)$, so it preserves dot and cross products and is $\sigma_R$ with $R\in SO(3,\mathbb Q)$. Conversely let $R\in SO(3,\mathbb Q)$. For $R=1$ take $\gamma=1$. Let $R\ne1$. From $\det(R-1)=\det R^{\mathsf T}\det(R-1)=\det(1-R^{\mathsf T})=-\det(R-1)$ we get $\det(R-1)=0$, so $R\mathbf n=\mathbf n$ for a rational $\mathbf n\ne\mathbf0$. Choose a rational $\mathbf v$ with $R\mathbf v\ne\mathbf v$ and put $\mathbf d=\mathbf v-R\mathbf v$. As in (iii), $s_{\mathbf d}$ exchanges $\mathbf v$ and $R\mathbf v$. It fixes $\mathbf n$, because $\mathbf n\cdot R\mathbf v=R\mathbf n\cdot R\mathbf v=\mathbf n\cdot\mathbf v$. So $s_{\mathbf d}R$ fixes $\mathbf n$ and $\mathbf v$, which are not parallel, and has determinant $-1$. Hence it is $s_{\mathbf e}$ with $\mathbf e=\mathbf n\times\mathbf v$, and $R=s_{\mathbf d}s_{\mathbf e}$. By (i), $-s_{\mathbf d}$ is conjugation by $\mathbf d$. So $R=(-s_{\mathbf d})(-s_{\mathbf e})$ is conjugation by the product $\mathbf d\mathbf e$. $\square$

## 5. Proof of Theorem 1

Let $\sim$ be compatible with recentring. As $a$ runs over $S$, so does $\bar a$. So $p\sim q$ implies $gp\sim gq$ for all $g\in S$. Let $H$ be the class of $1$. If $h\in H$, then $1\sim h$, and multiplying by $h^{-1}$ gives $h^{-1}\sim1$. If also $h'\in H$, then $1\sim h'$ gives $h\sim hh'$, and with $1\sim h$ this gives $1\sim hh'$. So $H$ is a subgroup. The class of $g$ is $\lbrace q:1\sim g^{-1}q\rbrace=gH$. Conversely the relation $p^{-1}q\in H$ is compatible, because $(\bar ap)^{-1}(\bar aq)=p^{-1}q$. $\square$

## 6. Proof of Theorem 2

**Lemma 3 (orders).** An element $q\in S$ has finite order if and only if $2\operatorname{Re}q$ is an integer. The order is $1,2,3,4,6$ for $\operatorname{Re}q=1,-1,-\frac12,0,\frac12$. The elements of order $6$ are the $-c$ with $c$ of order $3$.

*Proof.* Let $q=(w,\mathbf x)$. If $\mathbf x=\mathbf0$, then $q=\pm1$. Let $\mathbf x\ne\mathbf0$, so $\lvert w\rvert<1$. By (2.1) and $w^2+\lvert\mathbf x\rvert^2=1$ we have $q^2=(2w^2-1,2w\mathbf x)=2wq-1$. So $q$ is a zero of $m(t)=t^2-2wt+1$. This is the minimal polynomial of $q$ over $\mathbb Q$, because $q$ is not rational. If $q^n=1$, then $m$ divides $t^n-1$ in $\mathbb Q[t]$. By Gauss's lemma a monic rational factor of a monic integer polynomial has integer coefficients. So $2w$ is an integer and $w\in\lbrace-\frac12,0,\frac12\rbrace$.

Conversely, $w=0$ gives $q^2=-1$ and order $4$. For $w=-\frac12$ we have $q^2+q+1=0$, so $q^3=1$ and the order is $3$. For $w=\frac12$ we have $q^2-q+1=0$, so $q^3=-1$ and $q^6=1$. The order divides $6$. It is not $3$, and it is not $1$ or $2$ because $q\ne\pm1$. So it is $6$. The last statement follows from $\operatorname{Re}(-c)=-\operatorname{Re}c$. $\square$

**Lemma 4.** $-1$ is the only element of order $2$ in $S$. So every finite subgroup of even order contains $-1$, which commutes with everything.

*Proof.* The first statement is part of Lemma 3. The second follows from Cauchy's theorem. $\square$

**Lemma 5 (groups of prime power order).** Let $P$ be a finite subgroup of $S$.

1. If $\lvert P\rvert$ is a power of $2$, then $\lvert P\rvert\in\lbrace1,2,4,8\rbrace$. If $\lvert P\rvert=4$, then $P=\lbrace\pm1,\pm\mathbf u\rbrace$ for a pure unit $\mathbf u$. If $\lvert P\rvert=8$, then $P=\lbrace\pm1,\pm\mathbf u_1,\pm\mathbf u_2,\pm\mathbf u_3\rbrace$ with pure units that are pairwise orthogonal and $\mathbf u_1\times\mathbf u_2=\mathbf u_3$.
2. If $\lvert P\rvert$ is a power of $3$, then $\lvert P\rvert\in\lbrace1,3\rbrace$.

*Proof.* 1. Let $P\ne\lbrace1\rbrace$. By Lemma 3 the elements of $P$ have order $1$, $2$ or $4$, so they are $\pm1$ and pure units. $P$ contains $-1$, and with $\mathbf u$ also $-\mathbf u$. Let $\mathbf u,\mathbf u'$ be pure units in $P$ with $\mathbf u'\ne\pm\mathbf u$. Then $\mathbf u\mathbf u'=(-\mathbf u\cdot\mathbf u',\mathbf u\times\mathbf u')$ lies in $P$, so $\mathbf u\cdot\mathbf u'\in\lbrace-1,0,1\rbrace$. The values $\pm1$ would give $\mathbf u'=\pm\mathbf u$. So $\mathbf u\perp\mathbf u'$. There are at most three pairwise orthogonal vectors, so $\lvert P\rvert=2+2r$ with $r\le3$. This is a power of $2$ for $r=0,1,3$. For $r=3$ the product $\mathbf u_1\mathbf u_2=\mathbf u_1\times\mathbf u_2$ is $\pm\mathbf u_3$, and we choose the sign of $\mathbf u_3$.

2. By Lemma 3 every element of $P$ other than $1$ is $(-\frac12,\mathbf v)$ with $\lvert\mathbf v\rvert^2=\frac34$. For two of them, $\operatorname{Re}\bigl((-\frac12,\mathbf v)(-\frac12,\mathbf v')\bigr)=\frac14-\mathbf v\cdot\mathbf v'$ is $1$ or $-\frac12$. So $\mathbf v\cdot\mathbf v'=\pm\frac34=\pm\lvert\mathbf v\rvert\lvert\mathbf v'\rvert$ and $\mathbf v'=\pm\mathbf v$. Hence $P\subseteq\lbrace1,c,\bar c\rbrace$ with $c=(-\frac12,\mathbf v)$ and $\bar c=c^2$. $\square$

**Lemma 6 (the number 7).** $7$ is not a sum of three rational squares. So there are no $\mathbf u,\mathbf v\in\mathbb Q^3$ with $\lvert\mathbf u\rvert=1$, $\lvert\mathbf v\rvert^2=\frac34$ and $\mathbf u\cdot\mathbf v=0$.

*Proof.* Let $a^2+b^2+c^2=7e^2$ in integers with the least possible $e\ge1$. Squares are $0,1,4$ modulo $8$, and three of them never add up to $7$ modulo $8$. If $e$ were odd, $7e^2$ would be $7$ modulo $8$. So $e$ is even and $a^2+b^2+c^2$ is divisible by $4$. Squares are $0$ or $1$ modulo $4$, so $a,b,c$ are even. Division by $2$ gives a smaller solution, a contradiction. For the second statement, $\mathbf u$, $2\mathbf v$ and $2\thinspace \mathbf u\times\mathbf v$ would be pairwise orthogonal rational vectors with squared lengths $1,3,3$, and their sum would have squared length $7$. $\square$

*The orders.* Let $H$ be a finite subgroup of $S$. A prime $p\ge5$ does not divide $\lvert H\rvert$, by Cauchy's theorem and Lemma 3. By Sylow's theorem and Lemma 5, $\lvert H\rvert$ divides $24$.

*Order 12 is impossible.* Let $\lvert H\rvert=12$. The number of subgroups of order $3$ is $1$ modulo $3$ and divides $4$. If it were $4$, there would be $8$ elements of order $3$. Since $-1\in H$, their negatives would be $8$ elements of order $6$, too many. So $H$ has a normal subgroup $\lbrace1,c,\bar c\rbrace$ with $c=(-\frac12,\mathbf v)$, $\lvert\mathbf v\rvert^2=\frac34$. A Sylow subgroup of order $4$ is $\lbrace\pm1,\pm\mathbf u\rbrace$. The element $\mathbf uc\mathbf u^{-1}$ is $c$ or $\bar c$. By Lemma 2(i) its vector part is $2(\mathbf u\cdot\mathbf v)\mathbf u-\mathbf v$.

- If this is $\mathbf v$, then $\mathbf v=(\mathbf u\cdot\mathbf v)\mathbf u$ and the rational number $\mathbf u\cdot\mathbf v$ has the square $\frac34$. This is impossible.
- If it is $-\mathbf v$, then $\mathbf u\cdot\mathbf v=0$. This contradicts Lemma 6.

So $\lvert H\rvert\in\lbrace1,2,3,4,6,8,24\rbrace$.

*The seven groups.* By Lemma 3, $-1,\omega,i,-\omega$ have orders $2,3,4,6$, and $G_8$ is closed under multiplication. Lemma 2(i) with $q=\omega$ gives $\omega i\omega^{-1}=k$, $\omega k\omega^{-1}=j$, $\omega j\omega^{-1}=i$. So $\omega$ normalises $G_8$, and $G_8\cup\omega G_8\cup\omega^2G_8$ is a group of order $24$. Right multiplication by an element of $G_8$ permutes the eight quaternions $\pm1,\pm i,\pm j,\pm k$, so the $16$ elements outside $G_8$ are of the form $\frac12(\pm1\pm i\pm j\pm k)$. There are only $16$ such quaternions. So the group is $G_{24}$. By Lemma 3 it has $1,1,8,6,8$ elements of order $1,2,3,4,6$.

*The classification.* Let $H$ be a finite subgroup of order $m$.

- $m\le2$. Then $H=G_1$ or $H=G_2$ by Lemma 4.
- $m=3$. $H$ is generated by $c=(-\frac12,\mathbf v)$ with $\lvert\mathbf v\rvert^2=\frac34=\lvert\frac12(1,1,1)\rvert^2$. By Lemma 2(iii) there is $R$ with $R\thinspace \frac12(1,1,1)=\mathbf v$. Then $\sigma_R(\omega)=c$.
- $m=6$. $H$ contains $-1$ and an element $c$ of order $3$, so $H=\langle-c\rangle=\sigma_R(G_6)$ with $R$ as before.
- $m=4$. $H=\langle\mathbf u\rangle$ by Lemma 5. Take $R$ with $R\mathbf e_1=\mathbf u$.
- $m=8$. Let $\mathbf u_1,\mathbf u_2,\mathbf u_3$ be as in Lemma 5 and let $R$ be the matrix with these columns. It is orthogonal with $\det R=(\mathbf u_1\times\mathbf u_2)\cdot\mathbf u_3=1$, and $\sigma_R(G_8)=H$.
- $m=24$. The number of subgroups of order $3$ is $1$ modulo $3$ and divides $8$, so it is $1$ or $4$. Let $P=\lbrace\pm1,\pm\mathbf u_1,\pm\mathbf u_2,\pm\mathbf u_3\rbrace$ be a Sylow subgroup of order $8$. If there were only one subgroup $\lbrace1,c,\bar c\rbrace$ of order $3$, then as in the case of order $12$ each $\mathbf u_r$ would conjugate $c$ to $\bar c$ and be orthogonal to the vector part of $c$. This vector would be $\mathbf0$, a contradiction. So there are $8$ elements of order $3$ and, with their negatives, $8$ of order $6$. The remaining $8$ elements contain every subgroup of order $8$. So $P$ is the only one, and it is normal.

  Choose $R$ with $\sigma_R(G_8)=P$ and put $H'=\sigma_R^{-1}(H)$. Then $G_8$ is normal in $H'$. Let $c=(-\frac12,\mathbf v)\in H'$ have order $3$, and let $\rho(\mathbf x)=c\mathbf xc^{-1}$. This map permutes the six vectors $\pm\mathbf e_1,\pm\mathbf e_2,\pm\mathbf e_3$ and satisfies $\rho^3=1$. It is not the identity, because only real quaternions commute with $i,j,k$. If it kept each line $\mathbb Q\mathbf e_r$, it would be diagonal with entries $\pm1$, and $\rho=\rho^3=1$. So it permutes the three lines cyclically. Since $c$ commutes with its own vector part, $\rho\mathbf v=\mathbf v$. So the coordinates of $\mathbf v$ have equal absolute values, and $\lvert\mathbf v\rvert^2=\frac34$ makes them $\pm\frac12$. Hence $c\in G_{24}\setminus G_8$, and $H'=G_8\cup cG_8\cup c^2G_8\subseteq G_{24}$. Both groups have $24$ elements, so $H=\sigma_R(G_{24})$.

The number $m$ is the order of $H$, so it is unique. The form $\gamma G_m\gamma^{-1}$ follows from Lemma 2(iv).

*The three consequences.* Statement 1 follows from Theorem 1. For statement 2, $\lbrace\pm1\rbrace$ is the only subgroup of order $2$ by Lemma 4. For $m\ge3$ the group $G_m$ contains a non-real element $g$. Lemma 8 in Section 8 shows that $g$ has infinitely many conjugates $pgp^{-1}$, $p\in S$. If $G_m$ had only finitely many conjugates $pG_mp^{-1}$, these would contain only finitely many elements. So there are infinitely many subgroups of order $m$. Statement 3 has been proved above. $\square$

## 7. Proof of Theorem 3

*Equivalence.* Let $f:S/H\to S/H'$ be a bijection that commutes with all left multiplications, and let $f(H)=sH'$. The elements $g$ with $gH=H$ form the group $H$. The elements $g$ with $gsH'=sH'$ form $sH's^{-1}$. Since $f$ commutes with left multiplication, the two groups agree. Conversely, if $H=sH's^{-1}$, then $pH\mapsto psH'$ is well defined, bijective and commutes with left multiplications.

*The count.* The map $\gamma\mapsto\lvert\gamma\rvert^2$ is a homomorphism from $\mathbb H_{\mathbb Q}^\times$ to $\mathbb Q_{>0}$ with kernel $S$. It is surjective, because $\frac ab=\frac{ab}{b^2}$ and the positive integer $ab$ is a sum of four squares by Lagrange's theorem. By Theorem 2, $\mathbb H_{\mathbb Q}^\times$ acts transitively by conjugation on the set of subgroups of order $m$. Let $M_m$ be the stabiliser of $G_m$, that is, the set of $\gamma$ with $\gamma G_m\gamma^{-1}=G_m$. Two groups $\gamma G_m\gamma^{-1}$ and $\delta G_m\delta^{-1}$ are conjugate under $S$ if and only if $\delta\in S\gamma M_m$. Because $S$ is the kernel of the norm, this holds if and only if $\lvert\delta\rvert^2\in\lvert\gamma\rvert^2\cdot\lvert M_m\rvert^2$, where $\lvert M_m\rvert^2$ is the set of the squared norms of the elements of $M_m$. This is a subgroup of $\mathbb Q_{>0}$. So the classes correspond to $\mathbb Q_{>0}/\lvert M_m\rvert^2$, and it remains to show $\lvert M_m\rvert^2=N_m$.

- $m=4$. $\gamma\in M_4$ means $\gamma i\gamma^{-1}=\pm i$. The quaternions that commute with $i$ are $a+bi$ by (2.1), and $jij^{-1}=-i$. So $M_4$ consists of the nonzero $a+bi$ and $j(a+bi)$, with squared norms $a^2+b^2$.
- $m=3$ and $m=6$. $G_6$ and $G_3$ determine each other, since $G_6=G_3\cup-G_3$ and $G_3$ is the only subgroup of order $3$ of $G_6$. So $M_6=M_3$. The quaternions that commute with $\omega$ are $a+b(i+j+k)$, of squared norm $a^2+3b^2$. The vector $\mathbf d=i-j$ is orthogonal to $i+j+k$, so $\mathbf d\omega\mathbf d^{-1}=\bar\omega$ by Lemma 2(i), and $\lvert\mathbf d\rvert^2=2$. So $M_3$ consists of the nonzero $a+b(i+j+k)$ and $\mathbf d(a+b(i+j+k))$.
- $m=8$. Conjugation by $\gamma\in M_8$ permutes $\pm i,\pm j,\pm k$ and is a rotation. There are $24$ rotations of this kind, given by the signed permutation matrices of determinant $1$. The elements of $G_{24}$ give $12$ of them, because only $\pm1$ give the identity. Conjugation by $1+i$ maps $i,j,k$ to $i,k,-j$ and has order $4$. No element of $G_{24}$ gives a rotation of order $4$: the orders are $1,2,3$, since $h^6=1$ or $h^2=-1$ for $h\in G_{24}$, and in the first case $h^3=\pm1$. So $G_{24}$ and $(1+i)G_{24}$ give all $24$. Two quaternions that give the same rotation differ by a rational factor. So $M_8$ consists of the products of nonzero rational numbers with elements of $G_{24}\cup(1+i)G_{24}$, with squared norms $a^2$ and $2a^2$.
- $m=24$. $G_8$ is the only subgroup of order $8$ of $G_{24}$, so $M_{24}\subseteq M_8$. Conversely the $24$ rotations just described map $\frac12(\pm1\pm i\pm j\pm k)$ to quaternions of the same form. So $M_{24}=M_8$.

*The quotient is infinite.* A quotient of two different primes $q,q'$ in the following sets does not lie in $N_m$, so they represent different classes.

- $m=4$, primes congruent to $3$ modulo $4$. In a nonzero sum of two rational squares such a prime has an even exponent, because $-1$ is not a square modulo $q$.
- $m=3,6$, odd primes congruent to $2$ modulo $3$. In a nonzero $a^2+3b^2$ such a prime has an even exponent, because $-3$ is not a square modulo $q$.
- $m=8,24$, all odd primes.

Each set is infinite, by Euclid's argument applied to numbers of the form $4n-1$ and $6n-1$.

*The case $m=4$.* Let $\mathbf u\ne\pm\mathbf e_1$ be a rational unit vector. By Lemma 2(i), conjugation by $\gamma=i+\mathbf u$ maps $i$ to $\frac{2(1+u_1)}{2(1+u_1)}(i+\mathbf u)-i=\mathbf u$, and $\lvert\gamma\rvert^2=2(1+u_1)$. Since $2=1^2+1^2$ lies in $N_4$, the group $\langle\mathbf u\rangle=\gamma\langle i\rangle\gamma^{-1}$ is $S$-conjugate to $\langle i\rangle$ if and only if $1+u_1\in N_4$. For $u_1=-\frac13$ the number $\frac23=\frac69$ is not in $N_4$, because $3$ has exponent $1$ in $6$. $\square$

The generators $\mathbf u$ and $-\mathbf u$ of $\langle\mathbf u\rangle$ give the same answer, as they must: $(1+u_1)(1-u_1)=u_2^2+u_3^2$ lies in $N_4$.

## 8. Proof of Theorem 4 and of Proposition 1

**Lemma 7.** $\mathcal J(pH)=\mathcal J(p)\cdot pHp^{-1}$ for every $p\in S$ and every subgroup $H\le S$. More precisely $\mathcal J(ph)=\mathcal J(p)\cdot ph^{-1}p^{-1}$.

*Proof.* $\mathcal J(ph)=-\bar h\bar p=(-\bar p)(p\bar h\bar p)$. $\square$

**Lemma 8.** Let $g\in S$ be non-real. There are $p_t\in S\setminus\lbrace\pm1\rbrace$ for $t\in\mathbb Q$, $0<t<1$, that are pairwise different and for which the conjugates $p_tgp_t^{-1}$ are pairwise different. So $g$ has infinitely many conjugates in $S$, and a finite normal subgroup of $S$ lies in $\lbrace\pm1\rbrace$.

*Proof.* Let $g=(w,\mathbf v)$ and choose a coordinate vector $\mathbf n$ that is not parallel to $\mathbf v$. Put $p_t=\bigl(\frac{1-t^2}{1+t^2},\frac{2t}{1+t^2}\mathbf n\bigr)$. Its real part decreases strictly from $1$ to $0$ on $0<t<1$. By Lemma 2(i) conjugation by $p_t$ is the rotation about $\mathbf n$ by the angle $\varphi_t=4\arctan t$: with $\frac{1-t^2}{1+t^2}=\cos\frac{\varphi_t}2$ and $\frac{2t}{1+t^2}=\sin\frac{\varphi_t}2$ the coefficient of $\mathbf x$ is $\cos\varphi_t$ and that of $\mathbf n\times\mathbf x$ is $\sin\varphi_t$. The part of $\mathbf v$ orthogonal to $\mathbf n$ is not zero. So the images of $\mathbf v$ for two values of $t$ agree only if the angles agree modulo $2\pi$. But $\varphi_t$ increases strictly from $0$ to $\pi$. A normal subgroup contains all conjugates of its elements, and the real elements of $S$ are $\pm1$. $\square$

*Proof of Theorem 4.* **Part 1.** $\mathcal J$ induces a map of $S/H$ if and only if $\mathcal J(pH)\subseteq\mathcal J(p)H$ for all $p\in S$. By Lemma 7 this means $pHp^{-1}\subseteq H$ for all $p$, that is, $H$ is normal.

**Part 2.** The first claim follows from Part 1 and Lemma 8, since subgroups of $\lbrace\pm1\rbrace$ are normal. Now assume only that the inversion on $\mathbb Q^3\setminus\lbrace\mathbf0\rbrace$ respects $\sim_H$. By Lemma 1 this means: if $p$ and $ph$ are both different from $\pm1$ and $h\in H$, then $\mathcal J(p)\sim_H\mathcal J(ph)$. By Lemma 7 this gives $ph^{-1}p^{-1}\in H$. Let $h\in H$ be non-real and apply this to the $p_t$ of Lemma 8 for $g=h^{-1}$. They are different from $\pm1$, and $p_th=\pm1$ holds for at most two values of $t$, because the $p_t$ are pairwise different. The remaining conjugates $p_th^{-1}p_t^{-1}$ are infinitely many elements of $H$. So a finite $H$ contains only real elements. Conversely, for $H\subseteq\lbrace\pm1\rbrace$ the relation $\Phi(\mathbf v)=\pm\Phi(\mathbf u)$ is preserved by $\mathcal J$.

**Part 3.** By Theorem 1 and Part 2 the only fold in question is $S/\lbrace\pm1\rbrace$. The linear isometry $\mathcal J$ commutes with $p\mapsto-p$, so it induces an isometry of the orbit metric, and $\mathcal J^2=1$. It does not induce the identity, since $p=(\frac35,\frac45,0,0)$ has $\mathcal J(p)\ne\pm p$. By Lemma 1(iii), $-\Phi(\mathbf u)=\Phi(-\mathbf u^\ast)$. Finally $\mathcal J(\Phi(\mathbf u))=\Phi(\mathbf u)$ holds if and only if $\Phi(\mathbf u)$ is pure, that is $\lvert\mathbf u\rvert=1$, and $\mathcal J(\Phi(\mathbf u))=-\Phi(\mathbf u)$ holds only if $\Phi(\mathbf u)$ is real, that is $\mathbf u=\mathbf0$. For $\mathbf u=(2,3,6)$,

$$
\Phi(\mathbf u)=\tfrac1{25}(-24,2,3,6),\qquad \Phi(-\tfrac1{49}\mathbf u)=\tfrac1{25}(24,-2,-3,-6),\qquad \Phi(\tfrac1{49}\mathbf u)=\tfrac1{25}(24,2,3,6).
$$

The second is $-\Phi(\mathbf u)$, the third is not $\pm\Phi(\mathbf u)$. $\square$

An explicit failure for a larger group: let $H=\langle\omega\rangle$ and $p=(\frac35,\frac45,0,0)$. Then $p\sim_Hp\omega$, but $\mathcal J(p)$ and $\mathcal J(p\omega)$ lie in different cosets of $H$.

**The antipodal fold and projective space.** The map $\lbrace\pm p\rbrace\mapsto\mathbb Qp$ embeds $S/\lbrace\pm1\rbrace$ into the set $\mathbb{QP}^3$ of all rational lines through $0$ in $\mathbb Q^4$, the space of the rays in Section 30.8 and Appendix H.8 of the book. It is injective, and its image consists of the lines spanned by a vector $x$ for which $\lvert x\rvert^2$ is a rational square. The line of $(1,1,0,0)$ is not in the image, since $2r^2$ is never a rational square for rational $r\ne0$. So $S/\lbrace\pm1\rbrace$, although it is written like the real quotient $S^3(\mathbb R)/\lbrace\pm1\rbrace=\mathbb{RP}^3$, is a proper part of $\mathbb{QP}^3$.

*Proof of Proposition 1.* Let $p=\frac1n(a,b,c,e)$ in lowest terms with $n\ge1$, so $a^2+b^2+c^2+e^2=n^2$. If $n$ is even, the sum is divisible by $4$, so $a,b,c,e$ are all even or all odd. They are not all even, because the fraction is in lowest terms. Odd squares are $1$ modulo $8$, so $n^2\equiv4$ modulo $8$ and $n\equiv2$ modulo $4$.

Let $\mathbb Z_{(2)}$ be the ring of rational numbers with odd denominator. Let $\mathcal O$ be the set of the quaternions whose coordinates lie all in $\mathbb Z_{(2)}$ or all in $\frac12+\mathbb Z_{(2)}$, and let $\mathcal P\subset\mathcal O$ be the set of those with $\lvert x\rvert^2\in2\mathbb Z_{(2)}$. By the first paragraph $S\subset\mathcal O$. We use four facts.

- $\mathcal O$ is a ring. It consists of the sums $r_0\omega+r_1i+r_2j+r_3k$ with $r_0,\dots,r_3\in\mathbb Z_{(2)}$, and the products of $\omega,i,j,k$ are $\pm1$, $\pm i$, $\pm j$, $\pm k$ or $\frac12(\pm1\pm i\pm j\pm k)$.
- $\lvert x\rvert^2\in\mathbb Z_{(2)}$ for $x\in\mathcal O$. If the coordinates of $x$ lie in $\frac12+\mathbb Z_{(2)}$, then $4\lvert x\rvert^2$ is a sum of four squares of units of $\mathbb Z_{(2)}$ and is $4$ modulo $8$, so $x\notin\mathcal P$. Hence $\mathcal P$ consists of the $x$ with coordinates in $\mathbb Z_{(2)}$ whose sum is even. So $\mathcal P$ is closed under addition. Since the norm is multiplicative, $\mathcal P$ is a two-sided ideal.
- $\mathcal O/\mathcal P$ has four elements: the quaternions with coordinates in $\mathbb Z_{(2)}$ have index $2$ in $\mathcal O$, and $\mathcal P$ has index $2$ in them.
- If $x\in\mathcal O\setminus\mathcal P$, then $x^{-1}=\bar x/\lvert x\rvert^2$ lies in $\mathcal O$. So $\mathcal O/\mathcal P$ is a field with four elements, and its multiplicative group has order $3$.

Elements of $S$ have norm $1$, so they lie outside $\mathcal P$, and reduction modulo $\mathcal P$ is a homomorphism $\pi$ from $S$ to this group of order $3$. We have $\pi(p)=1$ if and only if $\lvert p-1\rvert^2=2-2w\in2\mathbb Z_{(2)}$, that is, if and only if the real part $w$ has an odd denominator. If $n$ is odd, this is so. If $n$ is even, $w=\frac an$ with $a$ odd, and it is not. So the kernel of $\pi$ is $N$. Since $\operatorname{Re}\omega=-\frac12$, $\pi(\omega)\ne1$, and $\pi$ is surjective. This proves that $N$ is normal of index $3$ with the cosets $N,\omega N,\omega^2N$.

$S/N$ is compatible with recentring by Theorem 1, and $\mathcal J$ acts on it by Theorem 4(1). In a field with four elements $-1=1$, and $\bar p=p^{-1}$. So $\pi(\mathcal J(p))=\pi(-\bar p)=\pi(p)^{-1}$. This fixes the class $1$ and exchanges the other two. The classes are infinite, because $N$ contains the infinitely many points $\frac1{s^2+4t^2}(s^2-4t^2,4st,0,0)$ with integers $s,t$ and $s$ odd. $\square$

## 9. Proof of Theorem 5

Let $p=\Phi(\mathbf u)=(w,\mathbf x)$. By Lemma 1(ii), $w\ne0$ and $\mathbf x\ne\mathbf0$. By Lemma 1(iii), $\Phi(\mathbf u^\ast)=-\bar p$. So $\Phi(\mathbf u)\sim_H\Phi(\mathbf u^\ast)$ means $p^{-1}(-\bar p)=-\overline{p^2}\in H$. Since $\bar h=h^{-1}$, this is equivalent to $-p^2\in H$.

Suppose $h=-p^2\in H$. We have $p^2=(2w^2-1,2w\mathbf x)$, which is non-real. By Lemma 3 the real part of $h$ is $0$ or $\pm\frac12$, so $w^2\in\lbrace\frac12,\frac34,\frac14\rbrace$. Among these only $\frac14$ is the square of a rational number. So $w=\pm\frac12$. If $w=\frac12$, then $p$ has order $6$ and $p^3=-1$, so $h=-p^2=p^5=p^{-1}$ and $p\in H$. If $w=-\frac12$, the same argument for $-p$ gives $-p\in H$. So $p=\pm g$ with $g\in H$ of order $6$. Conversely, if $p=\pm g$ with $g\in H$ of order $6$, then $-p^2=-g^2=g^5\in H$.

Write $g=(\frac12,\mathbf z)$. Then $\Phi^{-1}(g)=\mathbf z/\frac32=\frac23\mathbf z$ and $\Phi^{-1}(-g)=-\mathbf z/\frac12=-2\mathbf z$. With $g$ also $g^{-1}=(\frac12,-\mathbf z)$ is an element of order $6$ of $H$. So the exceptional vectors are the $\frac23\mathbf z$ and the $2\mathbf z$. They have squared lengths $\frac13$ and $3$, so they are different, and their number is twice the number of elements of order $6$. By Theorem 2 and Lemma 2(ii) this number of elements is the same for all groups of the same order. It is $0,0,0,0,2,0,8$ for $G_1,G_2,G_3,G_4,G_6,G_8,G_{24}$. $\square$

For $G_6$ the four vectors are $\pm\frac13(1,1,1)$ and $\pm(1,1,1)$. For $G_{24}$ the sixteen are $(\pm1,\pm1,\pm1)$ and $\frac13(\pm1,\pm1,\pm1)$. Corollary 1 follows, because there are infinitely many $\mathbf u\ne\mathbf0$ with $\lvert\mathbf u\rvert\ne1$, and because for $\lvert\mathbf u\rvert=1$ we have $\mathbf u^\ast=\mathbf u$.

## 10. Proof of Theorem 6 and Corollary 2

**Part 1.** For $p=(w,\mathbf x)$ and $q=(w',\mathbf x')$ in $S$ we have $d(p,q)^2=\frac12(1-\mathbf x\cdot\mathbf x'-ww')$ and $d(p,\mathcal J(q))^2=\frac12(1-\mathbf x\cdot\mathbf x'+ww')$. The smaller value is the formula. Each class $\lbrace(w,\mathbf x),(-w,\mathbf x)\rbrace$ meets $S_+$ in the one point $(\lvert w\rvert,\mathbf x)$. For $p,q\in S_+$ we have $\lvert ww'\rvert=ww'$, so $\bar d([p],[q])=d(p,q)$.

**Part 2.** By Part 1 we may work on $S_+$. Let $f:S_+\to S_+$ preserve $d$. Since $p\cdot q=1-2d(p,q)^2$, it preserves dot products. The points $1,\mathbf e_1,\mathbf e_2,\mathbf e_3$ lie in $S_+$, and their images are an orthonormal basis of $\mathbb Q^4$. Let $L$ be the linear map with $L(b)=f(b)$ for these four points $b$. It is orthogonal with a rational matrix. For $p\in S_+$,

$$
f(p)=\sum_b\bigl(f(p)\cdot f(b)\bigr)f(b)=\sum_b(p\cdot b)f(b)=L(p) .
$$

If $\mathbf e\in S$ is pure, then $\mathbf e$ and $-\mathbf e$ lie in $S_+$, so $L(\mathbf e)$ and $-L(\mathbf e)$ do, and $L(\mathbf e)$ is pure. So $L$ maps pure quaternions to pure quaternions. Since $L$ is orthogonal, $L(1)=\pm1$, and $L(1)\in S_+$ gives $L(1)=1$. Hence $L(w,\mathbf x)=(w,A\mathbf x)$ with $A\in O(3,\mathbb Q)$. Conversely each such map preserves $S_+$ and $d$ and is invertible. Composition of the maps corresponds to the product of the matrices, and different matrices give different maps. The class of $1$ is fixed.

**Part 3.** For $q=(w',\mathbf x')\in S_+$ we have $d(1,q)^2=\frac12(1-w')\le\frac12$, with equality for pure $q$. If $p=(w,\mathbf x)\in S_+$ is not $1$, some coordinate $x_r$ is not $0$. The point $q=\mp\mathbf e_r\in S_+$, with the sign opposite to that of $x_r$, has $d(p,q)^2=\frac12(1+\lvert x_r\rvert)>\frac12$. $\square$

*Proof of Corollary 2.* $R_a(pH)=\bar apH$ is well defined and preserves the least distance between cosets, because $R_a$ preserves $d$. $R_{\bar p}$ maps $H$ to $pH$, so the recentrings act transitively on $S/H$. An isometry from $\mathfrak M_{\mathcal K}$ to $S/H$ would make the isometry group of $\mathfrak M_{\mathcal K}$ transitive. But this group fixes the focus, and $\mathfrak M_{\mathcal K}$ has more than one point.

Let $R_a$ act on $\mathfrak M_{\mathcal K}$. The class $\lbrace1,-1\rbrace$ goes to the two different points $\bar a,-\bar a$, which must lie in one class. So $-\bar a=\mathcal J(\bar a)=-a$, hence $a$ is real and $a=\pm1$. Conversely $R_1$ is the identity, and $\mathcal J(-p)=-\mathcal J(p)$ shows that $R_{-1}$ acts. The class of $(-w,-\mathbf x)$ is the class of $(w,-\mathbf x)$. $\square$

## 11. Real coordinates

If all real unit quaternions are allowed, the proofs of Theorem 1, Theorem 4, Theorem 6 and Corollary 2 remain valid with $\mathbb R$ in place of $\mathbb Q$. The degrees change completely. The quaternions $\cos\frac{2\pi r}k+i\sin\frac{2\pi r}k$, $0\le r<k$, form a group of order $k$, so there are compatible folds of every degree $k$. The list $2,3,4,6,8,24$ is a consequence of rational coordinates: only for $k=1,2,3,4,6$ is $2\cos\frac{2\pi}k$ an integer, which excludes elements of all other orders, and a group of order $12$ without elements of order $12$ fails because of the number $7$.

Theorem 5 also depends on rational coordinates. For the real quaternion $p=\frac1{\sqrt2}(1+i)$ we have $-p^2=-i$, so in the real sphere the group $G_4$ glues $\Phi(\mathbf u)$ to $\Phi(\mathbf u^\ast)$ for $\mathbf u=\Phi^{-1}(p)=(\sqrt2-1,0,0)$. Proposition 1 has no real counterpart, because a normal subgroup of the real unit quaternions is the whole group or a subgroup of $\lbrace\pm1\rbrace$. This follows from the classical fact that $SO(3)$ is simple: a normal subgroup that is not contained in $\lbrace\pm1\rbrace$ then has index at most $2$, and it contains all squares, but every real unit quaternion is a square.

## 12. What this means for the book

| Fold | Class of $p$ | Recentrings that act | Inversion | $\mathbf u$ glued to $\mathbf u^\ast$, $\lvert\mathbf u\rvert\ne1$ |
| --- | --- | --- | --- | --- |
| $\mathfrak M_{\mathcal K}$ | $p,\mathcal J(p)$ | $a=\pm1$ | acts as the identity | always |
| $S/\lbrace\pm1\rbrace$ | $p,-p$ | all | acts, not as the identity | never |
| $S/H$, $\lvert H\rvert=3,4,8$ | $pH$ | all | does not act | never |
| $S/H$, $\lvert H\rvert=6$ | $pH$ | all | does not act | for 4 vectors |
| $S/H$, $\lvert H\rvert=24$ | $pH$ | all | does not act | for 16 vectors |

- **The two demands of Axiom 1.2 exclude each other for finite classes.** Gluing $\mathbf u$ to $\mathbf u^\ast$ leads to $\mathfrak M_{\mathcal K}$, where recentring is lost. Recentring leads to a coset fold, where $\mathbf u$ and $\mathbf u^\ast$ stay apart except for at most $16$ vectors off the unit sphere. The antipodal fold is the only one that keeps all recentrings and still lets the inversion act.
- **The example $(2,3,6)$.** On $\mathfrak M_{\mathcal K}$ the statement of the book is correct: $(2,3,6)$ and $\frac1{49}(2,3,6)$ are one point. On the antipodal fold the partner of $(2,3,6)$ is $-\frac1{49}(2,3,6)$. Far and near are still glued, but in opposite directions.
- **The focus.** The statement that every observer sits at $[1:0:0:0]$ in its own chart is a statement about $S$, or about a coset fold, where all points are alike. On $\mathfrak M_{\mathcal K}$ the focus can be found from distances alone. It is the only point whose distance to every other point is at most $\frac1{\sqrt2}$, and every isometry fixes it.
- **The statement about two-to-one folds.** The section's sentence that only the antipodal two-to-one fold is compatible with all recentrings is the case $k=2$ of Theorem 2. The word two-to-one is needed.
- **Projective rays are different.** [Appendix H.8](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/appendix-h.md#sec-appendix-h-8) shows that a finite group of rational quaternions up to rational factors has an order that divides $24$, and that every divisor of $24$ occurs, also $12$. This does not contradict Theorem 2, because a ray does not distinguish $p$ from $-p$. The group of order $12$ given there, generated by the rays of $1+i+j+k$ and $i$, is $G_{24}/\lbrace\pm1\rbrace$ and has $24$ elements in $S$. By Theorem 2 the finite groups of rays that come from $S$ have the orders $1,2,3,4,12$. A group of rays of order $6$, $8$ or $24$ therefore contains a ray whose squared norm is not a rational square. Examples are the rays of $3+i+j+k$ and $1+i$, of squared norms $12$ and $2$.

## 13. Earlier work and what is new

**Theorem 1** is a standard fact: the equivalence relations on a group that are invariant under left multiplication are the partitions into left cosets of a subgroup.

**Theorem 2 is known.** It can be derived from J. Voight, *Quaternion Algebras*, Graduate Texts in Mathematics 288, Springer 2021, [doi:10.1007/978-3-030-56694-4](https://doi.org/10.1007/978-3-030-56694-4), as follows. A finite subgroup $H$ of $S$ lies in an order of $\mathbb H_{\mathbb Q}$, that is, in a subring that is finitely generated as an additive group and spans $\mathbb H_{\mathbb Q}$ over $\mathbb Q$. If $H$ is not commutative, the combinations of elements of $H$ with integer coefficients form one. If $H$ is commutative and not contained in $\lbrace\pm1\rbrace$, it lies in a field and is generated by one element $\zeta$. Then take $\mathbb Z[\zeta]+\mathbb Z[\zeta]\mathbf y$ with a pure $\mathbf y\ne\mathbf0$ orthogonal to the vector part of $\zeta$ and $\mathbf y^2\in\mathbb Z$. Every order lies in a maximal order. By Proposition 11.3.7 all maximal orders of $\mathbb H_{\mathbb Q}$ are conjugate to the ring of Hurwitz quaternions, whose elements of norm $1$ form $G_{24}$. So $H$ is conjugate to a subgroup of $G_{24}$, and subgroups of $G_{24}$ of equal order are conjugate. Theorem 11.5.14 of the book lists the unit groups of orders in definite quaternion algebras over $\mathbb Q$. The group of order $12$ belongs to the algebra with $i^2=-3$, $j^2=-1$ and not to $\mathbb H_{\mathbb Q}$. Sections 32.4 to 32.7 treat the finite subgroups of $B^\times/F^\times$ for quaternion algebras $B$ over number fields $F$, following T. Chinburg and E. Friedman, *The finite subgroups of maximal arithmetic Kleinian groups*, Annales de l'Institut Fourier 50 (2000), 1765–1798, [doi:10.5802/aif.1807](https://doi.org/10.5802/aif.1807). Finite subgroups of general division rings are the subject of S. A. Amitsur, *Finite subgroups of division rings*, Transactions of the American Mathematical Society 80 (1955), 361–386, [doi:10.1090/S0002-9947-1955-0074393-9](https://doi.org/10.1090/S0002-9947-1955-0074393-9). Over the real numbers the classification goes back to F. Klein, *Vorlesungen über das Ikosaeder*, Teubner 1884. See also J. H. Conway and D. A. Smith, *On Quaternions and Octonions*, A K Peters 2003, [doi:10.1201/9781439864180](https://doi.org/10.1201/9781439864180). The proof in Section 6 uses none of this. It needs only Sylow's theorem and the number 7.

**Sums of squares.** That $7$ is not a sum of three rational squares is part of the theorem of Legendre and Gauss. The general rational statement is checked by the Lean kernel as [`rational_ternary_iff`](https://github.com/the-omega-institute/trureturing/blob/af912644e6e8a4fab744c88699ad78ad3b30a2e9/D5/S3/QuadraticForms/LegendreThreeSquares.lean#L763). The general construction of the metric on orbits is the Lean definition [`orbitMetricSpace`](https://github.com/the-omega-institute/trureturing/blob/af912644e6e8a4fab744c88699ad78ad3b30a2e9/D5/S3/Geometry/IsometricOrbitMetric.lean#L47), which the book cites.

**Theorem 3** is an instance of the usual count of conjugacy classes by orbits and stabilisers. Lemma 32.6.3 of Voight's book, after Chinburg and Friedman, uses a quotient of a norm group in a similar way: it counts the dihedral subgroups of $B^\times/F^\times$ up to conjugation in that group. No source was found that states the count for conjugation in $S$ or for these folds.

**The real analogue of Corollary 2.** Homogeneous quotients of round spheres by finite groups are treated in J. A. Wolf, *Spaces of Constant Curvature*, 6th edition, AMS Chelsea 2011, [doi:10.1090/chel/372](https://doi.org/10.1090/chel/372). Nothing from there is used.

**The book.** Section 39.15.1 contains $\Phi(\mathbf u^\ast)=\mathcal J(\Phi(\mathbf u))$ with the example, the formula of Theorem 6(1) for the orbit metric, the statement that $R_a$ passes to $\mathfrak M_{\mathcal K}$ only for $a=\pm1$, and the case $k=2$ of Theorem 2.

**Not found in earlier work**, after a limited search: the criterion of Theorem 4, the exceptional vectors of Theorem 5, and the determination of the distance-preserving maps and of the centre of $\mathfrak M_{\mathcal K}$ in Theorem 6. They are elementary, they answer questions that come from the book, and no priority is claimed. With respect to the book, the list of degrees, the exclusion of $12$ and Theorem 3 are new as well.

**Neighbouring notes.** [Which groups allow every point exactly one zero partner](unique-zero-partner-groups.md) shows how an element of order 2 in the centre decides about unique opposite points. Here the same element $-1$ makes the two-to-one fold unique. [The rational Peter–Weyl theorem](rational-peter-weyl-three-sphere.md) studies functions on $S$ and on $G_{24}$. [Rotations about the coordinate axes](../ch38-structure-theorems/coordinate-axis-rotations.md) proves Lemma 2(iv) in another form and studies the infinite group generated by the rational rotations about the three coordinate axes. [Readings that survive a change of centre](recentring-orbits-and-nine-bit-load.md) asks an analogous question for pairs of the 64 finite addresses of Section 39.20, where a change of centre is an affine map over a field with four elements.

**What is not covered.** Theorem 1 also describes the compatible folds with infinite classes, but this note does not classify the infinite subgroups of $S$ or its normal subgroups. By Section 9, a compatible fold that glues every $\mathbf u\ne\mathbf0$ to $\mathbf u^\ast$ belongs to a subgroup that contains $-p^2$ for every $p\in S\setminus\lbrace\pm1\rbrace$. Such a subgroup is infinite. The smallest one is not determined here. The proofs are written proofs. Apart from the two cited declarations they are not machine-checked.

## 14. Finite checks

The program [folds-of-the-rational-three-sphere.py](folds-of-the-rational-three-sphere.py) uses only the Python standard library, reads no files and works with exact rational numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/folds-of-the-rational-three-sphere.py
```

It prints one line per check and ends with `52 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 10 seconds of processor time. Random choices use fixed seeds.

| Statement | Range checked |
| --- | --- |
| Lemma 1 | 512 vectors $\mathbf u$ and pairs of them; the values at $(2,3,6)$ and $\pm\frac1{49}(2,3,6)$ |
| Lemma 2 | conjugation formula on 400 random cases; one explicit rational rotation, its $\sigma_R$ on 500 random cases |
| Points of $S$ | all 27752 points of denominator at most 24. Their numbers for each denominator agree with Jacobi's four-square theorem, so the list is complete |
| Lemmas 3 and 4 | order of all 27752 points, computed from powers up to the 12th; $-1$ is the only involution |
| Theorem 2 | all groups with at most 60 elements generated by up to three of the 120 elements $p$ of denominator at most 6 for which $2\operatorname{Re}p$ is an integer (77 groups); all finite groups generated by two of the 574 non-real elements of this kind of denominator at most 14 (551 groups; here infinite order is recognised by Lemma 3). None has order 12. For each group a rational rotation $R$ with $H=\sigma_R(G_m)$ is constructed and verified. Ten elements of $S$ conjugate $G_m$ into ten different groups for $m=3,4,6,8,24$ |
| Lemma 6 | residues; no solution of $a^2+b^2+c^2=7e^2$ with $1\le e\le60$; the norm identity on 300 random orthogonal pairs; none of the 966 pure units is orthogonal to the vector part of one of the 296 elements with real part $\frac12$ |
| Theorem 3 | for $m=3,4,8$ and all 2400 nonzero integer quaternions $\gamma$ with entries between $-3$ and $3$: an explicit $p\in S$ with $pG_mp^{-1}=\gamma G_m\gamma^{-1}$ when $\lvert\gamma\rvert^2\in N_m$, and no such $p$ of denominator at most 24 otherwise; the criterion with $1+u_1$ for 964 unit vectors; the normalisers; five primes for each of $m=3,4,8$ whose quotients lie outside $N_m$ |
| Theorem 4 | $\mathcal J$ and the inversion on the cosets of 60 points for all 77 groups; Lemma 7 for the 77 groups; the example $\langle\omega\rangle$; 25 conjugates for each non-real element of $G_{24}$ |
| Proposition 1 | denominators of all 27752 points; the class map on 20000 random pairs; $\mathcal J$ on all points |
| Theorem 5 | all points of denominator at most 24 for the seven groups and for the 77 groups; the explicit vectors for $G_{24}$ |
| Theorem 6 | the distance formula on 20000 random pairs; the eccentricity on the 1019 points of the hemisphere with denominator at most 9; all distance-preserving self-maps of the 15 and of the 207 hemisphere points of denominator at most 2 and at most 5, which are 48 in both cases and fix the focus |
| Corollary 2 | recentrings that respect the class $\lbrace1,-1\rbrace$ among all 27752 points |

The checks are finite samples. They do not prove that there is no subgroup of order 12, that there are infinitely many inequivalent folds, or that $\mathfrak M_{\mathcal K}$ has no further isometries. These statements rest on the proofs above.
