# Intersections by composing projections: one frame is the limit

Chapter 38 of *Geometric Intuition for Quantum Computing* reads 125 idempotent maps of the 64-point space $\mathbb F_4^3$ as statements about points. Composing two of the maps computes the intersection of their images whenever these meet, and eight of the maps form a Boolean algebra with a negation. The book asks for the same with subspaces in oblique position. This note answers the part of the question that concerns intersections, sums and negation. If projections onto linear subspaces compute all intersections of their images by composition, then the images are spanned by parts of one common basis. For affine subspaces the same holds at every point: the images through the point are spanned, as seen from there, by parts of one basis, which may depend on the point. So over a field with $q$ elements such a family of affine subspaces of $\mathbb F_q^n$ has at most $(q+1)^n$ members, and it has that many only if it consists of all translates of the coordinate subspaces of one coordinate system. For $\mathbb F_4^3$ the bound is 125, out of 485 affine subspaces. The negation of the eight maps extends to all linear subspaces of $\mathbb F_4^3$ in exactly ten ways. On the affine subspaces there is no negation at all.

## 1. The question

[Section 38.59.1.1](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s59-reconstructing-traditional-mathematics-on-closed-4096-and-throat42-coinduction.md#sec-ch38-59-1-1) of the book uses the 4096 *axis-wise* maps

$$
(x_1,x_2,x_3)\mapsto(a_1x_1+b_1,\ a_2x_2+b_2,\ a_3x_3+b_3),\qquad a_i,b_i\in\mathbb F_4,
$$

of the space $\mathbb F_4^3$ with 64 points. A map $P$ is *idempotent* if $P\circ P=P$. Exactly 125 of the 4096 maps are idempotent. Their images are the points, lines, planes and the whole space parallel to the coordinate axes, each once. If the images of two of these maps meet, then the image of $P\circ Q$ is their intersection. So composition is the word "and".

The eight idempotent maps with $b=0$ form the set $\mathcal B_8$. Their images are the eight coordinate subspaces, for example the first axis or the plane $x_1=0$. The book gives them a negation that exchanges a coordinate subspace with the complementary one. With $P\wedge Q=P\circ Q$ and $P\vee Q=\neg(\neg P\wedge\neg Q)$ they satisfy all laws of Boolean algebra, and $P\vee Q$ belongs to the sum of the two subspaces.

$\mathbb F_4^3$ also contains 288 lines and 72 planes in oblique position. Item 1 of the open problem at the end of [Section 38.59.3.2](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s59-reconstructing-traditional-mathematics-on-closed-4096-and-throat42-coinduction.md#sec-ch38-59-3-2) asks how to realise meets and joins of these by composition together with one uniform negation, as $\mathcal B_8$ does. The section observes that every affine subspace is the image of some idempotent affine map if matrices are allowed in place of the multipliers $a_i$. This map is no longer unique, and composition need not give the intersection. Can the maps be chosen so that it always does? For which families of subspaces? Which negations exist?

The answers in brief:

| | linear subspaces of $\mathbb F_4^3$ (44) | affine subspaces of $\mathbb F_4^3$ (485) |
| --- | --- | --- |
| largest families for which composition of affine projections gives every nonempty intersection | 8 members, the coordinate subspaces of one coordinate system | 125 members, their translates |
| number of these families | 1120 | 1120 |
| negations $\neg$ with $\neg(\neg P\wedge\neg Q)=P\vee Q$ | 1288 in all, 10 of them extend the negation of $\mathcal B_8$ | none |
| what can be added to $\mathcal B_8$ without changing its maps | nothing | the 117 other translates of coordinate subspaces, nothing oblique |

The results on intersections hold over every field and in every dimension. The counts and the list of negations are given for finite fields.

## 2. Definitions

**Subspaces.** $K$ is a field, $n\ge1$ and $V=K^n$. For finite $K$ we write $K=\mathbb F_q$. $\mathrm{Sub}(V)$ is the lattice of all linear subspaces, with $\cap$ as meet and $+$ as join. A *flat* is a nonempty affine subspace $F=x+U$. The linear subspace $U=U_F$ is its *direction*, and $\dim F=\dim U$. A flat of dimension $n-1$ is a *hyperplane*. The word *line* means a flat of dimension 1.

**Frames.** For a basis $B=(b_1,\dots,b_n)$ of $V$ and $S\subseteq\lbrace1,\dots,n\rbrace$ let $U_S=U_S(B)$ be the span of all $b_i$ with $i\in S$. These are the $2^n$ *coordinate subspaces* of $B$. Let $S^c$ be the complement of $S$. The *coordinate projection* $\pi_S$ is the linear projection onto $U_S$ with kernel $U_{S^c}$. It satisfies

$$
\pi_S(U_T)=U_{S\cap T}=U_S\cap U_T,\qquad \pi_S\circ\pi_T=\pi_{S\cap T}. \tag{1}
$$

All this depends only on the set $\Phi=\lbrace Kb_1,\dots,Kb_n\rbrace$ of lines, which we call a *frame*. The number of frames of $\mathbb F_q^n$ is $\lvert GL_n(\mathbb F_q)\rvert/((q-1)^nn!)$, because a frame is an unordered basis up to a scalar in each vector.

**Compatible families.** An affine map $P:V\to V$ with $P\circ P=P$ is called an *affine idempotent*. Let $\mathcal F$ be a set of flats, and let every $F\in\mathcal F$ carry an affine idempotent $P_F$ with image $F$. The family is *compatible* if

$$
\mathrm{im}(P_F\circ P_G)=F\cap G\qquad\text{for all }F,G\in\mathcal F\text{ with }F\cap G\ne\varnothing. \tag{2}
$$

Nothing is required for disjoint flats. The image of a map on a nonempty set is not empty, so an empty intersection can never be an image. We regard the maps $P_F$ as a part of the family.

**The family of a frame.** $\mathcal E_\Phi$ is the set of all translates $x+U_S$ of the coordinate subspaces of $\Phi$. Each carries its coordinate projection $y\mapsto x+\pi_S(y-x)$. If $K=\mathbb F_q$, then $\mathcal E_\Phi$ has $\binom nrq^{n-r}$ members of dimension $r$ and $(q+1)^n$ in all.

**The standard basis** is $e_1,\dots,e_n$, and $\mathcal B$ is the family of its $2^n$ coordinate subspaces with their coordinate projections. For $\mathbb F_4^3$ this is $\mathcal B_8$. A flat is *oblique* if its direction is not a coordinate subspace of the standard basis.

**Negations.** A map $\neg$ of a lattice into itself is a *De Morgan negation* if

$$
\neg(\neg P\wedge\neg Q)=P\vee Q\qquad\text{for all }P,Q. \tag{3}
$$

An *anti-automorphism* of a lattice is a bijection that reverses the order in both directions. Let $\neg$ be a De Morgan negation of $\mathrm{Sub}(V)$. A line $p$ through $0$ is an *absolute point* of $\neg$ if $p\subseteq\neg p$. The negation is an *orthocomplementation* if $U\cap\neg U=0$ for all $U$. An orthocomplementation has no absolute points. The name comes from projective geometry, where the lines through $0$ are the points of a projective space. By Lemma 4 below a De Morgan negation of $\mathrm{Sub}(K^3)$ is the same as a *polarity* of the projective plane.

## 3. Results

### One basis for all images

**Theorem 1.** Let $W$ be a vector space of finite dimension over $K$. Let $(P_i)_{i\in I}$ be any family of linear maps $W\to W$ with $P_i^2=P_i$ and images $X_i$. The following are equivalent.

- (a) $\mathrm{im}(P_iP_j)=X_i\cap X_j$ for all $i,j\in I$.
- (b) $P_i(X_j)\subseteq X_j$ for all $i,j\in I$.

If they hold, then $W$ has a basis $B$ such that every $X_i$ is spanned by the vectors of $B$ that it contains.

The maps need not commute, so this is not a statement about simultaneous diagonalisation. In $K^3$ let $P_1$ be the projection onto $Ke_1$ with kernel $\langle e_2,e_3\rangle$ and $P_2$ the projection onto $\langle e_1,e_2\rangle$ with kernel $K(e_1+e_3)$. Both conditions hold, but $P_1P_2e_3=-e_1$ and $P_2P_1e_3=0$.

**Theorem 2 (linear subspaces).** For a set $\mathcal L$ of linear subspaces of $K^n$ the following are equivalent.

- (a) There are affine idempotents $P_U$ with image $U$, for $U\in\mathcal L$, such that $\mathrm{im}(P_U\circ P_W)=U\cap W$ for all $U,W\in\mathcal L$.
- (b) All members of $\mathcal L$ are coordinate subspaces of one basis.
- (c) The sublattice of $\mathrm{Sub}(K^n)$ generated by $\mathcal L$ is distributive.

In this case $\mathcal L$ has at most $\binom nr$ members of dimension $r$ and at most $2^n$ in all. If $\lvert\mathcal L\rvert=2^n$, then $\mathcal L$ consists of all coordinate subspaces of one basis, and the maps in (a) are the coordinate projections.

So $\mathcal B_8$ is as large as possible. In $\mathbb F_4^3$ exactly 1120 sets of eight linear subspaces satisfy the conditions, one for each frame.

### Families of flats

**Theorem 3.** Let $\mathcal F$ be a compatible family of flats in $K^n$.

- (a) For every point $x$ there is a basis $B_x$ such that every member of $\mathcal F$ through $x$ has the form $x+U_S(B_x)$. So at most $\binom nr$ members of dimension $r$ and at most $2^n$ members in all contain $x$.
- (b) If $F_1,\dots,F_k\in\mathcal F$ have a common point, then the image of $P_{F_1}\circ\dots\circ P_{F_k}$ is $F_1\cap\dots\cap F_k$.
- (c) If $K=\mathbb F_q$, then $\mathcal F$ has at most $\binom nrq^{n-r}$ members of dimension $r$ and at most $(q+1)^n$ members in all.
- (d) For every frame $\Phi$ the family $\mathcal E_\Phi$ is compatible.

For $\mathbb F_4^3$ the bounds in (c) are $64,48,12,1$ for $r=0,1,2,3$, with sum 125. The numbers of all flats are $64,336,84,1$, with sum 485. The images of the 125 axis-wise idempotents form the family $\mathcal E_\Phi$ of the standard frame.

**Theorem 4 (largest families).** Let $\mathcal F$ be a compatible family of flats in $\mathbb F_q^n$.

- (a) Let $1\le r\le n-1$, and let $r\ge2$ or $r=n-1$. Suppose that $\mathcal F$ has $\binom nrq^{n-r}$ members of dimension $r$. Then there is exactly one frame $\Phi$ such that all members of $\mathcal F$ belong to $\mathcal E_\Phi$. $\mathcal F$ contains all members of dimension $r$ of $\mathcal E_\Phi$, and every $P_F$ is the coordinate projection of $\Phi$.
- (b) $\lvert\mathcal F\rvert=(q+1)^n$ if and only if $\mathcal F=\mathcal E_\Phi$ for a frame $\Phi$, with the coordinate projections. So there are $\lvert GL_n(\mathbb F_q)\rvert/((q-1)^nn!)$ families of this size. For $\mathbb F_4^3$ the number is $181440/162=1120$.
- (c) For $r=1$ and every $n\ge3$ the conclusion of (a) fails: there are compatible families of $nq^{n-1}$ lines that lie in no $\mathcal E_\Phi$.

Section 8 also gives an example of three lines in a plane which satisfy the conclusion of Theorem 3(a) at every point and carry no compatible idempotents. So Theorem 3(a) is necessary for compatibility and not sufficient.

**Theorem 5 (adding flats to the standard coordinate subspaces).** Let $\pi_i$ be the coordinate projection onto the axis $Ke_i$ and $H_i$ the hyperplane $x_i=0$, for $i=1,\dots,n$.

- (a) Let $n\ge2$. If a flat $A$ satisfies $\pi_i(A)=A\cap Ke_i$ for all $i$, then $A$ is a coordinate subspace.
- (b) A flat $A$ with a suitable idempotent $P_A$ can be added to $\mathcal B$ such that the family stays compatible if and only if $A$ is a translate of a coordinate subspace. The idempotent $P_A$ is then the coordinate projection. All these flats can be added at the same time.
- (c) For every oblique flat $A$ there is an $i$ with $A\cap H_i\ne\varnothing$ and $\pi_{\lbrace i\rbrace^c}(A)\ne H_i\cap A$. So the hyperplanes $H_i$ alone exclude every oblique flat, whatever idempotent it gets.

In $\mathbb F_4^3$ exactly 117 flats can be added to $\mathcal B_8$. An example is the line $\lbrace(t,1,0):t\in\mathbb F_4\rbrace$ with the map $x\mapsto(x_1,1,0)$. It meets the second axis and the plane $x_1=0$ only in $(0,1,0)$, lies in the plane $x_3=0$ and misses the origin, the two other axes and the plane $x_2=0$. If one demands (2) also for empty intersections, nothing can be added to $\mathcal B$: a flat $A$ then has to meet $\lbrace0\rbrace$, so it is linear, and by (b) it already belongs to $\mathcal B$.

### Negations

For vectors $x,y\in\mathbb F_q^n$ consider the forms

$$
\beta(x,y)=\sum_{i=1}^nh_i\sigma(x_i)y_i,\qquad h_1=1, \tag{4}
$$

where either $\sigma=\mathrm{id}$ and all $h_i\in\mathbb F_q\setminus\lbrace0\rbrace$, or $q=q_0^2$ is a square, $\sigma(t)=t^{q_0}$ and all $h_i\in\mathbb F_{q_0}\setminus\lbrace0\rbrace$. For a subspace $U$ write $U^\beta=\lbrace y:\beta(x,y)=0\text{ for all }x\in U\rbrace$.

**Theorem 6.** Consider the De Morgan negations of $\mathrm{Sub}(\mathbb F_q^n)$ that satisfy $\neg U_S=U_{S^c}$ for all coordinate subspaces of the standard basis.

- (a) For $n\ge3$ they are exactly the maps $U\mapsto U^\beta$ with the forms $\beta$ in (4).
- (b) Different parameters $(\sigma,h_2,\dots,h_n)$ give different maps. So for $n\ge3$ there are $(q-1)^{n-1}$ negations if $q$ is not a square, and $(q-1)^{n-1}+(q_0-1)^{n-1}$ if $q=q_0^2$.
- (c) For $n\ge3$ each of them has an absolute point. So none is an orthocomplementation.
- (d) For $\mathbb F_4^3$ there are ten. Nine come from the forms $x_1y_1+h_2x_2y_2+h_3x_3y_3$. Each of these has five absolute points, which lie on a line of the projective plane. One comes from the form $x_1^2y_1+x_2^2y_2+x_3^2y_3$. It has nine absolute points, which do not lie on a line.
- (e) For $n=2$ the number is $I(q-1)$, where $I(m)$ is the number of permutations $f$ of $m$ objects with $f^2=1$. All maps in (a) are among them. For $q\le4$ there are no others, and the formula in (b) remains true. For $q\ge5$ there are others.

**Proposition 1.** Let $q$ be even. Then every De Morgan negation of $\mathrm{Sub}(\mathbb F_q^3)$, whether it extends the coordinate one or not, has an odd number of absolute points. So $\mathrm{Sub}(\mathbb F_q^3)$ has no orthocomplementation.

**Theorem 7.** Let $K$ be any field.

- (a) For a linear subspace $U$ of $V=K^n$ let $r_U(x)=x$ for $x\in U$ and $r_U(x)=0$ otherwise. Then $r_U$ is idempotent with image $U$, and $r_U\circ r_W=r_{U\cap W}$. The map $r_U$ is affine only for $U=0$ and $U=V$.
- (b) Let $n\ge2$, let $\ell$ be a line through $0$ and $P_\ell$ an affine idempotent with image $\ell$. Among the hyperplanes $W$ through $0$ that do not contain $\ell$, only $W=\ker P_\ell$ satisfies $P_\ell(W)=\ell\cap W$. There are at least two such hyperplanes, and $q^{n-1}$ if $K=\mathbb F_q$.
- (c) For $n\ge2$ the lattice of all flats of $K^n$ together with the empty set has no anti-automorphism. So it has no De Morgan negation.
- (d) For $n\ge2$ there are no maps $P_F:K^n\to K^n$ at all, affine or not, such that $P_F(G)=F\cap G$ for all flats $F,G$ of $K^n$ that meet.

By (a) the whole recipe of $\mathcal B_8$ works on all 44 linear subspaces of $\mathbb F_4^3$ if maps are allowed that are not affine. Meets are given by $U\cap W=\mathrm{im}(r_U\circ r_W)$, and joins by $U+W=\neg(\neg U\cap\neg W)$ with any of the ten negations. By (b) no choice of affine idempotents does this. By (d) the trick with $r_U$ has no analogue for flats. It works for linear subspaces because they all contain $0$.

One might hope that longer words such as $P_U\circ P_W\circ P_U$ help where $P_U\circ P_W$ fails. They do so only in one tiny case.

**Proposition 2 (longer words).** Let $n\ge2$. A *word* in two maps $P,Q$ is any composition of at least one factor, each equal to $P$ or $Q$.

- (a) Let $K$ have at least 3 elements, and let $\ell_1,\dots,\ell_4$ be four different lines through $0$ in a common plane. Whatever affine idempotents $P_1,\dots,P_4$ onto them are chosen, there are $i\ne j$ such that no word in $P_i,P_j$ has image $\ell_i\cap\ell_j=0$.
- (b) Let $K=\mathbb F_2$. Idempotents onto all lines through $0$ such that every two of them have a word with image $0$ exist if and only if $n\le3$.
- (c) Affine idempotents $P_U$ onto all linear subspaces $U$ of $K^n$ such that for all $U,W$ some word in $P_U,P_W$ has image $U\cap W$ exist if and only if $K=\mathbb F_2$ and $n=2$. The same is true for all flats of $K^n$ and all nonempty intersections.

## 4. Two lemmas

**Lemma 1.** Let $P(y)=Ly+c$ be an affine idempotent with image $F$, and let $U$ be the direction of $F$.

- (a) $L^2=L$, $\mathrm{im}(L)=U$ and $V=U\oplus\ker L$. For every $x\in F$ and $v\in V$ we have $P(x+v)=x+Lv$. The point $P(y)$ is the only point of $F\cap(y+\ker L)$.
- (b) For every complement $C$ of $U$ there is exactly one affine idempotent with image $F$ whose linear part has kernel $C$. It takes $y$ to the point of $F\cap(y+C)$.
- (c) If $0\in F$, then $P$ is linear.

*Proof.* (a) $P(P(y))=L^2y+Lc+c$ equals $Ly+c$ for all $y$. For $y=0$ we get $Lc=0$, and then $L^2=L$. The image $c+\mathrm{im}(L)$ has direction $\mathrm{im}(L)$, so $\mathrm{im}(L)=U$. An idempotent linear map gives $V=\mathrm{im}(L)\oplus\ker L$. For $x\in F$ we have $P(x)=x$, because $x=P(z)$ for some $z$. So $P(x+v)=P(x)+Lv=x+Lv$. For any $y$ the vector $P(y)-y=L(y-x)-(y-x)$ lies in $\ker L$, so $P(y)\in F\cap(y+\ker L)$. This set has only one point because $U\cap\ker L=0$.

(b) Let $\pi$ be the linear projection onto $U$ with kernel $C$, and $x\in F$. Then $y\mapsto x+\pi(y-x)$ is an affine idempotent with image $F$ and linear part $\pi$. By (a) it is the only one with this kernel. (c) Take $x=0$ in (a). ∎

So an affine idempotent onto $F$ is the same thing as a complement of $U_F$. In a family we write $L_F$ for the linear part of $P_F$ and $C_F=\ker L_F$.

**Lemma 2.** Let $P_F,P_G$ be affine idempotents with images $F,G$, and let $F\cap G\ne\varnothing$. The following are equivalent.

- (a) $\mathrm{im}(P_F\circ P_G)=F\cap G$.
- (b) $L_F(U_G)\subseteq U_G$.
- (c) $U_G=(U_G\cap U_F)\oplus(U_G\cap C_F)$.

*Proof.* Let $z\in F\cap G$. By Lemma 1(a) $\mathrm{im}(P_F\circ P_G)=P_F(z+U_G)=z+L_F(U_G)$, and $F\cap G=z+(U_F\cap U_G)$. So (a) says $L_F(U_G)=U_F\cap U_G$. Here the inclusion $\supseteq$ is always true, since $L_F$ fixes every vector of $U_F$. Also $L_F(U_G)\subseteq U_F$ is always true. So (a) is equivalent to (b). If (b) holds, then $u=L_Fu+(u-L_Fu)$ is a decomposition as in (c) for every $u\in U_G$. The sum in (c) is direct because $U_F\cap C_F=0$. If (c) holds, then $L_F$ fixes the first summand and annihilates the second, and (b) follows. ∎

## 5. Proof of Theorem 1

The equivalence of (a) and (b) is Lemma 2 for the flats $X_i$, which all contain $0$. Now assume (b). We prove the existence of $B$ by induction on $\dim W$. If every $X_i$ is $0$ or $W$, any basis works. Otherwise choose $f\in I$ with $0\ne X_f\ne W$ and put $U=X_f$, $C=\ker P_f$. Then $W=U\oplus C$, and both summands have smaller dimension than $W$.

*Step 1.* By Lemma 2(c) for the pair $(X_f,X_j)$ we have $X_j=(X_j\cap U)\oplus(X_j\cap C)$ for all $j$.

*Step 2 (the part in $U$).* By (b) $P_i(U)\subseteq U$, so $P_i$ restricts to an idempotent map of $U$. The image of this restriction is $X_i\cap U$: it lies in $X_i$ and in $U$, and $P_i$ fixes every vector of $X_i$. Also $P_i(X_j\cap U)\subseteq X_j\cap U$. So the restrictions satisfy (b) on $U$ with the images $X_i\cap U$. By induction $U$ has a basis $B_1$ such that every $X_i\cap U$ is spanned by a part of it.

*Step 3 (the part in $C$).* Put $Q_i=(1-P_f)P_i$.

- $Q_i(W)\subseteq\mathrm{im}(1-P_f)=C$.
- $Q_i^2=(1-P_f)P_iP_i-(1-P_f)P_iP_fP_i=Q_i$. The second term is $0$, because $P_fP_i$ has values in $U$, $P_i(U)\subseteq U$ and $(1-P_f)(U)=0$.
- $Q_i(C)=X_i\cap C$. Indeed $Q_i(U)=0$ for the same reason, so $Q_i(C)=Q_i(W)=(1-P_f)(X_i)$. This lies in $X_i\cap C$ because $P_f(X_i)\subseteq X_i$. Every $c\in X_i\cap C$ satisfies $Q_ic=(1-P_f)c=c$.
- $Q_i(X_j\cap C)\subseteq(1-P_f)(X_j)\subseteq X_j\cap C$.

So the restrictions of the $Q_i$ to $C$ satisfy (b) on $C$ with the images $X_i\cap C$. By induction $C$ has a basis $B_2$ such that every $X_i\cap C$ is spanned by a part of it.

*Step 4.* $B=B_1\cup B_2$ is a basis of $W$. By Step 1 $X_i$ is spanned by $B_1\cap X_i$ and $B_2\cap X_i$. ∎

## 6. Proof of Theorem 2

**Lemma 3.** Let $\mathcal L$ be a distributive sublattice of $\mathrm{Sub}(V)$. Then $\lvert\mathcal L\rvert\le2^n$, and $V$ has a basis such that every member of $\mathcal L$ is spanned by a part of it.

*Proof.* We may add $0$ and $V$ to $\mathcal L$: the distributive law $X\cap(Y+Z)=(X\cap Y)+(X\cap Z)$ is clear if one of $X,Y,Z$ is $0$ or $V$. Call $j\in\mathcal L$ *irreducible* if $j\ne0$ and $j=X+Y$ with $X,Y\in\mathcal L$ implies $j=X$ or $j=Y$. Let $J$ be the set of irreducible members.

(i) *Every $X\in\mathcal L$ is the sum of the $j\in J$ with $j\subseteq X$.* This follows by induction on $\dim X$: if $X\ne0$ is not irreducible, it is the sum of two smaller members.

(ii) *If $j\in J$ and $j\subseteq X_1+\dots+X_k$ with $X_i\in\mathcal L$, then $j\subseteq X_i$ for some $i$.* For $k=2$ we have $j=j\cap(X_1+X_2)=(j\cap X_1)+(j\cap X_2)$, so $j=j\cap X_1$ or $j=j\cap X_2$. Use induction on $k$.

(iii) *$\lvert J\rvert\le n$ and $\lvert\mathcal L\rvert\le2^n$.* Let $j_1,\dots,j_m\in J$ be different and ordered by dimension. Put $D_k=j_1+\dots+j_k$. If $j_k\subseteq D_{k-1}$, then $j_k\subseteq j_a$ for some $a < k$ by (ii). Then $\dim j_k\ge\dim j_a$ gives $j_k=j_a$, a contradiction. So $D_{k-1}\ne D_k$ for all $k$, and $m\le\dim D_m\le n$. By (i) a member $X$ is determined by the set of all $j\in J$ in it.

(iv) *The basis.* Let $j_1,\dots,j_m$ now be all elements of $J$, ordered as before. For $j\in J$ let $j'$ be the sum of all $X\in\mathcal L$ with $X\subsetneq j$. There are finitely many of them, and $j$ is irreducible, so $j'\ne j$. Choose $C_j$ with $j=j'\oplus C_j$. By (i) $j_k'$ is a sum of irreducible members of smaller dimension than $j_k$, so $j_k'\subseteq D_{k-1}$ and $D_k=D_{k-1}+C_{j_k}$. By (iii) $D_{k-1}\cap j_k$ is a member of $\mathcal L$ different from $j_k$, so it lies in $j_k'$. Hence $D_{k-1}\cap C_{j_k}\subseteq j_k'\cap C_{j_k}=0$. It follows that $V=D_m$ is the direct sum of all $C_j$. By induction on $\dim j$ every $j\in J$ is the sum of the $C_{i}$ with $i\in J$, $i\subseteq j$: this holds for all irreducible members of $j'$, and $j=j'+C_j$. By (i) every $X\in\mathcal L$ is the sum of the $C_j$ with $j\subseteq X$. The union of bases of all $C_j$ is the basis we want. ∎

*Proof of Theorem 2.* By Lemma 1(c) the idempotents in (a) are linear. So (a) ⇒ (b) is Theorem 1. For (b) ⇒ (a) take the coordinate projections and (1). For (b) ⇒ (c) note that $U_S\cap U_T=U_{S\cap T}$ and $U_S+U_T=U_{S\cup T}$. So the coordinate subspaces form a lattice isomorphic to the lattice of subsets of $\lbrace1,\dots,n\rbrace$, which is distributive, and the lattice generated by $\mathcal L$ lies in it. (c) ⇒ (b) is Lemma 3.

The bounds follow from (b). Let $\lvert\mathcal L\rvert=2^n$. Then all coordinate subspaces of the basis are members. Let $P$ be the idempotent of $U_S$ and $c\notin S$. For $a\in S$ the hyperplane $U_{\lbrace a\rbrace^c}$ is a member, it contains $b_c$, and by Lemma 2(b) it is mapped into itself. So $Pb_c\in U_{\lbrace a\rbrace^c}\cap U_S=U_{S\setminus\lbrace a\rbrace}$ for all $a\in S$, and therefore $Pb_c=0$. If $S=\varnothing$, this is trivial. So $U_{S^c}\subseteq\ker P$. The dimensions agree, and $P=\pi_S$. ∎

**Remark (a second way to Theorem 1).** If $P_i$ maps two subspaces into themselves, it also maps their sum and their intersection into themselves. So every $P_i$ maps every member of the lattice $\mathcal L$ generated by the $X_j$ into itself. If $x\in X_i$ and $x=y+z$ with $y\in Y$, $z\in Z$, $Y,Z\in\mathcal L$, then $x=P_ix=P_iy+P_iz$ with $P_iy\in X_i\cap Y$ and $P_iz\in X_i\cap Z$. Hence $X_i\cap(Y+Z)=(X_i\cap Y)+(X_i\cap Z)$ for all $Y,Z\in\mathcal L$. In lattice theory it is known that the elements of a modular lattice with this property form a distributive sublattice, whose members are called neutral. So $\mathcal L$ is distributive, and Lemma 3 gives the basis. The proof in Section 5 does not use this fact.

## 7. Proof of Theorem 3

(a) By Lemma 1(a) $P_F(x+v)=x+L_Fv$ for every member $F$ through $x$. Any two members through $x$ meet, so by Lemma 2 the linear idempotents $L_F$ with the images $U_F$ satisfy condition (b) of Theorem 1. The basis given there is $B_x$.

(b) Let $x$ be a common point. Put $Y_k=U_{F_k}$ and $Y_j=U_{F_j}\cap Y_{j+1}$ for $j < k$. $Y_{j+1}$ is an intersection of directions $U_{F_i}$, and $L_{F_j}$ maps each of these into itself by Lemma 2. So $L_{F_j}(Y_{j+1})\subseteq U_{F_j}\cap Y_{j+1}$, and equality holds because $L_{F_j}$ fixes every vector of $U_{F_j}$. By induction the image of the word is $x+Y_1$, which is $F_1\cap\dots\cap F_k$.

(c) Let $N_r$ be the number of members of dimension $r$. Each has $q^r$ points. Counting the pairs of a point and a member of dimension $r$ through it gives $N_rq^r\le q^n\binom nr$ by (a). The sum over $r$ is $(q+1)^n$ by the binomial theorem.

(d) If $x+U_S$ and $y+U_T$ have a common point $z$, then by (1) the first projection maps $z+U_T$ onto $z+U_{S\cap T}$, and this is the intersection. ∎

An axis-wise map of $\mathbb F_4^3$ is idempotent exactly if every pair $(a_i,b_i)$ is $(1,0)$ or $(0,b)$. Its image is then a translate of a coordinate subspace, and its linear part is the coordinate projection. So these 125 maps are the projections of $\mathcal E_\Phi$ for the standard frame.

## 8. Largest families

*Proof of Theorem 4(a).* Let $\mathcal F$ have $\binom nrq^{n-r}$ members of dimension $r$, which we call $r$-members. Then equality holds in the count of Section 7, so exactly $\binom nr$ $r$-members pass through every point $x$. By Theorem 3(a) these are all $x+U_S(B_x)$ with $\lvert S\rvert=r$. Let $\Phi(x)$ be the frame of $B_x$. We use sets $S$ with $r$ elements throughout. Since $1\le r\le n-1$, the intersection of all $S$ that contain a given $c$ is $\lbrace c\rbrace$. So $Kb_c$ is the intersection of all $U_S$ with $c\in S$.

*Step 1: kernels.* Let $F=x+U_S(B_x)$. Then $C_F=U_{S^c}(B_x)$. To see this let $c\notin S$, $s\in S$ and $T=(S\setminus\lbrace s\rbrace)\cup\lbrace c\rbrace$. Then $x+U_T$ is a member and $L_F(U_T)\subseteq U_T\cap U_S=U_{S\setminus\lbrace s\rbrace}$ by Lemma 2. So $L_Fb_c\in U_{S\setminus\lbrace s\rbrace}$ for all $s\in S$, and $L_Fb_c=0$. The dimensions agree.

*Step 2: the frame does not depend on the point if $r\ge2$.* Let $b_c$ be a vector of $B_x$ and $y=x+tb_c$ with $t\in\mathbb F_q$. For $c\in S$ the member $F=x+U_S(B_x)$ contains $y$. So its direction $U_S(B_x)$ is a coordinate subspace of $B_y$, and by Step 1 for both points its kernel $U_{S^c}(B_x)$ is one as well. Intersections of coordinate subspaces of $B_y$ are coordinate subspaces of $B_y$. The line $Kb_c$ is the intersection of all $U_S(B_x)$ with $c\in S$. For $d\ne c$ the line $Kb_d$ is the intersection of all $U_{S^c}(B_x)$ with $c\in S$ and $d\notin S$. Indeed the sets $S^c$ that occur are all sets with $n-r$ elements that contain $d$ and not $c$. For $e\ne c,d$ there is one without $e$, because $n-r\le n-2$. So all lines of $\Phi(x)$ belong to $\Phi(y)$, and $\Phi(y)=\Phi(x)$. Any two points are joined by at most $n$ such steps. So $\Phi(x)=\Phi$ for all $x$. The $r$-members are all translates of the $r$-dimensional coordinate subspaces of $\Phi$, with the coordinate projections.

*Step 2′: the same conclusion if $r=n-1$.* Choose one hyperplane from $\mathcal F$ for each direction $W_1,\dots,W_D$ that occurs. Hyperplanes with different directions meet. So their linear parts satisfy (b) of Theorem 1, and the $W_a$ are different coordinate hyperplanes of one basis $B$. Hence $D\le n$. There are at most $q$ parallel hyperplanes in each direction and $nq$ in all. So $D=n$, all translates occur, and we can number the directions such that $W_a=U_{\lbrace a\rbrace^c}(B)$. Let $H\in\mathcal F$ have the direction $W_a$ and let $b\ne a$. By Lemma 2(c) $W_b=(W_b\cap W_a)\oplus(W_b\cap C_H)$. Since $\dim(W_b\cap W_a)=n-2$ and $\dim C_H=1$, it follows that $C_H\subseteq W_b$. So $C_H$ lies in the intersection of all $W_b$ with $b\ne a$, which is $Kb_a$. All hyperplanes of $\mathcal F$ carry the coordinate projections of the frame $\Phi$ of $B$.

*Step 3: all other members.* Let $G\in\mathcal F$, $Y=U_G$ and $z\in G$. For every $S$ the flat $z+U_S$ is a member with the linear part $\pi_S$. By Lemma 2 $\pi_S(Y)\subseteq Y$. By (1) and since $\lbrace c\rbrace$ is an intersection of sets $S$, also $\pi_{\lbrace c\rbrace}(Y)\subseteq Y$ for every $c$. Every $y\in Y$ is the sum of the vectors $\pi_{\lbrace c\rbrace}(y)$, so $Y$ is a coordinate subspace $U_T$. Let $c\notin T$. For every $S$ that contains $c$, Lemma 2 for the pair $(G,z+U_S)$ gives $L_G(U_S)\subseteq U_S$. So $L_Gb_c\in U_S\cap U_T=U_{S\cap T}$. The intersection over all these $S$ is $U_{\lbrace c\rbrace\cap T}=0$. So $U_{T^c}\subseteq C_G$, the dimensions agree, and $P_G$ is the coordinate projection.

The frame is unique, because its $r$-dimensional coordinate subspaces are the directions of the $r$-members and determine its lines.

*Proof of (b).* $\mathcal E_\Phi$ is compatible by Theorem 3(d) and has $(q+1)^n$ members. Conversely let $\lvert\mathcal F\rvert=(q+1)^n$. By Theorem 3(c) all bounds are attained. For $n\ge2$ part (a) with $r=n-1$ gives $\mathcal F\subseteq\mathcal E_\Phi$, and the sizes agree. For $n=1$ there are only the $q$ points and $V$, each with one possible idempotent. Different frames give different families, because the frame can be recovered from the family. The number of frames was given in Section 2, and $\lvert GL_3(\mathbb F_4)\rvert=63\cdot60\cdot48=181440$.

*Proof of (c): Example 1.* Let $n\ge3$ and $H=\langle e_1,\dots,e_{n-1}\rangle$. For every $c\in\mathbb F_q$ choose a basis $f_1(c),\dots,f_{n-1}(c)$ of $H$. Take

- all lines with direction $Ke_n$, each with the kernel $H$;
- in every layer $H+ce_n$ all lines with a direction $Kf_i(c)$, each with the kernel spanned by $e_n$ and the $f_k(c)$ with $k\ne i$.

Two different lines of the family that meet have different directions, and they are two lines of one layer or a line of a layer and a line with direction $Ke_n$. In both cases the direction of each lies in the kernel of the other. So the linear part of each maps the direction of the other to $0$, and the family is compatible by Lemma 2. The number of lines is $q^{n-1}+q\cdot(n-1)q^{n-2}=nq^{n-1}$. Now take $f_i(0)=e_i$ for all $i$. For $c\ne0$ take $f_2(c)=e_1+e_2$ and $f_i(c)=e_i$ for $i\ne2$. Then $n+1$ directions occur, and the family lies in no $\mathcal E_\Phi$. ∎

In $\mathbb F_2^3$ there are 280 compatible families of 12 lines, and only 28 of them come from frames. The number 28 is the number of frames. The number 280 is the result of a computation.

**Example 2.** In $K^2$ consider the lines $x_2=0$, $x_1=0$ and $(1,0)+K(1,1)$. They meet in three different points, and at every point at most two of them meet. So the conclusion of Theorem 3(a) holds at every point. If they were members of a compatible family, then by Lemma 2(c) the kernel of the first line would contain the directions of the two others. But it has dimension 1.

## 9. Proof of Theorem 5

Let $Y$ be the direction of $A$, and let $S$ be the set of all $i$ with $e_i\in Y$.

(a) $\pi_i(A)$ is not empty, so $A\cap Ke_i$ contains a vector $a_i=t_ie_i$. We have $\pi_i(A)=a_i+\pi_i(Y)$ and $A\cap Ke_i=a_i+(Y\cap Ke_i)$, so $\pi_i(Y)=Y\cap Ke_i$ for all $i$. Every $y\in Y$ is the sum of the $\pi_i(y)$, so $Y=U_S$. It remains to show $0\in A$. If two indices $j\ne k$ are not in $S$, then $t_je_j-t_ke_k\in U_S$, so $t_j=0$ and $0=a_j\in A$. If exactly one index $j$ is not in $S$, choose $k\in S$. Then $a_j-a_k\in U_S$ and $a_k\in U_S$, so $t_j=0$ again. If $S$ contains all indices, then $A=V$.

(c) Suppose that $A\cap H_i=\varnothing$ or $\pi_{\lbrace i\rbrace^c}(A)=H_i\cap A$ for every $i$. We show that $Y$ is a coordinate subspace. If $Y\not\subseteq H_i$, then the $i$-th coordinate takes all values on $A$, and $A$ meets $H_i$. By Lemma 2(c) for the pair $(H_i,A)$ we get $Y=(Y\cap H_i)\oplus(Y\cap Ke_i)$, and hence $e_i\in Y$. So for every $i$ either $e_i\in Y$ or $Y\subseteq H_i$. This means $Y=U_S$.

(b) Every flat that can be added is a translate of a coordinate subspace by (c). By Theorem 3(d) all of them together form the compatible family $\mathcal E_\Phi$ of the standard frame, which contains $\mathcal B$. Now let $A$ with direction $U_S$ be added with an idempotent $P_A$, and let $c\notin S$. For $i\in S$ the flat $A$ meets $H_i$, and Lemma 2 for the pair $(A,H_i)$ gives $L_A(H_i)\subseteq H_i$. So $L_Ae_c\in H_i\cap U_S=U_{S\setminus\lbrace i\rbrace}$ for all $i\in S$, and $L_Ae_c=0$. Hence $C_A=U_{S^c}$. ∎

For $n=1$ part (a) is false: every point $A$ of $K^1$ satisfies $\pi_1(A)=A$.

## 10. Negations

**Lemma 4.** A map $\neg$ of a lattice into itself is a De Morgan negation if and only if it is an anti-automorphism with $\neg\neg P=P$ for all $P$.

*Proof.* Let (3) hold. With $Q=P$ we get $\neg\neg P=P$. So $\neg$ is bijective, and applying it to (3) gives $\neg P\wedge\neg Q=\neg(P\vee Q)$. If $P\le Q$, then $\neg Q=\neg P\wedge\neg Q\le\neg P$. So $\neg$ reverses the order, and so does its inverse $\neg$. Conversely, an anti-automorphism exchanges meets and joins, so $\neg(\neg P\wedge\neg Q)=\neg\neg P\vee\neg\neg Q=P\vee Q$. ∎

**Lemma 5.** Let $n\ge2$. For a De Morgan negation of $\mathrm{Sub}(K^n)$ let $\varphi$ be its restriction to the lines through $0$. Then $\varphi$ takes these lines to hyperplanes through $0$, and

$$
p\subseteq\varphi(p')\iff p'\subseteq\varphi(p)\qquad\text{for all lines }p,p'\text{ through }0. \tag{5}
$$

Conversely, every map $\varphi$ from the lines through $0$ to the hyperplanes through $0$ with (5) comes from exactly one De Morgan negation. It takes $U$ to the intersection of all $\varphi(p)$ with $p\subseteq U$.

*Proof.* By Lemma 4 $\neg$ takes atoms to coatoms, and $p\subseteq\neg p'$ implies $p'=\neg\neg p'\subseteq\neg p$. This gives (5). $U$ is the join of the lines $p\subseteq U$, so $\neg U$ is the meet of the $\varphi(p)$.

Now let $\varphi$ satisfy (5), and define $\neg U$ as stated. For a line $p$ this gives $\neg p=\varphi(p)$. Clearly $\neg$ reverses the order. If $p\subseteq U$, then $p'\subseteq\varphi(p)$ for all $p'\subseteq\neg U$, so $p\subseteq\varphi(p')$ for all these $p'$ and $p\subseteq\neg\neg U$. So $U\subseteq\neg\neg U$. It remains to show $\dim\neg U=n-\dim U$ for all $U$, because then $\neg\neg U=U$, and Lemma 4 applies.

Choose subspaces $0=U_0\subset U_1\subset\dots\subset U_n=V$ with $\dim U_k=k$ such that $U$ is one of them, and let $U_k=U_{k-1}+p_k$ with lines $p_k$. Then $\neg U_k=\neg U_{k-1}\cap\varphi(p_k)$. Indeed let $r$ be a line in the right-hand side. By (5) $\varphi(r)$ contains $p_k$ and all lines of $U_{k-1}$, so it contains $U_k$. By (5) again, $r\subseteq\varphi(p)$ for all $p\subseteq U_k$. So the dimension of $\neg U_k$ drops by at most 1 in every step. It begins with $\dim\neg U_0=n$. At the end $\neg V=0$, because a line $r\subseteq\neg V$ would satisfy $p\subseteq\varphi(r)$ for all lines $p$, but $\varphi(r)\ne V$. So it drops by exactly 1 in each of the $n$ steps. ∎

*Proof of Theorem 6(a).* Let $\neg$ be a De Morgan negation of $\mathrm{Sub}(\mathbb F_q^n)$ with $\neg U_S=U_{S^c}$, and let $n\ge3$. For a subspace $U$ let $U^\circ$ be the space of all linear forms on $V$ that vanish on $U$. Then $U\mapsto(\neg U)^\circ$ is an isomorphism of the lattice $\mathrm{Sub}(V)$ onto the lattice $\mathrm{Sub}(V^\vee)$, where $V^\vee$ is the dual space. By the fundamental theorem of projective geometry, which needs $n\ge3$, it is induced by a bijective additive map $T:V\to V^\vee$ with $T(ax)=\sigma(a)T(x)$ for an automorphism $\sigma$ of $\mathbb F_q$. Put $\beta(x,y)=T(x)(y)$. Then $\neg U=U^\beta$. Write $\beta(x,y)=\sum_{i,j}\sigma(x_i)g_{ij}y_j$. The condition $\neg(Ke_i)=H_i$ says that $g_{ij}=0$ for $i\ne j$ and $g_{ii}\ne0$. Put $g_i=g_{ii}$.

By (5) $\beta(x,y)=0$ if and only if $\beta(y,x)=0$. Take $x=e_1+ae_2$ and $y=e_1+be_2$ with $a\ne0$, and put $c=-g_1/g_2$. Then $\beta(x,y)=0$ means $b=c/\sigma(a)$, and $\beta(y,x)=0$ means $\sigma(b)=c/a$. So

$$
\frac c{\sigma(a)}=\frac{\sigma^{-1}(c)}{\sigma^{-1}(a)}\qquad\text{for all }a\ne0.
$$

For $a=1$ this gives $\sigma(c)=c$, and then $\sigma(a)=\sigma^{-1}(a)$ for all $a$. So $\sigma^2=1$, and $g_2/g_1=-1/c$ is fixed by $\sigma$. The same holds for every $g_i/g_1$. Dividing $\beta$ by $g_1$ does not change $U^\beta$, so we may take $h_i=g_i/g_1$. The group of automorphisms of $\mathbb F_q$ is cyclic. It contains an element $\sigma\ne1$ with $\sigma^2=1$ only if $q=q_0^2$ is a square, and then it is $t\mapsto t^{q_0}$ with the fixed field $\mathbb F_{q_0}$.

Conversely let $\beta$ be as in (4), with any $n\ge2$. Then $\sigma(\beta(x,y))=\beta(y,x)$. So the map $\varphi(Kx)=(Kx)^\beta$ satisfies (5). Its De Morgan negation in Lemma 5 is $U\mapsto U^\beta$, and it takes $U_S$ to $U_{S^c}$.

*Proof of (b).* The space $(K(e_1+ae_i))^\beta\cap\langle e_1,e_i\rangle$ is spanned by $-h_i\sigma(a)e_1+e_i$. So the map $U\mapsto U^\beta$ determines $h_i\sigma(a)$ for all $a$. With $a=1$ we get $h_i$, and then $\sigma$. This also holds for $n=2$.

*Proof of (c).* We look for $x\ne0$ with $\beta(x,x)=0$. If $\sigma\ne1$, take $x=e_1+te_2$ with $t^{q_0+1}=-1/h_2$. This is possible because $t\mapsto t^{q_0+1}$ maps $\mathbb F_q\setminus\lbrace0\rbrace$ onto $\mathbb F_{q_0}\setminus\lbrace0\rbrace$. Let $\sigma=1$. If $q$ is even, every $h_i$ is a square, and $\sum h_ix_i^2$ is the square of a linear form. If $q$ is odd, then $x_1^2$ and $-h_3-h_2x_2^2$ each take $(q+1)/2$ values. Two sets of this size have a common element, so $x_1^2+h_2x_2^2+h_3=0$ has a solution, and $x=x_1e_1+x_2e_2+e_3$ works. For an absolute point $p$ we have $p\cap\neg p=p\ne0$.

*Proof of (d).* The number is $3^2+1^2=10$. For $\sigma=1$ the absolute points are the solutions of $\sum h_ix_i^2=(\sum\sqrt{h_i}x_i)^2=0$. They form a line of the projective plane, with 5 points. For $\sigma(t)=t^2$ we have $\beta(x,x)=x_1^3+x_2^3+x_3^3$, and $t^3=1$ for all $t\ne0$. So $x$ is a solution exactly if the number of its nonzero coordinates is even. That gives $3\cdot9=27$ nonzero vectors and 9 points. A line has only 5 points.

*Proof of (e).* $\mathrm{Sub}(\mathbb F_q^2)$ consists of $0$, $V$ and the $q+1$ lines through $0$, which are also the hyperplanes. By Lemma 5 the De Morgan negations are the permutations $\varphi$ of these lines with $\varphi^2=1$. The condition is that $\varphi$ exchanges $Ke_1$ and $Ke_2$. The other $q-1$ lines are free, which gives $I(q-1)$. The maps in (a) are among them. By (b) their number is $1,2,4$ for $q=2,3,4$, and $I(1)=1$, $I(2)=2$, $I(3)=4$. Now let $q\ge5$ and $m=q-1$. Counting the identity and the transpositions gives $I(m)\ge1+\frac{m(m-1)}2\ge1+\frac{3m}2$. The number of the maps in (a) is $m$, or $m+(q_0-1)$ if $q=q_0^2$. In the second case $q_0\ge3$ and $q_0-1=\frac m{q_0+1}\le\frac m4$. So it is smaller than $I(m)$. ∎

*Proof of Proposition 1.* Put $N=q^2+q+1$. Let $A$ be the matrix with rows and columns indexed by the $N$ lines through $0$ in $\mathbb F_q^3$, with $A_{pr}=1$ if $r\subseteq\neg p$ and $A_{pr}=0$ otherwise. It is symmetric by (5), and its trace is the number of absolute points. The entry $(A^2)_{pr}$ is the number of lines in $\neg p\cap\neg r$, which is $q+1$ for $p=r$ and $1$ otherwise. So $\mathrm{tr}(A^2)=N(q+1)$, and this is odd for even $q$. On the other hand $\mathrm{tr}(A^2)=\sum_pA_{pp}^2+2\sum_{p\lt r}A_{pr}^2$ has the same parity as $\mathrm{tr}A$. ∎

The argument uses only counts of points and lines, so it holds for every projective plane of even order.

## 11. Other maps and longer words

*Proof of Theorem 7.* (a) If $x\in W$, then $r_U(r_W(x))=r_U(x)$, which is $x$ for $x\in U\cap W$ and $0$ otherwise. If $x\notin W$, then $r_U(r_W(x))=r_U(0)=0$. For $U=W$ this shows that $r_U$ is idempotent. Now let $0\ne U\ne V$, and choose $u\in U$ with $u\ne0$ and $v\notin U$. Then $u+v\notin U$, so $r_U(u+v)-r_U(v)=0$, but $r_U(u)-r_U(0)=u$. For an affine map these two differences are equal.

(b) $P_\ell$ is linear by Lemma 1(c). If $\ell\not\subseteq W$, the condition says $P_\ell(W)=0$, so $W\subseteq\ker P_\ell$. Both have dimension $n-1$. The hyperplanes through $0$ that do not contain $\ell$ are the complements of $\ell$. If $u$ spans $\ell$ and $H$ is one of them, the others are the images of $H$ under $h\mapsto h+f(h)u$ with linear forms $f\ne0$ on $H$. So there is more than one, and there are $q^{n-1}$ for $K=\mathbb F_q$.

(c) Suppose that $\alpha$ is an anti-automorphism. Maximal chains from $\varnothing$ to a flat $F$ have $\dim F+1$ steps, and maximal chains from $F$ to $V$ have $n-\dim F$ steps. So $\alpha$ takes flats of dimension $d$ to flats of dimension $n-1-d$, for $0\le d\le n-1$. Let $H\ne H'$ be two parallel hyperplanes. They are the images of two points $p\ne p'$. The meet of $H$ and $H'$ is the image of the join of $p$ and $p'$, which is a flat of dimension 1. So this meet has dimension $n-2\ge0$. But $H\cap H'=\varnothing$. By Lemma 4 there is no De Morgan negation.

(d) Let $F$ be a flat of dimension 1, $f_1\ne f_2$ two of its points and $x\notin F$. Let $G_k$ be the flat of dimension 1 through $x$ and $f_k$. Then $F\cap G_k=\lbrace f_k\rbrace$. So $P_F(x)$ would have to be $f_1$ and $f_2$. ∎

If $K=\mathbb F_q$, part (c) can also be seen from numbers: there are $q^n$ points and $q(q^n-1)/(q-1)$ hyperplanes. For $\mathbb F_4^3$ these numbers are 64 and 84.

*Proof of Proposition 2.* All idempotents onto subspaces that contain $0$ are linear. Let $\ell=Ku$ be a line through $0$ and $P_\ell$ an idempotent onto it. Then $P_\ell x=f_\ell(x)u$ with a linear form $f_\ell$ and $f_\ell(u)=1$.

*Two lines.* Let $m=Kv$ be another line through $0$ with $P_mx=f_m(x)v$. We say that $\ell$ *kills* $m$ if $m\subseteq\ker P_\ell$, that is $f_\ell(v)=0$. If $\ell$ kills $m$, then $P_\ell P_m=0$ has the image $0$. If neither kills the other, then $f_\ell(v)\ne0$ and $f_m(u)\ne0$, and every word in $P_\ell,P_m$ is a nonzero multiple of $P_\ell$, $P_m$, $P_\ell P_m$ or $P_mP_\ell$. None of these is $0$. So a word with the image $0$ exists exactly if one of the two lines kills the other.

(a) Let $T$ be the plane. $\ker P_i\cap T$ has dimension 1, because $\ell_i\not\subseteq\ker P_i$. So each of the four lines kills at most one of the others. That makes at most 4 pairs, but there are 6.

(b) Let $K=\mathbb F_2$. We identify a line through $0$ with its nonzero vector $u$ and write $f_u$ for its form, so $f_u(u)=1$. There are $N=2^n-1$ lines. Each kills $2^{n-1}-1=\frac{N-1}2$ others. Suppose that in every pair one kills the other. There are $\frac{N(N-1)}2$ pairs, so in every pair exactly one kills the other:

$$
f_u(v)+f_v(u)=1\qquad\text{for all nonzero }u\ne v. \tag{6}
$$

Let $u\ne v$ be nonzero, $T=\lbrace0,u,v,u+v\rbrace$ and $w\notin T$. By (6)

$$
f_{u+v}(w)=1+f_w(u+v)=1+f_w(u)+f_w(v)=1+f_u(w)+f_v(w).
$$

So the linear form $f_{u+v}+f_u+f_v$ takes the value 1 at every $w\notin T$. For $n\ge4$ there are $w,w'$ such that $w$, $w'$ and $w+w'$ are not in $T$. This contradicts $1+1=0$. For $n=2$ let the three lines kill each other in a cycle: this is a valid choice, because the kernel of the projection onto a line can be any other line. For $n=3$ identify $\mathbb F_2^3$ with the field $\mathbb F_2(\alpha)$, $\alpha^3=\alpha+1$. The nonzero vectors are $\alpha^i$ with $i$ modulo 7. Since $\alpha+\alpha^2=\alpha^4$, the vectors $0,\alpha,\alpha^2,\alpha^4$ form a plane. Let the kernel for $\alpha^i$ be the plane that contains $\alpha^{i+1},\alpha^{i+2},\alpha^{i+4}$. It does not contain $\alpha^i$. For $i\ne j$ exactly one of $j-i$ and $i-j$ is $1$, $2$ or $4$ modulo 7. So in every pair one line kills the other.

(c) If $K$ has at least 3 elements, a plane in $K^n$ contains at least four lines through $0$, and (a) applies. Let $K=\mathbb F_2$. For $n=2$ the choice in (b) works, because pairs with $0$ or $V$ are trivial. Let $n\ge3$ and suppose that the idempotents exist. By (b) $n=3$, but we only use $n\ge3$ and (6).

Let $W$ be a hyperplane through $0$, let $m$ be the nonzero vector in $\ker P_W$, and let $u\notin W$. Then $P_Wu=u+m$, because $u+m\in W$ and $m\in\ker P_W$. Let $s=f_u(P_Wu)=1+f_u(m)$. We have $P_uP_WP_u=sP_u$. If $s=1$, then every word that contains $P_u$ is one of $P_u$, $P_uP_W$, $P_WP_u$ and $P_WP_uP_W$. None of these is $0$, because $f_u(P_Wu)\ne0$. The only other word is $P_W$, and its image $W$ is not $0$. So a word with the image $0=Ku\cap W$ exists only if $s=0$, that is $f_u(m)=1$. We have shown: if $f_u(m)=0$, then $u\in W$.

Let $S$ be the set of all nonzero $u$ with $f_u(m)=0$. Then $m\notin S$, and by (6) $S$ consists of all nonzero $u\ne m$ with $f_m(u)=1$. These are $2^{n-1}-1\ge3$ vectors. They all lie in $W$, which has $2^{n-1}-1$ nonzero vectors. So $S=W\setminus\lbrace0\rbrace$. Let $u\ne v$ be in $S$. Then $u+v\in W\setminus\lbrace0\rbrace=S$, but $f_m(u+v)=1+1=0$, a contradiction.

For flats, consider first $K=\mathbb F_2$ and $n=2$. Give every flat the linear part of the idempotent chosen for its direction. If two flats have a common point $z$, then by Lemma 1(a) the image of a word is $z$ plus the image of the word in the linear parts, so the statement for linear subspaces carries over. In all other cases the flats that contain $0$ already give a contradiction. ∎

## 12. Earlier work

Sources marked † were not consulted. They are cited for well-known results.

- **The axis-wise maps.** The number 125, the distribution $64,48,12,1$ and the fact that composition computes intersections for axis-wise idempotents are known. They have been checked by the Lean kernel: [`idempotents_card`](https://github.com/the-omega-institute/trureturing/blob/c4b73cc19cb6901e90445fc71e381814ec37bba8/D5/S3/Quantum/Algebra/AffineWalsh/FiniteAffine.lean#L474) and [`idempotents_by_rank`](https://github.com/the-omega-institute/trureturing/blob/c4b73cc19cb6901e90445fc71e381814ec37bba8/D5/S3/Quantum/Algebra/AffineWalsh/FiniteAffine.lean#L526) for $\mathbb F_4^3$, [`commute_tfae`](https://github.com/the-omega-institute/trureturing/blob/c4b73cc19cb6901e90445fc71e381814ec37bba8/D5/S3/Algebra/AxiswiseAffineIdempotents.lean#L214) and [`through_boolean`](https://github.com/the-omega-institute/trureturing/blob/c4b73cc19cb6901e90445fc71e381814ec37bba8/D5/S3/Algebra/AxiswiseAffineIdempotents.lean#L534) for any number of axes, the first over rings and the second over commutative rings. `commute_tfae` contains Theorem 3(d) for the standard frame. The other results of this note are written proofs. A keyword search of the same library found no declaration that states one of them.
- **Distributive lattices of subspaces.** Lemma 3 and the equivalence of (b) and (c) in Theorem 2 are known. They are used in the theory of Koszul algebras: A. Polishchuk and L. Positselski, *Quadratic Algebras*, University Lecture Series 37, American Mathematical Society, 2005, Chapter 1, Section 7, [doi:10.1090/ulect/037](https://doi.org/10.1090/ulect/037)†. T. Raedschelders and M. Van den Bergh, *The Manin Hopf algebra of a Koszul Artin–Schelter regular algebra is quasi-hereditary*, [arXiv:1509.03157](https://arxiv.org/abs/1509.03157), quote the existence of the basis from that section as Proposition 2.3.1. L. Positselski and A. Vishik, *Koszul duality and Galois cohomology*, Math. Res. Lett. 2 (1995), 771–781, [arXiv:alg-geom/9507010](https://arxiv.org/abs/alg-geom/9507010), Section 2, state the equivalence for finitely many subspaces. For neutral elements see G. Grätzer, *Lattice Theory: Foundation*, Birkhäuser, 2011, Chapter III, [doi:10.1007/978-3-0348-0018-1](https://doi.org/10.1007/978-3-0348-0018-1)†.
- **The bound $\binom nr$.** For members of a single dimension $r$ it also follows from the version for subspaces of the theorem of Bollobás on two families of sets. For different members $U,W$ of dimension $r$ in a compatible linear family we have $U\cap\ker P_U=0$ and $W\cap\ker P_U\ne0$, and this is the hypothesis of that theorem. See B. Bollobás, *On generalized graphs*, Acta Math. Acad. Sci. Hungar. 16 (1965), 447–452, [doi:10.1007/BF01904851](https://doi.org/10.1007/BF01904851)†; L. Lovász, *Flats in matroids and geometric graphs*, in: Combinatorial Surveys (Proc. 6th British Combinatorial Conf.), Academic Press, 1977, 45–86†; P. Frankl, *An extremal problem for two families of sets*, European J. Combin. 3 (1982), 125–127, [doi:10.1016/S0195-6698(82)80025-5](https://doi.org/10.1016/S0195-6698%2882%2980025-5)†. Theorem 1 says more, because it gives one basis for the members of all dimensions.
- **Polarities and forms.** The proof of Theorem 6(a) follows the usual route from anti-automorphisms to forms: G. Birkhoff and J. von Neumann, *The logic of quantum mechanics*, Ann. of Math. 37 (1936), 823–843, [doi:10.2307/1968621](https://doi.org/10.2307/1968621)†; R. Baer, *Linear Algebra and Projective Geometry*, Academic Press, 1952†. The fundamental theorem of projective geometry is in E. Artin, *Geometric Algebra*, Interscience, 1957, Chapter II, [doi:10.1002/9781118164518](https://doi.org/10.1002/9781118164518)†. The condition on the coordinate subspaces makes the form diagonal, and the count follows.
- **Absolute points.** Every polarity of a projective plane of order $m$ has at least $m+1$ absolute points: R. Baer, *Polarities in finite projective planes*, Bull. Amer. Math. Soc. 52 (1946), 77–93, [doi:10.1090/S0002-9904-1946-08506-7](https://doi.org/10.1090/S0002-9904-1946-08506-7)†. P. Dembowski, *Finite Geometries*, Springer, 1968, Section 3.3, [doi:10.1007/978-3-642-62012-6](https://doi.org/10.1007/978-3-642-62012-6), states this as result 2. His result 7 says that the plane over $\mathbb F_q$ has only polarities with $q+1$ and, for square $q$, with $q^{3/2}+1$ absolute points. For $q=4$ these numbers are 5 and 9. So Proposition 1 is known, and only the short proof is given here.
- **No orthocomplementation.** $\mathrm{Sub}(\mathbb F_q^n)$ with $n\ge2$ has an orthocomplementation only for $n=2$ and odd $q$. This is Theorem 13 of I. Chajda and H. Länger, *The lattice of subspaces of a vector space over a finite field*, Soft Computing 23 (2019), 3261–3267, [doi:10.1007/s00500-019-03866-y](https://doi.org/10.1007/s00500-019-03866-y), who attribute it to J.-P. Eckmann and Ph. Ch. Zabey, *Impossibility of quantum mechanics in a Hilbert space over a finite field*, Helv. Phys. Acta 42 (1969), 420–424†. The last sentence of Theorem 6(c) and of Proposition 1 are special cases. The book states the case $\mathbb F_4^3$ as well.

What this note adds is Theorem 1 for arbitrary families of projections that need not commute and whose images need not form a lattice, the bound $(q+1)^n$ for flats with the description of all families that attain it, the examples that show where rigidity ends, the answer to which flats can be added to $\mathcal B$, the explicit list of negations that extend the coordinate one, and Proposition 2. The tools are elementary or classical. The search for earlier sources was short. We found no source that states these results, and claim no priority.

## 13. What remains open

- For $r=1$ and $n\ge3$ we do not know all compatible families with $nq^{n-1}$ lines. Example 1 gives many of them, and the program finds 280 in $\mathbb F_2^3$. We have no formula for their number.
- Theorem 4 describes the largest compatible families. We did not classify the compatible families to which no further flat can be added.
- Proposition 2 concerns words in the two projections of the two subspaces. With further maps as letters the question changes, because every flat is the image of some affine idempotent. A useful question would have to restrict the letters or ask for one rule that works for all pairs.
- Item 1 of the problem in Section 38.59.3.2 also asks for a consequence relation with several truth values and for a statement about realizability. This note does not touch these questions.

## 14. Finite checks

The program [intersections-by-composing-projections.py](intersections-by-composing-projections.py) uses only the Python standard library and integer arithmetic. It reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/intersections-by-composing-projections.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `149 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs 10 to 16 seconds of processor time.

Compatibility is always tested by the definition (2), with images computed point by point. The polarities are found by a search over all maps with property (5) and only then compared with the forms (4).

| Statement | Range checked |
| --- | --- |
| Lemma 1 | all affine maps of $\mathbb F_2^2,\mathbb F_3^2,\mathbb F_4^2,\mathbb F_2^3$ |
| Lemma 2 | the equivalence of (a), (b) and (c) for all ordered pairs of affine idempotents with images that meet, in $\mathbb F_2^3,\mathbb F_3^2,\mathbb F_4^2$ |
| Theorem 1 | all 364, 8658 and 81760 maximal compatible systems of proper nonzero subspaces of $\mathbb F_q^3$ for $q=2,3,4$; the example of projections that do not commute for these $q$ |
| Theorem 2 | all $2^{14}$ sets of proper nonzero subspaces of $\mathbb F_2^3$: the three conditions hold for the same 904 sets; the largest sets for $\mathbb F_q^3$, $q=2,3,4$ |
| Theorem 3 | the numbers for $\mathbb F_4^3$; the 4096 axis-wise maps; all $125^2$ pairs and all $125^3$ words of length 3 of the 125 idempotents |
| Theorem 4(a) | all compatible families of flats of dimension $r=n-1$ with the largest number of members, for $\mathbb F_q^2$ with $q=2,3,4$, $\mathbb F_2^3$ and $\mathbb F_3^3$ |
| Theorem 4(b) | all largest families for $\mathbb F_2^2,\mathbb F_3^2,\mathbb F_4^2,\mathbb F_2^3$: they have $9,16,25,27$ members, and there are $3,6,10,28$ of them; the numbers of frames also for $\mathbb F_3^3,\mathbb F_2^4,\mathbb F_4^3$ |
| Theorem 4(c), Examples | the 280 families of 12 lines in $\mathbb F_2^3$; Example 1 for $q=2,3,4$ with $n=3$ and $q=2,3$ with $n=4$; Example 2 for $q=2,3,4$ |
| Theorem 5 | every flat with each of its idempotents in $\mathbb F_4^3,\mathbb F_3^3,\mathbb F_2^4,\mathbb F_4^2$; the example for $n=1$ in $\mathbb F_3^1$ |
| Lemma 4 | all self-maps of $\mathrm{Sub}(\mathbb F_2^2)$, $\mathrm{Sub}(\mathbb F_3^2)$, the Boolean lattice with 4 elements and the lattice $N_5$ |
| Lemma 5 | all polarities for $\mathbb F_2^3$ and $\mathbb F_3^3$; those that extend the coordinate negation for $\mathbb F_2^4$ and $\mathbb F_3^4$ |
| Theorem 6 | all maps with (5) that extend the coordinate negation, for $n=3$ and $q\le9$ and for $n=4$ and $q\le4$: there are $1,4,10,16,36,49,68$ and $1,8,28$; for $\mathbb F_4^3$ identity (3) on all pairs of subspaces; $n=2$ and $q\le9$ |
| Proposition 1 | all 28 polarities for $q=2$ and all 1288 for $q=4$, of which 1008 have 5 absolute points and 280 have 9 |
| Theorem 7 | (a) for $\mathbb F_4^3$; (b) for all lines and idempotents in $\mathbb F_4^3,\mathbb F_3^3,\mathbb F_2^4$; the counts in (c) for six spaces; (d) for $\mathbb F_2^2,\mathbb F_3^2,\mathbb F_4^2,\mathbb F_2^3,\mathbb F_4^3$ |
| Proposition 2 | (a) all choices for four lines in $\mathbb F_q^2$, $q=3,4,5$, and in $\mathbb F_4^3$; (b) and (c) all choices for $\mathbb F_2^2$ and $\mathbb F_2^3$; (b) for $\mathbb F_2^4$; the flats of $\mathbb F_2^2$ |

The computation covers only these cases. For $\mathbb F_4^3$ and $\mathbb F_3^3$ the program does not search for the largest families among all flats, so the bound 125 and the number 1120 rest on the proofs of Theorems 3 and 4. The case $2\le r\le n-2$ of Theorem 4(a), which begins with $n=4$, is not checked by the program. The proofs do not use the computation. Outside this section, the only statement that rests on computation alone is the number 280 in Section 8. The numbers 28 and 1288 of all polarities also follow from the classification by forms: there are $q^2(q-1)(q^3-1)$ invertible symmetric $3\times3$ matrices over $\mathbb F_q$, and $3024/3+280=1288$ for $q=4$, where 280 is the number of invertible Hermitian matrices. The program checks these counts of matrices. Theorem 6(a) uses the fundamental theorem of projective geometry, which is quoted without proof. In the cases listed above the search confirms the result without that theorem.
