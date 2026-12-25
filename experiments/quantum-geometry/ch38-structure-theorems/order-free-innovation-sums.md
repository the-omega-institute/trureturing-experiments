# Which sums of Gram–Schmidt innovations do not depend on the order

Vectors are absorbed one at a time into a growing subspace that starts from a seed vector. Each new vector has an innovation: the fraction of its squared length that is orthogonal to the subspace already built. A clock adds up a fixed function $f$ of these innovations. This note determines when the total does not depend on the order in which the vectors arrive. If the history may contain arbitrary combinations of vectors already absorbed, only counting the new dimensions works. If every vector brings a new direction, the order-free clocks are exactly those whose increments obey a multiplicative law on a specific set of pairs. Over the real numbers, in dimension at least 3, this forces $f(t)=f(1)+\lambda\log t$ for monotone $f$. Over the rationals, with the dot product and the seed $(1,0,\dots,0)$, it forces a weighted count of prime factors, $f(t)=f(1)+\sum_pc_pv_p(t)$, in every dimension from 4 on. In $\mathbb Q^3$ with the same seed there are other order-free clocks, and their totals are not even functions of the number of vectors and the Gram determinant. Over $\mathbb Q(\sqrt2)$ this happens in every dimension from 3 on, for a suitable form. For the plain sum of the innovations the exact range is given.

## 1. The question

[Section 38.13](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s13-self-contained-observer-definition-and-observer-is-universe.md) of *Geometric Intuition for Quantum Computing* describes an observer whose structure core $\mathcal K_0$ grows from the seed $o=(1,0,0,0)$ of $\mathbb Q^4$ with the standard inner product. A pairwise orthogonal basis of the span of the core is kept. A candidate $x$ has the residual $x_\perp$ against that span and the rational Schur innovation

$$
\Delta\mathcal I_{\mathrm{Schur}}(x\mid\mathcal K_0)=\frac{\langle x_\perp,x_\perp\rangle}{\langle x,x\rangle}\in\mathbb Q\cap[0,1].
$$

Section 38.13.2 defines structural proper time by summing these increments, together with topological increments, over the steps of the growth:

$$
\tau(\mathfrak O)\equiv\mathcal I_{\mathrm{struct}}(\mathcal K_0):=\sum_{\text{step}}\bigl(\Delta\mathcal I_{\mathrm{Schur}}+\alpha_{\mathrm{topo}}\,\Delta\mathcal I_{\mathrm{topo}}\bigr).
$$

It calls $\tau$ the total rational structural information crystallized inside $\mathcal K_0$. The notation suggests that the total depends only on the core. It does not. With $x=(1,1,0,0)$ and $y=(1,1,1,0)$ the order $(x,y)$ gives $\tfrac12+\tfrac13=\tfrac56$, and the order $(y,x)$ gives $\tfrac23+\tfrac14=\tfrac{11}{12}$. Both histories end with the same span.

So the question is which increments $f(\Delta\mathcal I_{\mathrm{Schur}})$ give an order-free total. It has three parts.

- (A) Which $f$ work when the history may contain redundant candidates, that is, vectors already in the span? The section's growth operator admits them, with the Schur increment 0.
- (B) Which $f$ work when every vector brings a new direction?
- (C) How far can the plain sum $\sum t_i$ move when the order changes?

The answers are as follows.

- (A) Only counting works. The function $f$ must take the value $f(1)$ at every nonzero innovation that occurs, and then the total is $f(1)$ times the number of new dimensions (Theorem A). Invariance under swapping the last two vectors of every list already forces this. So does the demand that, on lists without redundant vectors, the total depend only on the final span. Rescanning the seed or a vector absorbed before is harmless (Remark A.1). The redundant vectors that leave only counting are combinations of several absorbed ones.
- (B) The order-free clocks are those for which $\chi=f-f(1)$ satisfies $\chi(as)=\chi(a)+\chi(s)$ on *linked pairs* (Theorem B1). Every multiplicative $\chi$ works, and then the total is $nf(1)+\chi(D)$, where $D$ is the normalized Gram determinant (Corollary B2). These are all the order-free clocks in three cases: in dimension at least 3 if every positive element of the field is a square, as in $\mathbb R$ (Theorem B6); in $\mathbb Q^N$ with the dot product and the seed $(1,0,\dots,0)$ for every $N\ge4$, which includes the setting of the section (Proposition B9); and, for every seed, in $K^4$ with the dot product over any ordered field $K$ and in every quaternion algebra over $K$ whose norm is positive definite (Theorem B10). Over $\mathbb R$ with $f$ monotone they are $f(t)=f(1)+\lambda\log t$. In $\mathbb Q^3$ with the seed $(1,0,0)$, and in $\mathbb Q(\sqrt2)^N$ with a suitable form for every $N\ge3$, there are order-free clocks that are not multiplicative on the values that occur, and their totals are not functions of $n$ and $D$ (Examples B4 and B5).
- (C) For $f(t)=t$ and a history without redundant vectors, the total satisfies $nD^{1/n}\le T\le n-1+D$. Both bounds are attained, and over $\mathbb R$ every value in between occurs (Theorem C).

Section 11 states what this means for structural time.

## 2. Definitions and results

**Setting.** $K$ is an ordered field. $V$ is a $K$-vector space of dimension at least 2, possibly infinite. $B$ is a symmetric bilinear form on $V$ whose quadratic form $q(x)=B(x,x)$ is positive definite: $q(x)>0$ for $x\ne0$. A seed $o\ne0$ is fixed, and $M=o^\perp=\lbrace x\in V:B(x,o)=0\rbrace$.

**Residuals and innovations.** For a finite-dimensional subspace $U$ and $x\in V$ there is exactly one decomposition $x=P_Ux+\operatorname{res}_Ux$ with $P_Ux\in U$ and $\operatorname{res}_Ux\perp U$ (Section 3). For $x\ne0$ the *innovation* of $x$ over $U$ is

$$
t(x\mid U)=\frac{q(\operatorname{res}_Ux)}{q(x)} .
$$

**Lists.** A *list* $L=(x_1,\dots,x_n)$ is a finite sequence of nonzero vectors. Put $W_0=Ko$, $W_i=W_{i-1}+Kx_i$ and $t_i=t(x_i\mid W_{i-1})$. The list is *admissible* if $o,x_1,\dots,x_n$ are linearly independent. Its *normalized Gram determinant* is

$$
D(L)=\frac{\det G(o,x_1,\dots,x_n)}{q(o)\,q(x_1)\cdots q(x_n)},
$$

where $G(v_0,\dots,v_n)$ is the Gram matrix $\bigl(B(v_j,v_k)\bigr)_{j,k}$.

**Clocks.** $A$ is an abelian group, and $f:[0,1]\cap K\to A$ is a map with $f(0)=0$. The *total* of $f$ on $L$ is $T_f(L)=f(t_1)+\dots+f(t_n)$. Let $\mathcal F$ be a family of lists that is closed under permuting the entries of a list, such as all lists or all admissible lists. $T_f$ is *order-free on $\mathcal F$* if $T_f(L)=T_f(\pi L)$ for every $L\in\mathcal F$ and every permutation $\pi$ of its entries.

**Attained values.** $S$ is the set of nonzero innovations $t_i$ over all lists and all indices. Lemma 0 below shows $1\in S$ and $S\subseteq(0,1]$. On $S$ put $\chi=f-f(1)$.

**Linked pairs.** A *linked triple* $(U,x,p)$ consists of

- a finite-dimensional subspace $U$ that contains $o$,
- a vector $x\notin U$,
- a vector $p\in U^\perp$ with $p\notin U+Kx$.

Its *linked pair* is $(a,s)=\bigl(t(x\mid U),t(p\mid U+Kx)\bigr)$. The *linked law* for $\chi$ is $\chi(as)=\chi(a)+\chi(s)$ for every linked pair $(a,s)$.

A field is *Euclidean* if it is ordered and every positive element is a square. Examples are $\mathbb R$ and the real closed fields. For a prime $p$, $v_p$ is the $p$-adic valuation of a nonzero rational number.

### Results

**Lemma 3 (Gram product).** For every list, $t_1t_2\cdots t_n=D(L)$. Moreover $D(L)>0$ if and only if $L$ is admissible. The set $S$ equals the set of innovations of admissible lists, and also equals $\lbrace t(x\mid U):U\ni o\text{ finite-dimensional},\ x\notin U\rbrace$ (Lemma 0).

**Theorem A (all lists).** The following are equivalent.

1. $T_f$ is order-free on all lists.
2. $T_f(y_1,\dots,y_k,x,z)=T_f(y_1,\dots,y_k,z,x)$ for every list, that is, $T_f$ is invariant under swapping the last two entries.
3. $T_f(L)=T_f(L')$ whenever $L$ and $L'$ are admissible and have the same final span $W_n(L)=W_{n'}(L')$.
4. $f(a)=f(1)$ for every $a\in S$.

If they hold, then $T_f(L)=(\dim W_n-1)f(1)$ for every list.

**Remark A.1 (repeats are harmless).** Let $L'$ be an admissible list, and let $L$ arise from $L'$ by inserting, at any places, nonzero multiples of the seed and nonzero multiples of entries that occur earlier. Then $T_f(L)=T_f(L')$ for every $f$. Consequently a clock that is order-free on admissible lists has the same total on $L$ in every order.

**Results B (admissible lists).** Lemma 4 below shows: if $(U,x,p)$ is a linked triple with pair $(a,s)$, then $t(x\mid U+Kp)=as$, and $a$, $s$ and $as$ lie in $S$.

- **Theorem B1.** $T_f$ is order-free on admissible lists if and only if $\chi$ satisfies the linked law. It is enough that $T_f$ be invariant under swapping the last two entries of admissible lists. Then $T_f(L)=nf(1)+\sum_i\chi(t_i)$ for admissible $L$.
- **Corollary B2.** (a) If $\chi(ab)=\chi(a)+\chi(b)$ whenever $a$, $b$ and $ab$ lie in $S$, then $T_f$ is order-free on admissible lists. (b) If $\chi$ is the restriction to $S$ of a homomorphism $\tilde\chi:G\to A$, where $G$ is a subgroup of the multiplicative group $K^\times$ containing $S$, then $T_f(L)=nf(1)+\tilde\chi(D(L))$ for every admissible $L$.
- **Proposition B3.** Let $\varepsilon:K^\times\to E$ be a homomorphism to an abelian group that is constant, with value $e_M$, on $q(M\setminus0)$. Let $\varphi:E\to A$ be any map with $\varphi(0)=0$, and let $f(t)=\varphi(\varepsilon(t))$ for $t\ne0$. Then $T_f(L)=\sum_i\varphi\bigl(e_M-\varepsilon(q(x_i))\bigr)$ for every admissible $L$. In particular $T_f$ is order-free on admissible lists.
- **Example B4.** Let $V=\mathbb Q^3$ with the dot product and $o=e_0$. The clock $f(t)=1$ if $t\ne0$ and $v_3(t)$ is odd, $f(t)=0$ otherwise, with values in $\mathbb Z$, has $T_f(L)=\lvert\lbrace i:v_3(q(x_i))\text{ odd}\rbrace\rvert$ for admissible $L$. So it is order-free on admissible lists. The lists $((1,1,1),(1,1,-1))$ and $((0,1,0),(2,1,2))$ both have $n=2$ and $D=\tfrac49$, but their totals are 2 and 0. Hence $T_f$ is not a function of $(n,D)$. Also $\tfrac23$ and $\tfrac49$ lie in $S$, and $\chi(\tfrac23)+\chi(\tfrac23)=2\ne0=\chi(\tfrac49)$.
- **Example B5.** Let $K=\mathbb Q(\sqrt2)$ with the order of $\mathbb R$, let $3\le N\le\infty$, and let $V=K^N$ (finitely supported vectors if $N=\infty$) with $q(x)=x_0^2+\sqrt2\sum_{i\ge1}x_i^2$ and $o=e_0$. Let $\sigma$ be the automorphism with $\sigma(\sqrt2)=-\sqrt2$. The clock $f(t)=1$ if $t\ne0$ and $\sigma(t)<0$, $f(t)=0$ otherwise, has $T_f(L)=\lvert\lbrace i:\sigma(q(x_i))>0\rbrace\rvert$ for admissible $L$. It is order-free on admissible lists, and it is not a function of $(n,D)$. With $a=\sqrt2/(4+\sqrt2)$ both $a$ and $a^2=1/(9+4\sqrt2)$ lie in $S$, and $\chi(a)+\chi(a)=2\ne0=\chi(a^2)$.
- **Theorem B6.** If $K$ is Euclidean and $\dim V\ge3$, then $S=(0,1]\cap K$ and every pair in $S\times S$ is linked. Hence $T_f$ is order-free on admissible lists if and only if $f=f(1)+\tilde\chi$ on $(0,1]\cap K$ for a homomorphism $\tilde\chi:K_{>0}^\times\to A$. This homomorphism is unique, and $T_f(L)=nf(1)+\tilde\chi(D(L))$.
- **Corollary B6.1.** Let $K=A=\mathbb R$ and $\dim V\ge3$. If $f$ is monotone on $(0,1]$, then $T_f$ is order-free on admissible lists if and only if $f(t)=f(1)+\lambda\log t$ on $(0,1]$ for some $\lambda\in\mathbb R$. Then $T_f(L)=nf(1)+\lambda\log D(L)$. The same holds for Lebesgue measurable $f$, by the theorem of Banach and Sierpiński cited in Section 12.
- **Proposition B8.** Let $V=\mathbb Q^4$ with the dot product and any seed $o$. Then $S=\lbrace 1/(1+c):c\text{ a sum of three squares in }\mathbb Q\rbrace$, and $v_2(t)\ge-2$ for every $t\in S$, with equality for $t=\tfrac34$. So the clock $f(t)=2+v_2(t)$ for $t\ne0$, $f(0)=0$, takes only nonnegative integer values on the innovations that occur, and $T_f(L)=2n+v_2(D(L))$ for admissible $L$. This clock is not constant on $S$.
- **Proposition B9.** Let $N\ge4$, let $V=\mathbb Q^N$ with the dot product, and let $o=e_0$. If $N\ge5$, then $S=(0,1]\cap\mathbb Q$; for $N=4$ the set $S$ is given in B8. $T_f$ is order-free on admissible lists if and only if there are elements $c_p\in A$, one for each prime $p$, with $f(t)=f(1)+\sum_pc_pv_p(t)$ for all $t\in S$. The $c_p$ are unique and may be arbitrary, and $T_f(L)=nf(1)+\sum_pc_pv_p(D(L))$. For $N=4$ all this holds for every seed.
- **Theorem B10.** Let $V$ be a quaternion algebra over $K$ (defined in Section 9) whose norm form $N(x)=x\bar x$ is positive definite, with $q(x)=N(x)$ and any seed $o$. This includes $K^4$ with the dot product for every ordered field $K$. The set $\Gamma=q(V\setminus0)$ is a subgroup of $K^\times$ that contains $S$. $T_f$ is order-free on admissible lists if and only if $\chi$ is the restriction to $S$ of a homomorphism $\tilde\chi:\Gamma\to A$. It is enough that $T_f(x,z)=T_f(z,x)$ for all admissible lists $(x,z)$ of length 2. Then $T_f(L)=nf(1)+\tilde\chi(D(L))$.

So for the dot product on $\mathbb Q^N$ with the seed $e_0$ it is known in which dimensions every order-free clock is multiplicative. For $N=2$ admissible lists have at most one entry, so every $f$ is order-free, multiplicative or not. For $N=3$ there are order-free clocks that are not multiplicative (B4). For $N\ge4$ there are none (B9).

**Theorem C (the plain sum).** Let $f(t)=t$, so that $T=t_1+\dots+t_n$, and let $D=t_1\cdots t_n$.

- **Theorem C1.** For any $t_1,\dots,t_n\in[0,1]\cap K$, $T\le n-1+D$, with equality if and only if at most one $t_i$ differs from 1. By Lemma 3 this holds for every list, admissible or not.
- **Theorem C2.** For admissible lists with $n\ge1$, $D\le(T/n)^n$, with equality if and only if $t_1=\dots=t_n$. Where $D$ has a positive $n$-th root in $K$, this reads $nD^{1/n}\le T$.
- **Theorem C3.** Let $K=\mathbb R$, $n\ge1$, $\dim V\ge n+1$ and $D\in(0,1]$. The set of totals $T(L)$ over admissible lists $L$ of length $n$ with $D(L)=D$ is exactly the interval $[nD^{1/n},n-1+D]$.

**Open question.** For which other spaces over fields that are not Euclidean is every solution of the linked law the restriction of a homomorphism? B5 shows that a large dimension alone is not enough. Over $\mathbb Q$ the question is not settled here for spaces that none of B4, B9 and B10 covers, for example $\mathbb Q^5$ with the dot product and the seed $(1,1,0,0,0)$.

The following table collects the examples. All of them use the seed $e_0$ and the dot product unless stated.

| Space | Lists | Innovations | Plain sum | Other clock |
| --- | --- | --- | --- | --- |
| $\mathbb Q^4$ | $(x,y)$ and $(y,x)$, $x=(1,1,0,0)$, $y=(1,1,1,0)$ | $(\tfrac12,\tfrac13)$ and $(\tfrac23,\tfrac14)$ | $\tfrac56$ and $\tfrac{11}{12}$ | |
| $\mathbb Q^4$ | $(h_1,g_{120})$ and $(g_{120},h_1)$, $h_1=(1,1,0,0)$, $g_{120}=(1,1,1,1)$ | $(\tfrac12,\tfrac12)$ and $(\tfrac34,\tfrac13)$ | $1$ and $\tfrac{13}{12}$ | |
| $\mathbb Q^3$ | $((1,1,1),(1,1,-1))$ and $((0,1,0),(2,1,2))$ | $(\tfrac23,\tfrac23)$ and $(1,\tfrac49)$ | | B4: 2 and 0 |
| $\mathbb Q(\sqrt2)^N$, form of B5 | $(2e_0+e_1,2e_0+e_2)$ and $(e_2,2\sqrt2e_0+e_1+2\sqrt2e_2)$ | $(a,a)$ and $(1,a^2)$ | | B5: 2 and 0 |

## 3. Residuals and five lemmas

**Projections.** Let $U$ be finite-dimensional with a basis $u_1,\dots,u_k$. Gram–Schmidt gives $u_j'=u_j-\sum_{l<j}\frac{B(u_j,u_l')}{q(u_l')}u_l'$. Here $u_j'\ne0$, because $u_j$ is not in $\operatorname{span}(u_1,\dots,u_{j-1})=\operatorname{span}(u_1',\dots,u_{j-1}')$, so each division is by some $q(u_l')>0$. The $u_j'$ are pairwise orthogonal. Put $P_Ux=\sum_j\frac{B(x,u_j')}{q(u_j')}u_j'$ and $\operatorname{res}_Ux=x-P_Ux$. Then $\operatorname{res}_Ux\perp U$. A decomposition $x=u+r$ with $u\in U$ and $r\perp U$ is unique, because $U\cap U^\perp=0$ by definiteness. So $P_U$ does not depend on the basis, and:

- (P1) $q(x)=q(P_Ux)+q(\operatorname{res}_Ux)$;
- (P2) $\operatorname{res}_Ux=0$ if and only if $x\in U$, and $\operatorname{res}_Ux=x$ if and only if $x\perp U$;
- (P3) if $U\subseteq U'$ with $U'$ finite-dimensional, then $\operatorname{res}_{U'}x=\operatorname{res}_{U'}(\operatorname{res}_Ux)$, because $\operatorname{res}_{U'}$ is linear and kills $P_Ux\in U'$.

By (P1) and (P2), $t(x\mid U)\in[0,1]$, $t(x\mid U)=0$ if and only if $x\in U$, and $t(x\mid U)=1$ if and only if $q(P_Ux)=0$, that is, if and only if $x\perp U$. No completeness of $V$ is needed, since only finite-dimensional subspaces are projected on.

**Lemma 0 (attained values).** $S=\lbrace t(x\mid U):U\ni o\text{ finite-dimensional},\ x\notin U\rbrace$, and this is also the set of innovations of admissible lists. Moreover $1\in S$.

*Proof.* If $t_i(L)\ne0$, then $U=W_{i-1}$ is finite-dimensional, contains $o$ and does not contain $x_i$. Conversely, let $U\ni o$ be finite-dimensional and $x\notin U$. Extend $o$ to a basis $o,y_1,\dots,y_k$ of $U$. The list $(y_1,\dots,y_k,x)$ is admissible, has $W_k=U$, and its last innovation is $t(x\mid U)$. An admissible list has only nonzero innovations, because $x_i\notin W_{i-1}$. Finally, $\dim V\ge2$ gives some $y\notin Ko$. Then $m=\operatorname{res}_{Ko}y$ is nonzero and lies in $M$, so $m\notin Ko$ and $t(m\mid Ko)=1$. ∎

**Lemma 1 (factorization).** Let $U\subseteq U'$ be finite-dimensional and $x\notin U$. Then $t(x\mid U')=t(x\mid U)t(\operatorname{res}_Ux\mid U')$.

*Proof.* Put $r=\operatorname{res}_Ux$, which is nonzero by (P2). By (P3), $\operatorname{res}_{U'}x=\operatorname{res}_{U'}r$. Hence

$$
\frac{q(\operatorname{res}_{U'}x)}{q(x)}=\frac{q(r)}{q(x)}\cdot\frac{q(\operatorname{res}_{U'}r)}{q(r)} .
$$

∎

**Lemma 2 (symmetry).** Let $U$ be finite-dimensional and let $p,r\in U^\perp$ be nonzero. Then

$$
t(p\mid U+Kr)=t(r\mid U+Kp)=1-\frac{B(p,r)^2}{q(p)\,q(r)} .
$$

*Proof.* Put $c=B(p,r)/q(r)$. The vector $p-cr$ is orthogonal to $U$, because $p$ and $r$ are, and $B(p-cr,r)=0$. Since $cr\in U+Kr$, uniqueness of the decomposition gives $\operatorname{res}_{U+Kr}p=p-cr$. Its form value is $q(p)-2cB(p,r)+c^2q(r)=q(p)-B(p,r)^2/q(r)$. Dividing by $q(p)$ gives the formula, which is symmetric in $p$ and $r$. ∎

**Lemma 3 (Gram product).** For every list, $\prod_it_i=D(L)$, and $D(L)>0$ if and only if $L$ is admissible.

*Proof.* Write $v_0=o$ and $v_i=x_i$.

*Dependent lists.* A nontrivial relation $\sum_kc_kv_k=0$ gives $Gc=0$, because $(Gc)_j=B(v_j,\sum_kc_kv_k)$. So $\det G=0$ and $D(L)=0$. Let $i$ be the least index for which $v_0,\dots,v_i$ are dependent. Then $i\ge1$ because $o\ne0$, and $x_i\in W_{i-1}$, so $t_i=0$. Both sides vanish.

*Admissible lists.* Put $r_0=o$ and $r_i=\operatorname{res}_{W_{i-1}}x_i$. By induction $W_i=\operatorname{span}(r_0,\dots,r_i)$, since $x_i-r_i\in W_{i-1}$. The $r_i$ are pairwise orthogonal, since $r_i\perp W_{i-1}\ni r_j$ for $j<i$. So $x_i=r_i+\sum_{j<i}c_{ij}r_j$, that is, $(v_0,\dots,v_n)=(r_0,\dots,r_n)C$ with $C$ upper unitriangular. Hence $G(v)=C^{\mathsf T}\operatorname{diag}\bigl(q(r_0),\dots,q(r_n)\bigr)C$, so $\det G(v)=q(o)\prod_iq(r_i)>0$ and $D(L)=\prod_iq(r_i)/q(x_i)=\prod_it_i$. ∎

**Lemma 4 (linked triples).** Let $(U,x,p)$ be a linked triple with pair $(a,s)$. Then $t(x\mid U+Kp)=as$. Moreover $a$, $s$ and $as$ lie in $S$.

*Proof.* Put $r=\operatorname{res}_Ux$. It is nonzero and lies in $U^\perp$, and so does $p$, which is nonzero because $p\notin U+Kx$. Lemma 1 for $U\subseteq U+Kp$, then Lemma 2, give

$$
t(x\mid U+Kp)=a\,t(r\mid U+Kp)=a\,t(p\mid U+Kr)=a\,t(p\mid U+Kx).
$$

The last step uses $U+Kr=U+Kx$. Membership in $S$ follows from Lemma 0 once $x\notin U+Kp$ is checked. Suppose $x=u+cp$ with $u\in U$. Then $c\ne0$ because $x\notin U$, so $p=c^{-1}(x-u)\in U+Kx$, a contradiction. ∎

## 4. The plain sum depends on the order

In this section $V=\mathbb Q^4$ with the dot product and $o=e_0=(1,0,0,0)$.

**Example 1.** Let $x=(1,1,0,0)$ and $y=(1,1,1,0)$. In the order $(x,y)$ the residuals are $e_1$ and $e_2$, and the innovations are $\tfrac12$ and $\tfrac13$, with sum $\tfrac56$. In the order $(y,x)$ the first residual is $(0,1,1,0)$, with innovation $\tfrac23$. The second residual is $(0,\tfrac12,-\tfrac12,0)$, with $q=\tfrac12$ and innovation $\tfrac14$. The sum is $\tfrac{11}{12}$. In both orders the product is $\tfrac16=D$.

**Example 2 (vectors of Section 38.13).** After the seed, the worked trace of Section 38.13.4 scans $h_1=(1,1,0,0)$ and $h_2=(1,0,1,0)$. Their residuals against $Ke_0$ are $e_1$ and $e_2$, which are orthogonal, so both orders give $\tfrac12+\tfrac12$. The same trace produces the vector $g_{120}=(1,1,1,1)$ by its ternary transport. The order $(h_1,g_{120})$ gives $\tfrac12+\tfrac12=1$. The order $(g_{120},h_1)$ gives $\tfrac34+\tfrac13=\tfrac{13}{12}$. The two histories absorb the same vectors and end with the same span.

**Example 3.** Take $x$ and $y$ from Example 1 and $z=(1,1,1,1)$. The six orders give the sums $\tfrac{13}{12},\tfrac76,\tfrac76,\tfrac76,\tfrac54,\tfrac{11}9$. The product of the innovations is $\tfrac1{24}=D$ in every order, as Lemma 3 says.

So with $f(t)=t$ the total is a property of the ordered history and not of the set of absorbed vectors.

## 5. Proof of Theorem A

*(4) implies (1), (3) and the formula.* By Lemma 0, $t_i\ne0$ if and only if $x_i\notin W_{i-1}$, which holds if and only if $\dim W_i=\dim W_{i-1}+1$. So exactly $\dim W_n-1$ indices have $t_i\ne0$. Each of them contributes $f(1)$ and the others contribute $f(0)=0$. The span $W_n=\operatorname{span}(o,x_1,\dots,x_n)$ does not depend on the order.

*(1) implies (2).* This is a special case.

*(2) implies (4).* Let $a\in S$. By Lemma 0, $a=t(x\mid U)$ with $U=\operatorname{span}(o,y_1,\dots,y_k)$ for a basis $o,y_1,\dots,y_k$ of $U$, and $x\notin U$. Put $r=\operatorname{res}_Ux\ne0$. Compare the lists $(y_1,\dots,y_k,x,r)$ and $(y_1,\dots,y_k,r,x)$. Their first $k$ innovations agree.

- In the first list the last two innovations are $t(x\mid U)=a$ and $t(r\mid U+Kx)=0$, because $r=x-P_Ux\in U+Kx$.
- In the second list they are $t(r\mid U)=1$, because $r\perp U$, and $t(x\mid U+Kr)=0$, because $x=P_Ux+r\in U+Kr$.

So (2) gives $f(a)+f(0)=f(1)+f(0)$, that is, $f(a)=f(1)$.

*(3) implies (4).* With $a$, $U$, $x$ and $r$ as above, the lists $(y_1,\dots,y_k,x)$ and $(y_1,\dots,y_k,r)$ are admissible ($r\notin U$ because $r\ne0$ and $r\perp U$) and have the same span $U+Kx=U+Kr$. Their innovations agree except the last, which is $a$ in the first list and $1$ in the second. So (3) gives $f(a)=f(1)$. ∎

*Proof of Remark A.1.* An inserted vector lies in the span of what precedes it, so its innovation is 0 and it does not enlarge the span. Every other entry therefore keeps its innovation, and $T_f(L)=T_f(L')$. Now let $\pi L$ be a permutation of $L$. Delete from $\pi L$ all multiples of the seed, and for each remaining line $Kx$ all but the first vector on it. What is left is a permutation of $L'$ in which each entry may be multiplied by a nonzero factor. This list $L''$ is admissible, and $\pi L$ arises from it by insertions as in the remark, so $T_f(\pi L)=T_f(L'')$. Since $t(cx\mid U)=t(x\mid U)$ for $c\ne0$, the factors do not change the total. So $T_f(\pi L)$ is the total of a permutation of $L'$, which is $T_f(L')$ if the clock is order-free on admissible lists. ∎

The comparison in (2) implies (4) uses a redundant last vector $r=x-P_Ux$, which is in general a combination of several absorbed vectors. By Remark A.1 this cannot be avoided: histories with repeats of single vectors as the only redundant steps exclude none of the clocks that are order-free on admissible lists. A history in which arbitrary redundant vectors may occur leaves room only for counting.

## 6. The linked law: proofs of Theorem B1 and Corollary B2

*Proof of B1.* For admissible $L$ every $t_i$ lies in $S$, so $T_f(L)=\sum_i\bigl(f(1)+\chi(t_i)\bigr)=nf(1)+\sum_i\chi(t_i)$. Consider three conditions.

- (i) $T_f$ is order-free on admissible lists.
- (ii) $T_f(y,x,z)=T_f(y,z,x)$ for every admissible list $(y_1,\dots,y_k,x,z)$.
- (iii) $\chi$ satisfies the linked law.

*(i) is equivalent to (ii).* (i) implies (ii) trivially. Conversely, swap the entries in positions $j$ and $j+1$ of an admissible list. The innovations with $i<j$ do not change. Nor do those with $i>j+1$, because $W_{j+1}$ does not change. So the change of $T_f$ is the change for the admissible list $(x_1,\dots,x_{j+1})$ under swapping its last two entries, which is zero by (ii). A permuted admissible list is admissible, and adjacent transpositions generate all permutations.

*(ii) implies (iii).* Let $(U,x,p)$ be a linked triple with pair $(a,s)$, and let $o,y_1,\dots,y_k$ be a basis of $U$. The lists $(y,x,p)$ and $(y,p,x)$ are admissible. The last two innovations are $(a,s)$ for $(y,x,p)$, and $\bigl(t(p\mid U),t(x\mid U+Kp)\bigr)=(1,as)$ for $(y,p,x)$, by $p\perp U$ and Lemma 4. So (ii) gives $f(a)+f(s)=f(1)+f(as)$, which is $\chi(a)+\chi(s)=\chi(as)$.

*(iii) implies (ii).* Let $(y,x,z)$ be admissible and $U=W_k=\operatorname{span}(o,y_1,\dots,y_k)$. Put $a=t(x\mid U)$, $b=t(z\mid U)$, $r=\operatorname{res}_Ux$ and $p=\operatorname{res}_Uz$. Both residuals are nonzero and lie in $U^\perp$. By Lemma 2, $s:=t(p\mid U+Kr)=t(r\mid U+Kp)$.

The triple $(U,x,p)$ is linked: $z\notin U+Kx$ and $z-p\in U$, so $p\notin U+Kx$. Its pair is $\bigl(a,t(p\mid U+Kx)\bigr)=(a,s)$, since $U+Kx=U+Kr$. In the same way $(U,z,r)$ is linked with pair $(b,s)$.

By Lemma 1 for $U\subseteq U+Kx$, $t(z\mid U+Kx)=bt(p\mid U+Kx)=bs$. So the last two innovations are $(a,bs)$ for $(y,x,z)$ and, symmetrically, $(b,as)$ for $(y,z,x)$. By (iii) applied to the pairs $(b,s)$ and $(a,s)$,

$$
f(a)+f(bs)=2f(1)+\chi(a)+\chi(b)+\chi(s)=f(b)+f(as).
$$

∎

*Proof of B2.* (a) By Lemma 4 a linked pair has $a,s,as\in S$, so the hypothesis gives the linked law, and B1 applies. (b) For admissible $L$, $\sum_i\chi(t_i)=\tilde\chi(\prod_it_i)=\tilde\chi(D(L))$ by Lemma 3. ∎

The converse of B2(a) would say that every clock that is order-free on admissible lists satisfies $\chi(ab)=\chi(a)+\chi(b)$ whenever $a$, $b$ and $ab$ lie in $S$. It would follow from B1 if every such pair $(a,b)$ were linked. The next section shows that the converse is false in general.

## 7. Clocks from characters that see only the seed

*Proof of B3.* For admissible $L$ put $r_i=\operatorname{res}_{W_{i-1}}x_i$. It is nonzero and orthogonal to $W_{i-1}\ni o$, so $r_i\in M\setminus0$. Hence $\varepsilon(t_i)=\varepsilon(q(r_i))-\varepsilon(q(x_i))=e_M-\varepsilon(q(x_i))$. The resulting sum is a symmetric function of the entries of $L$. Note also $f(1)=\varphi(\varepsilon(1))=\varphi(0)=0$, so $\chi=f$ on $S$. ∎

When $E=\mathbb Z/2$ and $\varphi(1)=c$ with $2c\ne0$ in $A$, for instance $c=1$ in $A=\mathbb Z$, $\mathbb Q$ or $\mathbb R$, the clock $\varphi\circ\varepsilon$ is not additive. The two examples show that this happens on values in $S$. (With $A=\mathbb Z/2$ and $\varphi$ the identity the same $f$ is a homomorphism, so the failure concerns lifting a sign character into a group in which $1+1\ne0$.)

### Example B4

**Lemma B4.1.** $v_3(u^2+v^2)$ is even for all $(u,v)\in\mathbb Q^2\setminus0$.

*Proof.* Let $u,v$ be integers, not both divisible by 3. Squares are $0$ or $1$ modulo 3, so $u^2+v^2\equiv0\pmod3$ would force $u\equiv v\equiv0$. Hence $3\nmid u^2+v^2$. For arbitrary integers write $u=3^ku'$ and $v=3^kv'$ with $k=\min(v_3(u),v_3(v))$, so $v_3(u^2+v^2)=2k$. For rationals multiply by $d^2$, where $d$ is a common denominator: $v_3(u^2+v^2)=v_3\bigl((du)^2+(dv)^2\bigr)-2v_3(d)$. ∎

*Proof of B4.* Here $M=\lbrace(0,u,v)\rbrace$, and $q(M\setminus0)$ consists of the nonzero sums of two squares. The homomorphism $\varepsilon(c)=v_3(c)\bmod2$ from $\mathbb Q^\times$ to $\mathbb Z/2$ vanishes on $q(M\setminus0)$ by Lemma B4.1. With $\varphi(0)=0$ and $\varphi(1)=1$, B3 gives $T_f(L)=\lvert\lbrace i:v_3(q(x_i))\text{ odd}\rbrace\rvert$ for admissible $L$.

The list $L_1=((1,1,1),(1,1,-1))$ has $t_1=q(0,1,1)/3=\tfrac23$. The span $W_1$ is $\operatorname{span}(e_0,(0,1,1))$, the residual of $(1,1,-1)$ against it is $(0,1,-1)$, and $t_2=\tfrac23$.

The list $L_2=((0,1,0),(2,1,2))$ has $t_1=1$. The residual of $(2,1,2)$ against $\operatorname{span}(e_0,e_1)$ is $(0,0,2)$, and $t_2=\tfrac49$.

Both lists have $n=2$ and $D=\tfrac49$. Since $v_3(\tfrac23)=-1$ and $v_3(\tfrac49)=-2$, the totals are $T_f(L_1)=2$ and $T_f(L_2)=0$. So no formula $T_f=nf(1)+\Phi(D)$ holds, for any function $\Phi$. The values $\tfrac23$ and $\tfrac49=\tfrac23\cdot\tfrac23$ lie in $S$, and $\chi(\tfrac23)+\chi(\tfrac23)=2\ne0=\chi(\tfrac49)$. So no $\chi$ that is multiplicative on attained values exists, although $T_f$ is order-free on admissible lists. ∎

Both hypotheses of B4 matter.

- *Admissibility.* The dependent list $((1,1,1),(1,1,1))$ has innovations $(\tfrac23,0)$ and total 1, while the count of entries with odd $v_3(q)$ is 2. By Theorem A, a clock that is not constant on $S$ is order-free on no family that contains all dependent lists.
- *The seed.* With the seed $(1,1,0)$ the lists $((1,0,1),(1,0,0))$ and $((1,0,0),(1,0,1))$ have innovations $(\tfrac34,\tfrac13)$ and $(\tfrac12,\tfrac12)$ and totals 2 and 0. Here $M$ carries the form $2u^2+v^2$, which takes the value 3, so $\varepsilon$ is not constant on $q(M\setminus0)$.

**Remark B4.2.** For every prime $p\equiv3\pmod4$ the clock with $v_p$ in place of $v_3$ is order-free on admissible lists of $\mathbb Q^3$ with $o=e_0$, with total $\lvert\lbrace i:v_p(q(x_i))\text{ odd}\rbrace\rvert$. Indeed $-1$ is not a square modulo $p$, so the proof of Lemma B4.1 goes through. The character $(-1)^{v_p}$ is the Hilbert symbol $(\cdot,-1)_p$, which is trivial on sums of two squares, the norms from $\mathbb Q(i)$.

### Example B5

*Proof of B5.* The form $q$ is positive definite, because $\sqrt2>0$. The map $\varepsilon(c)=1$ if $\sigma(c)<0$ and $\varepsilon(c)=0$ otherwise is a homomorphism $K^\times\to\mathbb Z/2$, because $\sigma$ and the sign are multiplicative. For $m\in M\setminus0$, $\sigma(q(m))=-\sqrt2\sum_i\sigma(m_i)^2<0$, so $e_M=1$. B3 with $\varphi(0)=0$, $\varphi(1)=1$ gives $T_f(L)=\lvert\lbrace i:\varepsilon(q(x_i))=0\rbrace\rvert=\lvert\lbrace i:\sigma(q(x_i))>0\rbrace\rvert$.

The list $L_1=(2e_0+e_1,2e_0+e_2)$ has $q(2e_0+e_1)=4+\sqrt2$, and the residual against $Ke_0$ is $e_1$, with $q(e_1)=\sqrt2$. So $t_1=a=\sqrt2/(4+\sqrt2)$. The residual of $2e_0+e_2$ against $\operatorname{span}(e_0,e_1)$ is $e_2$, so $t_2=a$. Since $\sigma(a)=-\sqrt2/(4-\sqrt2)<0$, $T_f(L_1)=2$.

The list $L_2=(e_2,z)$ with $z=2\sqrt2e_0+e_1+2\sqrt2e_2$ has $t_1=1$. The residual of $z$ against $\operatorname{span}(e_0,e_2)$ is $e_1$, and $q(z)=8+9\sqrt2$, so $t_2=\sqrt2/(8+9\sqrt2)=1/(9+4\sqrt2)$. Since $(4+\sqrt2)^2=2(9+4\sqrt2)$, this is $a^2$. Since $\sigma(a^2)=1/(9-4\sqrt2)>0$, $T_f(L_2)=0$.

Both lists have $n=2$ and $D=a^2$. As in B4, $\chi(a)+\chi(a)=2\ne0=\chi(a^2)$ with $a,a^2\in S$. ∎

So over $\mathbb Q(\sqrt2)$ the converse of B2(a) fails in every dimension $N\ge3$, for the form of this example.

## 8. Fields with square roots

*Proof of B6.* First, $S=(0,1]\cap K$. Pick $r\in M\setminus0$. For $a\in(0,1]$ put $\lambda=\sqrt{q(r)(1/a-1)/q(o)}$, which exists in the Euclidean field $K$. Then $x=\lambda o+r\notin Ko$, its residual against $Ko$ is $r$, and

$$
t(x\mid Ko)=\frac{q(r)}{\lambda^2q(o)+q(r)}=a .
$$

Second, every pair is linked. Since $\dim V\ge3$ there is a vector $y\notin\operatorname{span}(o,r)$. Its residual $p_0$ against $\operatorname{span}(o,r)$ is nonzero, lies in $M$ and is orthogonal to $r$. For $(a,s)\in(0,1]^2$ let $x=\lambda o+r$ as above, and put $p=\alpha r+p_0$ with $\alpha=\sqrt{q(p_0)(1/s-1)/q(r)}$. Then $p\perp o$, and $p\notin\operatorname{span}(o,r)=Ko+Kx$, because $p_0\ne0$ is orthogonal to that span. So $(Ko,x,p)$ is a linked triple. By Lemma 2 with $U=Ko$,

$$
t(p\mid Ko+Kr)=1-\frac{\alpha^2q(r)^2}{q(p)\,q(r)}=\frac{q(p_0)}{\alpha^2q(r)+q(p_0)}=s .
$$

Third, the linked law becomes Cauchy's multiplicative equation. By B1, $T_f$ is order-free on admissible lists if and only if $\chi(as)=\chi(a)+\chi(s)$ for all $a,s\in(0,1]$. Every positive $u\in K$ is a quotient $a/b$ of elements of $(0,1]$: take $(u,1)$ if $u\le1$ and $(1,1/u)$ if $u>1$. Put $\tilde\chi(a/b)=\chi(a)-\chi(b)$.

- It is well defined. If $a/b=a'/b'$, then $ab'=a'b\in(0,1]$, so $\chi(a)+\chi(b')=\chi(a')+\chi(b)$.
- It is a homomorphism, because $(a/b)(c/d)=(ac)/(bd)$ with $ac,bd\in(0,1]$.
- It restricts to $\chi$ on $(0,1]$, and it is the only homomorphism that does, since every positive element is such a quotient.

Conversely every homomorphism gives an order-free clock by B2(b). Finally $D(L)\in(0,1]=S$ by Lemma 3. ∎

*Proof of B6.1.* Let $\tilde\chi$ be the homomorphism of B6 and put $g(u)=\tilde\chi(e^{-u})$ for $u\in\mathbb R$. Then $g$ is additive. For $u\ge0$, $g(u)=f(e^{-u})-f(1)$.

*Monotone case.* Replacing $f$ by $-f$ if necessary, $g$ is nondecreasing on $[0,\infty)$. Additivity gives $g(m/k)=\tfrac mkg(1)$ for integers $m\ge0$ and $k\ge1$. For $u\ge0$ and rationals $0\le\rho\le u\le\rho'$ this gives $\rho g(1)\le g(u)\le\rho'g(1)$. Letting $\rho$ and $\rho'$ tend to $u$ gives $g(u)=ug(1)$. Since $g$ is additive, $g(-u)=-g(u)$, so $g(u)=ug(1)$ for all $u$. Hence $\tilde\chi(y)=-g(1)\log y$, and $\lambda=-g(1)$.

*Measurable case.* The map $u\mapsto e^{-u}$ from $[0,\infty)$ onto $(0,1]$ has the $C^1$ inverse $-\log$, which maps null sets to null sets. So preimages of Lebesgue measurable sets are measurable, and $g$ is Lebesgue measurable on $[0,\infty)$. Being odd, it is measurable on $\mathbb R$. A measurable additive function on $\mathbb R$ is linear by the theorem of Banach and of Sierpiński (both in Fundamenta Mathematicae 1, 1920; see Section 12). This theorem is used here without proof.

Conversely, $\log$ is a homomorphism, so $f(1)+\lambda\log t$ is order-free with total $nf(1)+\lambda\log D$. ∎

## 9. Quaternion algebras and rational spaces

**Notation.** A *quaternion algebra* over $K$ is a four-dimensional associative algebra with a basis $1,i,j,k$ and the rules $i^2=-m_1$, $j^2=-m_2$, $ij=-ji=k$, for some nonzero $m_1,m_2\in K$. The conjugate of $x=x_0+x_1i+x_2j+x_3k$ is $\bar x=x_0-x_1i-x_2j-x_3k$. Put $\operatorname{Re}x=x_0=\frac12(x+\bar x)$. The norm $N(x)=x\bar x=x_0^2+m_1x_1^2+m_2x_2^2+m_1m_2x_3^2$ is multiplicative, because $\overline{xy}=\bar y\bar x$. It is positive definite if and only if $m_1,m_2>0$. An element $x$ is *pure* if $\operatorname{Re}x=0$. Let $V$ be a quaternion algebra over $K$ with positive definite norm, and take $q(x)=N(x)$. (A letter $N$ without an argument denotes a dimension.) Then $B(x,y)=\operatorname{Re}(x\bar y)$, every $x\ne0$ has the inverse $\bar x/N(x)$, and for $g\in V$

$$
B(gx,gy)=B(xg,yg)=N(g)\,B(x,y).
$$

For $x=y$ this is $N(gx)=N(xg)=N(g)N(x)$, and the general case follows by polarization.

So for $g\ne0$ the maps $x\mapsto gx$ and $x\mapsto xg$ are linear bijections that preserve orthogonality and all innovations: $t(gx\mid gU)=t(x\mid U)=t(xg\mid Ug)$. The case $m_1=m_2=1$ is $K^4$ with the dot product, where $e_0=1$, $e_1=i$, $e_2=j$ and $e_3=k$. For $K=\mathbb Q$ this is the algebra $\mathbb H_{\mathbb Q}$ of rational quaternions, and the pure quaternions form $\mathbb Q^3$ with the dot product.

**Remark B7 (the construction of B3 gives nothing over $\mathbb Q^N$).** Let $V=\mathbb Q^N$ with the dot product, $N\ge4$ and $o=e_0$. Then $1=q(e_1)\in q(M\setminus0)$, so $e_M=\varepsilon(1)=0$, and $\varepsilon$ vanishes on every positive integer that is a sum of $N-1\ge3$ squares. By Legendre's three-square theorem a positive integer is a sum of three squares if and only if it is not of the form $4^a(8b+7)$. So every prime $p\not\equiv7\pmod8$ is a sum of three squares, and so is $2p$ for $p\equiv7\pmod8$, because then $2p\equiv14\pmod{16}$. Also $2=1+1$. Hence $\varepsilon(p)=0$ for every prime $p$, so $\varepsilon$ is trivial on $\mathbb Q_{>0}^\times$, and the clock of B3 vanishes on $S$.

### The attained values in $\mathbb Q^4$

**Lemma B8.1.** Let $V=\mathbb Q^4$ with the dot product. For every seed $o$, $S=S_4:=\lbrace1/(1+c):c\in\Sigma_3\rbrace$, where $\Sigma_3$ is the set of sums of three squares of rational numbers.

*Proof.* Right multiplication by $o^{-1}$ preserves innovations and maps the subspaces containing $o$ onto the subspaces containing $1$. Hence $S$ is the same for $o$ and for $1$, and we may assume $o=1$.

Let $t=t(x\mid U)$ with $1\in U$ and $x\notin U$. Write $x=w+r$ with $w=P_Ux$ and $r=\operatorname{res}_Ux\ne0$, and put $\gamma=w\bar r/N(r)$. Then $\operatorname{Re}\gamma=B(w,r)/N(r)=0$, so $\gamma$ is a pure quaternion, and $N(\gamma)=N(w)/N(r)$. Hence

$$
\frac1t=\frac{N(w)+N(r)}{N(r)}=1+N(\gamma)=N(1+\gamma), \tag{1}
$$

and $1/t-1=N(\gamma)\in\Sigma_3$. Conversely, let $c=N(m)$ with $m$ a nonzero pure quaternion. The vector $x=c+m$ has residual $m$ against $\mathbb Q1$, so $t(x\mid\mathbb Q1)=c/(c^2+c)=1/(1+c)$. The case $c=0$ gives $t=1\in S$. ∎

*Proof of B8.* Let $t\in S$. By (1), $1/t=N(1+\gamma)$ with $\gamma$ pure. Write $1+\gamma=(d,a,b,c)/d$, where $d\ge1$ is the least common denominator of the four coordinates. Then $\gcd(d,a,b,c)=1$: a prime dividing all four would make $d$ divided by it a common denominator. A primitive integer vector has $v_2(d^2+a^2+b^2+c^2)\le2$, because squares are $0$, $1$ or $4$ modulo 8 and odd squares are $1$:

- one or three odd coordinates give an odd sum;
- two odd coordinates give a sum $\equiv2$ or $6\pmod8$;
- four odd coordinates give a sum $\equiv4\pmod8$.

Hence $v_2(1/t)\le2-2v_2(d)\le2$, that is, $v_2(t)\ge-2$. The vector $(1,1,1,1)$ with seed $e_0$ has $t=\tfrac34$, and $v_2(\tfrac34)=-2$. By Lemma B8.1 the set $S$ does not depend on the seed, so $\tfrac34\in S$ for every seed. Finally $v_2$ is a homomorphism $\mathbb Q^\times\to\mathbb Z$ and $f(1)=2$, so B2(b) gives $T_f(L)=2n+v_2(D(L))$. The clock is not constant on $S$, since $f(\tfrac34)=0$ and $f(1)=2$. ∎

For example $x=(1,1,1,1)$ contributes no tick and $x=e_1$ contributes two. B8 needs admissible lists: the dependent list $(e_1,e_1)$ has innovations $(1,0)$, total 2 and $D=0$. B8 is also special to four dimensions. In $\mathbb Q^5$ the vector $(7,2,1,1,1)$ has $t=\tfrac18$ over $Ke_0$, and by B9 every rational number in $(0,1]$ occurs, so $v_2$ is unbounded below on $S$.

### Proof of Theorem B10

$\Gamma$ is a group because the norm is multiplicative and $N(x^{-1})=N(x)^{-1}$. For $K^4$ it is the group of nonzero sums of four squares. A nonzero innovation is a quotient $q(r)/q(x)$ of nonzero norms, so $S\subseteq\Gamma$. If $\chi$ is the restriction of a homomorphism $\Gamma\to A$, then B2(b) gives order-freeness and the formula. Conversely, assume that $T_f(x,z)=T_f(z,x)$ for all admissible lists $(x,z)$ of length 2.

*Step 1 (every seed).* For linearly independent $u,x,z\in V$ put $T(u;x,z)=f\bigl(t(x\mid Ku)\bigr)+f\bigl(t(z\mid Ku+Kx)\bigr)$. Right multiplication by $u^{-1}o$ maps $u$ to $o$ and preserves innovations. So the assumption gives $T(u;x,z)=T(u;z,x)$ for every $u$.

*Step 2 (a cocycle).* For linearly independent $y,y'$ put $x=y-y'$ and

$$
c(y,y')=f\bigl(t(y\mid Kx)\bigr)-f\bigl(t(y'\mid Kx)\bigr).
$$

Then $c(y',y)=-c(y,y')$. If $q(y)=q(y')$, then $c(y,y')=0$, because $y-y'\in Kx$ gives $\operatorname{res}_{Kx}y=\operatorname{res}_{Kx}y'$. The claim is

$$
c(y,y')+c(y',y'')=c(y,y'')\qquad\text{for linearly independent }y,y',y''. \tag{2}
$$

Let $P$ be the plane spanned by the differences of $y,y',y''$. A combination $\alpha y+\beta y'+\gamma y''$ lies in $P$ if and only if $\alpha+\beta+\gamma=0$, so none of the three vectors lies in $P$. Let $z,z'$ be two of them. Put $u=z-z'$ and choose $v$ with $P=Ku+Kv$. Then $u,v,z$ are independent, $u,v,z'$ are independent, and $Ku+Kz=Ku+Kz'$. Step 1 gives

$$
f\bigl(t(v\mid Ku)\bigr)+f\bigl(t(z\mid P)\bigr)=f\bigl(t(z\mid Ku)\bigr)+f\bigl(t(v\mid Ku+Kz)\bigr),
$$

and the same with $z'$ in place of $z$. In the difference of the two equations the terms with $v$ cancel, and $f(t(z\mid P))-f(t(z'\mid P))=c(z,z')$ remains. So with $F(z)=f(t(z\mid P))$ all three values of $c$ in (2) are differences of the same function $F$, and (2) follows.

*Step 3 (a potential).* There is a map $h:V\setminus0\to A$ with $c(y,y')=h(y)-h(y')$ for all linearly independent $y,y'$. To see this, let $y_1,\dots,y_m,y_{m+1}=y_1$ be a closed path in which consecutive vectors are independent. An ordered field is infinite, so $V$ is not a finite union of proper subspaces, and there is a $w$ outside all planes $Ky_i+Ky_{i+1}$. By (2),

$$
\sum_{i=1}^mc(y_i,y_{i+1})=\sum_{i=1}^m\bigl(c(y_i,w)-c(y_{i+1},w)\bigr)=0 .
$$

Any two nonzero vectors are joined by a path in which consecutive vectors are independent. Fix a vector $y_0\ne0$. Two paths from $y$ to $y_0$ form a closed path when one of them is reversed, and reversing changes the sign of the sum because $c(y',y)=-c(y,y')$. So the sum of $c$ along a path from $y$ to $y_0$ depends only on $y$. Let $h(y)$ be this sum. A path that starts with the step from $y$ to $y'$ gives $h(y)=c(y,y')+h(y')$.

*Step 4 ($h$ depends only on the norm).* Let $q(y)=q(y')$. If $y,y'$ are independent, then $h(y)=h(y')$ by step 2. Otherwise choose $u\notin Ky\cup y^\perp$, which is possible because $V$ is not a union of two proper subspaces, and put $w=y-\frac{2B(y,u)}{q(u)}u$. Then $q(w)=q(y)$, and $w\notin Ky=Ky'$ because $B(y,u)\ne0$ and $u\notin Ky$. So $h(y)=h(w)=h(y')$. Hence $h(y)=\eta(q(y))$ for a map $\eta:\Gamma\to A$. Adding a constant to $h$ we may assume $\eta(1)=0$; here $1=q(1)\in\Gamma$.

*Step 5 ($\eta$ is a homomorphism).* Let $m,\kappa\in\Gamma$. Choose $y$ with $q(y)=m$ and put $y'=1$; if they are dependent, replace $y$ by the vector $w$ of step 4. So $y,y'$ are independent with $q(y)=m$ and $q(y')=1$. Let $N(g)=\kappa$. Left multiplication by $g$ preserves innovations and $gy-gy'=g(y-y')$, so $c(gy,gy')=c(y,y')$, that is, $\eta(\kappa m)-\eta(\kappa)=\eta(m)-\eta(1)=\eta(m)$.

*Step 6 (conclusion).* Let $t=t(x\mid U)\in S$, $w=P_Ux$ and $r=\operatorname{res}_Ux$, so that $q(r)=tq(x)$. If $w=0$, then $t=1$ and $\chi(1)=0=\eta(1)$. Otherwise $w$ and $r$ are nonzero and orthogonal, so $x=w+r$ and $r$ are independent, and $x-r=w$. Here $\operatorname{res}_{Kw}x=r$, so $t(x\mid Kw)=t$ and $t(r\mid Kw)=1$. Therefore

$$
\chi(t)=f(t)-f(1)=c(x,r)=\eta(q(x))-\eta(q(r))=-\eta(t).
$$

The last equality holds because $\eta$ is a homomorphism and $q(r)=tq(x)$ with $t\in\Gamma$. So $\tilde\chi=-\eta$ is the required homomorphism. ∎

Steps 2 to 4 need only $\dim V\ge3$ and the swap identity of step 1 for every seed. In $\mathbb Q^3$ the clock of B4 satisfies that identity for the seed $e_0$ but not for the seed $(1,1,0)$. The quaternions enter in two places: right multiplications carry any seed to any other, and left multiplications multiply $q$ by any element of $\Gamma$.

### Proof of Proposition B9

**Lemma B9.1.** Every positive rational number is a quotient $g/h$, where $g$ and $h$ are finite products of elements of $S_4$.

*Proof.* The quotients $g/h$ of this kind form a group under multiplication, so it is enough to treat a prime $p$. A number $4^a(8b+7)$ is $7$ modulo 8 if $a=0$ and divisible by 4 if $a\ge1$. So by Legendre's theorem every positive integer that is $2$ modulo 4 or $1$ modulo 8 is a sum of three squares. If $p=2$, then $p-1=1\in\Sigma_3$. If $p\equiv3\pmod4$, then $p-1\equiv2\pmod4$. In both cases $1/p\in S_4$, and $p=1\big/\frac1p$ with $1\in S_4$. If $p\equiv1\pmod4$, then $2p-1\equiv1\pmod8$, so $1/(2p)\in S_4$. Since $\frac12\in S_4$ by the case $p=2$, $p=\frac12\big/\frac1{2p}$ is of the required kind. ∎

*Proof of B9 for $N=4$.* By Lagrange's four-square theorem every positive integer is a sum of four squares. Writing a positive rational number as $m/k=mk/k^2$ shows that it is a sum of four rational squares, so $\Gamma=\mathbb Q_{>0}^\times$. This group is free abelian on the primes, so its homomorphisms to $A$ are exactly the maps $t\mapsto\sum_pc_pv_p(t)$ with arbitrary $c_p\in A$, where the sum is finite for each $t$. Theorem B10 gives the equivalence and the formula. By Lemma B9.1 a homomorphism is determined by its restriction to $S_4$, so the $c_p$ are unique. The seed was not used.

*Proof of B9 for $N\ge5$.* Identify $\operatorname{span}(e_1,\dots,e_4)\subseteq M$ with $\mathbb H_{\mathbb Q}$. Let $a\in(0,1]$ be rational. If $a < 1$, choose $r\in\mathbb H_{\mathbb Q}$ with $q(r)=1/c_a$, where $c_a=1/a-1>0$, and put $x=o+r$. Such an $r$ exists, because every positive rational number is a sum of four rational squares. If $a=1$, put $x=r=e_1$. In both cases $x\notin Ko$, $\operatorname{res}_{Ko}x=r$ and $t(x\mid Ko)=a$; for $a < 1$ this is $q(r)/(1+q(r))=1/(1+c_a)=a$. So $S=(0,1]\cap\mathbb Q$.

*For $a\in(0,1]\cap\mathbb Q$ and $s\in S_4$ the pair $(a,s)$ is linked.* Let $x$ and $r$ be as above and $s=1/(1+c)$ with $c\in\Sigma_3$. If $c\ne0$, choose a pure quaternion $\mu$ with $q(\mu)=c$ and put $p_0=c^{-1}r\mu$ and $p=r+p_0$. If $c=0$, put $p=p_0=ri$. In both cases $p_0\ne0$ is orthogonal to $o$ and to $r$, because $B(r,r\mu)=q(r)\operatorname{Re}\bar\mu=0$ for pure $\mu$. So $p\perp o$ and $p\notin\operatorname{span}(o,r)=Ko+Kx$, and $(Ko,x,p)$ is a linked triple with first entry $a$. If $c=0$, then $p\perp r$ and the second entry is $1=s$. If $c\ne0$, then $q(p_0)=q(r)/c$, and Lemma 2 gives

$$
t(p\mid Ko+Kr)=1-\frac{q(r)^2}{q(p)\,q(r)}=\frac{q(p_0)}{q(r)+q(p_0)}=\frac1{1+c}=s .
$$

*Conclusion.* Let $T_f$ be order-free on admissible lists. Let $H$ be the set of all $b\in(0,1]\cap\mathbb Q$ with $\chi(ab)=\chi(a)+\chi(b)$ for every $a\in(0,1]\cap\mathbb Q$. By B1 and the linked pairs just found, $S_4\subseteq H$. If $g,h\in H$, then $gh\in H$, because $\chi(agh)=\chi(ag)+\chi(h)=\chi(a)+\chi(g)+\chi(h)=\chi(a)+\chi(gh)$. If $g,h\in H$ and $b=g/h\le1$, then $b\in H$: subtracting $\chi(g)=\chi(bh)=\chi(b)+\chi(h)$ from

$$
\chi(a)+\chi(g)=\chi(ag)=\chi(ab\cdot h)=\chi(ab)+\chi(h)
$$

gives $\chi(ab)=\chi(a)+\chi(b)$. By Lemma B9.1, $H=(0,1]\cap\mathbb Q$. So $\chi$ satisfies $\chi(ab)=\chi(a)+\chi(b)$ on all of $(0,1]\cap\mathbb Q$, and the third step of the proof of B6 applies verbatim with $K=\mathbb Q$: $\chi$ extends to a unique homomorphism $\mathbb Q_{>0}^\times\to A$, which has the form $\sum_pc_pv_p$ as in the case $N=4$. The converse and the formula are B2(b). ∎

### A test of the case $N=4$ by linear algebra

The case $N=4$ can also be tested without Theorem B10, by solving the linked law for an unknown clock on a finite box of values. In this subsection $V=\mathbb Q^4$ with the dot product.

**Lemma B8.2 (linked pairs from orthogonal pure quaternions).** Let $o=e_0$, and let $\alpha,\beta\in M$ be nonzero and orthogonal (pure quaternions, written as vectors of $\mathbb Q^3$). Put $r=\alpha\times\beta$ and $v=\alpha\times r$ with the cross product of $\mathbb Q^3$. Let $k,c\in\mathbb Q^\times$, $U=\operatorname{span}(o,v)$, $x=kv+r$ and $p=r+c^{-1}\alpha$. Then $(U,x,p)$ is a linked triple, and its pair $(a,s)$ satisfies $1/a-1=k^2q(\alpha)$ and $1/s-1=c^2q(\beta)$. So every pair with $1/a-1\in q(\alpha)\mathbb Q^{\times2}$ and $1/s-1\in q(\beta)\mathbb Q^{\times2}$ is linked.

*Proof.* The vectors $\alpha$, $r$ and $v$ are pairwise orthogonal and orthogonal to $o$, with $q(r)=q(\alpha)q(\beta)$ and $q(v)=q(\alpha)q(r)$ by Lagrange's identity $q(y\times z)=q(y)q(z)-(y\cdot z)^2$. The residual of $x$ against $U$ is $r$, so $x\notin U$ and $1/a-1=q(kv)/q(r)=k^2q(\alpha)$. The vector $p$ lies in $U^\perp$. It is not in $U+Kx=\operatorname{span}(o,v,r)$, because $c^{-1}\alpha\ne0$ is orthogonal to that span. By Lemma 2,

$$
s=t(p\mid U+Kr)=1-\frac{q(r)^2}{q(p)\,q(r)}=\frac{c^{-2}q(\alpha)}{q(r)+c^{-2}q(\alpha)},
$$

so $1/s-1=c^2q(r)/q(\alpha)=c^2q(\beta)$. ∎

**The computation.** The height of $t=v/u$ in lowest terms is $uv$. By Lemma B8.1, by the lemma of Davenport and Cassels (an integer that is a sum of three rational squares is a sum of three integer squares) and by Legendre's theorem, the values $t\ne1$ of $S$ with height at most $H$ are the fractions $v/u$ with $u>v\ge1$ coprime, $uv\le H$, and $(u-v)v$ not of the form $4^a(8b+7)$. For $H=300$ there are 546 of them, and 60 primes divide their numerators and denominators.

The program lists the pairs $(d_\alpha,d_\beta)$ of squarefree parts of $q(\alpha)$ and $q(\beta)$ over all orthogonal pairs $\alpha,\beta$ of primitive integer vectors in $\lbrace-12,\dots,12\rbrace^3$. For each such pair it forms all pairs $(a,s)$ with $1/a-1\in d_\alpha\mathbb Q^{\times2}$ and $1/s-1\in d_\beta\mathbb Q^{\times2}$ for which $1/a$ and $1/s$ have height at most 2000 and $1/(as)$ has height at most 6000. By Lemma B8.2 these are linked pairs. This gives 107985 relations $\chi(a)+\chi(s)=\chi(as)$ among 10020 values. For $F=\mathrm{GF}(2)$, $\mathrm{GF}(3)$ and $\mathbb Q$ it computes the dimension of the space of $F$-valued solutions restricted to the 546 small values. The result is 60 in all three cases. The homomorphisms $\mathbb Q_{>0}^\times\to F$ restricted to the same values also form a space of dimension 60, and they are solutions. So every $F$-valued solution of the linked law agrees on these 546 values with a homomorphism.

This agrees with Proposition B9. The computation uses only Lemma B8.2 and linear algebra, and it is limited to the stated heights and fields.

## 10. The plain sum: proof of Theorem C

*Proof of C1.* For $1\le k\le n$ put $P_k=t_1\cdots t_k$ and $E_k=\sum_{i\le k}t_i-(k-1+P_k)$. Then $E_1=0$ and

$$
E_{k+1}=E_k-(1-t_{k+1})(1-P_k) .
$$

Since all factors lie in $[0,1]$, $E_n\le0$, which is the inequality. Equality holds if and only if, for each $k<n$, $t_{k+1}=1$ or $P_k=1$. As the $t_i$ lie in $[0,1]$, $P_k=1$ holds if and only if $t_1=\dots=t_k=1$. If two indices $i<j$ had $t_i\ne1$ and $t_j\ne1$, the condition for $k=j-1$ would fail. Conversely, if at most one $t_j$ differs from 1, the condition holds for every $k$. ∎

*Proof of C2 (Cauchy's argument, valid in every ordered field).* Let $a_1,\dots,a_m$ be positive with mean $\mu$. The claim is $\prod_ia_i\le\mu^m$, with equality if and only if all $a_i$ are equal.

*For $m=2^k$*, by induction on $k$. The case $k=0$ is trivial. Split $2^{k+1}$ numbers into two halves with means $\mu'$ and $\mu''$. By induction, and since all quantities are positive,

$$
\prod_ia_i\le\mu'^{2^k}\mu''^{2^k}=(\mu'\mu'')^{2^k}\le\Bigl(\frac{\mu'+\mu''}2\Bigr)^{2^{k+1}} .
$$

The second step uses $(\mu'-\mu'')^2\ge0$ and that $y\mapsto y^{2^k}$ is strictly increasing on positive elements. Equality holds if and only if both halves are constant and $\mu'=\mu''$.

*For general $m$*, choose $2^k\ge m$ and add $2^k-m$ copies of $\mu$. The mean is still $\mu$, so $\prod_ia_i\cdot\mu^{2^k-m}\le\mu^{2^k}$. Dividing by $\mu^{2^k-m}>0$ gives the claim. Equality holds if and only if the padded family is constant.

For an admissible list all $t_i$ are positive by Lemma 0, and $D=\prod_it_i$ by Lemma 3. ∎

*Proof of C3.* Since $\dim V\ge n+1$, $M$ contains pairwise orthogonal nonzero vectors $e_1,\dots,e_n$. For $\lambda_1,\dots,\lambda_n\in K$ the list $x_i=\lambda_io+e_i$ is admissible. In every order the residual of $x_i$ is $e_i$, because the span of $o$ and the earlier entries is the span of $o$ and the earlier $e_j$, and $e_i$ is orthogonal to it. So

$$
t_i=\frac{q(e_i)}{\lambda_i^2q(o)+q(e_i)}
$$

in every order. Over $\mathbb R$ a suitable $\lambda_i$ realizes every value $t_i\in(0,1]$. So every point $c\in(0,1]^n$ is the innovation vector of an admissible list. The set $\lbrace c\in(0,1]^n:\prod_ic_i=D\rbrace$ is the image of the simplex $\lbrace u\in\mathbb R_{\ge0}^n:\sum u_i=-\log D\rbrace$ under $u\mapsto(e^{-u_1},\dots,e^{-u_n})$. So it is connected, and the continuous map $c\mapsto\sum_ic_i$ takes on it an interval of values. That interval lies in $[nD^{1/n},n-1+D]$ by C1 and C2, and contains both endpoints: $c=(D,1,\dots,1)$ gives $n-1+D$, and $c=(D^{1/n},\dots,D^{1/n})$ gives $nD^{1/n}$. ∎

The bounds are also attained over $\mathbb Q$. In $\mathbb Q^{n+1}$ the list $x_i=e_0+e_i$ has all $t_i=\tfrac12$, so $T=n/2=nD^{1/n}$ with $D=2^{-n}$. The list $(3e_0+e_1,e_2,\dots,e_n)$ has $t=(\tfrac1{10},1,\dots,1)$ and $T=n-1+D$.

## 11. What this means for structural time in Section 38.13

The theorems concern the geometric term $\sum_s\Delta\mathcal I_{\mathrm{Schur}}^{(s)}$ of $\tau$.

1. With $\Delta\mathcal I_{\mathrm{Schur}}=t$, that is, $f(t)=t$, the geometric term depends on the order in which the same vectors are absorbed. Examples 1 and 2 give $\tfrac56$ against $\tfrac{11}{12}$ and, with the section's own vectors $h_1$ and $g_{120}$, $1$ against $\tfrac{13}{12}$. Over $\mathbb R$, the lists of length $n$ with the same value of $D$ give every total in $[nD^{1/n},n-1+D]$ (C3). So the geometric term is a function of the ordered history and not of the final core. What does not depend on the order is the dimension of the final span and, for histories without redundant steps, the product of the innovations, which is $D$.
2. The topological term telescopes. On the Betti gauge its sum over the steps is $\alpha_{\mathrm{topo}}\bigl(b_1(\text{final graph})-b_1(\text{initial graph})\bigr)$. In the prototype of Section 38.13.4, where each new edge adds $\tfrac14$, it is a quarter of the number of edges added. In both cases it is a function of the initial and final graphs. So it cannot cancel the order dependence between two histories that start from the same seed and end at the same graph. Their values of $\tau$ differ exactly by the difference of their geometric terms.
3. The section's growth operator reads its candidates cyclically, so it also meets redundant ones. Tautology steps, which rescan the seed or a vector absorbed before, have innovation 0 and create no order dependence of their own (Remark A.1). Candidates that are combinations of several absorbed vectors are different. If they are admitted, then by Theorem A the only geometric term $\sum f(t_i)$ that is invariant under reordering is $f(1)(\operatorname{rank}-1)$, which up to the factor $f(1)$ is an integer count like $b_1$. The same holds for any such term that depends only on the span (condition 3 of Theorem A).
4. If only histories are admitted in which every vector brings a new direction or repeats an earlier one, order-free alternatives exist: $nf(1)+\tilde\chi(D)$ (B2), where $n$ and $D$ refer to the list without the repeats. Examples are $\lambda\log D$ over $\mathbb R$ and $2n+v_2(D)$ on $\mathbb Q^4$ (B8), which takes only nonnegative integer values. On $\mathbb Q^4$, the space of the section, the complete list is $nf(1)+\sum_pc_pv_p(D)$ (B9). By Theorem A, none of these depends on the span alone unless $\tilde\chi$ vanishes on $S$.

## 12. Literature and what is new

- J. P. Gram, *Ueber die Entwickelung reeller Functionen in Reihen mittelst der Methode der kleinsten Quadrate*, J. reine angew. Math. 94 (1883), 41–73, [doi:10.1515/crll.1883.94.41](https://doi.org/10.1515/crll.1883.94.41), and E. Schmidt, *Zur Theorie der linearen und nichtlinearen Integralgleichungen*, Math. Ann. 63 (1907), 433–476, [doi:10.1007/BF01449770](https://doi.org/10.1007/BF01449770). The orthogonalization. Lemma 3, that the Gram determinant is the product of the squared residual norms, is the classical identity behind it.
- A.-L. Cauchy, *Cours d'analyse de l'École royale polytechnique* (1821), Note II; English translation by R. E. Bradley and C. E. Sandifer, *Cauchy's Cours d'analyse: An Annotated Translation*, Springer, 2009, [doi:10.1007/978-1-4419-0549-9](https://doi.org/10.1007/978-1-4419-0549-9). Note II proves the inequality of arithmetic and geometric means by the induction over powers of 2 followed by padding that is used in C2.
- The inequality $\prod(1-a_i)\ge1-\sum a_i$ for $a_i\in[0,1]$, which is C1 with $a_i=1-t_i$, is known as the Weierstrass product inequality; see D. S. Mitrinović, *Analytic Inequalities*, Springer, 1970, [doi:10.1007/978-3-642-99970-3](https://doi.org/10.1007/978-3-642-99970-3).
- S. Banach, *Sur l'équation fonctionnelle f(x+y)=f(x)+f(y)*, Fund. Math. 1 (1920), 123–124, [doi:10.4064/fm-1-1-123-124](https://doi.org/10.4064/fm-1-1-123-124), and W. Sierpiński, *Sur l'équation fonctionnelle f(x+y)=f(x)+f(y)*, Fund. Math. 1 (1920), 116–122, [doi:10.4064/fm-1-1-116-122](https://doi.org/10.4064/fm-1-1-116-122). Measurable additive functions are linear; used in B6.1.
- J.-P. Serre, *A Course in Arithmetic*, Springer, 1973, [doi:10.1007/978-1-4684-9884-4](https://doi.org/10.1007/978-1-4684-9884-4). Chapter III gives the Hilbert symbol (Remark B4.2). The appendix to Chapter IV proves the three-square theorem of Legendre and Gauss with the lemma of Davenport and Cassels (Remark B7, Lemma B9.1 and the computation in Section 9).
- G. H. Hardy and E. M. Wright, *An Introduction to the Theory of Numbers*, 6th ed., Oxford University Press, 2008, Chapter XX, Theorem 369. Lagrange's four-square theorem, used in B9.
- W. Kruskal, *Relative importance by averaging over orderings*, The American Statistician 41 (1987), 6–10, [doi:10.1080/00031305.1987.10475432](https://doi.org/10.1080/00031305.1987.10475432). In regression the share of variance credited to a variable when the variables enter one at a time depends on the order of entry, and Kruskal averages over all orders. Here $t_i$ is the unexplained share in the regression of $x_i$ itself on the seed and the vectors before it. So the order dependence is of the same kind, but the shares do not refer to one common response variable.
- S. Watanabe, *Information theoretical analysis of multivariate correlation*, IBM J. Res. Develop. 4 (1960), 66–82, [doi:10.1147/rd.41.0066](https://doi.org/10.1147/rd.41.0066). For a Gaussian vector whose covariance is the Gram matrix of $o,x_1,\dots,x_n$, the total correlation defined there equals $-\tfrac12\log D$. The chain rule for entropy then makes $-\tfrac12\sum_i\log t_i$ order-free. This is the clock $\lambda\log t$ of B6.1.
- J. P. Vigneaux, *Information cohomology of classical vector-valued observables*, in *Geometric Science of Information* (GSI 2021), Lecture Notes in Computer Science, Springer, 2021, 537–546, [doi:10.1007/978-3-030-80209-7_58](https://doi.org/10.1007/978-3-030-80209-7_58). The paper studies the functionals that satisfy the chain rule of information cohomology for vector-valued observables. It recalls from the author's thesis (*Topology of Statistical Systems*, Université de Paris, 2019) that on sufficiently rich structures such functionals of Gaussian laws are combinations of $\log\det$ of the covariance and of the dimension. Theorem B6 and Corollary B6.1 have the same shape, $\lambda\log D$ plus a multiple of the rank, in a different setting: sums of one-step residual ratios along a single ordered history, over any Euclidean field and with values in any abelian group.

The following is standard: the projections and Lemmas 0 to 3, the bounds C1 and C2 with their equality cases, Cauchy's functional equation as used in B6 and B6.1, and the number-theoretic facts in B4, B7, B8 and Lemma B9.1. We did not find in the literature the following: the characterization of order-free innovation sums by counting (Theorem A) and by the linked law (Theorem B1), the clocks of B3 to B5 that are order-free but not multiplicative, the multiplicative description over Euclidean fields, over $\mathbb Q^N$ for $N\ge4$ with the seed $e_0$, and over quaternion algebras (B6, B9, B10), the 2-adic clock on $\mathbb Q^4$ (B8), and the exact range in C3. The search was limited, and no priority is claimed. No statement of this note is checked in Lean.

## 13. Finite checks

The proofs above do not use a computer. The program [order-free-innovation-sums.py](order-free-innovation-sums.py) tests the statements on finite families and recomputes every example. All arithmetic is exact: Python fractions for $\mathbb Q$, and a small class for $\mathbb Q(\sqrt2)$ with an exact sign. Most random families use positive definite forms $P^{\mathsf T}\operatorname{diag}(d)P$ with a random invertible integer matrix $P$, so the form is in general not diagonal, and residuals are compared with a second computation from the normal equations. Random choices use a fixed seed. The program needs only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/order-free-innovation-sums.py
```

It prints one line per check and ends with `73 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 25 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| Lemmas 0 and 3 | 600 random lists in dimensions 2 to 5, 266 of them dependent |
| Lemmas 1, 2 and 4 | 400 random configurations each |
| Examples 1 to 3 | all values, sums and products |
| Theorem A | the two comparisons of the proof in 400 random cases; the count $\dim W_n-1$ for all 18278 lists of length at most 3 from $\lbrace-1,0,1\rbrace^3$; with $f$ unknown, the swap equations of all pairs of primitive vectors from $\lbrace-4,\dots,4\rbrace^2$ and from $\lbrace-2,\dots,2\rbrace^3$, dependent pairs included, leave only $f$ constant on the values that occur |
| Remark A.1 | the clock of B4 in all 120 orders of $x$, $z$, two rescaled repeats and the seed, for 200 admissible pairs $(x,z)$ in $\mathbb Q^3$ |
| Theorem B1 | the innovations $(a,bs)$ and $(b,as)$ and both linked triples in 400 random cases; with $f$ unknown on the 197 values that occur in admissible pairs of primitive vectors from $\lbrace-3,\dots,3\rbrace^3$, the swap equations of all these pairs and the swap equations of the linked ones (one vector orthogonal to the seed) have the same 15-dimensional solution space |
| Corollary B2 | $f=5+3v_2-v_5$ in every order of 150 random admissible lists |
| Example B4 | Lemma B4.1 on $[-60,60]^2$; all 12400 ordered admissible pairs from $\lbrace-2,\dots,2\rbrace^3$; 3000 random admissible lists; the two lists; the dependent list and the other seed |
| Remark B4.2 | the prime 7, in every order of 2000 random admissible lists |
| Example B5 | $N=3,4,5$: 80 random admissible lists each, in every order, and the two lists |
| Theorem B6 | the linked triple of the proof for 300 rational choices of $\lambda$ and $\alpha$ |
| Lemma B8.1, Proposition B8 | identity (1) in 1877 cases; $v_2\le2$ for all primitive vectors in $[-8,8]^4$; $T=2n+v_2(D)$ in every order of 400 admissible lists with random seeds, least $v_2$ equal to $-2$; the examples and the vector in $\mathbb Q^5$ |
| Remark B7 | Legendre's criterion, and that $p$ or $2p$ is a sum of three squares, for the 303 primes below 2000 |
| Theorem B10 | identity (2) as a signed sum of six swap relations for 200 random triples in dimensions 3 to 5; for 40 pairs $t_1,t_2$ in $S_4$ with $t_1t_2\in S_4$, among them $t_1=t_2=\tfrac23$, the relation $f(t_1)+f(t_2)=f(t_1t_2)+f(1)$ as a signed sum of 36 swap relations of admissible pairs in $\mathbb Q^4$ with the seed $e_0$, following the proof |
| Lemma B9.1, Proposition B9 | $p-1$ or $2p-1$ is a sum of three squares for the 303 primes below 2000; in $\mathbb Q^5$ the set $S$ for 200 values and the linked triple of the proof for 240 pairs $(a,s)$, among them pairs with $a=1$ or $s=1$ |
| Lemma B8.2 and the computation in Section 9 | 301 of the generated relations checked with explicit vectors; the solution dimensions over $\mathrm{GF}(2)$, $\mathrm{GF}(3)$ and $\mathbb Q$ |
| Theorem C | C1 and C2 with equality cases on 1000 random admissible lists; C1 on 300 dependent lists; the prescription of C3 in every order of 200 families; both bounds attained for $n\le5$ |

The checks do not cover the following. Random families test identities on samples only. Theorem B10 is computed only for $\mathbb Q^4$ with the dot product, and Proposition B9 only for $N=4$ and $N=5$. Example B5 is computed for $N\le5$. The measurable case of B6.1 and the interval statement of C3 concern real numbers and are not computed. The computation of Section 9 is limited to the stated heights and fields, and the solution dimensions in the rows for Theorems A and B1 are computed over $\mathrm{GF}(1000003)$, not over $\mathbb Q$.
