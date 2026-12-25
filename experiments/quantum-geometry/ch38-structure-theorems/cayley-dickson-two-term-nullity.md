# The nullity of a two-term basis sum in every Cayley–Dickson algebra

The Cayley–Dickson doubling produces the complex numbers, the quaternions, the octonions, the 16-dimensional sedenions and then an infinite sequence of further algebras. From dimension 16 on, some sums $e_a\pm e_b$ of two basis vectors are zero divisors. This note computes the dimension of the kernel of multiplication by such a sum, for every pair of basis vectors in every algebra of the sequence. The kernel dimension is an integer that can be read off the binary digits of $a$ and $b$. In dimension 16 it gives the known split of 64 pairs into 42 singular and 22 invertible ones. The same rule continues in every later dimension.

## 1. The question

[Section 38.36](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s36-rank-collapse-at-4096-sedenion-zero-divisors-and-nullspace-mass.md) of *Geometric Intuition for Quantum Computing* studies left multiplication by $e_i\pm e_{8+j}$, $0\le i,j\le 7$, on the sedenions. For each sign 22 of the 64 pairs have rank 16 and 42 have rank 12. The section reads the third tensor power, of dimension $16^3=4096$, as the place where rank collapse sets in.

Three questions follow. Which property of $(i,j)$ decides between the two ranks? What are the ranks in dimension 32, 64 and beyond? Is anything about dimension 16 special apart from being the first case? Theorem 3 answers the first question, Theorems 1 and 2 the second and Theorem 3(b) the third.

## 2. Definitions

**Algebras.** Let $F$ be a field of characteristic different from 2 and let $\gamma_0,\gamma_1,\dots$ be nonzero elements of $F$. Put $A_0=F$ with trivial conjugation, and $A_{t+1}=A_t\times A_t$ with

$$
(a,b)(c,d)=(ac+\gamma_t\bar d b, da+b\bar c),\qquad \overline{(a,b)}=(\bar a,-b). \tag{1}
$$

$A_n$ has dimension $2^n$. Its basis is defined by $e_0=1$ in $A_0$ and, for $0\le p<2^t$, by $e_p=(e_p,0)$ and $e_{2^t+p}=(0,e_p)$ in $A_{t+1}$. The *standard* algebra has $\gamma_t=-1$ for all $t$. Over the real numbers it is $\mathbb C$, $\mathbb H$, $\mathbb O$ and the sedenions for $n=1,2,3,4$.

**Indices.** An index $0\le a<2^n$ is identified with its vector of binary digits in $\mathbb F_2^n$. The digit of weight $2^t$ is $a_t$, and $a\oplus b$ is the bitwise sum mod 2. Two indices are *independent* if they are distinct and both nonzero, which is linear independence over $\mathbb F_2$. For a basis vector put $n(e_a)=e_a\bar e_a$. This is the scalar $\prod_{t: a_t=1}(-\gamma_t)$, as Section 5 shows. In the standard algebra it is 1 for every $a$.

**The integer $\nu_n(a,b)$.** For $0\le a,b<2^n$ and $a\ne b$ put $h=2^{n-1}$, $i=a \bmod h$, $j=b\bmod h$. Define

- (R1) $\nu_n(a,b)=2\nu_{n-1}(i,j)$ if $a,b$ lie in the same half, that is, both are $< h$ or both are $\ge h$;
- (R2) $\nu_n(a,b)=h-4-2\nu_{n-1}(i,j)$ if they lie in opposite halves and $i,j$ are independent;
- (R3) $\nu_n(a,b)=0$ if they lie in opposite halves and $i,j$ are not independent.

In (R1) we have $i\ne j$. In (R2) we have $h\ge4$, because for $h\le2$ the residues $i,j$ are 0 or 1 and no such pair is independent.

## 3. Results

**Theorem 1 (nullity).** Let $a\ne b$, let $\alpha,\beta\in F$ be nonzero, and let $L$ be left multiplication by $\alpha e_a+\beta e_b$ on $A_n$. Then

- $\dim\ker L=\nu_n(a,b)$ if $\alpha^2 n(e_a)=\beta^2 n(e_b)$;
- $\dim\ker L=2^{n-1}-\nu_n(a,b)$ if $\alpha^2 n(e_a)=-\beta^2 n(e_b)$;
- $\dim\ker L=0$ otherwise.

The integer $\nu_n(a,b)$ depends neither on $F$ nor on the parameters $\gamma_t$. Right multiplication satisfies the same formulas. In the standard algebra $e_a+e_b$ and $e_a-e_b$ both have nullity $\nu_n(a,b)$.

**Theorem 2 (closed form).** Let $k=a\oplus b$. If $a=0$ or $b=0$, then $\nu_n(a,b)=0$. Otherwise let $r$ be the least integer such that $a\bmod 2^r$ and $b\bmod 2^r$ are independent. Then

$$
\nu_n(a,b)=4\sum_{s=3}^{n-1}2^{n-1-s}E_s,\qquad E_s=\bigoplus_{t=\max(s,r)}^{n-1}k_t\in\lbrace 0,1\rbrace. \tag{2}
$$

**Theorem 3 (singular sums).**

- (a) Let $t$ be the position of the highest digit in which $a$ and $b$ differ. Then $\nu_n(a,b)\ne0$ if and only if $t\ge3$ and $a\bmod2^t$, $b\bmod2^t$ are independent.
- (b) Let $m\ge3$ and $0\le i,j<2^m$. In the standard algebra $A_{m+1}$ the sum $e_i\pm e_{2^m+j}$ is singular if and only if $i,j$ are independent. For each sign this gives $(2^m-1)(2^m-2)$ singular and $3\cdot2^m-2$ nonsingular pairs. The nullities that occur on the singular pairs are exactly $4,12,20,\dots,2^m-4$. So the nullity is constant on them only for $m=3$. For $m=2$ there are 6 independent pairs and no singular sum.

**Theorem 4 (distribution).** For $n\ge3$ the values of $\nu_n$ are exactly $0,4,8,\dots,2^{n-1}-4$. For $n\ge4$ and $0\le x<2^{n-3}$ let $\ell(x)$ be the length of the initial run of equal digits in the $(n-3)$-digit binary expansion of $x$, leading zeros included. The number of ordered pairs $a\ne b$ with $\nu_n(a,b)=4x$ is

$$
M_n(x)=3\cdot2^{n-1}(2\ell(x)+1)+3\cdot2^{n-1-\ell(x)}+[x=0](5\cdot2^n-8). \tag{3}
$$

So $2^{n-2}(6n-5)+2$ unordered pairs have $\nu_n=0$ (for $n\ge3$), and $2^{n-2}(6n-15)+6$ unordered pairs have the largest value $2^{n-1}-4$ (for $n\ge4$).

**Theorem 5 (total).** Let $h=2^{n-1}$ with $n\ge1$. The sum of $\nu_n(a,b)$ over all unordered pairs is $(h-1)(h-2)(h-4)$. For $h\ge 8$ this is the number of ordered linearly independent triples in $\mathbb F_2^{n-1}$, and it is 0 for $h\le4$.

**Theorem 6 (singular values).** In the standard real algebra let $\alpha,\beta$ be nonzero reals. Left multiplication by $\alpha e_a+\beta e_b$ has the singular values $\lvert\alpha\rvert+\lvert\beta\rvert$ and $\bigl\lvert\lvert\alpha\rvert-\lvert\beta\rvert\bigr\rvert$, each $\nu_n(a,b)$ times, and $\sqrt{\alpha^2+\beta^2}$, $2^n-2\nu_n(a,b)$ times. Hence $\lvert\det L\rvert=(\alpha^2+\beta^2)^{2^{n-1}-\nu}\lvert\alpha^2-\beta^2\rvert^{\nu}$ with $\nu=\nu_n(a,b)$.

**Examples.** The first opposite-half cases, for either sign, are

| dimension | $m$ | singular pairs | nonsingular pairs | nullities of the singular pairs |
| ---: | ---: | ---: | ---: | --- |
| 8 | 2 | 0 | 16 | none |
| 16 | 3 | 42 | 22 | 4 (42 pairs) |
| 32 | 4 | 210 | 46 | 4 (84 pairs), 12 (126 pairs) |
| 64 | 5 | 930 | 94 | 4, 12, 20, 28 |
| 128 | 6 | 3906 | 190 | 4, 12, …, 60 |

For the book's witness $e_1+e_{10}$ we have $n=4$, $a=0001$, $b=1010$ in binary, $k=1011$. The residues mod 4 are 1 and 2, so $r=2$. The only digit is $E_3=k_3=1$, and $\nu_4(1,10)=4$.

The kernel always has a basis of two-term sums of basis vectors, see (6) and the proof of Lemma 1. The rank of a tensor power is the power of the rank, so for $m=3$ the third tensor power has rank $12^3=1728$, as the book states.

## 4. Elementary facts

The first two facts hold for all parameters.

**(F1)** $e_0$ is a two-sided unit, $\overline{xy}=\bar y\bar x$ and $\bar{\bar x}=x$.

*Proof.* $(1,0)(c,d)=(c,d)$ and $(a,b)(1,0)=(a,b)$ because $\bar1=1$. For the second claim use induction. By (1), $\overline{(a,b)(c,d)}=(\bar c\bar a+\gamma\bar b d,-da-b\bar c)$, and $\overline{(c,d)}\cdot\overline{(a,b)}=(\bar c,-d)(\bar a,-b)=(\bar c\bar a+\gamma\bar b d,-b\bar c-da)$. ∎

**(F2)** $\bar e_a=-e_a$ for $a\ne0$, and $e_ae_b=c(a,b)e_{a\oplus b}$ with

$$
c(a,b)=\sigma(a,b)g(a,b),\qquad g(a,b)=\prod_{t: a_t=b_t=1}(-\gamma_t),\qquad \sigma(a,b)\in\lbrace1,-1\rbrace. \tag{4}
$$

Here $\sigma$ is the function $c$ of the standard algebra. It does not depend on $\gamma$ or $F$.

*Proof.* The statement on conjugation is immediate from (1). For products use induction on the level. For $p,q<2^t$ formula (1) gives $(e_p,0)(e_q,0)=(e_pe_q,0)$, $(e_p,0)(0,e_q)=(0,e_qe_p)$, $(0,e_p)(e_q,0)=(0,e_p\bar e_q)$ and $(0,e_p)(0,e_q)=(\gamma_t\bar e_qe_p,0)$. Each result is a scalar times the basis vector with index $a\oplus b$. The scalar is $c(p,q)$, $c(q,p)$, $\pm c(p,q)$ or $\pm\gamma_tc(q,p)$, where the sign comes from $\bar e_q=\pm e_q$ and does not depend on $\gamma$. The function $g$ is symmetric. In the first three cases the digit $t$ is not set in both $a$ and $b$, so $g(a,b)=g(p,q)$. In the last case $g(a,b)=(-\gamma_t)g(p,q)$, and the standard algebra has $-1$ where $A_{t+1}$ has $\gamma_t$, so the ratio of the two scalars is multiplied by $-\gamma_t$. ∎

From here to the end of Section 6, $e_a$ denotes a basis vector of the **standard** algebra. Integer coefficients suffice for the products of basis vectors, so all identities below hold over every field.

**(F3)** $\bar e_a(e_ax)=x=(xe_a)\bar e_a$ for every $x$. In particular $e_a^2=-1$ for $a\ne0$.

*Proof.* It suffices to prove $\bar e(ex)=x$ for all basis vectors $e$ and all $x$. Since $\bar e=\pm e$, it also gives $e(\bar ex)=x$, and conjugation gives $(xe)\bar e=\overline{e(\bar e\bar x)}=x$. Use induction on the level. For $e=(u,0)$ we have $(u,0)(c,d)=(uc,du)$ and $(\bar u,0)(uc,du)=(\bar u(uc),(du)\bar u)=(c,d)$. For $e=(0,v)$ we have $(0,v)(c,d)=(-\bar dv,v\bar c)$ and $\bar e=(0,-v)$. Now $(0,-v)(C,D)=(\bar Dv,-v\bar C)$. With $C=-\bar dv$ and $D=v\bar c$ we get $\bar D=c\bar v$ and $\bar C=-\bar vd$, so the result is $((c\bar v)v,v(\bar vd))=(c,d)$ by the induction hypothesis for $\bar v=\pm v$. For the last claim put $x=e_0$. ∎

**(F4)** If $a,b$ are independent, then $e_ae_b=-e_be_a$.

*Proof.* $e_ae_b=\pm e_{a\oplus b}$ with $a\oplus b\ne0$, so $-e_ae_b=\overline{e_ae_b}=\bar e_b\bar e_a=e_be_a$. ∎

**(F5)** $(e_ax)e_a=e_a(xe_a)$ for every basis vector $x$.

*Proof.* This is clear if $a=0$, $x=1$ or $x=e_a$. Otherwise $e_ax=-xe_a$ by (F4). With (F3) and $\bar e_a=-e_a$ we get $(e_ax)e_a=-(xe_a)e_a=x$ and $e_a(xe_a)=-e_a(e_ax)=x$. ∎

## 5. Reduction to a count

Fix $a\ne b$ in $[0,2^n)$ and put $d=a\oplus b\ne0$. For $0\le k<2^n$ define

$$
P(k)=\sigma(a,k)\,\sigma(a,k\oplus d)\,\sigma(b,k)\,\sigma(b,k\oplus d)\in\lbrace1,-1\rbrace. \tag{5}
$$

Since $P(k)=P(k\oplus d)$, this is a function on the $2^{n-1}$ two-element sets $\lbrace k,k\oplus d\rbrace$. Let $q_n(a,b)$ be the number of these sets with $P=1$. Section 6 proves $q_n=\nu_n$.

**Lemma 1.** Theorem 1 holds with $q_n(a,b)$ in place of $\nu_n(a,b)$.

*Proof.* Work in $A_n$ with arbitrary parameters. Let $k'=k\oplus d$. Then $a\oplus k'=b\oplus k$ and $b\oplus k'=a\oplus k$. So $L$ maps the plane spanned by $e_k,e_{k'}$ to the plane spanned by $e_{a\oplus k},e_{b\oplus k}$. The source planes partition the basis, and the target planes do so too, being their images under $k\mapsto a\oplus k$. So $\dim\ker L$ is the sum of the nullities of the blocks

```math
\begin{pmatrix}\alpha c(a,k)&\beta c(b,k')\\ \beta c(b,k)&\alpha c(a,k')\end{pmatrix}.
```

All entries are nonzero. A block has nullity 1 if its determinant $\Delta=\alpha^2c(a,k)c(a,k')-\beta^2c(b,k)c(b,k')$ vanishes, and 0 otherwise.

By (4), $c(a,k)c(a,k')=\sigma(a,k)\sigma(a,k')g(a,k)g(a,k')$. Take a digit $t$ with $a_t=1$. If $d_t=1$, exactly one of $k_t,k'_t$ is 1 and the factor of $g(a,k)g(a,k')$ is $-\gamma_t$. If $d_t=0$, it is $(-\gamma_t)^{2k_t}$. Hence

$$
g(a,k)g(a,k')=g(a,d)w,\qquad w=\prod_{t: d_t=0, a_t=1}(-\gamma_t)^{2k_t}.
$$

Where $d_t=0$ we have $a_t=b_t$, so $g(b,k)g(b,k')=g(b,d)w$ with the same $w\ne0$. Therefore

$$
\Delta=\pm w\bigl(\alpha^2g(a,d)-P(k)\beta^2g(b,d)\bigr).
$$

Next, $n(e_a)=\prod_{a_t=1}(-\gamma_t)$. For $a=0$ this is 1. For $a\ne0$ we have $n(e_a)=-c(a,a)=-\sigma(a,a)g(a,a)=g(a,a)$ by (F3). Split the digits with $a_t=1$ into those with $b_t=0$, where $d_t=1$, and those with $b_t=1$. This gives $n(e_a)=g(a,d)g(a,b)$, and likewise $n(e_b)=g(b,d)g(a,b)$. So $\Delta=0$ if and only if $\alpha^2n(e_a)=P(k)\beta^2n(e_b)$.

If $\alpha^2n(e_a)=\beta^2n(e_b)$, a block with $P=-1$ would need $2\beta^2n(e_b)=0$, which is impossible. So the singular blocks are those with $P=1$, and there are $q_n(a,b)$ of them. If $\alpha^2n(e_a)=-\beta^2n(e_b)$, they are the blocks with $P=-1$, and there are $2^{n-1}-q_n(a,b)$. Otherwise no block is singular.

*Right multiplication.* By (F1), $yx=\overline{\bar x\bar y}$, so right multiplication by $x$ has the same nullity as left multiplication by $\bar x$. For $x=\alpha e_a+\beta e_b$ we have $\bar x=\pm\alpha e_a\pm\beta e_b$, and the three cases depend only on $\alpha^2$ and $\beta^2$. ∎

*Kernel vectors.* In the standard algebra and for $s=\pm1$, on each plane with $P(k)=1$ the kernel of left multiplication by $e_a+se_b$ is spanned by

$$
e_k-s\,\sigma(a,k)\sigma(b,k\oplus d)\,e_{k\oplus d}. \tag{6}
$$

**Lemma 2.** If $a=0$ or $b=0$, then $q_n(a,b)=0$. If $a,b$ are independent, then $2q_n(a,b)=N_n(a,b)$ with

$$
N_n(a,b)=\bigl\lvert\lbrace k: e_a(e_be_k)=e_b(e_ae_k)\rbrace\bigr\rvert .
$$

For every other $k$, $e_a(e_be_k)=-e_b(e_ae_k)$.

*Proof.* Both products are $\pm e_{d\oplus k}$, which gives the last sentence. By (F3), $e_c(e_ce_j)=-e_j$ for $c\ne0$, that is $\sigma(c,j)\sigma(c,c\oplus j)=-1$. If $a=0$, then $d=b$ and $P(k)=\sigma(b,k)\sigma(b,b\oplus k)=-1$ for all $k$. The case $b=0$ is the same. If both are nonzero, apply the identity to $(c,j)=(a,b\oplus k)$ and $(b,a\oplus k)$. It gives $\sigma(a,k\oplus d)=-\sigma(a,b\oplus k)$ and $\sigma(b,k\oplus d)=-\sigma(b,a\oplus k)$, so

$$
P(k)=[\sigma(b,k)\sigma(a,b\oplus k)]\cdot[\sigma(a,k)\sigma(b,a\oplus k)].
$$

The brackets are the signs of $e_a(e_be_k)$ and $e_b(e_ae_k)$. So $N_n(a,b)$ counts the $k$ with $P(k)=1$, and each two-element set contains two values of $k$. ∎

## 6. The recursion for the count

Here $q_n$ is shown to satisfy (R1), (R2) and (R3). Since $A_0$ has no pair $a\ne b$, this gives $q_n=\nu_n$ and, with Lemma 1, Theorem 1.

Let $h=2^{n-1}$, let $A$ be the standard algebra of dimension $h$, and let $u=e_i$, $v=e_j$ in $A$. For $c,d\in A$

$$
(u,0)(c,d)=(uc,du),\qquad(0,v)(c,d)=(-\bar dv,v\bar c). \tag{7}
$$

Every condition below is linear in a basis vector $x$, so it holds for $x$ if and only if it holds for $\bar x=\pm x$. For independent $i,j$ let $\mathrm{Com}(i,j)$ be the set of $k<h$ with $u(ve_k)=v(ue_k)$. It has $N_{n-1}(i,j)$ elements.

**Both indices in the lower half: $a=i$, $b=j$.** If one of them is 0, both sides of (R1) are 0 by Lemma 2. Let both be nonzero. On $(x,0)$ we compare $u(vx)$ with $v(ux)$. On $(0,x)$ we compare $(xv)u$ with $(xu)v$. Conjugation turns the second comparison into $u(v\bar x)$ against $v(u\bar x)$. Both conditions say $k\in\mathrm{Com}(i,j)$, so $N_n(a,b)=2N_{n-1}(i,j)$. This is (R1).

**Both in the upper half: $a=h+i$, $b=h+j$, $i\ne j$.** From (7),

$$
(0,u)[(0,v)(c,d)]=(-(c\bar v)u,-u(\bar vd)),\qquad(0,v)[(0,u)(c,d)]=(-(c\bar u)v,-v(\bar ud)).
$$

If $i,j$ are both nonzero, then $\bar u=-u$, $\bar v=-v$ and the two vectors are $((cv)u,u(vd))$ and $((cu)v,v(ud))$. These are the comparisons of the previous case, so $N_n(a,b)=2N_{n-1}(i,j)$. If $i=0$, then $u=1$, $\bar v=-v$, and the vectors are $(cv,vd)$ and $(-cv,-vd)$. They are never equal on a basis vector, so $N_n(a,b)=0=2q_{n-1}(0,j)$. For $j=0$ exchange the roles. This is (R1).

**Opposite halves: $a=i$, $b=h+j$.** The other order is the same, because $P$ is symmetric in $a,b$. If $i=0$, then $q_n(a,b)=0$ by Lemma 2, as (R3) says. Let $i\ne0$, so $\bar u=-u$. From (7),

$$
(u,0)[(0,v)(c,d)]=(-u(\bar dv),(v\bar c)u),\qquad(0,v)[(u,0)(c,d)]=((u\bar d)v,-v(\bar cu)).
$$

Put $x=\bar c$ on the first copy of $A$ and $x=\bar d$ on the second. Then

$$
(e_k,0)\text{ is counted in }N_n(a,b)\iff(vx)u=-v(xu)\text{ for }x=e_k, \tag{8}
$$

$$
(0,e_k)\text{ is counted in }N_n(a,b)\iff(ux)v=-u(xv)\text{ for }x=e_k. \tag{9}
$$

If $j=0$, then $v=1$, (8) says $xu=-xu$ and (9) says $ux=-ux$. Neither ever holds. If $j=i$, both conditions say $(ux)u=-u(xu)$, which contradicts (F5). In both cases $N_n(a,b)=0$. This is (R3).

Let $i,j$ be independent. Then $\bar u=-u$ and $\bar v=-v$. Conjugation turns (8) into $u(\bar xv)=-(u\bar x)v$, which is (9) for $\bar x$. So the two counts agree and

$$
N_n(a,b)=2\bigl\lvert\lbrace k<h: (ux)v=-u(xv)\text{ for }x=e_k\rbrace\bigr\rvert. \tag{10}
$$

**Claim.** Let $W=\lbrace0,i,j,i\oplus j\rbrace$. It has four elements.

1. For $k\in W$ and $x=e_k$: $(ux)v=u(xv)$ and $k\notin\mathrm{Com}(i,j)$.
2. For $k\notin W$ and $x=e_k$: $(ux)v=-u(xv)$ if and only if $k\notin\mathrm{Com}(i,j)$.

*Proof of 1.* By (F3) and (F4), $u(uv)=-v$, $(uv)v=-u$ and $v(uv)=-v(vu)=u$. The vector with index $i\oplus j$ is $\pm uv$. This gives the table

| $x$ | $(ux)v$ | $u(xv)$ | $u(vx)$ | $v(ux)$ |
| --- | --- | --- | --- | --- |
| $1$ | $uv$ | $uv$ | $uv$ | $-uv$ |
| $u$ | $-v$ | $-v$ | $v$ | $-v$ |
| $v$ | $-u$ | $-u$ | $-u$ | $u$ |
| $uv$ | $1$ | $1$ | $-1$ | $1$ |

The second and third columns agree. The fourth and fifth are opposite.

*Proof of 2.* For $k\notin W$ the vectors $x$ and $v$ have distinct nonzero indices, and $ux=\pm e_{i\oplus k}$ with $i\oplus k\notin\lbrace0,j\rbrace$. So (F4) gives $(ux)v=-v(ux)$ and $xv=-vx$, hence $u(xv)=-u(vx)$. Therefore $(ux)v=-u(xv)$ is equivalent to $v(ux)=-u(vx)$. By the last sentence of Lemma 2 this means $k\notin\mathrm{Com}(i,j)$. ∎

By the claim, the set counted in (10) is the complement of $\mathrm{Com}(i,j)$ without $W$, and $W$ lies in that complement. So it has $h-N_{n-1}(i,j)-4$ elements. With Lemma 2,

$$
q_n(a,b)=\tfrac12N_n(a,b)=h-4-N_{n-1}(i,j)=h-4-2q_{n-1}(i,j).
$$

This is (R2). **Theorem 1 is proved.** ∎

*Reading of the count.* For $m\ge 1$ and all $i,j<2^m$, $\nu_{m+1}(i,2^m+j)$ is the number of basis vectors $x$ of the standard $A_m$ with $(e_ix)e_j\ne e_i(xe_j)$. For independent $i,j$ this is (10). If $i=0$ or $j=0$ the two products agree, and for $i=j$ they agree by (F5).

## 7. Proof of the closed form

If $a=0$ or $b=0$, then $\nu_n(a,b)=0$ by Lemma 2. Otherwise some $r\le n$ exists, since $a,b<2^n$ are distinct and nonzero. No two residues mod 2 are independent, so $r\ge2$. Fix $r$ and use induction on $n\ge r$, for all pairs whose least independent level is $r$.

*Start, $n=r$.* The residues of $a,b$ mod $2^{r-1}$ are not independent. If $a,b$ lie in the same half, these residues are distinct, so one of them is 0, and $\nu_r(a,b)=0$ by (R1) and Lemma 2. If they lie in opposite halves, $\nu_r(a,b)=0$ by (R3). In (2) every $E_s$ is an empty sum, because $\max(s,r)>r-1$. Both sides are 0.

*Step from $n$ to $n+1$.* Let $a,b<2^{n+1}$ and let $a',b'$ be their residues mod $2^n$. These are independent and have the same $r$. Let $E'_s$ be the digits for $(a',b')$ and $E_s$ those for $(a,b)$. For $3\le s\le n$ we have $\max(s,r)\le n$, so $E_s=E'_s\oplus k_n$, where $E'_n=0$ is an empty sum. By the induction hypothesis,

$$
4\sum_{s=3}^{n}2^{n-s}E'_s=2\cdot4\sum_{s=3}^{n-1}2^{n-1-s}E'_s=2\nu_n(a',b').
$$

If $k_n=0$, then $a,b$ lie in the same half and the right side of (2) is $2\nu_n(a',b')$, as in (R1). If $k_n=1$, they lie in opposite halves, every digit is complemented, and the right side of (2) is $4\sum_{s=3}^n2^{n-s}-2\nu_n(a',b')=2^n-4-2\nu_n(a',b')$, as in (R2). ∎

It follows that $\nu_n=0$ for $n\le3$ and that for $n\ge3$

$$
4\mid\nu_n(a,b),\qquad0\le\nu_n(a,b)\le4(2^{n-3}-1)=2^{n-1}-4. \tag{11}
$$

**The level $r$ is needed.** The nullity is not a function of $a\oplus b$. For example $1\oplus10=3\oplus8=11$, but $\nu_4(1,10)=4$, with $r=2$, and $\nu_4(3,8)=0$, with $r=4$.

**Gray code.** Let $r\le3$ and $x=\nu_n(a,b)/4$. The binary digits of $x$, highest first, are $E_3,\dots,E_{n-1}$ with $E_s=k_s\oplus\dots\oplus k_{n-1}$. The inverse Gray code of $\lfloor k/8\rfloor$ has the same digits with $E_s$ at weight $2^{s-3}$. So $x$ is the reversal of that code, written with $n-3$ digits. For $r>3$ the digits $k_3,\dots,k_{r-1}$ play no role and $E_3=\dots=E_r$.

## 8. Proof of Theorem 3

(a) Suppose $\nu_n(a,b)\ne0$. By (2) some $E_s$ is 1, so $k_{t'}=1$ for some $t'\ge\max(3,r)$. The highest differing digit then satisfies $t\ge t'$, so $t\ge3$ and $t\ge r$, and $a,b$ are independent mod $2^t$. Conversely let $t\ge3$ and let $a,b$ be independent mod $2^t$. Then $r\le t$, $k_t=1$ and all higher digits of $k$ are 0. So $E_t=1$ and $\nu_n(a,b)\ge4\cdot2^{n-1-t}>0$.

(b) For the pair $(i,2^m+j)$ the highest differing digit is $t=m\ge3$, so (a) with $n=m+1$ gives the criterion. There are $(2^m-1)(2^m-2)$ ordered independent pairs in $\mathbb F_2^m$, and $4^m-(2^m-1)(2^m-2)=3\cdot2^m-2$.

If $i,j$ are independent, then $\nu_{m+1}(i,2^m+j)=2^m-4-2\nu_m(i,j)$ by (R2). Here $4\mid\nu_m(i,j)$ and $8\mid2^m$, so the value is $\equiv4$ mod 8. By (11) it lies between $2^m-4-2(2^{m-1}-4)=4$ and $2^m-4$. All the values $4,12,\dots,2^m-4$ occur, because $\nu_m$ takes every value $4x$ with $0\le x<2^{m-3}$ on independent pairs. This is shown at the end of Section 9. There is one value only if $2^m-4=4$, that is $m=3$. For $m=2$, (R2) gives $4-4-0=0$. ∎

## 9. Proof of Theorem 4

Let $n\ge4$ and let $D_r=(2^r-1)(2^r-2)$ be the number of ordered independent pairs in $[0,2^r)$. Sort the ordered pairs $a\ne b$ in $[0,2^n)$ by $r$.

- *One of $a,b$ is 0.* There are $2(2^n-1)$ such pairs, with $\nu=0$.
- *Case $r\le3$.* The residues mod 8 form one of $D_3=42$ independent pairs, and the digits $t\ge3$ of $a$ and $b$ are free. Each string $(k_3,\dots,k_{n-1})$ arises from $2^{n-3}$ choices of these digits. The map $(k_3,\dots,k_{n-1})\mapsto(E_3,\dots,E_{n-1})$ is a bijection, with inverse $k_{n-1}=E_{n-1}$, $k_s=E_s\oplus E_{s+1}$. So each $x$ is attained $42\cdot2^{n-3}$ times.
- *Case $4\le r\le n-1$.* The residues are independent mod $2^r$ and not mod $2^{r-1}$. Each pair mod $2^{r-1}$ has 4 lifts, and all lifts of an independent pair are independent. So there are $D_r-4D_{r-1}=3\cdot2^r-6$ such residue pairs. Here $E_3=\dots=E_r$, and $(k_r,\dots,k_{n-1})\mapsto(E_r,\dots,E_{n-1})$ is a bijection, each string arising $2^{n-r}$ times. So $x$ is attained $(3\cdot2^r-6)2^{n-r}$ times if its first $r-2$ digits are equal, that is if $r\le\ell(x)+2$, and never otherwise.
- *Case $r=n$.* There are $D_n-4D_{n-1}=3\cdot2^n-6$ pairs, with $\nu=0$.

Write $\ell=\ell(x)\le n-3$. The number of ordered pairs with $\nu_n=4x$ is

```math
\begin{aligned}
M_n(x)&=42\cdot2^{n-3}+\sum_{r=4}^{\ell+2}(3\cdot2^n-6\cdot2^{n-r})+[x=0]\,(3\cdot2^n-6+2^{n+1}-2)\\
&=42\cdot2^{n-3}+3(\ell-1)2^n-6(2^{n-3}-2^{n-\ell-2})+[x=0]\,(5\cdot2^n-8)\\
&=9\cdot2^{n-1}+6(\ell-1)2^{n-1}+3\cdot2^{n-1-\ell}+[x=0]\,(5\cdot2^n-8),
\end{aligned}
```

which is (3). It is positive for each $x$, so all multiples of 4 from 0 to $2^{n-1}-4$ occur, and no other values by (11). For $n=3$ we have $\nu_3=0$ for all pairs.

For $x=0$ we have $\ell=n-3$, so $M_n(0)/2=3\cdot2^{n-2}(2n-5)+6+5\cdot2^{n-1}-4=2^{n-2}(6n-5)+2$. For $n=3$ this formula gives 28, the number of all pairs, which is correct. The largest value belongs to $x=2^{n-3}-1$, whose digits are all 1. Again $\ell=n-3$, so $M_n(x)/2=2^{n-2}(6n-15)+6$ for $n\ge4$.

*Independent pairs only.* Leave out the $2(2^n-1)$ pairs that contain 0. They all have $x=0$. For $n\ge4$ the number of independent ordered pairs with $\nu_n=4x$ is $3\cdot2^{n-1}(2\ell+1)+3\cdot2^{n-1-\ell}+[x=0](3\cdot2^n-6)$, which is positive for every $x$. For $n=3$ it is 42 for $x=0$. So every value occurs on independent pairs, as Section 8 needs. By (R2) this is also the number of $(i,j)$ with $\nu_{n+1}(i,2^n+j)=2^n-4-8x$. For $n=4$ it gives 126 pairs of nullity 12 and 84 of nullity 4. ∎

## 10. Total, zero products and fixed difference

*Proof of Theorem 5.* Let $S_n$ be the sum of $\nu_n(a,b)$ over ordered pairs $a\ne b$. Pairs containing 0 contribute nothing. Sum (R1) over the two halves, and (R2), (R3) over the two orders of opposite halves:

$$
S_n=2\cdot2S_{n-1}+2\bigl[(h-1)(h-2)(h-4)-2S_{n-1}\bigr]=2(h-1)(h-2)(h-4).
$$

The unordered sum is half of this. ∎

**Corollary 7 (zero products).** In the standard algebra call two-element sets $\lbrace a,b\rbrace$ and $\lbrace c,d\rbrace$ *related* if $(e_a+se_b)(e_c+te_d)=0$ for some signs $s,t$. Each set $\lbrace a,b\rbrace$ is related to exactly $\nu_n(a,b)$ sets. The relation is symmetric and irreflexive. The number of unordered related pairs is $\frac12(h-1)(h-2)(h-4)$, that is 84, 1260, 13020 for $n=4,5,6$.

*Proof.* The product is a combination of $e_{a\oplus c},e_{b\oplus d},e_{a\oplus d},e_{b\oplus c}$ with coefficients $\pm1$, and $a\oplus c$ differs from $a\oplus d$ and $b\oplus c$. So it vanishes only if $a\oplus c=b\oplus d$, that is $c\oplus d=a\oplus b$. Then $\lbrace c,d\rbrace$ is one of the sets $\lbrace k,k\oplus a\oplus b\rbrace$ that Section 5 attaches to $a,b$. By (6) it is related to $\lbrace a,b\rbrace$ if and only if $P=1$ on it. This gives $\nu_n(a,b)$ sets.

Let the two sets be related. Then $a,b\ne0$, since otherwise $\nu_n(a,b)=0$. Also $c,d\ne0$, because $P(k)=-1$ for $k=0$: there $e_a(e_be_0)=-e_b(e_ae_0)$ by (F4). So all four vectors change sign under conjugation, and conjugating the product shows that the relation is symmetric. It is irreflexive because $P(a)=-1$: by (F3) and (F4), $e_a(e_be_a)=-e_a(e_ae_b)=e_b$ and $e_b(e_ae_a)=-e_b$. The number of unordered related pairs is therefore half of the total in Theorem 5. ∎

**Corollary 8 (fixed difference).** Let $T_n(k)$ be the sum of $\nu_n(a,a\oplus k)$ over $0\le a<2^n$, for $0<k<2^n$. Put $h=2^{n-1}$. Then $T_n(k)=4T_{n-1}(k)$ for $k<h$, $T_n(h)=0$, and $T_n(h+S)=2(h-2)(h-4)-4T_{n-1}(S)$ for $0<S<h$.

*Proof.* For $k<h$ the pairs lie in the same half and (R1) applies in both halves. For $k=h+S$ the residues are $i$ and $i\oplus S$, each value of $i$ occurring for two values of $a$. They are independent if and only if $S\ne0$ and $i\notin\lbrace0,S\rbrace$, which leaves $h-2$ values of $i$. Sum (R2). ∎

*Proof of Theorem 6.* Take the block of Lemma 1 with $c=\sigma$. Both columns have squared length $\alpha^2+\beta^2$. Their inner product is $\alpha\beta[\sigma(a,k)\sigma(b,k')+\sigma(b,k)\sigma(a,k')]$, which is 0 if $P(k)=-1$ and $\pm2\alpha\beta$ if $P(k)=1$. So the squared singular values of the block are $\alpha^2+\beta^2$ twice in the first case and $(\lvert\alpha\rvert\pm\lvert\beta\rvert)^2$ in the second. The source planes are mutually orthogonal, and so are the target planes, so the singular values of $L$ are those of the blocks. There are $\nu_n(a,b)$ blocks with $P=1$ and $2^{n-1}-\nu_n(a,b)$ with $P=-1$. The product of the singular values is the determinant formula. ∎

## 11. Scope

- **The other doubling rule.** Many texts use $(a,b)(c,d)=(ac+\gamma_td\bar b,\bar ad+cb)$. Let $A'_n$ be built with it. Define $\Phi_0=\mathrm{id}$ and $\Phi_{t+1}(a,b)=(\Phi_t(a),\overline{\Phi_t(b)})$. This is an isomorphism $A_n\to A'_n$ with $\Phi(e_a)=\pm e_a$. To see it, note that $\Phi$ commutes with conjugation, as it fixes $e_0$ and maps every other $e_a$ to $\pm e_a$. Write $a'$ for $\Phi(a)$ and so on. The image of the product (1) is $(a'c'+\gamma_t\bar d'b',\overline{d'a'+b'\bar c'})$. The product $(a',\bar b')(c',\bar d')$ in $A'_{t+1}$ is $(a'c'+\gamma_t\bar d'b',\bar a'\bar d'+c'\bar b')$. The two agree. Theorem 1 depends only on $\alpha^2$ and $\beta^2$, so it holds for $A'_n$ with the same $\nu_n$. The opposite algebras are covered by the statement on right multiplication.
- **Characteristic 2 is excluded.** There $1=-1$, and by the determinant formula in Lemma 1 all $2^{n-1}$ blocks are singular as soon as $\alpha^2n(e_a)=\beta^2n(e_b)$.
- **The second case of Theorem 1 occurs**, for example for $1+\sqrt{-1}e_1$ in $A_1$ over the complex numbers, and for $1+e_1$ in the split complex numbers ($\gamma_0=1$). Both have nullity 1.
- **The condition $m\ge3$** in Theorem 3(b) cannot be lowered.

**Consequence for §38.36.** The split $22+42$ is the case $m=3$ of a rule that holds in every later algebra. The proportion $(2^m-1)(2^m-2)/4^m$ of singular opposite-half pairs increases to 1. From dimension 32 on, the rank is no longer constant on them. The theorem gives no reason to single out 16 or 4096 beyond the fact that 16 is the first dimension in which the standard real algebra has zero divisors. The interpretation of 4096 as a closing point in the book is a model assumption, and this note neither supports nor refutes it.

## 12. Literature and what is new

- S. Zhilina, *Orthogonality graphs of real Cayley–Dickson algebras. Part II: The subgraph on pairs of basis elements*, Int. J. Algebra Comput. 31 (2021), 691–725, [doi:10.1142/S0218196721500338](https://doi.org/10.1142/S0218196721500338), [arXiv:2608.28163](https://arxiv.org/abs/2608.28163). Corollary 3.21 decides for $i\ne0$ which $(e_i,\pm e_j)$ are zero divisors in every real Cayley–Dickson algebra. It is quoted there from Part I, Theorem 6.16, Int. J. Algebra Comput. 31 (2021), 663–689, [doi:10.1142/S0218196721500326](https://doi.org/10.1142/S0218196721500326). For $F=\mathbb R$ and $i\ne0$ it contains the criterion of Theorem 3(b). Lemma 3.19 and Theorem 3.20 describe, recursively in the level, which such elements multiply to zero, so for $F=\mathbb R$ they determine the number of partners of a pair, our $\nu_n$, implicitly. The proof of Lemma 5.1(2) contains our maximal value as the degree $2^n-4$ of a vertex in $A_{n+1}$.
- G. P. Wilmot, *Structure of the Cayley–Dickson algebras*, [arXiv:2505.11747v5](https://arxiv.org/abs/2505.11747v5), Theorem 11, counts the pairs of two-term zero divisors as $\frac12N(N-1)(N-3)$ with $N=2^{n-1}-1$. This is the count in Corollary 7, half of the total in Theorem 5.
- R. P. C. de Marrais, *Placeholder substructures III*, [arXiv:0704.0112](https://arxiv.org/abs/0704.0112), Theorems 15 and 16, describes for fixed $a\oplus b=2^{n-1}+S$ how a new high bit of $S$ switches the zero-product pairs off and on. His unit of count is the box-kite, a configuration of 12 related pairs, so $T_n(2^{n-1}+S)$ is 48 times the number of box-kites. Corollary 8 gives his count of 23 box-kites in dimension 64 for $24< S<32$. In dimension 128 with $S=57$, where he gives no count, it gives 63.
- D. K. Biss, D. Dugger and D. C. Isaksen, *Large annihilators in Cayley–Dickson algebras*, Comm. Algebra 36 (2008), 632–664, [doi:10.1080/00927870701724094](https://doi.org/10.1080/00927870701724094), prove that the annihilator of any nonzero element of the real standard algebra has dimension at most $2^n-4n+4$. They attribute to G. Moreno the theorem that these dimensions are multiples of 4: *The zero divisors of the Cayley–Dickson algebras over the real numbers*, Bol. Soc. Mat. Mexicana (3) 4 (1998), 13–28, [arXiv:q-alg/9710013](https://arxiv.org/abs/q-alg/9710013).
- Two parts are checked in Lean. [`sedenion_statistics`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Algebra/CayleyDicksonLeftRank.lean#L980) is the case $m=3$ of Theorem 3(b) over $\mathbb Q$ for the plus sign, with nullity 4 on the 42 independent pairs and 0 on the other 22. [`leftSum_rank`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Algebra/CayleyDicksonCrossHalfRank.lean#L211) reduces the rank of $e_i+e_{2^n+j}$ to a count of nonzero $2\times2$ determinants, for every level of the standard algebra over $\mathbb Q$. It does not evaluate the count.

The closed formula (2) for a single pair, the distribution in Theorem 4, the form of Theorem 1 with arbitrary parameters and coefficients over any field of characteristic different from 2, and the multiplicities in Theorem 6 were not found in these sources. The proof is elementary and the search was short, so no claim of priority is made. The theorems are written proofs. Apart from the two Lean declarations above they are not machine-checked.

## 13. Finite checks

The program [cayley-dickson-two-term-nullity.py](cayley-dickson-two-term-nullity.py) uses only the Python standard library and exact integer, rational or modular arithmetic, and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/cayley-dickson-two-term-nullity.py
```

It prints one line per check and ends with `192 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 10 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| sign table against the product (1) | $n\le5$, four parameter lists |
| (F3)–(F5), the claim in Section 6, the associator count | $n\le6$, all indices |
| Theorem 1, standard algebra over $\mathbb Q$, by elimination | $n\le4$ all pairs, both signs, left and right; $n=5$ all unordered pairs, left |
| number of sets with $P=1$ against (R1)–(R3) and (2) | $n\le10$, all 698 027 unordered pairs |
| Theorems 3(a), 4, 5 | the same pairs |
| Theorem 3(b), evaluated from (2) | $2\le m\le9$ |
| all $2^n$ choices $\gamma_t=\pm1$ | $n\le6$, all pairs |
| Theorem 1 with random parameters and coefficients over $\mathbb F_3,\mathbb F_5,\mathbb F_7,\mathbb F_{13},\mathbb F_{101}$ | all ordered pairs for $n\le4$, 80 samples for $n=5,6$, for each field |
| Theorem 6, three coefficient pairs, as nullities of $L^TL-\lambda$ | $n\le4$, all pairs |
| Corollary 7, direct products, with the number of partners of every pair | $n\le6$; for $n\ge5$ only products with $a\oplus b=c\oplus d$ |
| Corollary 8 | $n\le8$ |
| second doubling rule with $\gamma_t=-1$, characteristic 2 | $n\le4$ |

The parameters and coefficients over finite fields are drawn from a generator with a fixed seed, so every run is identical. The checks test the theorems in these ranges. The statements for all $n$ rest on the proofs above.
