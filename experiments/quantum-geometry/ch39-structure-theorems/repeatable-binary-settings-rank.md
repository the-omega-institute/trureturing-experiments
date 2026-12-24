# How many independent repeatable yes/no settings a $d$-level system holds

A yes/no measurement is repeatable if asking the same question again surely gives the same answer. Several such settings on one $d$-level quantum system are described by a real matrix $H$: after answer $a=\pm1$ to setting $i$, setting $j$ answers $b=\pm1$ with probability $(1+ab\thinspace H_{ij})/2$. This note determines how large the rank of $H$ can be, that is, how many of the settings can have linearly independent rows in $H$. The largest rank is $3$ for $d=2$, $6$ for $d=3$, $d^2-1$ for every even $d$ and $d^2-2$ for every odd $d\ge7$. For $d=5$ it is $22$ or $23$. The general effects of quantum theory are allowed, not only projections. The note also gives an explicit family of settings indexed by the points of the sphere $S^{2d-2}$ whose matrix $H$ is the matrix of inner products of the points. So every positive semidefinite matrix with unit diagonal and rank at most $2d-1$ occurs in dimension $d$, and in dimension three this covers every rank up to five. A seventh independent setting forces a fourth level.

## 1. The question

[Section 39.3](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch39-s26-axiom-omega-quantum-mechanics-five-postulates.md) of *Geometric Intuition for Quantum Computing* asks how many levels a quantum system needs to reproduce the sequential records of five arithmetic settings. The entries $H_{ij}$ are inner products of unit vectors built from the zeros of the Riemann zeta function, one vector for each real number $s_j\ge\frac12$ in a finite list. These numbers are called nodes. By [Section 39.2](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch39-s25-axiom-omega-five-tier-deduction-cascade.md), $N$ distinct nodes $s_j>\frac12$ give a matrix $H$ of rank $N$, and Section 39.3 extends this to the node $\frac12$. Section 39.3 proves two facts for general effects.

- Every real positive semidefinite $5\times5$ matrix with unit diagonal can be realized in dimension $3$. The proof splits the five settings into three and two and treats singular matrices by a limit.
- In dimension $d$ the rank of $H$ is at most $d^2-1$, because differences of two states are traceless Hermitian matrices. In dimension $2$ this bound is $3$.

[Appendix I.12](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/appendix-i.md) treats the special case $H=I$, in which any two different settings are uncorrelated. The largest number $r(d)$ of such settings satisfies $r(3)=6$, $21\le r(5)\le22$ and $d^2-\frac{d+3}2\le r(d)\le d^2-2$ for odd $d$.

This leaves the following questions about arbitrary $H$.

1. Why five? Is there a construction without a case split, and what is its analogue in dimension $d$?
2. What is the largest rank of $H$ in dimension $d$, and is it reached by a positive definite $H$?
3. How many levels do $N$ nodes need?

## 2. Definitions

All matrices are complex $d\times d$ matrices unless stated otherwise, and $d\ge2$. $X^\ast$ is the conjugate transpose, $E_{kl}$ is a matrix unit, and $\lvert v\rangle\langle w\rvert$ is the matrix $vw^\ast$. For Hermitian $X,Y$ the inner product is $\langle X,Y\rangle=\operatorname{Tr}(XY)$, a real number. The real vector space $\operatorname{Herm}(d)$ of Hermitian matrices has dimension $d^2$, and $\perp$ refers to this inner product. An *involution* is a matrix with $A^2=I$. A *state* is a positive semidefinite matrix of trace $1$. $X\le Y$ means that $Y-X$ is positive semidefinite.

**Repeatable setting.** A triple $(A,\sigma^+,\sigma^-)$ of a Hermitian matrix $A$ with $-I\le A\le I$ and two states such that

$$
A\sigma^+=\sigma^+,\qquad A\sigma^-=-\sigma^- .
$$

The effects of the two answers are $(I\pm A)/2$, and $\sigma^\pm$ is the state after the answer $\pm$. They need not be projections, that is, $A^2\ne I$ is allowed.

**Realized matrix.** A family $(A_i,\sigma_i^\pm)$, $i=1,\dots,n$, of repeatable settings *realizes* the real $n\times n$ matrix $H$ if

$$
\operatorname{Tr}(A_j\sigma_i^{a})=a\,H_{ij}\qquad\text{for all }i,j\text{ and }a=\pm1. \tag{1}
$$

Symmetry of $H$ is not assumed. $H_{ii}=1$ holds automatically. A matrix with unit diagonal has all diagonal entries equal to $1$.

**Largest rank and least dimension.** $M(d)$ is the largest rank of a matrix realized in $\mathbb C^d$, over all $n$ and all families. For a real matrix $H$, $d_{\min}(H)$ is the least $d$ for which $H$ is realized in $\mathbb C^d$. In dimension $1$ there is no setting at all, because $A$ would need both eigenvalues $1$ and $-1$.

**Devices and records.** The definition describes exactly the devices of Section 39.3. Take a device whose whole memory is a system with space $\mathbb C^d$. Each setting $i$ is a fixed instrument with two outcomes. Suppose that at the first use both outcomes of every setting have positive probability, and that after outcome $a$ of setting $i$ the next setting $j$ gives $b$ with probability $(1+ab\thinspace H_{ij})/2$, where $H_{ii}=1$. Let $(I+A_j)/2$ be the effect of outcome $+$ of setting $j$, and let $\sigma_i^a$ be the state after outcome $a$ of a first use of setting $i$. The probabilities give (1). For $j=i$ they give $\operatorname{Tr}((I-aA_i)\sigma_i^a)=0$. Both factors are positive semidefinite, so $(I-aA_i)\sigma_i^a=0$. Hence the family realizes $H$. Conversely let a family realize $H$. Let setting $i$ measure the effects $(I\pm A_i)/2$ and then prepare $\sigma_i^\pm$, and start in the state $(\sigma_1^++\sigma_1^-)/2$. By (1) every first outcome is unbiased, and every later outcome follows the rule, in records of every length. So $d_{\min}(H)$ is the least dimension of a device with these records.

## 3. Results

**Theorem 1 (a sphere of settings).** Let $\mathbb C^d=\mathbb Cn\oplus F$ with a unit vector $n$ and $F=n^\perp$, and regard $F$ as the real Euclidean space $\mathbb R^{2d-2}$ with inner product $\operatorname{Re}\langle u,v\rangle$. For a unit vector $x=(z,u)\in\mathbb R\oplus F=\mathbb R^{2d-1}$ put

$$
A_x=z\,(2\lvert n\rangle\langle n\rvert-I)+\lvert n\rangle\langle u\rvert+\lvert u\rangle\langle n\rvert .
$$

If $u\ne0$, let $\sigma_x^{\pm}$ be the projections onto the $\pm1$ eigenvectors of $A_x$ in the plane $\operatorname{span}(n,u)$. If $u=0$, so that $z=\pm1$, let the state with the sign of $z$ be $\lvert n\rangle\langle n\rvert$ and the other one any state on $F$. These are repeatable settings, and any family of points $x_1,\dots,x_n$ of $S^{2d-2}$ realizes

$$
H_{ij}=\langle x_i,x_j\rangle=z_iz_j+\operatorname{Re}\langle u_i,u_j\rangle .
$$

Consequently every real positive semidefinite matrix with unit diagonal and rank at most $2d-1$, of any size, is realized in $\mathbb C^d$.

For $d=3$ and $x=(z,p,q,r,s)\in S^4$, in an orthonormal basis that starts with $n$,

$$
A_x=\begin{pmatrix}z&p-iq&r-is\\ p+iq&-z&0\\ r+is&0&-z\end{pmatrix},
$$

with eigenvalues $1$, $-1$, $-z$.

**Theorem 2 (largest rank).**

| $d$ | even | $3$ | $5$ | odd, $\ge7$ |
| --- | --- | --- | --- | --- |
| $M(d)$ | $d^2-1$ | $6$ | $22$ or $23$ | $d^2-2$ |

In each column the stated value ($22$ for $d=5$) is the rank of a *positive definite* matrix with unit diagonal, realized by exactly that many settings. So wherever $M(d)$ is determined, it is also the largest rank of a realized symmetric matrix and of a realized positive semidefinite matrix. For $d=3$ the six matrices $E_{kl}+E_{lk}$ and $iE_{kl}-iE_{lk}$ with $k<l$, the off-diagonal Gell-Mann matrices, realize $H=I_6$.

**Theorem 3 (dimension three).** Let a family in $\mathbb C^3$ realize $H$, put $Q_i=\sigma_i^++\sigma_i^-$ and let $m$ be the dimension of the real span of all $Q_i$.

1. If $m=1$, then $H$ is the matrix of inner products of unit vectors in $\mathbb R^3$.
2. If $m=2$, then the family is one of those of Theorem 1 for a suitable unit vector $n$. So $H$ is the matrix of inner products of unit vectors in $\mathbb R^5$.
3. If $m\ge3$, then $\operatorname{rank}H\le9-m$.

So $\operatorname{rank}H\le6$. Rank $6$ requires $m=3$ and $\operatorname{span}\lbrace A_j\rbrace=\operatorname{span}\lbrace Q_i\rbrace^\perp$.

**Theorem 4 (families of rank $d^2-2$).** Let $d$ be odd and let a family in $\mathbb C^d$ realize a matrix of rank $d^2-2$.

1. The matrices $Q_i=\sigma_i^++\sigma_i^-$ commute with each other and span a two-dimensional real space. In a common eigenbasis $Q_i=\operatorname{diag}(f_1(t_i),\dots,f_d(t_i))$ with real numbers $t_i$ and affine functions $f_k$ on $\mathbb R$.
2. (Covering condition.) For all $k\ne l$ there is a setting $i$ with $f_k(t_i)=f_l(t_i)>0$ and $(A_i)_{kl}\ne0$.
3. The set $J$ of all $t$ with $f_1(t),\dots,f_d(t)\ge0$ is a compact interval, and no $f_k$ vanishes at an interior point of $J$. At each end of $J$ at least one $f_k$ vanishes, and all $f_k$ that vanish there are the same function.

**Proposition 5 (dimension five).** If a family in $\mathbb C^5$ realizes a matrix of rank $23$, then in the notation of Theorem 4 at most one pair $k<l$ satisfies $f_k=f_l$ identically.

**Corollary 6 (how many levels are needed).** Let $H$ be a real positive semidefinite matrix with unit diagonal and rank $n$.

| rank $n$ | $1,2,3$ | $4,5$ | $6$ | $7$ | $n\ge8$ |
| --- | --- | --- | --- | --- | --- |
| $d_{\min}(H)$ | $2$ | $3$ | $3$ or $4$ | $4$ | between $\min\lbrace d:M(d)\ge n\rbrace$ and $\lceil(n+1)/2\rceil$ |

For $n=6$ the value $3$ occurs for $H=I_6$. For all $n\ge1$

$$
\min\lbrace d:M(d)\ge n\rbrace\le d_{\min}(H)\le\max\big(2,\lceil(n+1)/2\rceil\big).
$$

By Section 39.2 this applies to $n$ distinct arithmetic nodes. Five nodes need three levels, as Section 39.3 finds, and seven nodes need four, although the effects are not assumed to be projections.

## 4. Reformulation

**Lemma 1.** Let $A$ be Hermitian with $-I\le A\le I$. If $(A,\sigma^+,\sigma^-)$ is a repeatable setting, then $Q=\sigma^++\sigma^-$ satisfies

$$
Q\ge0,\quad\operatorname{Tr}Q=2,\quad AQ=QA,\quad A^2Q=Q,\quad\operatorname{Tr}(AQ)=0, \tag{2}
$$

and $\sigma^\pm=Q(I\pm A)/2$, $\sigma^+-\sigma^-=AQ$. Conversely, for every $Q$ with (2) the matrices $\sigma^\pm=Q(I\pm A)/2$ make $(A,\sigma^+,\sigma^-)$ a repeatable setting.

*Proof.* Let a setting be given. The adjoint of $A\sigma^\pm=\pm\sigma^\pm$ is $\sigma^\pm A=\pm\sigma^\pm$. So $A$ commutes with $\sigma^\pm$ and with $Q$. Also $AQ=\sigma^+-\sigma^-$, $A^2Q=A(\sigma^+-\sigma^-)=Q$, $\operatorname{Tr}(AQ)=1-1=0$ and $Q(I\pm A)/2=\sigma^\pm$. Conversely, $Q(I\pm A)/2$ is a product of two commuting positive semidefinite matrices, hence positive semidefinite, with trace $(2\pm0)/2=1$, and $A\thinspace Q(I\pm A)/2=(AQ\pm Q)/2=\pm Q(I\pm A)/2$. $\square$

From now on a setting is given by a pair $(A_i,Q_i)$ with (2), and $D_i=A_iQ_i$. Put

$$
\mathcal A=\operatorname{span}\lbrace A_j\rbrace,\qquad\mathcal Q=\operatorname{span}\lbrace Q_i\rbrace,\qquad\mathcal D=\operatorname{span}\lbrace D_i\rbrace,
$$

real subspaces of $\operatorname{Herm}(d)$.

**Lemma 2.** The family realizes $H$ if and only if

$$
\operatorname{Tr}(A_jQ_i)=0\quad\text{and}\quad H_{ij}=\tfrac12\operatorname{Tr}(A_jD_i)=\tfrac12\operatorname{Re}\operatorname{Tr}(A_jA_iQ_i)\qquad\text{for all }i,j.
$$

In particular $\mathcal A\perp\mathcal Q$.

*Proof.* $\operatorname{Tr}(A_j\sigma_i^a)=\frac12\big(\operatorname{Tr}(A_jQ_i)+a\operatorname{Tr}(A_jD_i)\big)$. This equals $aH_{ij}$ for $a=1$ and $a=-1$ exactly under the two conditions. $\operatorname{Tr}(A_jD_i)$ is real because both factors are Hermitian. $\square$

For Hermitian $X,Y,Q$ we have $\overline{\operatorname{Tr}(XYQ)}=\operatorname{Tr}(QYX)=\operatorname{Tr}(YXQ)$. So $\operatorname{Re}\operatorname{Tr}(XYQ)$ is a symmetric bilinear form in $X,Y$. If $Q\ge0$, then $\operatorname{Tr}(X^2Q)=\operatorname{Tr}\big((Q^{1/2}X)^\ast(Q^{1/2}X)\big)\ge0$, with equality if and only if $QX=0$. This gives the following criterion.

**Lemma 3 (blocks).** Let a family with $\mathcal A\perp\mathcal Q$ be divided into groups $g$ such that all settings of group $g$ have the same matrix $Q_g$, and let $W_g$ be the span of the $A_i$ of this group. Suppose $\operatorname{Re}\operatorname{Tr}(A_jA_iQ_i)=0$ whenever $i$ and $j$ lie in different groups, and $Q_gX\ne0$ for all $0\ne X\in W_g$. Then the family realizes a symmetric positive semidefinite matrix $H$ of rank $\sum_g\dim W_g$. If for every $g$ one keeps only settings whose $A_i$ form a basis of $W_g$, the realized matrix is positive definite, of order $\sum_g\dim W_g$, with unit diagonal.

*Proof.* By Lemma 2, $H$ is block diagonal, and the block of $g$ is the Gram matrix of the $A_i$ for the inner product $\frac12\operatorname{Re}\operatorname{Tr}(XYQ_g)$ on $W_g$, which is positive definite by assumption. $\square$

**Lemma 4 (involutions).** Let $R$ be a Hermitian involution on $\mathbb C^s$.

- (a) $\operatorname{Tr}R$ is an integer congruent to $s$ modulo $2$, and $\lvert\operatorname{Tr}R\rvert\le s$. In particular $\operatorname{Tr}R\ne0$ if $s$ is odd.
- (b) If $R_{kl}\ne0$ for some $k\ne l$, then $\lvert R_{kk}\rvert<1$ and $\lvert R_{ll}\rvert<1$, and $\lvert\operatorname{Tr}R\rvert\le s-2$.

*Proof.* The eigenvalues are $\pm1$, which gives (a). The columns of $R$ are unit vectors, which gives the first part of (b). If $\lvert\operatorname{Tr}R\rvert=s$, then $R=\pm I$ has no off-diagonal entry, so by (a) $\lvert\operatorname{Tr}R\rvert\le s-2$. $\square$

## 5. Proof of Theorem 1

Let $x=(z,u)$ with $z^2+\lvert u\rvert^2=1$. Then $A_xn=zn+u$, $A_xu=\lvert u\rvert^2n-zu$, and $A_xv=-zv$ for $v\in F$ with $v\perp u$ in $\mathbb C^d$.

Let $u\ne0$ and $\hat u=u/\lvert u\rvert$. On the plane $\operatorname{span}(n,\hat u)$ we have $A_xn=zn+\lvert u\rvert\hat u$ and $A_x\hat u=\lvert u\rvert n-z\hat u$. So $A_x$ has trace $0$ and determinant $-z^2-\lvert u\rvert^2=-1$ there. Its eigenvalues on the plane are $\pm1$, and $-I\le A_x\le I$. The states $\sigma_x^\pm$ satisfy $A_x\sigma_x^\pm=\pm\sigma_x^\pm$. With $N=\lvert n\rangle\langle n\rvert$,

$$
Q_x=N+\lvert\hat u\rangle\langle\hat u\rvert,\qquad D_x=A_xQ_x=z\big(N-\lvert\hat u\rangle\langle\hat u\rvert\big)+\lvert n\rangle\langle u\rvert+\lvert u\rangle\langle n\rvert .
$$

If $u=0$, then $A_x=z(2N-I)$ with $z=\pm1$. With the chosen state $\tau$ on $F$ we have $Q_x=N+\tau$ and $D_x=z(N-\tau)$, and the triple is a repeatable setting.

Let $x_i,x_j$ be two points. For every state $\tau$ on $F$, $\operatorname{Tr}(A_{x_j}\tau)=-z_j$, because the last two terms of $A_{x_j}$ vanish between vectors of $F$. Hence

$$
\operatorname{Tr}(A_{x_j}Q_{x_i})=z_j-z_j=0,\qquad
\operatorname{Tr}(A_{x_j}D_{x_i})=z_i\big(z_j-(-z_j)\big)+2\operatorname{Re}\langle u_i,A_{x_j}n\rangle=2z_iz_j+2\operatorname{Re}\langle u_i,u_j\rangle ,
$$

where $u_i\perp n$ was used, and both formulas also hold if $u_i=0$. By Lemma 2 the family realizes $H_{ij}=\langle x_i,x_j\rangle$.

A real positive semidefinite matrix $H$ of rank at most $2d-1$ has a factorization $H=V^{T}V$ with $2d-1$ rows in $V$. Unit diagonal means that the columns of $V$ are unit vectors in $\mathbb R^{2d-1}$. $\square$

**The construction in Section 39.3.** With an orthonormal basis $e_1,e_2,e_3$ the section uses $A=a_xX+a_yY+a_zZ+a_z\lvert e_3\rangle\langle e_3\rvert$, where $X,Y,Z$ are the Pauli matrices on $\operatorname{span}(e_1,e_2)$, and the analogous matrices with $\alpha e_1-\beta e_3$ in place of $e_1$. This is Theorem 1 with $n=e_2$, $z=-a_z$ and $u=(a_x-ia_y)e_1$, and for the second group $z=-b_z$ and $u=(b_x-ib_y)(\alpha e_1-\beta e_3)$. So the section uses two complex lines in $F=\operatorname{span}(e_1,e_3)$. If $u$ ranges over all of $F$, neither the case split nor the limit is needed.

## 6. Upper bounds and proof of Theorem 4

**Lemma 5 (count).** $\operatorname{rank}H=\dim\mathcal A-\dim(\mathcal A\cap\mathcal D^\perp)\le\dim\mathcal A\le d^2-\dim\mathcal Q$.

*Proof.* Let $\alpha:\mathbb R^n\to\mathcal A$ be the surjective linear map with $\alpha(e_j)=A_j$, and let $\beta:\mathcal A\to\mathbb R^n$, $\beta(X)=(\frac12\langle D_i,X\rangle)_i$, with kernel $\mathcal A\cap\mathcal D^\perp$. By Lemma 2 the matrix of $\beta\alpha$ is $H$. The last inequality is $\mathcal A\perp\mathcal Q$. $\square$

Since $\operatorname{Tr}Q_i=2$, $\dim\mathcal Q\ge1$. So $\operatorname{rank}H\le d^2-1$ for every $d$.

**Lemma 6 (a single $Q$).** If $d$ is odd and $\dim\mathcal Q=1$, then $\operatorname{rank}H\le(d-1)^2$.

*Proof.* All $Q_i$ have trace $2$, so they are equal to one matrix $Q$. If $Q=\frac2dI$, then (2) gives $A_1^2=I$ and $\operatorname{Tr}A_1=0$, which contradicts Lemma 4(a). So $Q$ has eigenspaces of dimensions $k_1,\dots,k_s$ with $s\ge2$. The Hermitian matrices that commute with $Q$ form a space of dimension $\sum k_t^2\le(d-1)^2+1$. It contains $\mathcal A$ and $Q$, and $\mathcal A\perp Q$. So $\dim\mathcal A\le(d-1)^2$. $\square$

**Lemma 7 (two sums that do not commute).** If $\dim\mathcal Q=2$ and $Q_aQ_b\ne Q_bQ_a$ for some $a,b$, then $\operatorname{rank}H\le d^2-3$.

*Proof.* $Q_a,Q_b$ is a basis of $\mathcal Q$. Let $C=[Q_a,Q_b]=Q_aQ_b-Q_bQ_a$. For a setting $j$ write $Q_j=xQ_a+yQ_b$. Since $A_j$ commutes with $Q_j$, for every $X$

$$
\operatorname{Tr}(A_j[X,Q_j])=\operatorname{Tr}(Q_jA_jX)-\operatorname{Tr}(A_jQ_jX)=0 .
$$

If $y\ne0$, take $X=Q_a$, so that $[X,Q_j]=yC$. If $y=0$, then $Q_j=Q_a$, and $X=Q_b$ gives $[X,Q_j]=-C$. In both cases $\operatorname{Tr}(A_jC)=0$. Also $\operatorname{Tr}(CQ_a)=\operatorname{Tr}(CQ_b)=0$. So the nonzero Hermitian matrix $iC$ is orthogonal to $\mathcal Q$ and to $\mathcal A$, and $\dim\mathcal A\le d^2-3$. $\square$

**Upper bound in Theorem 2 for odd $d\ge3$.** If $\dim\mathcal Q\ge2$, then $\operatorname{rank}H\le d^2-2$ by Lemma 5. If $\dim\mathcal Q=1$, then $\operatorname{rank}H\le(d-1)^2\le d^2-2$ by Lemma 6. Hence $M(d)\le d^2-2$ for odd $d$. The better bound for $d=3$ is Theorem 3.

**Proof of Theorem 4.** Let $d$ be odd and $\operatorname{rank}H=d^2-2$.

*Part 1.* By Lemma 5, $\dim\mathcal Q\le2$. Lemma 6 excludes $\dim\mathcal Q=1$, because $(d-1)^2<d^2-2$. So $\dim\mathcal Q=2$, and by Lemma 7 the $Q_i$ commute. Choose an orthonormal basis of common eigenvectors. All matrices of $\mathcal Q$ are then diagonal. The $Q_i$ lie on the line $\lbrace X\in\mathcal Q:\operatorname{Tr}X=2\rbrace$. With an affine parameter $t$ on this line, its $k$-th diagonal entry is an affine function $f_k(t)$, and $Q_i$ has a parameter $t_i$.

*Part 2.* By Lemma 5, equality $\operatorname{rank}H=d^2-2$ forces $\mathcal A=\mathcal Q^\perp$ and $\mathcal A\cap\mathcal D^\perp=0$. So $(\mathcal Q+\mathcal D)^\perp=0$, that is, $\mathcal Q+\mathcal D=\operatorname{Herm}(d)$. The matrices of $\mathcal Q$ are diagonal, so for $k\ne l$ some $D_i$ has $(D_i)_{kl}\ne0$. From $D_i=A_iQ_i=Q_iA_i$ we get $(D_i)_{kl}=(A_i)_{kl}f_l(t_i)=f_k(t_i)(A_i)_{kl}$. Hence $(A_i)_{kl}\ne0$ and $f_k(t_i)=f_l(t_i)\ne0$, and this value is positive since $Q_i\ge0$.

*Part 3.* The $Q_i$ are not all equal, so the $f_k$ are not all constant. Since $\sum_kf_k=2$, there are $f_k$ of positive and of negative slope, and $J$ is a compact interval. It contains all $t_i$, among them two different ones. An affine function that is nonnegative on $J$ and vanishes at an interior point is identically zero, and $f_k=0$ contradicts part 2. By definition of $J$ some $f_k$ vanishes at each end. Suppose $f_k$ and $f_l$ vanish at the same end $t_\ast$ and are different functions. Then $t_\ast$ is the only parameter with $f_k=f_l$, and the common value there is $0$. This contradicts part 2 for the pair $k,l$. $\square$

## 7. Proof of Theorem 3

Let $d=3$.

**The shape of $Q_i$.** The states $\sigma_i^+$ and $\sigma_i^-$ have orthogonal supports, because the supports lie in different eigenspaces of $A_i$. In $\mathbb C^3$ one of the two supports has dimension $1$. So $Q_i=\lvert v\rangle\langle v\rvert+\tau$ with a unit vector $v$ and a state $\tau$ on $v^\perp$. In particular $0\le Q_i\le I$, and $1$ is an eigenvalue of $Q_i$. There are two types.

- *Type P:* $\tau$ has rank $1$. Then $Q_i$ is a projection of rank two, and $A_i$ acts on its range as a Hermitian involution of trace $0$. On the unit vector $w$ orthogonal to the range, $A_iw=\zeta w$ with a real number $\zeta$.
- *Type S:* $\tau$ has rank $2$, with eigenvalues $\lambda,1-\lambda$, $0<\lambda<1$. Then $A_i$ is $\pm1$ on $v$ and $\mp1$ on $v^\perp$, that is, $A_i=\pm(2\lvert v\rangle\langle v\rvert-I)$.

**Part 1.** Let all $Q_i$ equal $Q$. For type S, $A_i=\varepsilon_i(2\lvert v\rangle\langle v\rvert-I)$ with $\varepsilon_i=\pm1$, and $H_{ij}=\varepsilon_i\varepsilon_j$. For type P the involutions of trace $0$ on the range of $Q$ are $b_i\cdot\boldsymbol\sigma$ with unit vectors $b_i\in\mathbb R^3$, where $\boldsymbol\sigma$ is the vector of the three Pauli matrices. By Lemma 2, $H_{ij}=\frac12\operatorname{Tr}\big((b_j\cdot\boldsymbol\sigma)(b_i\cdot\boldsymbol\sigma)\big)=b_i\cdot b_j$.

**Part 2.** Let $m=2$. All $Q_i$ lie on the line $\lbrace X\in\mathcal Q:\operatorname{Tr}X=2\rbrace$. Write it as $T(s)=T_0+sK$ with $K\ne0$ and $\operatorname{Tr}K=0$, and $Q_i=T(s_i)$. At least two of the $s_i$ are different. Since $K\in\mathcal Q$, $\operatorname{Tr}(A_iK)=0$ for all $i$.

*Step 1: $p(s)=\det(T(s)-I)$ is identically zero.* The polynomial $p$ has degree at most $3$. We show that it has a zero of multiplicity at least two at every $s_i$. Two different $s_i$ then give more than three zeros. For type P, $T(s_i)-I$ has a kernel of dimension two. In an orthonormal basis that contains a basis of this kernel, two rows of $T(s)-I$ are divisible by $s-s_i$. For type S, the adjugate of $Q_i-I$ is $(\lambda-1)(-\lambda)\lvert v\rangle\langle v\rvert$. By Jacobi's formula $p'(s_i)=\lambda(1-\lambda)\langle v,Kv\rangle$. From $A_i=\pm(2\lvert v\rangle\langle v\rvert-I)$ we get $0=\operatorname{Tr}(A_iK)=\pm2\langle v,Kv\rangle$. So $p(s_i)=p'(s_i)=0$.

*Step 2: there is a common eigenvector.* Let $Q_a\ne Q_b$ be two of the sums. By Step 1 their midpoint $\frac12(Q_a+Q_b)$ has a unit eigenvector $n$ with eigenvalue $1$. So $\langle n,(I-Q_a)n\rangle+\langle n,(I-Q_b)n\rangle=0$. Both terms are nonnegative, hence zero, and $I-Q_a\ge0$ gives $Q_an=n$. Similarly $Q_bn=n$. So $T(s)n=n$ for all $s$, and $Q_i=\lvert n\rangle\langle n\rvert+\tau_i$ with a state $\tau_i$ on $F=n^\perp$ for every $i$.

*Step 3: every $A_i$ has the form of Theorem 1.* For type S the eigenvalue $1$ of $Q_i$ is simple, so $v=n$ up to a phase and $A_i=\pm(2\lvert n\rangle\langle n\rvert-I)$. This is $A_x$ with $x=(\pm1,0)$, and the two states are $\lvert n\rangle\langle n\rvert$ and $\tau_i$. For type P, $\tau_i=\lvert v\rangle\langle v\rvert$ with a unit vector $v\in F$. Let $w\in F$ be a unit vector orthogonal to $v$. Then

$$
A_i=z\big(\lvert n\rangle\langle n\rvert-\lvert v\rangle\langle v\rvert\big)+\lvert n\rangle\langle u\rvert+\lvert u\rangle\langle n\rvert+\zeta\lvert w\rangle\langle w\rvert,\qquad u\in\mathbb Cv,\quad z^2+\lvert u\rvert^2=1 ,
$$

because $A_i$ is an involution of trace $0$ on $\operatorname{span}(n,v)$. Choose $j$ with $Q_j\ne Q_i$ and put $t=\langle v,\tau_jv\rangle$. If $t$ were $1$, then $\tau_j=\lvert v\rangle\langle v\rvert=\tau_i$. So $t<1$ and

$$
0=\operatorname{Tr}(A_iQ_j)=z-zt+\zeta(1-t)=(z+\zeta)(1-t),
$$

hence $\zeta=-z$, and $A_i=z(2\lvert n\rangle\langle n\rvert-I)+\lvert n\rangle\langle u\rvert+\lvert u\rangle\langle n\rvert=A_x$ with $x=(z,u)$. The states are determined by $\sigma_i^\pm=Q_i(I\pm A_i)/2$. If $u\ne0$, then $Q_i$ is the projection onto $\operatorname{span}(n,u)$, and these are the states $\sigma_x^\pm$ of Theorem 1. If $u=0$, they are $\lvert n\rangle\langle n\rvert$ and the state $\lvert v\rangle\langle v\rvert$ on $F$. In every case the setting belongs to the family of Theorem 1, and $H_{ij}=\langle x_i,x_j\rangle$.

**Part 3** is Lemma 5. In parts 1 and 2 the rank is at most $5$, and for $m\ge4$ it is at most $5$ as well. So rank $6$ requires $m=3$ and $\dim\mathcal A=6$, which means $\mathcal A=\mathcal Q^\perp$. $\square$

## 8. Lower bounds in Theorem 2

In all constructions the $Q_i$ are diagonal matrices. For each family we check (2), then $\mathcal A\perp\mathcal Q$, then the assumptions of Lemma 3 (in Section 8.4, a direct replacement for them). Where a construction allows infinitely many matrices $A$, a finite selection with the same spans is meant.

**Matchings.** Let $S$ be a set of indices with an even number of elements, let $k\ne l$ be in $S$, and let $M$ be a partition of $S$ into pairs that contains $\lbrace k,l\rbrace$. For $\omega\in\lbrace1,-1,i\rbrace$ put

$$
R_{M,\omega}=\omega E_{kl}+\bar\omega E_{lk}+\sum_{\lbrace x,y\rbrace\in M,\ \lbrace x,y\rbrace\ne\lbrace k,l\rbrace}(E_{xy}+E_{yx}).
$$

This is a Hermitian involution on $\mathbb C^S$ with zero diagonal. We have $R_{M,1}-R_{M,-1}=2(E_{kl}+E_{lk})$ and $R_{M,i}-\frac12(R_{M,1}+R_{M,-1})=i(E_{kl}-E_{lk})$. So, over all pairs $\lbrace k,l\rbrace$, these matrices span the space $Z(S)$ of all Hermitian matrices on $\mathbb C^S$ with zero diagonal, of dimension $\lvert S\rvert(\lvert S\rvert-1)$.

### 8.1 Even $d$: rank $d^2-1$

Let $Q=\frac2dI$ for all settings. Let the $A_i$ be the matrices $R_{M,\omega}$ for $S=\lbrace1,\dots,d\rbrace$ and the matrices $\operatorname{diag}(\varepsilon)$ with $\varepsilon\in\lbrace\pm1\rbrace^d$, $\sum_k\varepsilon_k=0$. They are involutions of trace $0$, so (2) holds and $\mathcal A\perp Q$. For $k\ne l$ two balanced sign vectors that differ by exchanging $\varepsilon_k=1$ and $\varepsilon_l=-1$ have the difference $2(E_{kk}-E_{ll})$. So $\mathcal A$ consists of all Hermitian matrices of trace $0$, of dimension $d^2-1$. Since $Q$ is invertible, Lemma 3 with one group applies. Here $H_{ij}=\frac1d\operatorname{Tr}(A_iA_j)$.

### 8.2 Dimension three: $H=I_6$

For $k<l$ in $\lbrace1,2,3\rbrace$ and $\omega\in\lbrace1,i\rbrace$ take $A=\omega E_{kl}+\bar\omega E_{lk}$ and $Q=E_{kk}+E_{ll}$. Then $AQ=QA=A$ and $A^2=Q$, so (2) holds. All $A$ have zero diagonal, so $\mathcal A\perp\mathcal Q$. With $D_i=A_i$, $H_{ij}=\frac12\operatorname{Tr}(A_jA_i)=\delta_{ij}$. The sphere $S^4$ of Theorem 1 contains $H=I_5$: four of these six matrices, those that involve $n$, together with the diagonal matrix $2\lvert n\rangle\langle n\rvert-I$. Replacing the diagonal matrix by the two remaining off-diagonal ones gives six.

### 8.3 Odd $d\ge7$: rank $d^2-2$

Write $d=1+p+q$ with odd $p,q\ge3$, for example $p=3$ and $q=d-4$. Divide the indices into $b_0=\lbrace0\rbrace$, $b_1$ with $p$ elements and $b_2$ with $q$ elements. Let $P_0,P_1,P_2$ be the corresponding coordinate projections and let

$$
Q_0=\tfrac2{p+1}(P_0+P_1),\qquad Q_1=\tfrac2{q+1}(P_0+P_2),\qquad Q_2=\tfrac2{d+1}(2P_0+P_1+P_2).
$$

They are positive semidefinite, have trace $2$ and lie in $\operatorname{span}(P_0+P_1,\thinspace P_0+P_2)$.

*Group 0* has the matrix $Q_0$ and $A=R_{M,\omega}\oplus0$ with $S=b_0\cup b_1$, a set with the even number $p+1$ of elements. Then $A$ commutes with $Q_0$, $A^2Q_0=Q_0$, and $A$ has zero diagonal. So (2) holds and $A$ is orthogonal to all diagonal matrices. *Group 1* is the same construction for $S=b_0\cup b_2$ and $Q_1$.

*Group 2* has the matrix $Q_2$ and $A=aE_{00}\oplus L$, where $a=\pm1$ and $L$ is a Hermitian involution on $b_1\cup b_2$ whose diagonal blocks $P_1LP_1$ and $P_2LP_2$ are diagonal matrices of trace $-a$. Then $A$ commutes with $Q_2$ and $A^2=I$. Also $\operatorname{Tr}(A(P_0+P_1))=a-a=0$ and $\operatorname{Tr}(A(P_0+P_2))=0$. So $A\perp\mathcal Q$, and in particular (2) holds. Explicitly, choose $k\ne k'$ in $b_1$, $l\ne l'$ in $b_2$, real $c,s$ with $c^2+s^2=1$ and $s>0$, and $\omega\in\lbrace1,-1,i\rbrace$. Let $L$ have the blocks

$$
\begin{pmatrix}c&\omega s\\ \bar\omega s&-c\end{pmatrix}\ \text{on }(e_k,e_l),\qquad
\begin{pmatrix}-c&s\\ s&c\end{pmatrix}\ \text{on }(e_{k'},e_{l'}),
$$

and let it act on the other $p-2$ coordinates of $b_1$, and on the other $q-2$ coordinates of $b_2$, by signs with sum $-a$ each. This is possible because $p-2$ and $q-2$ are odd and positive.

Then $L^2=I$. The four diagonal entries of the two blocks contribute $c-c=0$ to the trace of $P_1LP_1$ and $-c+c=0$ to that of $P_2LP_2$.

*Different groups are orthogonal.* Let $A_i$ be in group 0. Then $A_iQ_0=\frac2{p+1}A_i$, so $\operatorname{Re}\operatorname{Tr}(A_jA_iQ_0)$ is a multiple of $\langle A_j,A_i\rangle$. The matrix $A_i$ has zero diagonal and is supported on $(b_0\cup b_1)^2$. For $A_j$ in group 1 the supports meet only in the position $(0,0)$, where both entries are $0$. For $A_j$ in group 2 the part of $A_j$ on $(b_0\cup b_1)^2$ is diagonal. So $\langle A_j,A_i\rangle=0$ in both cases, and group 1 is treated in the same way. Let $A_i$ be in group 2. Then $A_iQ_2$ is $A_i$ with the entry $a$ at $(0,0)$ multiplied by $\frac4{d+1}$ and all others by $\frac2{d+1}$. It is again diagonal on $(b_0\cup b_1)^2$ and on $(b_0\cup b_2)^2$, so its inner product with every $A_j$ of group 0 or 1 is $0$.

*No kernels.* $Q_0X=\frac2{p+1}X$ on $W_0$, similarly on $W_1$, and $Q_2$ is invertible.

*Dimensions.* $W_0=Z(b_0\cup b_1)$ has dimension $p(p+1)$ and $W_1=Z(b_0\cup b_2)$ has dimension $q(q+1)$. We claim

$$
W_2=\mathcal O\oplus C_1\oplus C_2\oplus\mathbb Ry,\qquad y=E_{00}-\tfrac1pP_1-\tfrac1qP_2 ,
$$

where $\mathcal O$ is the space of Hermitian matrices supported on $(b_1\times b_2)\cup(b_2\times b_1)$, and $C_g$ is the space of real diagonal matrices on $b_g$ with trace $0$. The dimension of the right side is $2pq+(p-1)+(q-1)+1$. The inclusion $\subseteq$ holds because the diagonal of $A$ is $ay$ plus an element of $C_1\oplus C_2$. For $\supseteq$, fix all data except $\omega$. As with the matchings, the three values of $\omega$ give $2s(E_{kl}+E_{lk})$ and $is(E_{kl}-E_{lk})$. So $\mathcal O\subseteq W_2$. Two members that differ only in the value of $c$, with $c\ne c'$, differ modulo $\mathcal O$ by $(c-c')\thinspace g(k,k';l,l')$, where $g(k,k';l,l')=E_{kk}-E_{k'k'}-E_{ll}+E_{l'l'}$. And $g(k,k';l,l')+g(k,k';l',l)=2(E_{kk}-E_{k'k'})$, which gives $C_1$. In the same way we get $C_2$. Finally any member of the group is $\pm y$ modulo $\mathcal O\oplus C_1\oplus C_2$.

By Lemma 3 the family realizes a matrix of rank

$$
p(p+1)+q(q+1)+2pq+p+q-1=(p+q+1)^2-2=d^2-2 .
$$

For $d=5$ the only decomposition into odd numbers is $\lbrace p,q\rbrace=\lbrace1,3\rbrace$. If $p=1$, then $P_1LP_1$ is a single entry of absolute value $1$, so $L$ has no nonzero entries in $b_1\times b_2$, and the construction fails.

### 8.4 Dimension five: rank 22

Use the indices $0,1,2,3,4$. For $r\in\lbrace0,1,2\rbrace$ let $Q_r=\frac12(I-E_{rr})$ and $\lbrace s,s'\rbrace=\lbrace0,1,2\rbrace\setminus\lbrace r\rbrace$, and let $T_r$ be the space of Hermitian matrices $Y$ on $\operatorname{span}(e_s,e_{s'},e_3,e_4)$ with $\operatorname{Tr}Y=0$ and $Y_{ss}=Y_{s's'}$. Its dimension is $16-2=14$. As settings with the matrix $Q_r$ take all

$$
A=R\oplus R_{ss}E_{rr},\qquad R\in T_r\text{ a Hermitian involution}.
$$

Here $\lvert R_{ss}\rvert\le1$, so $-I\le A\le I$. $A$ commutes with $Q_r$, $A^2Q_r=Q_r$ and $\operatorname{Tr}(AQ_r)=\frac12\operatorname{Tr}R=0$. So (2) holds. Put $\theta(A)=R_{ss}$. Then $A_{00}=A_{11}=A_{22}=\operatorname{Tr}A=\theta(A)$. So $\operatorname{Tr}(AQ_{r'})=\frac12(\operatorname{Tr}A-A_{r'r'})=0$ for all $r'\in\lbrace0,1,2\rbrace$, and $\mathcal A\perp\mathcal Q$. All $A$ lie in

$$
\mathcal V=\lbrace X\in\operatorname{Herm}(5):X_{00}=X_{11}=X_{22}=\operatorname{Tr}X\rbrace,\qquad\dim\mathcal V=25-3=22 .
$$

*$H$ is a Gram matrix.* If $A_i$ has the matrix $Q_r$, the column $r$ of $A_i$ is $\theta(A_i)e_r$, so $(A_jA_i)_{rr}=\theta(A_j)\theta(A_i)$. By Lemma 2,

$$
H_{ij}=\tfrac14\big(\operatorname{Tr}(A_jA_i)-\theta(A_j)\theta(A_i)\big).
$$

On $\mathcal V$ the form $\langle X,Y\rangle-X_{00}Y_{00}$ is positive definite: $\langle X,X\rangle-X_{00}^2$ is the sum of the squares of the absolute values of all entries except $X_{00}$. If it is zero, then $X_{11}=0$, so $X_{00}=0$ and $X=0$. Hence $\operatorname{rank}H=\dim\mathcal A$, and a basis of $\mathcal A$ among the $A_i$ gives a positive definite $H$.

*The settings span $\mathcal V$.* In the order $(s,s',3,4)$ let $R_0=2P-I$, where $P$ is the projection onto the span of the orthogonal vectors $(1,1,1,1)$ and $(1,-1,2,-2)$. Then

$$
R_0=\frac1{10}\begin{pmatrix}-3&3&9&1\\3&-3&1&9\\9&1&3&-3\\1&9&-3&3\end{pmatrix}\in T_r .
$$

Let $G$ be the group of unitary matrices $\operatorname{diag}(w_1,w_2)\oplus V$ with $\lvert w_1\rvert=\lvert w_2\rvert=1$ and $V\in U(2)$. For $U\in G$ the matrix $UR_0U^\ast$ is again an involution in $T_r$. Under conjugation by $G$ the real space $T_r$ is the direct sum of five subspaces:

1. the entry $Y_{ss'}$, of real dimension $2$, multiplied by $w_1\bar w_2$;
2. the vector $(Y_{3s},Y_{4s})\in\mathbb C^2$, multiplied by $\bar w_1V$;
3. the vector $(Y_{3s'},Y_{4s'})\in\mathbb C^2$, multiplied by $\bar w_2V$;
4. the traceless part of the block on $\lbrace3,4\rbrace$, of real dimension $3$, on which $V$ acts by all rotations;
5. the line of $\operatorname{diag}(1,1,-1,-1)$, on which $G$ acts trivially.

Each of these real representations is irreducible, since $G$ acts transitively on the unit spheres of the first four. They are pairwise not isomorphic. Their dimensions are $2,4,4,3,1$, and $w_1$ acts trivially on the third but not on the second. So every $G$-invariant subspace is the sum of some of the five. The span of all $UR_0U^\ast$ is invariant and has a nonzero component in each of them, as the entries of $R_0$ show. So it is $T_r$.

Therefore $\mathcal A$ contains $Y\oplus Y_{ss}E_{rr}$ for all $Y\in T_r$ and $r=0,1,2$. Every pair of indices $k\ne l$ avoids some $r\in\lbrace0,1,2\rbrace$, so $\mathcal A$ contains all matrices with zero diagonal. It also contains $\operatorname{diag}(1,1,1,-1,-1)$ and $\operatorname{diag}(0,0,0,1,-1)$, which span the diagonal matrices of $\mathcal V$. Hence $\mathcal A=\mathcal V$ and $\operatorname{rank}H=22$.

**End of the proof of Theorem 2.** The upper bounds are $d^2-1$ from Lemma 5, $d^2-2$ for odd $d$ from Section 6, and $6$ for $d=3$ from Theorem 3. The families are those of Sections 8.1 to 8.4. $\square$

## 9. Proof of Proposition 5

Let $d=5$ and $\operatorname{rank}H=23=d^2-2$, and use the notation of Theorem 4. Call $k$ and $l$ equivalent if $f_k=f_l$ identically. We show that the sizes of the classes are $2,1,1,1$ or $1,1,1,1,1$.

**Conditions on one setting.** Let $t=t_i$ be the parameter of a setting $(A,Q)$ and divide the five indices into blocks on which $f_k(t)$ is constant. Since $A$ commutes with $Q$, it is a direct sum over the blocks. On a block $B$ with value $\lambda_B>0$ it is an involution, because $A^2Q=Q$. Let $\tau_B$ be the trace of $A$ on $B$. Then

$$
\sum_{\lambda_B>0}\lambda_B\tau_B=\operatorname{Tr}(AQ)=0. \tag{3}
$$

If the setting covers a pair $k,l$ as in Theorem 4(2), then $k$ and $l$ lie in a block $B$ with $\lambda_B>0$ and $A_{kl}\ne0$. Lemma 4 gives $\lvert A_{kk}\rvert<1$, $\lvert A_{ll}\rvert<1$, and $\tau_B\equiv\lvert B\rvert$ modulo $2$ with $\lvert\tau_B\rvert\le\lvert B\rvert-2$. For every other block with $\lambda_B>0$ we have $\tau_B\equiv\lvert B\rvert$ modulo $2$ and $\lvert\tau_B\rvert\le\lvert B\rvert$. Blocks with $\lambda_B=0$ do not enter (3). If all five values are equal, then $Q=\frac25I$ and $\operatorname{Tr}A=0$ for an involution on $\mathbb C^5$, which contradicts Lemma 4(a). So this parameter does not occur.

**One class of size 5.** Then all $f_k$ are equal, hence constant, which contradicts Theorem 4(1).

**Classes of sizes $4,1$ or $3,2$.** A pair from the two different classes can be covered only where all five values are equal. This does not occur.

**Classes $\mathsf A,\mathsf B$ of size 2 and $\mathsf c$ of size 1.** Let $(\alpha,\beta,\gamma)$ be the values, $2\alpha+2\beta+\gamma=2$.

- *Covering a pair between $\mathsf A$ and $\mathsf c$:* $\alpha=\gamma$, a block of size 3 with $\tau=\pm1$. If $\beta=0$, then (3) reads $\alpha\tau=0$, which is impossible. So $\beta>0$, and (3) gives $\alpha=2\beta$ with trace $\mp2$ on $\mathsf B$. Hence $(\alpha,\beta,\gamma)=(\frac12,\frac14,\frac12)$.
- *Covering a pair between $\mathsf B$ and $\mathsf c$:* in the same way $(\frac14,\frac12,\frac12)$.
- *Covering a pair between $\mathsf A$ and $\mathsf B$:* $\alpha=\beta$, a block of size 4 with trace $0$ or $\pm2$. If $\gamma>0$, the trace on $\mathsf c$ is $\pm1$, so (3) gives $\gamma=2\alpha$ and $(\frac13,\frac13,\frac23)$. If $\gamma=0$, the point is $(\frac12,\frac12,0)$.

The three points lie on one line. On the line through the first two, $\gamma=\frac12$ everywhere. The third point has $\gamma=\frac23$ or $\gamma=0$. This is a contradiction.

**A class $\mathsf A$ of size 3 and two classes $\lbrace x\rbrace,\lbrace y\rbrace$.** Let $(\lambda;\mu,\nu)$ be the values on $\mathsf A$, $x$, $y$, with $3\lambda+\mu+\nu=2$.

- *Pairs between $\mathsf A$ and $x$:* $\lambda=\mu$, a block of size 4. As above the point is $(\frac13;\frac13,\frac23)$ or $(\frac12;\frac12,0)$.
- *Pairs between $\mathsf A$ and $y$:* $(\frac13;\frac23,\frac13)$ or $(\frac12;0,\frac12)$.
- *The pair $x,y$:* $\mu=\nu$, a block of size 2 with trace $0$. By (3), $\lambda$ times the trace on $\mathsf A$ is $0$. That trace is odd if $\lambda>0$. So $\lambda=0$, and the point is $(0;1,1)$.

The three points lie on one line. From $(0;1,1)$ the directions to the four candidates above are proportional to $(1;-2,-1)$, $(1;-1,-2)$, $(1;-1,-2)$ and $(1;-2,-1)$. So the second and third candidate belong together, and so do the first and fourth. Exchanging $x$ and $y$ exchanges these two cases. Consider the points $(\frac13;\frac13,\frac23)$, $(\frac12;0,\frac12)$ and $(0;1,1)$. By the covering condition each of them belongs to a setting of the family. The last one is the matrix $E_{xx}+E_{yy}$. So this matrix lies in $\mathcal Q$, and since $\mathcal A\perp\mathcal Q$ every $A_j$ satisfies

$$
(A_j)_{xx}+(A_j)_{yy}=0 .
$$

A pair between $\mathsf A$ and $x$ is covered by a setting $A$ at the point $(\frac13;\frac13,\frac23)$. There $\lbrace y\rbrace$ is a block of size 1 with positive value, so $A_{yy}=\pm1$ and $A_{xx}=\mp1$. But covering requires $\lvert A_{xx}\rvert<1$. This is a contradiction. $\square$

## 10. Proof of Corollary 6

*Upper bound.* $d=\max(2,\lceil(n+1)/2\rceil)$ satisfies $d\ge2$ and $2d-1\ge n$, so Theorem 1 realizes $H$ in $\mathbb C^d$. The maximum with $2$ matters only for $n=1$, where dimension $1$ admits no setting.

*Lower bound.* If $H$ is realized in $\mathbb C^d$, then $n=\operatorname{rank}H\le M(d)$.

*The table.* $M(2)=3$, $M(3)=6$ and $M(4)=15$. For $n\le3$ the upper bound is $2$, and dimension $1$ is excluded. For $n=4,5$ the lower and the upper bound are $3$. For $n=6$ they are $3$ and $4$, and $I_6$ is realized in $\mathbb C^3$ by Section 8.2. For $n=7$ both are $4$. $\square$

## 11. Literature and what is new

- The count behind $\operatorname{rank}H\le d^2-1$ is standard in the theory of dimension witnesses for prepare-and-measure experiments. See J. Bowles, M. T. Quintino and N. Brunner, *Certifying the dimension of classical and quantum systems in a prepare-and-measure scenario with independent devices*, Phys. Rev. Lett. 112, 140407 (2014), [doi:10.1103/PhysRevLett.112.140407](https://doi.org/10.1103/PhysRevLett.112.140407), and R. Gallego, N. Brunner, C. Hadley and A. Acín, *Device-independent tests of classical and quantum dimensions*, Phys. Rev. Lett. 105, 230501 (2010), [doi:10.1103/PhysRevLett.105.230501](https://doi.org/10.1103/PhysRevLett.105.230501). Section 39.3 cites the first paper for this count. In that scenario the prepared states are unrelated to the measurements. Here repeatability ties $\sigma_i^\pm$ to $A_i$, and the values below $d^2-1$ in Theorem 2 come from this condition.
- Certifying a dimension from the records of sequential *projective* measurements is studied by A. Sohbi, D. Markham, J. Kim and M. T. Quintino, *Certifying dimension of quantum systems by sequential projective measurements*, Quantum 5, 472 (2021), [doi:10.22331/q-2021-06-10-472](https://doi.org/10.22331/q-2021-06-10-472). The present question differs in two points. The effects need not be projections, and the state after an outcome may be any state that repeats it, so the update need not be the projection rule.
- Realizing matrices of inner products by observables with values $\pm1$ goes back to B. S. Cirel'son (Tsirelson), *Quantum generalizations of Bell's inequality*, Lett. Math. Phys. 4, 93–100 (1980), [doi:10.1007/BF00417500](https://doi.org/10.1007/BF00417500). His correlations are between two parties. For unit vectors in $\mathbb R^n$ his observables are linear combinations of anticommuting involutions in dimension $2^{\lfloor n/2\rfloor}$, and such a combination is again an involution. The matrices $A_x$ of Theorem 1 have the further eigenvalue $-z$ if $d\ge3$, so they are in general not involutions. This freedom matters: in dimension three, repeatable settings with projective effects give rank at most $3$ (Section 39.3), against $5$ in Theorem 1 and $6$ in Theorem 2.
- The off-diagonal matrices in Section 8.2 are those of M. Gell-Mann, *Symmetries of baryons and mesons*, Phys. Rev. 125, 1067–1084 (1962), [doi:10.1103/PhysRev.125.1067](https://doi.org/10.1103/PhysRev.125.1067).
- The decomposition of a representation into irreducible ones used in Section 8.4 is in T. Bröcker and T. tom Dieck, *Representations of Compact Lie Groups*, Springer 1985, [doi:10.1007/978-3-662-12918-0](https://doi.org/10.1007/978-3-662-12918-0).
- The book already contains the bound $d^2-1$, the realization of every $5\times5$ matrix in dimension three (Section 39.3), and, for $H=I$, the value $r(3)=6$, the bound $r(d)\le d^2-2$ for odd $d$ with the parity argument of Lemma 6, the six settings of Section 8.2, and $r(5)\le22$ (Appendix I.12). The count $\operatorname{rank}H\le d^2-\dim\mathcal Q$ of Lemma 5 is also there for $H=I$. So is the argument for part 2 of Theorem 3, with the cubic polynomial $\det(T(s)-I)$, the common eigenvector and the resulting form of $A_i$. Section 7 carries it out for arbitrary $H$.

New relative to the book are the sphere family in every dimension, the values $M(d)$ for arbitrary $H$, the three-block construction that reaches $d^2-2$ for odd $d\ge7$, the rank $22$ in dimension five, Theorem 3 for arbitrary $H$, Theorem 4, Proposition 5 and the least dimension for ranks above five. No published source for these statements was found. The search was short, and no claim of priority is made. The results rest on the written proofs above. They are not checked by the Lean kernel.

**Difference from $H=I$.** For odd $d\ge7$ Theorem 2 gives a positive definite matrix of order $d^2-2$, not the identity matrix. It does not determine the number $r(d)$ of pairwise uncorrelated settings. Conversely $r(5)\le22$ excludes $23$ pairwise uncorrelated settings in dimension five but leaves rank $23$ open for other matrices.

## 12. What remains open

- Whether $M(5)$ is $22$ or $23$. By Theorem 4 and Proposition 5, rank $23$ would need five affine functions on an interval, at most two of them equal, that satisfy the covering condition.
- Which matrices $H$ are realized in $\mathbb C^d$. Necessary are unit diagonal, $\lvert H_{ij}\rvert\le1$ and $\operatorname{rank}H\le M(d)$. Sufficient is that $H$ is positive semidefinite with unit diagonal and rank at most $2d-1$.
- Which matrices of rank $6$ are realized in $\mathbb C^3$. Theorem 3 restricts such families to $m=3$ but does not list them. In particular it is not known here whether some positive semidefinite $H$ of rank $6$ needs dimension $4$.
- The value of $d_{\min}(H)$ for ranks $n\ge8$ between the two bounds of Corollary 6.

## 13. Finite checks

The program [repeatable-binary-settings-rank.py](repeatable-binary-settings-rank.py) uses only the Python standard library, reads no files and is deterministic. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/repeatable-binary-settings-rank.py
```

It prints one line per check, `ok   <claim>` or `FAIL <claim>: got ..., expected ...`, and ends with `133 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 5 seconds of processor time.

All arithmetic is exact, with integers and fractions. For every family of settings the program checks the definitions directly: $A$ is Hermitian, $I-A^2\ge0$, $\sigma^\pm$ are states, $A\sigma^\pm=\pm\sigma^\pm$, and $\operatorname{Tr}(A_j\sigma_i^-)=-\operatorname{Tr}(A_j\sigma_i^+)$ for all pairs. Ranks of the large integer matrices are computed modulo the prime $2^{61}-1$, which gives a lower bound for the rank. The upper bound is $d^2-\dim\mathcal Q$ from Lemma 5. Positive definiteness of a submatrix of that order is decided by exact elimination.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | $d=2,\dots,6$ with $2d+7$ rational points each, among them $u=0$ with both signs of $z$, a mixed and a pure state on $F$, a repeated and an antipodal point; all ordered pairs; rank $2d-1$ |
| records in Section 2 | $d=3$, five settings: unbiased first outcomes and all $1000$ records of length three |
| Theorem 2, even $d$ | $d=2,4,6,8$ with $5$, $24$, $65$, $154$ settings: ranks $3$, $15$, $35$, $63$, and that many settings with a positive definite $H$ |
| Theorem 2, $d=3$ | the six Gell-Mann settings, $H=I_6$, $\dim\mathcal Q=3$, $\dim\mathcal A=6$ |
| Theorem 2, odd $d\ge7$ | $(p,q)=(3,3),(3,5),(5,5),(3,7)$ with $144$, $243$, $390$, $354$ settings: vanishing between groups, block ranks $p(p+1)$, $q(q+1)$, $2pq+p+q-1$, total ranks $47$, $79$, $119$, $119$, and that many settings with a positive definite $H$ |
| Theorem 2, $d=5$ | $R_0$ and its five components; $40$ conjugates of $R_0$ by Gaussian-rational elements of $G$ that span $T_r$; $120$ settings with $\operatorname{rank}H=22$ and the formula for $H_{ij}$ |
| Theorem 3, part 2 | $25$ pairs of rank-two projections with Gaussian-rational entries: $\det(T(s)-I)=0$ at four points, and all Hermitian $A$ that commute with one of the two and are orthogonal to both span the five-dimensional space of the $A_x$; one family of seven settings at three points of a line with rank $5$ |
| Theorem 4 and Proposition 5 | for $d=3$ the covering condition has no solution, which excludes rank $7$ again, independently of Section 7; for $d=5$ the points of Section 9 for the classes $4,1$; $3,2$; $2,2,1$; $3,1,1$, the number of lines through them and the exclusion of the two remaining lines |
| Corollary 6 | the table for $n\le8$ with both possible values of $M(5)$; the choice of $d$ for $n\le40$ |

The checks test finitely many families. They do not prove the constructions for all even $d$ or all odd $d\ge7$, the realization of every matrix in Theorem 1, or the upper bounds for all families. Those rest on the proofs above. No computation in the program decides whether $M(5)$ is $22$ or $23$.
