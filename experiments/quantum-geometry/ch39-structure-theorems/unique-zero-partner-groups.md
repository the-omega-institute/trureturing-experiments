# Which groups allow every point exactly one zero partner?

A similarity reading on a group assigns to two elements $x,y$ a number $\kappa(x,y)=f(x^{-1}y)$ between 0 and 1. On the unit quaternions with $\kappa(x,y)=\frac{1+\langle x,y\rangle}2$ every $x$ has exactly one partner with reading zero, namely $-x$. A reading here also has positive semidefinite matrices $(\kappa(x_i,x_j))$, takes the value 1 only for $x=y$, and does not change under left or right translations. This note determines all groups on which some reading gives every point exactly one zero partner. They are exactly the groups whose centre contains an element of order 2, and an explicit formula produces the reading. The partner of $x$ is $xz$ with such an element $z$. For compact Lie groups the note computes the least number of real coordinates such a reading needs. It is 5 for $SU(2)$, 17 for $SO(4)$, 33 for $SU(4)$ and 3137 for $E_7$. The last part describes all zero sets that readings can have.

## 1. The question

Chapter 39 of *Geometric Intuition for Quantum Computing* characterizes the unit three-sphere by properties of a comparison between points. [Section 39.1](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s24-axiom-omega-origin-free-ternary-comparison-closure.md) uses the clause "every point has exactly one zero partner" twice.

- In the remark "A Single-Structure Form of Law (III): the Round-Trip Law and d'Alembert's Functional Equation" the clause stands next to the round-trip law. On connected manifolds the two together leave only the circle and the three-sphere. The clause cannot be dropped, because $SO(3)$ with the reading $\langle x,y\rangle^2$ satisfies the round-trip law and has infinitely many zero partners for each point.
- In the remark "Must the readings of two cells be multiplied?" the clause selects, among the compositions of $N$ cells considered there, the reading $\frac{1+n_1n_2\cdots n_N}2$.

What does the clause say on its own? Does it exclude $SO(3)$ only for the one reading $\langle x,y\rangle^2$, or for every reading? Which groups pass, how many coordinates do they need, and what other zero sets are possible?

## 2. Definitions

**Kernel functions.** Let $G$ be a group. A *normalized kernel function* on $G$ is a function $\varphi:G\to\mathbb R$ with

- (N1) $\varphi(1)=1$ and $\varphi(g^{-1})=\varphi(g)$ for all $g$;
- (N2) $\sum_{i,j}c_ic_j\varphi(x_i^{-1}x_j)\ge0$ for all finite families $x_i\in G$, $c_i\in\mathbb R$.

It is a *class function* if $\varphi(kgk^{-1})=\varphi(g)$ for all $g,k$.

**Readings.** A *one-sided reading* is a normalized kernel function $f$ with $f\ge0$ and $f(g)=1$ only for $g=1$. A *reading* is a one-sided reading that is a class function. The comparison attached to $f$ is $\kappa(x,y)=f(x^{-1}y)$. It satisfies $\kappa(ax,ay)=\kappa(x,y)$ for all $a$. It satisfies $\kappa(xb,yb)=\kappa(x,y)$ for all $b$ exactly when $f$ is a class function. So a reading is invariant on both sides, a one-sided reading in general only on the left.

This is the setting of the book. A ternary comparison structure in the sense of Section 39.1 becomes a group with a reading after the choice of a base point, and its transfer is $[x,y,z]=xy^{-1}z$.

**Zero partners.** A zero partner of $x$ is an element $y$ with $\kappa(x,y)=0$. Put $Z(f)=\lbrace g\in G:f(g)=0\rbrace$. The zero partners of $x$ are the elements $xz$ with $z\in Z(f)$. So every $x$ has exactly one zero partner if and only if $Z(f)$ has exactly one element.

**Rank.** Let $\varphi:G\to\mathbb R$ satisfy (N2) and $\varphi(g^{-1})=\varphi(g)$. The value $\varphi(1)$ need not be 1. The rank of $\varphi$ is the supremum of the ranks of the matrices $(\varphi(x_i^{-1}x_j))_{i,j}$. It is a natural number or $\infty$. It equals the dimension of the real vector space $V_\varphi$ spanned by the functions $\varphi_x:y\mapsto\varphi(x^{-1}y)$, $x\in G$. It is also the *feature rank*, the least $r$ for which there is a map $\Phi:G\to\mathbb R^r$ with $\varphi(x^{-1}y)=\langle\Phi(x),\Phi(y)\rangle$. To see this, put $\langle\varphi_x,\varphi_y\rangle:=\varphi(x^{-1}y)$. This defines a symmetric bilinear form on $V_\varphi$, because $\langle v,\varphi_y\rangle=v(y)$ depends only on the function $v$. By (N2) $\langle v,v\rangle\ge0$. If $\langle v,v\rangle=0$, the Cauchy–Schwarz inequality gives $v(y)=\langle v,\varphi_y\rangle=0$ for all $y$. So the form is an inner product, the matrices are Gram matrices of vectors that span $V_\varphi$, and $x\mapsto\varphi_x$ is a map $\Phi$ into a space of dimension $\dim V_\varphi$. Conversely a map to $\mathbb R^r$ gives matrices of rank at most $r$.

**Involutions.** An involution is an element $z$ with $z^2=1\ne z$. The centre of $G$ is $Z(G)$.

**Representations.** For a compact group (always Hausdorff), $\lambda$ runs over the irreducible unitary representations up to equivalence. Its dimension is $d_\lambda$, its character $\chi_\lambda$, its complex conjugate $\bar\lambda$. A set $S$ of irreducibles is *conjugation-closed* if $\bar\lambda\in S$ for all $\lambda\in S$. It is *jointly faithful* if only $g=1$ lies in all kernels $\ker\lambda$, $\lambda\in S$. If $z$ is a central involution, then $\lambda(z)=\pm1$ by Schur's lemma, and $\lambda$ is *even* or *odd* under $z$ accordingly.

Compact Lie groups include the finite groups.

## 3. Results

**Theorem 1.** Let $p$ be a reading on a group $G$ and let $z\in G$ be an involution. Put

$$
f_z(g)=\frac12+\frac{(1+p(g))^2-(1+p(zg))^2}{2\bigl(4-(1+p(z))^2\bigr)} .\tag{1}
$$

1. $f_z$ is a one-sided reading with $Z(f_z)=\lbrace z\rbrace$. It is continuous if $p$ is continuous for a topology on $G$ with continuous translations. If $p$ has finite rank $r$, then $f_z$ has rank at most $1+\frac{(r+1)(r+2)}2$.
2. $f_z$ is a reading, that is, invariant on both sides, if and only if $z$ is central.
3. Conversely, let $f:G\to\mathbb R$ satisfy $f(kgk^{-1})=f(g)=f(g^{-1})$ and $f(1)\ne0$, and let $f$ have exactly one zero $z$. Then $z$ is a central involution.

**Corollary 1 (which groups).**

1. An abstract group $G$ has a reading with exactly one zero partner for every point if and only if $Z(G)$ contains an element of order 2. Here the rank may be infinite.
2. A compact group has a continuous reading of finite rank if and only if it is a Lie group. It has a continuous reading of any rank if and only if it is metrizable.
3. Let $G$ be a compact Lie group, connected or not. Then $G$ has a continuous finite-rank reading with exactly one zero partner for every point if and only if $Z(G)$ contains an element of order 2. The partner of $x$ is $xz$ with $z$ a central involution, and every central involution occurs. The same equivalence holds for every topological group that has a continuous finite-rank reading, and, with continuous readings of any rank, for every compact metrizable group.
4. A compact Lie group has a continuous finite-rank *one-sided* reading with exactly one zero partner for every point if and only if it contains an element of order 2. Every nontrivial connected compact Lie group does.

**Theorem 2 (structure and least rank).** Let $z$ be a central involution of a group $G$.

1. The formulas $p(g)=f(g)+f(zg)$, $q(g)=f(g)-f(zg)$ and $f=\frac12(p+q)$ define a bijection between the readings $f$ with $f(z)=0$ and the pairs $(p,q)$ of normalized kernel class functions with

   $$
   p(zg)=p(g),\qquad q(zg)=-q(g),\qquad\lvert q\rvert\le p,\qquad q(g)=1\text{ only for }g=1 .
   $$

   Under this bijection $Z(f)=\lbrace zg:p(g)=q(g)\rbrace$. For every such $q$ the constant function $p=1$ is allowed, and then $Z(f)=\lbrace z\rbrace$.
2. $\operatorname{rank}f=\operatorname{rank}p+\operatorname{rank}q$, where both sides may be infinite.
3. Let $G$ be a compact Lie group. The least rank of a continuous reading with $f(z)=0$ is

   $$
   r(G,z)=1+m(G,z),\qquad m(G,z)=\min_S\sum_{\lambda\in S}d_\lambda^2,
   $$

   where $S$ runs over the finite, conjugation-closed, jointly faithful sets of irreducibles that are odd under $z$. Such sets exist. The least rank of a continuous reading with $Z(f)=\lbrace z\rbrace$ is the same number.
4. The continuous readings of rank $r(G,z)$ with $f(z)=0$ are exactly the functions $f=\frac12\bigl(1+\sum_{\lambda\in S}b_\lambda\frac{\chi_\lambda}{d_\lambda}\bigr)$ with $S$ attaining the minimum, $b_\lambda=b_{\bar\lambda}>0$ and $\sum_Sb_\lambda=1$. All of them have $Z(f)=\lbrace z\rbrace$.

**Corollary 2 (rank five).** Let $G$ be a nonabelian compact Lie group and $z$ a central involution. Then $r(G,z)\ge5$. Equality holds if and only if there is an isomorphism of $G$ onto a nonabelian closed subgroup of $SU(2)$, or onto a nonabelian closed subgroup of $O(2)$ that contains $-1$, which sends $z$ to $-1$. Among connected groups only $SU(2)$ attains 5, and there $\frac12(1+\operatorname{Re}q)$ is the only continuous reading of rank 5 that vanishes at $-1$.

**Theorem 3 (values).** The table lists $r(G,z)$. Its rows cover every central involution of every group listed.

| $G$ | $z$ | a set $S$ attaining the minimum | $r(G,z)$ |
| --- | --- | --- | --- |
| $SU(2)$ | $-1$ | $\mathbb C^2$ | $5$ |
| $SU(2n+1)$ with $n\ge1$, $SO(3)$ | none | | no such reading |
| $SU(2n)$, $n\ge2$ | $-1$ | $\mathbb C^{2n}$ and its conjugate | $1+8n^2$ |
| $U(n)$, $n\ge1$ | $-1$ | $\mathbb C^n$ and its conjugate | $1+2n^2$ |
| $\mathbb T^n$, $n\ge1$ | each of the $2^n-1$ involutions | $n$ pairs of characters $\pm m_i$, where $m_1,\dots,m_n$ is a basis of $\mathbb Z^n$ of characters odd under $z$ | $1+2n$ |
| $SO(2n)$, $n\ge2$ | $-1$ | $\mathbb C^{2n}$ | $1+4n^2$ |
| $Sp(n)$, $n\ge1$ | $-1$ | $\mathbb C^{2n}$ | $1+4n^2$ |
| $Spin(2n+1)$, $n\ge1$ | $-1$ | spin representation | $1+4^n$ |
| $Spin(2n)$, $n\ge2$ | generator of the kernel of $Spin(2n)\to SO(2n)$ | both half-spin representations | $1+2^{2n-1}$ |
| $Spin(2n)$, $n\ge2$ even | each of the other two | $\mathbb C^{2n}$ and one half-spin representation | $1+4n^2+4^{n-1}$ |
| $E_7$, simply connected | generator of the centre | the 56-dimensional representation | $3137$ |
| $SU(2)^k$ | $-1$ in the $a\ge1$ factors $i\in A$, $1$ in the others | $\mathbb C^2_i$ for $i\in A$, $\mathbb C^2_j\otimes\mathbb C^2_{i_0}$ for $j\notin A$, with a fixed $i_0\in A$ | $1+4a+16(k-a)$ |
| $SU(2)^N$ modulo even sign changes | class of $(-1,1,\dots,1)$ | $(\mathbb C^2)^{\otimes N}$ | $1+4^N$ |
| $O(2)$ | $-1$ | $\mathbb C^2$ | $5$ |
| $Q_8$ and the dihedral group of order 8 | the central involution | the 2-dimensional irreducible | $5$ |
| cyclic group $C_2$ | generator | sign character | $2$ |
| $C_{2n}$, $n\ge2$ | the involution | a faithful character and its conjugate | $3$ |
| $C_2^n$, $n\ge1$ | each of the $2^n-1$ involutions | $n$ independent characters odd under $z$ | $1+n$ |

"Even sign changes" are the elements $(\varepsilon_1,\dots,\varepsilon_N)\in\lbrace\pm1\rbrace^N$ with $\prod\varepsilon_i=1$. In particular $r=33$ for $SU(4)$, $17$ for $SO(4)$, $3$ for $U(1)$, and $4k+1$ for $SU(2)^k$ with $z=(-1,\dots,-1)$.

**Theorem 4 (all zero sets).** Let $G$ be a compact Lie group. Representative functions are finite linear combinations of matrix coefficients of irreducible representations.

1. A set $Z\subseteq G$ is the zero set of a continuous finite-rank reading if and only if $Z$ is the common zero set of a family of representative functions, $kZk^{-1}=Z$ for all $k\in G$, $Z^{-1}=Z$, and some finite combination $F=\sum a_\lambda\chi_\lambda\ne0$ with all $a_\lambda\ge0$ vanishes on $Z$.
2. For $g\ne1$ let $D(g)$ be the union of the conjugacy classes of $g$ and $g^{-1}$. Every finite union of sets $D(g)$, the empty union included, is the zero set of a continuous finite-rank reading.
3. If $G$ is finite, or $G$ is $U(1)$, $SU(2)$ or $SO(3)$, there are no other zero sets.
4. The condition on $F$ in 1 cannot be dropped. In $SU(2)^2$ the set $\lbrace(q_1,q_2):\operatorname{Re}q_2=\operatorname{Re}q_1+\frac12\rbrace$ is not empty, does not contain 1 and has all other properties in 1, but no continuous finite-rank reading vanishes on it.

**Corollary 3 (number of zero partners).** Let $G$ be a compact Lie group and $n\ge1$. There is a continuous finite-rank reading with exactly $n$ zero partners for every point if and only if $G\setminus\lbrace1\rbrace$ has a subset with $n$ elements that is closed under conjugation and inversion. If $G$ is connected, such a subset lies in the centre. So for connected $G$:

- if $Z(G)$ is infinite, every $n\ge1$ occurs;
- if $Z(G)$ has $c$ elements, $i$ of them involutions, the values are the $n=2a+b\ge1$ with $0\le a\le\frac{c-1-i}2$ and $0\le b\le i$;
- if $Z(G)=1$, for example for $SO(3)$ and $G_2$, every nonempty zero set is infinite.

For $SU(3)$ the only finite number is 2. It is realized by $\frac19(3+2\operatorname{Re}\operatorname{tr}g)$.

## 4. Elementary facts

Let $\varphi,\psi$ be normalized kernel functions on $G$.

**(F1)** $\lvert\varphi\rvert\le1$. The matrix of $\varphi$ for the points $1,g$ has determinant $1-\varphi(g)^2\ge0$.

**(F2)** The constant 1, products $\varphi\psi$ and convex combinations are normalized kernel functions. For products this is the Schur product theorem.

**(F3)** Let $\varphi$ be a class function and $z^2=1$. Put $\varphi_\pm(g)=\frac12(\varphi(g)\pm\varphi(zg))$. Then $\varphi_\pm$ satisfies (N2), $\varphi_\pm(g^{-1})=\varphi_\pm(g)$ and $\lvert\varphi_\pm(g)\rvert\le\varphi_\pm(1)$. Here $z$ need not be central. If it is, $\varphi_\pm$ is a class function.

*Proof.* Apply (N2) to the points $x_i$ and $x_iz$ with coefficients $c_i$ and $\pm c_i$. For $g=x_i^{-1}x_j$ the four matrix entries are $\varphi(g)$, $\varphi(gz)$, $\varphi(zg)$, $\varphi(zgz)$. Since $\varphi$ is a class function and $z^{-1}=z$, we have $\varphi(gz)=\varphi(zg)$ and $\varphi(zgz)=\varphi(g)$. So the sum in (N2) is $4\sum c_ic_j\varphi_\pm(x_i^{-1}x_j)$, and it is not negative. Next, $\varphi(zg^{-1})=\varphi((zg^{-1})^{-1})=\varphi(gz)=\varphi(zg)$. The bound follows from the points $1,g$ as in (F1). If $z$ is central, then $\varphi(zkgk^{-1})=\varphi(kzgk^{-1})=\varphi(zg)$. $\square$

## 5. Proof of Theorem 1

*Part 3.* $f(kzk^{-1})=f(z)=0$ gives $kzk^{-1}=z$ for all $k$, because $z$ is the only zero. $f(z^{-1})=0$ gives $z^{-1}=z$. And $z\ne1$ because $f(1)\ne0$.

*Part 1.* Put $c=p(z)$. As $z\ne1$, we have $0\le c<1$. By (F2) the function $P=(1+p)^2$ is four times a normalized kernel class function. By (F3) the function $P_-(g)=\frac12(P(g)-P(zg))$ satisfies (N2), is invariant under $g\mapsto g^{-1}$, and $P_-(1)=\frac12(4-(1+c)^2)>0$. So $q=P_-/P_-(1)$ is a normalized kernel function, and so is $f_z=\frac12(1+q)$. Its values lie in $[0,1]$ by (F1).

Where is $f_z=1$? Let $q(g)=1$ and put $u=p(g)$, $v=p(zg)$. Then $(1+u)^2-(1+v)^2=(u-v)(2+u+v)$, so

$$
(u-v)(2+u+v)=(1-c)(3+c).
$$

By (F3) for $\varphi=p$ we have $\lvert u-v\rvert\le1-c$ and $0\le u+v\le1+c$, so $0<2+u+v\le3+c$. The product can reach the positive value $(1-c)(3+c)$ only if $u-v=1-c$ and $u+v=1+c$. Then $u=1$, so $g=1$.

Where is $f_z=0$? Since $z^2=1$, $q(zg)=-q(g)$. So $f_z(g)=0$ means $q(zg)=1$, hence $zg=1$ and $g=z$.

Rank. If $p$ has rank $r$, then $1+p$ is an inner product of vectors in $\mathbb R^{r+1}$, and its square is an inner product of vectors in the symmetric square of $\mathbb R^{r+1}$, which has dimension $\frac{(r+1)(r+2)}2$. As $P(zx^{-1}y)=P(x^{-1}yz)$, the space $V_{P_-}$ is the image of $V_P$ under $h\mapsto\frac12(h-h(\cdot z))$. So $\operatorname{rank}P_-\le\operatorname{rank}P$, and adding the constant $\frac12$ adds at most 1. Continuity is clear from (1).

*Part 2.* If $z$ is central, then $g\mapsto p(zg)$ is a class function, so $f_z$ is one. If $f_z$ is a class function, Part 3 applied to $f_z$ shows that $z$ is central. $\square$

**Two instances.** For $p=\delta_1$, the function that is 1 at the identity and 0 elsewhere, $f_z=\frac12(1+\delta_1-\delta_z)$. If $p=\frac12(1+q)$ with $q(zg)=-q(g)$, then $p(z)=0$, $p(zg)=1-p(g)$ and $f_z=p$. So (1) returns the reading $\frac12(1+\operatorname{Re}q)$ of $SU(2)$ unchanged.

## 6. Finite-rank readings of compact groups

**Lemma 1.** Let $G$ be a compact group. The continuous class functions $\varphi:G\to\mathbb R$ of finite rank that satisfy (N2) and $\varphi(g^{-1})=\varphi(g)$ are exactly the functions $\varphi=\sum_{\lambda\in S}a_\lambda\chi_\lambda$ with $S$ finite and conjugation-closed and $a_\lambda=a_{\bar\lambda}>0$. Moreover $\operatorname{rank}\varphi=\sum_{\lambda\in S}d_\lambda^2$, and $\varphi(g)=\varphi(1)$ if and only if $\lambda(g)=1$ for all $\lambda\in S$.

*Proof.* Let $\varphi$ be such a sum. It is real, and invariant under inversion because $\chi_\lambda(g^{-1})=\chi_{\bar\lambda}(g)$. From $\chi_\lambda(x^{-1}y)=\sum_{i,j}\overline{\lambda(x)_{ij}}\lambda(y)_{ij}$ we get (N2) and

$$
\varphi(x^{-1}y)=\sum_{\lambda\in S}\sum_{i,j}a_\lambda\overline{\lambda(x)_{ij}}\lambda(y)_{ij}.
$$

The $\sum_Sd_\lambda^2$ functions $\lambda_{ij}$ are linearly independent by Schur orthogonality. So the vectors $(\overline{\lambda(x)_{ij}})_{\lambda,i,j}$, $x\in G$, span the whole coordinate space, and the complex span of the functions $\varphi_x$ is the span of all $\lambda_{ij}$, $\lambda\in S$. Its dimension is $\sum_Sd_\lambda^2$. The real rank is the same, because real functions that are independent over $\mathbb R$ are independent over $\mathbb C$. Finally, $\varphi(1)-\varphi(g)=\sum a_\lambda\operatorname{Re}(d_\lambda-\chi_\lambda(g))$ has terms $\ge0$, and $\operatorname{Re}\chi_\lambda(g)=d_\lambda$ only if all eigenvalues of the unitary matrix $\lambda(g)$ are 1.

Conversely let $\varphi$ be as described and let $V$ be the complex span of the functions $\varphi_x$. It is finite-dimensional and consists of continuous functions. Because $\varphi$ is a class function, $\varphi(x^{-1}yk)=\varphi(kx^{-1}y)$, so $V$ is invariant under the right translations $(R_kh)(y)=h(yk)$. For $h\in V$ we have $h(y)=(R_yh)(1)$. So $h$ is a matrix coefficient of the finite-dimensional continuous representation $R$ of $G$ on $V$, that is, a finite combination of functions $\lambda_{ij}$. Averaging over conjugation leaves $\varphi$ fixed and replaces $\lambda_{ij}$ by $\delta_{ij}\chi_\lambda/d_\lambda$. So $\varphi=\sum a_\lambda\chi_\lambda$ is a finite sum.

A real symmetric positive semidefinite matrix is also positive semidefinite for complex coefficients. Hence $\iint\varphi(x^{-1}y)\overline{u(x)}u(y)dxdy\ge0$ for every continuous $u$, since this integral is a limit of sums as in (N2). For $u=\overline{\chi_\lambda}$ its value is $a_\lambda/d_\lambda$, because $\int\chi_\mu(x^{-1}y)\overline{\chi_\lambda(y)}dy=\delta_{\lambda\mu}\overline{\chi_\lambda(x)}/d_\lambda$. So $a_\lambda\ge0$. As $\varphi$ is real, $a_{\bar\lambda}=\overline{a_\lambda}=a_\lambda$. $\square$

**Proof of Corollary 1.** *Part 1.* If $Z(G)$ contains an involution $z$, apply Theorem 1 to $p=\delta_1$. Its matrices are block matrices of ones, so it is a reading. Conversely a reading is a class function with $f(g^{-1})=f(g)$ and $f(1)=1$, and Theorem 1, Part 3 applies.

*Part 2, finite rank.* A compact Lie group has a faithful unitary representation $\rho$ of some finite dimension $d$. Then $p=\frac12\bigl(1+\frac1d\operatorname{Re}\operatorname{tr}\rho\bigr)$ is a continuous reading. Indeed $\operatorname{Re}\operatorname{tr}(\rho(x)^\ast\rho(y))$ is a real inner product on complex $d\times d$ matrices, so the rank is at most $1+2d^2$, and $\operatorname{Re}\operatorname{tr}\rho(g)=d$ forces $\rho(g)=1$. Conversely let $f$ be a continuous reading of finite rank on a compact group $G$. By Lemma 1, $f(g)=1$ exactly if $\lambda(g)=1$ for finitely many given irreducibles $\lambda$. So their direct sum is injective, and $G$ is isomorphic to a closed subgroup of a unitary group. Such a subgroup is a Lie group by Cartan's theorem.

*Part 2, any rank.* If $p$ is a continuous reading, then $\sqrt{2-2p(x^{-1}y)}$ is the distance of the feature vectors of $x$ and $y$. It is a continuous metric on the compact space $G$, so it defines the topology. Conversely let $G$ be compact and metrizable. Then $L^2(G)$ is separable, so there are only countably many irreducibles $\lambda_1,\lambda_2,\dots$ Choose $w_n>0$ with $\sum w_n=1$. The function $p=\frac12\bigl(1+\sum_nw_n\operatorname{Re}\chi_{\lambda_n}/d_{\lambda_n}\bigr)$ is a uniformly convergent sum, hence a continuous normalized kernel class function with values in $[0,1]$. If $p(g)=1$, then $\lambda_n(g)=1$ for all $n$, and $g=1$ by the theorem of Peter and Weyl.

*Part 3.* Necessity is Theorem 1, Part 3. For sufficiency take a continuous reading $p$, of finite rank where this is required, and a central involution $z$. Then $f_z$ has the desired properties by Theorem 1.

*Part 4.* If $G$ contains an involution $z$, take $f_z$ with $p$ from Part 2. Conversely let $f$ be a one-sided reading with $Z(f)=\lbrace z\rbrace$. Then $f(z^{-1})=f(z)=0$ and $f(1)=1$, so $z^{-1}=z\ne1$. A nontrivial connected compact Lie group contains a circle, and a circle contains an involution. $\square$

**Topological groups with a continuous finite-rank reading.** These are exactly the topological groups $G$ with an injective continuous homomorphism into some $U(n)$. If $\rho$ is such a homomorphism, $\frac12(1+\frac1n\operatorname{Re}\operatorname{tr}\rho)$ is a reading as above. Conversely let $f$ be a continuous finite-rank reading with feature map $\Phi$, and let $V$ be the span of $\Phi(G)$. The maps $L(g)\Phi(x)=\Phi(gx)$ preserve inner products, so they extend to a homomorphism $L:G\to O(V)$. It is continuous because $\langle L(g)\Phi(x),\Phi(y)\rangle=f(x^{-1}g^{-1}y)$. It is injective because $f(g)=\langle L(g)\Phi(1),\Phi(1)\rangle=1$ only for $g=1$. The closure $K$ of $L(G)$ is a compact Lie group. The function $\tilde f(k)=\langle k\Phi(1),\Phi(1)\rangle$ on $K$ satisfies $\tilde f\circ L=f$, so by density it is a normalized kernel class function with $\tilde f\ge0$. If $\tilde f(k)=1$, then also $\tilde f(L(g)^{-1}kL(g))=1$. So $k$ fixes $\Phi(g)$ for all $g\in G$, and $k=1$. Hence $\tilde f$ is a reading on $K$ of the same rank as $f$.

It follows that Theorem 2, Parts 3 and 4 hold for these groups too, if the irreducibles are the finite-dimensional continuous unitary ones. A central involution of $G$ is mapped to a central involution of $K$ by density, and the irreducibles of $K$ restrict to pairwise inequivalent irreducibles of $G$. So Lemma 1 for $\tilde f$ gives the lower bound for $f$ in the same way as in Section 7. For the upper bound let $S$ be a finite jointly faithful set of odd irreducibles of $G$. They are also irreducibles of the closure of the image of $G$ under their direct sum, which is a compact Lie group, and Lemma 1 there gives the rank of $\sum_Sb_\lambda\chi_\lambda/d_\lambda$.

**The role of the second invariance.** On $SO(3)$ consider $f(g)=\frac12\bigl(1+\frac{g_{11}+g_{22}}2\bigr)$. It is a one-sided reading. A feature vector of $g$ is $\frac1{\sqrt2}\bigl(1,\frac{ge_1}{\sqrt2},\frac{ge_2}{\sqrt2}\bigr)\in\mathbb R^7$. It is 1 only if $ge_1=e_1$ and $ge_2=e_2$, so only at 1. It is 0 only if $ge_1=-e_1$ and $ge_2=-e_2$, so only at $\operatorname{diag}(-1,-1,1)$. So with left invariance alone $SO(3)$ does allow a unique zero partner. Uniqueness and invariance on both sides together exclude it, for every reading: they turn "an involution" into "a central involution".

## 7. Proof of Theorem 2 and Corollary 2

*Part 1.* Let $f$ be a reading with $f(z)=0$. In the notation of (F3), $p=2f_+$ and $q=2f_-$. So both are class functions with (N2) and invariant under inversion, and $p(1)=q(1)=1$. The behaviour under $g\mapsto zg$ is clear from $z^2=1$. From $p(g)-q(g)=2f(zg)\ge0$ and $p+q=2f\ge0$ we get $\lvert q\rvert\le p$. If $q(g)=1$, then $1\le p(g)\le1$, so $f(g)=1$ and $g=1$.

Conversely let $(p,q)$ be a pair as described and $f=\frac12(p+q)$. It is a normalized kernel class function with $f\ge0$. If $f(g)=1$, then $q(g)=1$ by (F1), so $g=1$. Also $f(z)=\frac12(p(1)-q(1))=0$. The two constructions are inverse to each other. As $f(g)=\frac12(p(zg)-q(zg))$, $f(g)=0$ if and only if $p(zg)=q(zg)$, which is the formula for $Z(f)$. For $p=1$ the condition $\lvert q\rvert\le1$ is (F1), and $q(g)=1$ only for $g=1$, so $Z(f)=\lbrace z\rbrace$.

*Part 2.* Since $z$ is central, $f(x^{-1}zy)=f((zx)^{-1}y)$. So $h\mapsto h(z\cdot)$ maps $V_f$ to itself, and $V_f$ is the direct sum of its subspaces of functions with $h(zg)=h(g)$ and with $h(zg)=-h(g)$. These are spanned by the corresponding parts of the functions $f_x$, which are $\frac12p(x^{-1}\cdot)$ and $\frac12q(x^{-1}\cdot)$. So the two subspaces are $V_p$ and $V_q$.

*Part 3.* Let $f$ be a continuous reading of finite rank with $f(z)=0$, and let $(p,q)$ be its pair. By Lemma 1, $q=\sum_Sa_\lambda\chi_\lambda$ with $a_\lambda>0$. Since $q(zg)=-q(g)$ and characters are linearly independent, every $\lambda\in S$ is odd. Since $q(g)=1$ only for $g=1$, $S$ is jointly faithful by Lemma 1. So $\operatorname{rank}f=\operatorname{rank}p+\operatorname{rank}q\ge1+m(G,z)$. A continuous finite-rank reading with $f(z)=0$ exists by Corollary 1, so sets $S$ exist. For $S$ attaining the minimum, $p=1$ and $q=\sum_Sb_\lambda\chi_\lambda/d_\lambda$ with $b_\lambda=b_{\bar\lambda}>0$, $\sum b_\lambda=1$ form a pair as in Part 1. They give a reading of rank $1+m(G,z)$ with $Z(f)=\lbrace z\rbrace$.

*Part 4.* In case of equality $\operatorname{rank}p=1$ and $\operatorname{rank}q=m(G,z)$. Rank 1 means $p(x^{-1}y)=\varphi(x)\varphi(y)$ with a real function $\varphi$. Taking $x=y$ gives $\varphi^2=1$, so $p$ has values $\pm1$. As $p\ge\lvert q\rvert\ge0$, $p=1$. The form of $q$ is Lemma 1. $\square$

The step $\lvert q\rvert\le p$ is where nonnegativity of the reading enters. One could imagine that a nonconstant $p$ separates points that $q$ does not separate, and so allows a cheaper $q$. This is impossible, since $p=1$ wherever $q=1$.

*Proof of Corollary 2.* If all $\lambda\in S$ had dimension 1, a jointly faithful $S$ would make $G$ abelian. So some $d_\lambda\ge2$ and $m(G,z)\ge4$. Equality holds if and only if there is one $\lambda$ with $d_\lambda=2$ that is faithful, equivalent to $\bar\lambda$, and has $\lambda(z)=-1$. An irreducible representation equivalent to its conjugate has a nonzero invariant bilinear form, which is symmetric or alternating (Frobenius and Schur). In the first case the image of $\lambda$ is conjugate to a subgroup of $O(2)$. In the second case it lies in $Sp(2,\mathbb C)\cap U(2)=SU(2)$.

Conversely let $H$ be a nonabelian closed subgroup of $SU(2)$ or of $O(2)$. Its inclusion into $U(2)$ is irreducible, since otherwise $H$ would be diagonalizable, and its character is real. It remains to see that a nonabelian closed $H\subset SU(2)$ contains $-1$. If $H$ is infinite, its identity component contains a circle, which is a maximal torus of $SU(2)$ and contains $-1$. If $H$ is finite, it has an irreducible representation of dimension 2, so its order is even and it contains an involution. The only involution of $SU(2)$ is $-1$.

The connected closed subgroups of $SU(2)$ are 1, circles and $SU(2)$, and those of $O(2)$ are abelian. So among connected groups only $SU(2)$ has $r=5$. Its only irreducible of dimension 2 has character $2\operatorname{Re}q$, and Theorem 2, Part 4 gives uniqueness. $\square$

## 8. Proof of Theorem 3

By Theorem 2 we have to show $m(G,z)=r(G,z)-1$. For connected $G$ let $T$ be a maximal torus, $X(T)$ its group of characters, $W$ the Weyl group and $Q\subseteq X(T)$ the root lattice. For a root $\alpha$, $\alpha^\vee$ is the coroot. The following facts are standard.

- **(W1)** The set of weights of a representation is invariant under $W$.
- **(W2)** If $\mu$ is a weight of a representation, $\alpha$ a root and $\langle\mu,\alpha^\vee\rangle\ge1$, then $\mu-\alpha$ is a weight.
- **(W3)** The weights of an irreducible representation lie in one class modulo $Q$.
- **(W4)** A set of representations is jointly faithful if and only if their weights generate $X(T)$. Indeed the common kernel $K$ is normal and every element of $K$ is conjugate into $T$. So $K=1$ if and only if $K\cap T=1$, and $K\cap T$ is the common kernel of the weights.

**Lemma 2.** Let $\lambda$ be an irreducible representation of a compact connected Lie group and $\mu$ a weight of $\lambda$ of least length for a $W$-invariant inner product on $X(T)\otimes\mathbb R$. Then $\langle\mu,\alpha^\vee\rangle\in\lbrace-1,0,1\rbrace$ for every root $\alpha$. In particular $d_\lambda$ is at least the number of elements of the orbit $W\mu$.

*Proof.* Suppose $\langle\mu,\alpha^\vee\rangle\ge2$. By (W2) $\mu-\alpha$ is a weight, and $\lvert\mu-\alpha\rvert^2=\lvert\mu\rvert^2-\lvert\alpha\rvert^2(\langle\mu,\alpha^\vee\rangle-1)<\lvert\mu\rvert^2$, a contradiction. For values $\le-2$ use $-\alpha$. The last statement is (W1). $\square$

**$SU(N)$ and $U(N)$, a bound.** *An irreducible $\lambda$ of $SU(N)$ or $U(N)$ that is not trivial on $SU(N)$ has $d_\lambda\ge N$, $N\ge2$.* Weights are vectors in $\mathbb Z^N$, for $SU(N)$ modulo $(1,\dots,1)$, and $W=S_N$. Some weight $\mu$ has two different coordinates. Its stabilizer lies in a group $S_a\times S_{N-a}$ with $1\le a\le N-1$, so its orbit has at least $\binom Na\ge N$ elements. They remain different modulo $(1,\dots,1)$, because all have the same coordinate sum.

**$SU(2)$.** The irreducible of dimension $d$ is odd if and only if $d$ is even. So $m\ge4$, attained by $\mathbb C^2$.

**$SU(2n)$, $n\ge2$.** The centre is cyclic of order $2n$, generated by the scalar $\zeta=e^{i\pi/n}$, and $-1=\zeta^n$. Let $\lambda(\zeta)=e^{i\pi k_\lambda/n}$ with $k_\lambda\in\mathbb Z/2n$. If all members of $S$ were equivalent to their conjugates, then $2k_\lambda=0$, so $k_\lambda\in\lbrace0,n\rbrace$, and $\zeta^2\ne1$ would act trivially in all of them. So a jointly faithful $S$ contains some $\lambda\not\cong\bar\lambda$ together with $\bar\lambda$. By the bound above $\sum_Sd_\lambda^2\ge2(2n)^2$. The set $\lbrace\mathbb C^{2n},\overline{\mathbb C^{2n}}\rbrace$ attains it.

**$U(n)$.** Let $\lambda(t\cdot1)=t^k$. $\lambda$ is odd if and only if $k$ is odd. Then $\bar\lambda$ belongs to $-k\ne k$, so $\lambda\not\cong\bar\lambda$. For $n\ge2$ a jointly faithful $S$ contains a $\lambda$ that is not trivial on $SU(n)$, and also $\bar\lambda$. So $\sum_Sd_\lambda^2\ge2n^2$. For $n=1$ the same bound 2 is clear. $\lbrace\mathbb C^n,\overline{\mathbb C^n}\rbrace$ attains it.

**$\mathbb T^n$, $C_{2n}$, $C_2^n$.** The irreducibles are the characters. A set of characters is jointly faithful if and only if it generates the dual group, by duality. The involution $z$ is a surjection $\varepsilon$ of the dual group onto $\mathbb Z/2$, and the odd characters are those with $\varepsilon=1$.

For $\mathbb T^n$ an odd $m\in\mathbb Z^n$ is not 0, so $m\ne-m$, and generating $\mathbb Z^n$ needs at least $n$ pairs $\pm m$. A basis of odd vectors exists: some member $b_1$ of any basis is odd, and one replaces each even $b_i$ by $b_i+b_1$. So $m(G,z)=2n$. For $C_2^n$ all characters are real, at least $n$ are needed, and the same replacement gives $n$ odd ones. For $C_{2n}$ with $n\ge2$ a single real character has a kernel of index at most 2 and is not faithful. So at least 2 characters are needed, and a faithful character and its conjugate suffice. For $C_2$ the sign character is faithful.

**$Sp(n)$.** $X(T)=\mathbb Z^n$, and the coroot pairings are $\pm\mu_i$ and $\pm\mu_i\pm\mu_j$ with $i\ne j$. The element $-1$ acts on the weight $\mu$ by $(-1)^{\mu_1+\dots+\mu_n}$. So for an odd $\lambda$ the weight $\mu$ of Lemma 2 is not 0, and $\lvert\mu_i\rvert+\lvert\mu_j\rvert\le1$ for $i\ne j$, $\lvert\mu_i\rvert\le1$. So $\mu=\pm e_i$. Its orbit under signed permutations has $2n$ elements, and $d_\lambda\ge2n$. $\mathbb C^{2n}$ is faithful, odd and equivalent to its conjugate.

**$SO(2n)$, $n\ge2$.** $X(T)=\mathbb Z^n$, the roots are $\pm e_i\pm e_j$ with $i\ne j$, and the pairings are $\pm\mu_i\pm\mu_j$. $W$ consists of the permutations combined with an even number of sign changes. Again $-1$ acts on $\mu$ by the parity of $\sum\mu_i$. For odd $\lambda$ the weight of Lemma 2 satisfies $\mu\ne0$ and $\lvert\mu_i\rvert+\lvert\mu_j\rvert\le1$ for $i\ne j$, so $\mu=\pm e_i$. The orbit has $2n$ elements, because a sign change of $\mu_i$ can be combined with one of a zero coordinate. So $d_\lambda\ge2n$. $\mathbb C^{2n}$ is irreducible for $n\ge2$, faithful, odd, and equivalent to its conjugate.

**$Spin(2n+1)$.** $X(T)=\mathbb Z^n\cup(\mathbb Z^n+h)$ with $h=(\frac12,\dots,\frac12)$. The element $-1$ acts by $-1$ exactly on the half-integral weights, those in $\mathbb Z^n+h$. The roots $\pm e_i$ give the pairings $\pm2\mu_i$. So for odd $\lambda$ the weight of Lemma 2 has all $\lvert\mu_i\rvert=\frac12$. $W$ contains all sign changes, so $d_\lambda\ge2^n$. The spin representation has exactly the weights $(\pm\frac12,\dots,\pm\frac12)$. They generate $X(T)$, so it is faithful by (W4), and it is equivalent to its conjugate because this set is symmetric under $-1$.

**$Spin(2n)$, $n\ge2$.** $X(T)$ is as before and the roots are those of $SO(2n)$. $Q=\lbrace\mu\in\mathbb Z^n:\sum\mu_i\text{ even}\rbrace$ has index 4 in $X(T)$, with the classes $Q$, $v=e_1+Q$, $s=h+Q$ and $c=h-e_n+Q$. If $\lambda$ has half-integral weights, then $\lvert\mu_i\rvert+\lvert\mu_j\rvert\le1$ in Lemma 2 forces all $\lvert\mu_i\rvert=\frac12$, and the orbit has $2^{n-1}$ elements. So $d_\lambda\ge2^{n-1}$ in the classes $s$ and $c$, and the half-spin representations attain this. If $\lambda$ belongs to $v$, then $\mu=\pm e_i$ and $d_\lambda\ge2n$, attained by $\mathbb C^{2n}$.

Let $z_0$ generate the kernel of $Spin(2n)\to SO(2n)$. It acts by $-1$ exactly on the half-integral weights, so the members of $S$ belong to $s$ or $c$. Both classes must occur. For odd $n$, conjugation exchanges $s$ and $c$, because $-h-(h-e_n)=e_n-(1,\dots,1)$ has coordinate sum $1-n$, which is even. For even $n$ the sets $Q\cup s$ and $Q\cup c$ are subgroups of index 2, because $2h$ and $2(h-e_n)$ lie in $Q$. So if only one class occurred, the weights would not generate $X(T)$. Hence $m\ge2\cdot4^{n-1}$. The two half-spin representations attain it: the difference of $h$ and $h-e_n$ is $e_n$, so by (W1) their weights generate $X(T)$.

Let $n$ be even and $z_1\ne z_0$ another central involution. The centre is dual to $X(T)/Q\cong(\mathbb Z/2)^2$, so $z_1$ acts by $-1$ on exactly two of the three classes $v,s,c$, and these are $v$ and one of $s,c$. As $Q\cup v=\mathbb Z^n$ and $Q\cup s$, $Q\cup c$ are proper subgroups, $S$ must contain irreducibles of both classes. So $m\ge4n^2+4^{n-1}$. The representation $\mathbb C^{2n}$ and the half-spin representation of the right class attain it. Their weights contain all $e_i$ and one half-integral vector, so they generate $X(T)$. For even $n$ the weights of a half-spin representation are symmetric under $-1$, so both are equivalent to their conjugates.

**$E_7$.** Let $G$ be the simply connected group of type $E_7$. Its centre has order 2 and $X(T)/Q\cong\mathbb Z/2$. An odd $\lambda$ has its weights outside $Q$, so the weight $\mu$ of Lemma 2 is not 0. We may take it dominant, $\mu=\sum m_i\omega_i$ with fundamental weights $\omega_i$ and integers $m_i\ge0$. The highest coroot is $\sum c_i\alpha_i^\vee$ with $c=(2,2,3,4,3,2,1)$ in Bourbaki's numbering. By Lemma 2, $\sum c_im_i\le1$, so $\mu=\omega_7$. Its stabilizer in $W$ is the Weyl group of $E_6$. So $d_\lambda\ge\lvert W(E_7)\rvert/\lvert W(E_6)\rvert=2903040/51840=56$. The irreducible representation with highest weight $\omega_7$ has dimension 56 and exactly these weights. It is equivalent to its conjugate because $-1\in W(E_7)$. Its kernel is a proper closed normal subgroup of a connected group with simple Lie algebra, so it lies in the centre $\lbrace1,z\rbrace$, and it does not contain $z$. So the representation is faithful, and $m=56^2=3136$.

**$SU(2)^k$.** The irreducibles are $\bigotimes_iV_{d_i}$ with $\dim V_{d_i}=d_i$. Let $v_\lambda\in\mathbb F_2^k$ be the vector with $i$-th entry 1 if $d_i$ is even, that is, if $-1$ in the $i$-th factor acts by $-1$. Write $\lvert v\rvert$ for the number of ones and view $v$ as a subset of $\lbrace1,\dots,k\rbrace$. Then $d_\lambda^2\ge4^{\lvert v_\lambda\rvert}$, and $\lambda$ is odd if and only if $\lvert v_\lambda\cap A\rvert$ is odd.

If $S$ is jointly faithful, the vectors $v_\lambda$ separate the points of the centre $\lbrace\pm1\rbrace^k$, so they span $\mathbb F_2^k$. Choose $k$ members whose vectors form a basis, and let $t$ be the number of those with $v_\lambda\not\subseteq A$. Projection to the coordinates outside $A$ shows $t\ge k-a$. Such a $v_\lambda$ meets $A$ and its complement, so it contributes at least 16. The other members contribute at least 4. So

$$
\sum_Sd_\lambda^2\ge16t+4(k-t)\ge4a+16(k-a).
$$

The set in the table consists of odd representations equivalent to their conjugates. Its weights are $\pm e_i$ for $i\in A$ and $\pm e_j\pm e_{i_0}$ for $j\notin A$. They generate $\mathbb Z^k$, so the set is jointly faithful. It attains the bound.

**$SU(2)^N$ modulo even sign changes.** $\bigotimes V_{d_i}$ is trivial on all even sign changes if and only if $v_\lambda$ is orthogonal to all vectors of even weight in $\mathbb F_2^N$, that is, $v_\lambda\in\lbrace0,(1,\dots,1)\rbrace$. The odd ones have $v_\lambda=(1,\dots,1)$, so $d_\lambda\ge2^N$. The representation $(\mathbb C^2)^{\otimes N}$ is odd and equivalent to its conjugate. It is faithful on the quotient: if $g_1\otimes\cdots\otimes g_N=1$, every $g_i$ is a scalar $\pm1$ and the product of the signs is 1. The centre of the quotient has order 2. Indeed, if $(g_i)$ commutes with every $(h_i)$ up to a sign change, the commutators of $g_i$ and $h_i$ are $\pm1$, and by connectedness they are 1. So all $g_i=\pm1$.

**$O(2)$, $Q_8$ and the dihedral group of order 8.** The irreducibles of $O(2)$ are 1, $\det$ and two-dimensional $\rho_k$, $k\ge1$, with $\rho_k(-1)=(-1)^k$. Odd ones have dimension 2, and $\rho_1=\mathbb C^2$ is faithful with a real character. In the two groups of order 8 the one-dimensional characters are trivial on the commutator subgroup $\lbrace1,z\rbrace$, and the two-dimensional irreducible is faithful with a real character.

**Centres.** The centres of $SU(N)$ and $U(n)$ consist of scalars. The centre of $SU(2n+1)$ has odd order $2n+1$, and the centre of $SO(3)$ is trivial, so Corollary 1 excludes these groups. The centres of $SO(2n)$ with $n\ge2$, $Sp(n)$, $Spin(2n+1)$ and $O(2)$ are $\lbrace\pm1\rbrace$. The centre of $Spin(2n)$ is cyclic of order 4 for odd $n$. $\square$

**Which connected groups pass.** The centre of a connected compact Lie group is $\mathbb T^s\times F$ with $F$ finite. It has no involution exactly if $s=0$ and $F$ has odd order. So the connected groups without a unique zero partner are exactly the semisimple groups with centre of odd order, the trivial group included. Examples are $SO(3)$, all groups with trivial centre, $SU(2n+1)$, $G_2$, $F_4$, $E_6$, $E_8$ and their products. The torus $\mathbb T^n$ passes for every $n\ge1$.

## 9. Proof of Theorem 4 and Corollary 3

$G$ is a compact Lie group, realized as a closed subgroup of some $U(n)$. Let $\mathcal R(G)$ be the algebra of representative functions.

**Polynomials.** $\mathcal R(G)$ consists of the restrictions to $G$ of the complex polynomials in the entries $g_{ij}$ and $\overline{g_{ij}}$. For let $M_\lambda$ be the span of the matrix coefficients of $\lambda$. These are irreducible and pairwise inequivalent under left and right translations. The restrictions of the polynomials of bounded degree form a finite-dimensional space that is invariant under both translations, so it is a sum of some $M_\lambda$. All polynomials together are dense in $C(G)$ by the Stone–Weierstrass theorem, so every $M_\lambda$ occurs.

**Lemma 3.** For every $g\ne1$ in $G$ there is an irreducible $\lambda$ with $\operatorname{Re}\chi_\lambda(g)<0$.

*Proof.* Let $\varepsilon=\frac12\lVert g-1\rVert>0$ in the operator norm and $u(x)=\max(0,\varepsilon-\lVert x-1\rVert)$. This is a continuous class function with $u\ge0$ and $\int u>0$. Put $(Mu)(x)=\int_Gu(kg^{-1}k^{-1}x)dk$. If $u(x)>0$ and $u(kg^{-1}k^{-1}x)>0$, then $\lVert x-1\rVert<\varepsilon$ and $\lVert x-kgk^{-1}\rVert<\varepsilon$, so $\lVert g-1\rVert=\lVert kgk^{-1}-1\rVert<2\varepsilon$, a contradiction. So $\langle Mu,u\rangle=0$.

By the theorem of Peter and Weyl $u=\sum_\lambda c_\lambda\chi_\lambda$ in $L^2(G)$. By Schur's lemma $\int\lambda(kg^{-1}k^{-1})dk$ is the scalar $\chi_\lambda(g^{-1})/d_\lambda$, so $M\chi_\lambda=\frac{\chi_\lambda(g^{-1})}{d_\lambda}\chi_\lambda$. The operator $M$ is bounded, because it is an average of translations. Therefore

$$
0=\operatorname{Re}\langle Mu,u\rangle=\Bigl(\int u\Bigr)^2+\sum_{\lambda\ne1}\lvert c_\lambda\rvert^2\frac{\operatorname{Re}\chi_\lambda(g)}{d_\lambda}.
$$

The first term is positive, so some $\operatorname{Re}\chi_\lambda(g)$ is negative. $\square$

For finite $G$ this is the orthogonality relation $\sum_\lambda d_\lambda\chi_\lambda(g)=0$.

**Theorem 4, Part 1.** *Necessity.* If $f$ is a continuous finite-rank reading with $Z=Z(f)$, then $f$ is itself such an $F$ by Lemma 1. It is a class function in $\mathcal R(G)$ with $f(g^{-1})=f(g)$, which gives the other conditions.

*Sufficiency, Step 1.* Let $h\in G\setminus Z$. There is $\phi\in\mathcal R(G)$ that vanishes on $Z$ with $\phi(h)\ne0$. Put $P_0(g)=\int_G\lvert\phi(kgk^{-1})\rvert^2dk$ and $P(g)=P_0(g)+P_0(g^{-1})$. Then $P$ is a class function in $\mathcal R(G)$. It vanishes on $Z$, because $Z$ is closed under conjugation and inversion, and $P(h)>0$. It is real and invariant under inversion, so $P=\sum c_\lambda\chi_\lambda$ is a finite sum with real $c_\lambda$.

*Step 2.* We make the coefficients nonnegative. Let $F=\sum a_\lambda\chi_\lambda$ be as in the theorem and $a_{\lambda_0}>0$. Every irreducible $\lambda$ is contained in $\lambda_0\otimes\bar\lambda_0\otimes\lambda$. So $\bar\lambda_0\otimes\lambda$ has an irreducible constituent $\mu$ such that $\lambda$ is contained in $\lambda_0\otimes\mu$. Let $B$ be a finite set that contains such a $\mu$ for each $\lambda$ with $c_\lambda\ne0$. The function $F'=F\cdot\sum_{\mu\in B}\chi_\mu$ is a combination of irreducible characters with coefficients $\ge0$, and the coefficient of each $\lambda$ with $c_\lambda\ne0$ is positive. So $F_h=NF'+P$ has only coefficients $\ge0$ for all large integers $N$. It vanishes on $Z$. Since $P(h)\ne0$, the value $F_h(h)=NF'(h)+P(h)$ is zero for at most one $N$. Fix a large $N$ with $F_h(h)\ne0$.

*Step 3.* $Z$ is the common zero set of the functions $F_h$, $h\in G\setminus Z$. There is at least one such $h$, because $F(1)=\sum a_\lambda d_\lambda>0$ and so $1\notin Z$. All $F_h$ are restrictions of polynomials. By Hilbert's basis theorem finitely many of them, $F_1,\dots,F_s$, have the same common zero set. Put $f_0=\sum_iF_i\overline{F_i}$. Products of characters are characters, so $f_0$ is a combination of irreducible characters with coefficients $\ge0$. It is real, so it is as in Lemma 1. We have $f_0\ge0$, $Z(f_0)=Z$ and $f_0(1)>0$.

*Step 4.* Let $\rho$ be a faithful representation of dimension $d$ and $p_0=\frac13\bigl(2+\frac1d\operatorname{Re}\chi_\rho\bigr)\ge\frac13$. Then $f=p_0f_0/f_0(1)$ is a continuous normalized kernel class function of finite rank with $f\ge0$ and $Z(f)=Z$. If $f(g)=1$, then $p_0(g)=1$, because both factors are at most 1. So $\rho(g)=1$ and $g=1$. $\square$

**Part 2.** Let $Z=D(g_1)\cup\dots\cup D(g_s)$. We verify the conditions of Part 1. Closure under conjugation and inversion is clear.

*$Z$ is a common zero set.* Let $h\notin Z$ and fix $i$. There is a continuous function that is 0 on the compact set $D(h)$ and 1 on the disjoint compact set $D(g_i)$. Averaging over conjugation and inversion gives a continuous class function $w$ with $w(g^{-1})=w(g)$, $w(h)=0$ and $w(g_i)=1$. By the theorem of Peter and Weyl, $w$ is a uniform limit of finite combinations of functions $\operatorname{Re}\chi_\lambda$. So there is $\lambda$ with $\operatorname{Re}\chi_\lambda(h)\ne\operatorname{Re}\chi_\lambda(g_i)$. The function $\phi_i=\operatorname{Re}\chi_\lambda-\operatorname{Re}\chi_\lambda(g_i)$ vanishes on $D(g_i)$ and not at $h$. So $\prod_i\phi_i\in\mathcal R(G)$ vanishes on $Z$ and not at $h$.

*The function $F$.* By Lemma 3 choose $\lambda_i$ with $\operatorname{Re}\chi_{\lambda_i}(g_i)<0$. The function $F_i=\operatorname{Re}\chi_{\lambda_i}-\operatorname{Re}\chi_{\lambda_i}(g_i)$ has coefficients $\ge0$, vanishes on $D(g_i)$, and $F_i(1)>0$. So $F=\prod_iF_i$ vanishes on $Z$, has coefficients $\ge0$, and $F(1)>0$. For $s=0$ take $F=1$. $\square$

**Part 3.** A zero set does not contain 1 and is closed under conjugation and inversion. For finite $G$ it is therefore a finite union of sets $D(g)$. For $U(1)$, $SU(2)$ and $SO(3)$ the restriction of $f$ to a maximal torus is a Laurent polynomial in one variable, and it is not zero because $f(1)=1$. So it has finitely many zeros on the torus. Every conjugacy class meets the torus, so $Z(f)$ is a finite union of classes. The converse is Part 2. $\square$

**Part 4.** With $x=\operatorname{Re}q_1$ and $y=\operatorname{Re}q_2$ the irreducible characters of $SU(2)^2$ are $U_i(x)U_j(y)$, $i,j\ge0$, where $U_i$ are the Chebyshev polynomials of the second kind. By Lemma 1 a continuous finite-rank reading is $\sum a_{ij}U_i(x)U_j(y)$ with $a_{ij}\ge0$. If it vanishes on the given set, then $\sum a_{ij}U_i(x)U_j(x+\frac12)=0$ for $-1\le x\le\frac12$, hence for all real $x$. At $x=1$ we have $U_i(1)=i+1>0$ and $U_j(\frac32)=\frac{\sinh((j+1)t)}{\sinh t}>0$ with $\cosh t=\frac32$. So all $a_{ij}=0$, a contradiction. The set is the zero set of $\operatorname{Re}q_2-\operatorname{Re}q_1-\frac12$, is closed under conjugation and inversion, contains $(-1,q)$ with $\operatorname{Re}q=-\frac12$, and does not contain 1. $\square$

The same argument works in $\mathbb T^2$ for $\lbrace(e^{ia},e^{ib}):\cos b=\cos a+\frac12\rbrace$. A combination $\sum a_{mn}e^{i(ma+nb)}$ with $a_{mn}\ge0$ that vanishes there can be averaged over $a\mapsto\pm a$, $b\mapsto\pm b$. This gives $\sum a_{mn}T_{\lvert m\rvert}(\cos a)T_{\lvert n\rvert}(\cos b)$ with Chebyshev polynomials of the first kind, and $T_i(1)=1$, $T_j(\frac32)=\cosh(jt)>0$.

**Proof of Corollary 3.** A zero set with $n$ elements is a subset as described, by Theorem 4, Part 1. Conversely a finite subset of $G\setminus\lbrace1\rbrace$ closed under conjugation and inversion is a finite union of sets $D(g)$, and Theorem 4, Part 2 applies. If $G$ is connected, a finite conjugacy class is connected, so it is one point. Hence the subset lies in $Z(G)$ and is closed under inversion. It consists of $b$ involutions and $a$ pairs $\lbrace t,t^{-1}\rbrace$. If $Z(G)$ is infinite, it contains a circle, and with it an involution and infinitely many pairs.

For $SU(3)$ the centre has order 3, so $n=2$. Let $g$ have the eigenvalues $e^{ia},e^{ib},e^{-i(a+b)}$. Then

$$
3+2\operatorname{Re}\operatorname{tr}g=3+2\cos a+2\cos b+2\cos(a+b)=\bigl\lvert1+e^{ia}+e^{-ib}\bigr\rvert^2 .
$$

This is $\ge0$. It is zero if and only if $1,e^{ia},e^{-ib}$ are the three cube roots of unity, that is, if and only if $g$ is one of the scalars $e^{\pm2\pi i/3}$. The value 9 is taken only at $g=1$. So $\frac19(3+2\operatorname{Re}\operatorname{tr}g)$ is a reading of rank $1+9+9=19$ with exactly two zeros. $\square$

## 10. What this means for the book

- **What the clause does by itself.** It excludes $SO(3)$ for every reading that is invariant on both sides, whatever its rank. It also excludes $SU(3)$, $G_2$ and all other groups without a central involution. It keeps all tori of positive dimension, $U(n)$, $SU(2)^k$, $SO(2n)$ and all spin groups. So it does not single out dimension 3. In the round-trip theorem of Section 39.1 the choice of the circle and the three-sphere comes from the round-trip law, and the clause removes $SO(3)$.
- **Both invariances are needed for this.** With left invariance alone $SO(3)$ has the reading of Section 6 with exactly one zero partner.
- **$N$ cells.** On the group where configurations that differ by an even sign change are identified, the reading $\frac{1+n_1\cdots n_N}2$ has rank $1+4^N$. The book singles it out among the readings that agree with the single-cell reading when only one cell changes. By Theorem 3 its rank is the least among all continuous readings on that group that vanish at $z$, without this restriction. On $SU(2)^N$ itself, without identification, the least rank for $z=(-1,\dots,-1)$ is $4N+1$. An example is $\frac12\bigl(1+\frac1N\sum_an_a\bigr)$.
- **The number $4k+1$.** The remark "How many three-dimensional cells do independent central flips determine?" finds the least rank $4k+1$ for chain connected and reading complete groups with $k$ independent central involutions in the closure of the commutator subgroup. For $SU(2)^k$ and $z=(-1,\dots,-1)$ the value here is the same. If $-1$ is prescribed in only $a < k$ factors, the least rank rises to $1+4a+16(k-a)$.
- **Rank five.** Among connected nonabelian compact Lie groups a unique zero partner with rank 5 leaves only $SU(2)$ with $\frac12(1+\operatorname{Re}q)$. The note on [ranks of ternary comparison](ternary-comparison-rank-spectrum.md) reaches the same structure without the clause: it is the only noncommutative, chain connected, reading complete structure of rank 5 whose reading takes the value 0. The terms *chain connected* and *reading complete*, also used in the previous item, are defined there.

## 11. Earlier work and what is new

- The tools are textbook material on compact groups: the theorem of Peter and Weyl, orthogonality relations, faithful representations of compact Lie groups, maximal tori. See T. Bröcker and T. tom Dieck, *Representations of Compact Lie Groups*, Springer 1985, [doi:10.1007/978-3-662-12918-0](https://doi.org/10.1007/978-3-662-12918-0). Lemma 1 is the finite-rank case of the description of positive definite class functions by nonnegative character coefficients. In the more general setting of homogeneous spaces this goes back to S. Bochner, *Hilbert distances and positive definite functions*, Annals of Mathematics 42 (1941), 647–656, [doi:10.2307/1969252](https://doi.org/10.2307/1969252).
- Facts (W1) to (W3) and the orders of the Weyl groups are in J. E. Humphreys, *Introduction to Lie Algebras and Representation Theory*, Springer 1972, [doi:10.1007/978-1-4612-6398-2](https://doi.org/10.1007/978-1-4612-6398-2). The weights in Lemma 2 are the minuscule weights together with 0. The data for $E_7$ are in the tables of N. Bourbaki, *Lie Groups and Lie Algebras, Chapters 4–6*, Springer 2002, [doi:10.1007/978-3-540-89394-3](https://doi.org/10.1007/978-3-540-89394-3).
- Least faithful representations have been studied for the sum of the dimensions $d_\lambda$ in place of $\sum d_\lambda^2$. For a finite $p$-group and a field of characteristic other than $p$ that contains a primitive $p$-th root of unity, the least dimension of a faithful representation over the field equals the essential dimension of the group, by N. A. Karpenko and A. S. Merkurjev, *Essential dimension of finite p-groups*, Inventiones mathematicae 172 (2008), 491–508, [doi:10.1007/s00222-007-0106-6](https://doi.org/10.1007/s00222-007-0106-6).
- Values of characters on compact Lie groups, in particular zeros, are the subject of J.-P. Serre, [*On the values of the characters of compact Lie groups*](https://www.college-de-france.fr/media/jean-pierre-serre/UPL8835246706135048784_On_the_values_of_the_characters_of_compact_Lie_groups.pdf), Oberwolfach Reports 1 (2004), 666–667. Every irreducible character of degree greater than 1 vanishes at some element of finite order.
- For tori the condition on $F$ in Theorem 4 asks when an ideal of Laurent polynomials contains a nonzero element with nonnegative coefficients. This is the question in the title of M. Einsiedler and S. Tuncel, *When does a polynomial ideal contain a positive polynomial?*, Journal of Pure and Applied Algebra 164 (2001), 149–152, [doi:10.1016/S0022-4049(00)00148-1](https://doi.org/10.1016/S0022-4049%2800%2900148-1). The paper is named only as a pointer. Its results were not consulted, and nothing in this note uses them.
- The solutions of the full two-variable law on groups, which the book uses next to the clause, are due to T. M. K. Davison, *D'Alembert's functional equation on topological groups*, Aequationes mathematicae 76 (2008), 33–53, [doi:10.1007/s00010-007-2916-4](https://doi.org/10.1007/s00010-007-2916-4), and *D'Alembert's functional equation on topological monoids*, Publicationes Mathematicae Debrecen 75 (2009), 41–66, [doi:10.5486/PMD.2009.4440](https://doi.org/10.5486/PMD.2009.4440).

Theorem 1, Part 3 is a one-line symmetry argument. No source was found for the following statements: formula (1), which works on every group; the least rank $1+\min\sum d_\lambda^2$ with its complete list of minimizers; the table; and the description of zero sets in Theorem 4. They combine known tools for a question that comes from the book. The search was short, and no claim of priority is made.

**What remains open here.** For groups of rank at least 2, Theorem 4 reduces the description of zero sets to the condition on $F$. This note gives no procedure that decides this condition. The theorems are written proofs. They are not machine-checked.

## 12. Finite checks

The program [unique-zero-partner-groups.py](unique-zero-partner-groups.py) uses only the Python standard library, reads no files and uses fixed random seeds. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/unique-zero-partner-groups.py
```

It prints one line per check and ends with `107 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs less than 10 seconds of processor time.

All arithmetic is exact except in one check. Semidefiniteness and ranks of the Gram matrices of finite groups are decided by fraction-free elimination over the integers. Character tables are computed modulo a prime with the method of J. D. Dixon, *High speed computation of group characters*, Numerische Mathematik 10 (1967), 446–450, [doi:10.1007/BF02162877](https://doi.org/10.1007/BF02162877), lifted to eigenvalue multiplicities, and then verified by the orthogonality relations in the ring of cyclotomic integers. The check of Lemma 3 compares floating-point cosine sums with $-10^{-6}$.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | 40 finite groups of order at most 48 with two or three starting readings each, all involutions: 178 cases with $z$ central, 332 with $z$ not central; $SO(3)$ on 2400 integer quaternions and on samples of 12 rotations; $SU(2)$ and $SU(2)^2$ |
| Theorem 2, least rank | 42 finite groups of order at most 120; for 21 of them 930 linear programs show that no smaller jointly faithful support carries a reading that vanishes at $z$, and exactly the 76 supports of Part 4 occur at the least rank; rank $f$ = rank $p$ + rank $q$ in 50 cases |
| Corollary 2 | the nonabelian groups in the list, 11 cases with $r=5$ |
| Theorem 3 | $SU(2)^k$ for $k\le5$ and all 57 involutions by parity vectors; $SU(N)$ for $N\le8$, $Spin(N)$ for $N=4,5,7,8,9,10,12$, $Sp(n)$ for $n\le4$, $SO(4),SO(6),SO(8),SO(10),SO(12)$, $SU(2)^3$ and its quotient, $E_7$ by a complete list of small irreducibles from the Weyl dimension formula; $U(n)$ for $n\le5$ with highest weights between $-3$ and $3$; ranks of the readings on $SU(2)^k$, $k\le3$, from sample points |
| Lemma 2 | least dimension in all 45 nontrivial classes modulo the root lattice for $A_1$ to $A_7$, $B_2$ to $B_4$, $C_3$, $C_4$, $D_4$ to $D_6$, $E_6$, $E_7$; the data for $E_7$ |
| Lemma 3 | all elements of the 42 groups |
| Theorem 4 | 932 unions of sets $D(g)$, all of them for the groups of order at most 24 with at most 7 such sets, $g\ne1$; positivity at $(1,\frac32)$ up to degree 40; a linear program up to degree 6 for the set $\operatorname{Re}q_2=\operatorname{Re}q_1+\frac12$ |
| Corollary 3 | the identity for $SU(3)$ as Laurent polynomials; its zeros on the grid of 60th roots of unity |

For the finite groups that are not in the table of Theorem 3 the program finds, for example, $r=9$ for $GL(2,3)$, for the central product $C_4\circ D_4$ and for $S_3\times C_4$, $r=10$ for $C_2\times S_4$, and $r=17$ for both extraspecial groups of order 32.

The lists of small irreducibles are complete up to a bound on the dimension, and the bound is large enough: a set that contains a larger irreducible costs more than the minimum found. So for the listed groups the values of the least rank are confirmed independently of the arguments in Section 8, given Theorem 2. The sampled ranks are lower bounds that agree with the values from Lemma 1. The checks do not prove the statements for all $n$, for all compact Lie groups or for infinite groups. These rest on the proofs above.
