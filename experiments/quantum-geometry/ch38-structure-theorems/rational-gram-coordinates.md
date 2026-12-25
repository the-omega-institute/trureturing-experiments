# How many rational coordinates a Gram matrix needs

A real positive semidefinite $N\times N$ matrix $G$ of rank $r$ can be written as $G=XX^{\mathsf T}$ with a real matrix $X$ of $r$ columns: its rows are vectors in $\mathbb R^r$ with the inner products $G_{ij}$. If $G$ is rational and $X$ must be rational too, $r$ coordinates are sometimes not enough. This note determines the least number exactly. It is $r+e(G)$ with $e(G)\in\lbrace0,1,2,3\rbrace$, and four cases, read off from the discriminant and the Hasse symbols of $G$, decide which value occurs (Theorem A). The result is classical in substance. The note uses it to settle questions left open in the book: the rational dilation dimension of a rational contraction, in particular for several windows of share $1/8$; the exact coordinate counts of a cospectral pair; and the threshold when the matrix is only fixed up to a positive factor, which explains why two rows of a table in Appendix J.7 coincide (Theorem D).

## 1. The question

Several sections of *Geometric Intuition for Quantum Computing* ask how many rational coordinates are needed to realise prescribed inner products.

- [Section 38.12.6](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s12-spacetime-motion-equivalence-and-memory-schur-split.md#sec-ch38-12-memory-window-composition) compresses an orthogonal projection to a window. For a symmetric rational $A$ with $0\le A\le I$ it asks for a rational orthogonal projection $R$ on $\mathbb Q^N\oplus\mathbb Q^n$ whose upper left block is $A$. The theorem `thm-ch38-window-compression-gram` says that $R$ exists exactly when the defect $A(I-A)$ has a rational Gram factor with $n$ columns. The paragraph [on the worst case](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s12-spacetime-motion-equivalence-and-memory-schur-split.md#sec-ch38-12-rational-memory-overhead) shows that $r+3$ auxiliary coordinates always suffice, $r=\operatorname{rank}A(I-A)$, and that $\operatorname{diag}(\tfrac12,\dots,\tfrac12,\tfrac18)$ needs all of them (`thm-ch38-window-rational-sharp-family`). It does not say which $A$ need $r$, $r+1$ or $r+2$.
- [Section 38.12.4](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s12-spacetime-motion-equivalence-and-memory-schur-split.md#sec-ch38-12-4) lists, for each carrier dimension, the shares $\kappa$ that a rational window can read from a rational state.
- [Section 32.5.3.3](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch39-s29-constant-free-rational-axiom-omega.md#sec-ch39-29-3-3) asks for unit vectors in $\mathbb Q^n$ with a prescribed Gram matrix. It proves the bound $r+3$ and its sharpness, gives a test for $r+2$, a table for the regular simplex, a rank-four matrix that needs seven coordinates, and a cospectral pair of $4\times4$ families whose coordinate minima differ. At $t=-3/16$ it shows that four coordinates are not enough for the pair, without giving the minimum.
- [Appendix J.7](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/appendix-j-s07-klein64-preparation-rank-sampling.md#sec-klein64-rank-predicate) tabulates for which points $(x,z)$ of the disk a rank-one preparation with $k$ payload coordinates per sheet exists. The rows $k=3$ and $k=4$ are equal.

All four are instances of one question: for a rational positive semidefinite $G$, what is the least $n$ with $G=XX^{\mathsf T}$ and $X\in\mathbb Q^{N\times n}$? Appendix J.7 normalises by a trace, so there the question is the same for $\lambda G$ with a free rational $\lambda>0$.

The answers are as follows.

- The least $n$ is $r+e(G)$, and $e(G)$ is given by Theorem A. Every value $0,1,2,3$ occurs in every rank.
- The rational dilation dimension is $n_{\mathbb Q}(A)=\dim V+e\bigl((A|_V)^{-1}-I\bigr)$ on $V=\operatorname{ran}A(I-A)$ (Corollary C1). For $m$ windows of share $1/8$ next to $a$ windows of share $1/2$ it is $a+4\lceil m/4\rceil$ (Corollary C2): the overhead depends on all windows together, and four windows $1/8$ need no overhead at all.
- The cospectral pair needs exactly $6$ and $6$ coordinates at $t=-3/16$ (Corollary C4).
- With a free common factor the threshold $r+\bar e$ is given by Theorem D for every rank. For rank two it is $2$, $3$ or $5$ and never $4$, which is why the rows $k=3$ and $k=4$ of Appendix J.7 agree.

## 2. Definitions and results

**Forms.** $\langle a_1,\dots,a_r\rangle$ is the quadratic form $\sum a_ix_i^2$ and $I_n=\langle1,\dots,1\rangle$ is $\mathbb Q^n$ with the dot product. $\perp$ is the orthogonal sum and $\cong$ is isometry. A form $q$ *embeds* in $Q$, written $q\hookrightarrow Q$, if some injective linear map carries the bilinear form of $Q$ back to that of $q$. All forms are over $\mathbb Q$ unless a completion $\mathbb Q_p$ is named.

**Hilbert symbols.** For a prime $p$ and $a,b\in\mathbb Q_p^\times$, $(a,b)_p=1$ if $ax^2+by^2=1$ has a solution in $\mathbb Q_p$, and $(a,b)_p=-1$ otherwise. For $\mathbb R=\mathbb Q_\infty$, $(a,b)_\infty=-1$ exactly when $a,b<0$. For a diagonal form $q=\langle a_1,\dots,a_r\rangle$ over $\mathbb Q_p$ the *discriminant* is $d(q)=a_1\cdots a_r$ modulo squares and the *Hasse symbol* is $c_p(q)=\prod_{i<j}(a_i,a_j)_p$. Neither depends on the diagonalisation (F3 below).

**The data of a Gram matrix.** Let $G\in\mathbb Q^{N\times N}$ be symmetric positive semidefinite of rank $r\ge1$. The form $u\mapsto u^{\mathsf T}Gu$ on $\mathbb Q^N$ has radical $\ker G$ and induces a positive definite form $q_G$ on $\mathbb Q^N/\ker G$. (If $u^{\mathsf T}Gu=0$, then $0\le(u+tw)^{\mathsf T}G(u+tw)=2tw^{\mathsf T}Gu+t^2w^{\mathsf T}Gw$ for all real $t$ forces $w^{\mathsf T}Gu=0$ for all $w$.) Write $q_G\cong\langle a_1,\dots,a_r\rangle$ with $a_i>0$, for example the pivots of a rational $LDL^{\mathsf T}$ decomposition, and put

$$
d=a_1\cdots a_r,\qquad c_p=\prod_{i<j}(a_i,a_j)_p,\qquad \eta_p=c_p\,(d,-1)_p,\qquad T=\lbrace p\text{ prime}:\eta_p=-1\rbrace .
$$

Let $g(G)$ be the least $n$ for which $G=XX^{\mathsf T}$ with $X\in\mathbb Q^{N\times n}$, and $e(G)=g(G)-r$. For $G=0$ put $g(0)=0$.

> **Theorem A.** The set $T$ is finite and has an even number of elements. The equation $G=XX^{\mathsf T}$ has a solution $X\in\mathbb Q^{N\times n}$ exactly for $n\ge r+e(G)$, where
>
> - $e=0$ iff $T$ is empty and $d$ is a rational square;
> - $e=1$ iff $T$ is empty and $d$ is not a square;
> - $e=2$ iff $T$ is not empty and $-d$ is a non-square in $\mathbb Q_p$ for every $p\in T$;
> - $e=3$ iff $-d$ is a square in $\mathbb Q_p$ for some $p\in T$.
>
> Equivalently: $e=0$ iff $d$ is a square and $c_p=1$ for all $p$; $e\le1$ iff $c_p=(d,-1)_p$ for all $p$; $e\le2$ iff $c_p(d,-1)_p=1$ at every prime $p$, $p=2$ included, at which $-d$ is a square in $\mathbb Q_p$; $e\le3$ always.

For an odd prime $p$, $-d$ is a square in $\mathbb Q_p$ iff $v_p(d)$ is even and $-d/p^{v_p(d)}$ is a quadratic residue modulo $p$, that is, iff $p$ splits in $\mathbb Q(\sqrt{-d})$. For $p=2$ it holds iff the squarefree part of $d$ is $\equiv7\pmod8$. So $e(G)=3$ iff some odd $p\in T$ splits in $\mathbb Q(\sqrt{-d})$, or $2\in T$ and the squarefree part of $d$ is $\equiv7\pmod8$.

> **Proposition B.** (i) For positive definite $q_1,q_2$ with discriminants $d_1,d_2$, $\eta_p(q_1\perp q_2)=\eta_p(q_1)\eta_p(q_2)(d_1,d_2)_p$. In particular $e(q\perp I_k)=e(q)$.
> (ii) In every rank $r\ge1$, $e(I_{r-1}\perp\langle c\rangle)=0,1,2,3$ for $c=1,2,3,7$.

Here and below $e(q)$ for a positive definite form $q$ means $e$ of any Gram matrix of $q$, and Theorem A applies with $q_G=q$.

**Dilation dimension.** For a rational symmetric $A\in\mathbb Q^{N\times N}$ with $0\le A\le I$, let $n_{\mathbb Q}(A)$ be the least $n$ for which a rational symmetric idempotent $R$ on $\mathbb Q^{N}\oplus\mathbb Q^n$ has upper left block $A$. Put $V=\operatorname{ran}A(I-A)$.

> **Corollary C1.** If $V=0$, that is, if $A$ is already a projection, then $n_{\mathbb Q}(A)=0$. Otherwise $A$ maps $V$ onto itself and
> $$n_{\mathbb Q}(A)=g\bigl(A(I-A)\bigr)=\dim V+e\bigl((A|_V)^{-1}-I\bigr),$$
> where $(A|_V)^{-1}-I$ is read as the form $y\mapsto y^{\mathsf T}((A|_V)^{-1}-I)y$ on $V$. For diagonal $A$ this form is the orthogonal sum of the forms $\langle\alpha^{-1}-1\rangle$ over the diagonal entries $\alpha$ with $0<\alpha<1$.

> **Corollary C2.** For $a\ge0$ and $m\ge1$, $n_{\mathbb Q}\bigl(\operatorname{diag}(\tfrac12I_a,\tfrac18I_m)\bigr)=a+4\lceil m/4\rceil$. The overhead over $a+m$ is $3,2,1,0$ for $m\equiv1,2,3,0\pmod4$.

**Unit vectors.** Unit vectors $u_1,\dots,u_N\in\mathbb Q^n$ with Gram matrix $G$ are the rows of a rational $X$ with $XX^{\mathsf T}=G$, so the least $n$ is $g(G)$. For the regular simplex, let $G_d$ have diagonal $1$ and all other entries $-1/d$ (size $d+1$), and write $S(m)$ if every prime $\equiv3\pmod4$ divides $m$ to an even power.

> **Corollary C3.** $e(G_d)$ is $0$ if $d\equiv0\pmod4$ and $d+1$ is a square, $1$ for the other $d\equiv0$; $2$ for $d\equiv2$; $1$ for $d\equiv3$; and for $d\equiv1\pmod4$ it is $0$ if $d$ is a square, otherwise $1$ if $S(d)$ and $S(d+1)$, $2$ if $S(d+1)$ but not $S(d)$, and $3$ if not $S(d+1)$.

This is the table of Section 32.5.3.3, which the book derives from Kominers's classification; it is included because it follows in a few lines from Theorem A.

Let $P(t)$ have diagonal $1$, entries $2t$ on the disjoint edges $\lbrace1,4\rbrace,\lbrace2,3\rbrace$ and $t$ elsewhere, and $T(t)$ diagonal $1$, entries $2t$ on the triangle $\lbrace2,3,4\rbrace$ and $0$ elsewhere. These are the matrices `pairedEdges` and `triangleBlock` of the book. Put $\alpha=1+4t$ and $\beta=2(1-2t)$.

> **Corollary C4.** For rational $-\tfrac14<t<\tfrac12$ both matrices have rank four and discriminant $\alpha$ modulo squares, and
> $$\eta_p(P)=(\alpha\beta,-1)_p,\qquad \eta_p(T)=(3,-1)_p\,(\alpha\beta,-3)_p .$$
> At $t=-\tfrac3{16}$ both need exactly $6$ coordinates. At the endpoints $t=-\tfrac14$ both need exactly $5$, and at $t=\tfrac12$ they need $4$ and $2$.

**Window shares.** Let $\psi\in\mathbb Q^D\setminus0$, $N=\psi\cdot\psi$, $1\le M\le D-1$, $0<\kappa<1$ rational and $c=\kappa(1-\kappa)$.

> **Corollary C5.** Some $M$-dimensional rational subspace $W$ has $\psi\cdot P_W\psi=\kappa N$ iff $g(\operatorname{diag}(N,cN))\le D$. This holds for $D=2$ iff $c$ is a square; for $D=3$ iff $(c,-N)_p=(N,-1)_p$ for every prime $p$; for $D=4$ iff $c$ is a sum of three rational squares; and always for $D\ge5$. It never depends on $M$.

**Payload.** For rational $x,z$ with $\Delta=1-x^2-z^2>0$, call $(x,z)$ *preparable with $k$ coordinates* if there are $a,b\in\mathbb Q^k$ with $L=|a|^2+|b|^2>0$, $x=2a\cdot b/L$ and $z=(|a|^2-|b|^2)/L$.

> **Corollary C6.** The least such $k$ is $2$ if $\Delta$ is a square; $3$ if $\Delta$ is not a square and $-\Delta$ is not a square in $\mathbb Q_2$; and $5$ if $-\Delta$ is a square in $\mathbb Q_2$. The value $4$ never occurs. By §5, $-\Delta$ is not a square in $\mathbb Q_2$ iff $\Delta$ is a sum of three rational squares.

**A free common factor.** For a positive definite $q$ of rank $r$ let $\bar e(q)=\min_{\lambda\in\mathbb Q_{>0}}e(\lambda q)$. By Theorem A, $r+\bar e(q_G)$ is the least $n$ for which some $\lambda G$ with rational $\lambda>0$ is $XX^{\mathsf T}$ with $X\in\mathbb Q^{N\times n}$.

> **Theorem D.** Let $q$ be positive definite of rank $r$, let $d$, $c_p$ and $T$ be its data as defined above, and let $B=\lbrace p\in T:d\text{ is a square in }\mathbb Q_p\rbrace$.
>
> - $r\equiv1\pmod4$: $\bar e=0$ iff $c_p=1$ for all $p$; $\bar e=1$ iff $c_p=1$ for every $p\equiv1\pmod4$ but not for every $p$; $\bar e=2$ otherwise.
> - $r\equiv3\pmod4$: $\bar e=0$ iff $T$ is empty, and $\bar e=2$ otherwise.
> - $r\equiv2\pmod4$: $\bar e=3$ iff $e(q)=3$; otherwise $\bar e=0$ if $d$ is a square and $\bar e=1$ if not.
> - $r\equiv0\pmod4$ and $d$ a square: $e(\lambda q)=e(q)$ for every $\lambda$, so $\bar e=e(q)\in\lbrace0,2,3\rbrace$.
> - $r\equiv0\pmod4$ and $d$ not a square: $\bar e=1$ iff $B$ is empty; $\bar e=2$ iff $B$ is not empty and contains no $p\equiv1\pmod4$; $\bar e=3$ otherwise.
>
> Every value listed occurs in every rank of its residue class, except that $\bar e=0$ for every form of rank $1$. So some form needs $r+3$ coordinates at every scale iff $r$ is even, and $r+2$ always suffice at a suitable scale if $r$ is odd.

> **Corollary D1.** For $q=\langle1,\Delta\rangle$, $r+\bar e(q)\in\lbrace2,3,5\rbrace$ as in Corollary C6.

> **Corollary D2.** Let $s>0$ be rational and $\lambda=s/2$. A regular $d$-simplex with squared edge $s$ has rational vertices in $\mathbb Q^n$ exactly for $n\ge d+e$, where $e$ is given by Theorem A from the discriminant and the signs
>
> | $d\bmod4$ | $0$ | $1$ | $2$ | $3$ |
> | --- | --- | --- | --- | --- |
> | discriminant | $d+1$ | $\lambda(d+1)$ | $d+1$ | $\lambda(d+1)$ |
> | $\eta_p$ | $(\lambda,d+1)_p$ | $(\lambda,-1)_p$ | $(\lambda,-(d+1))_p$ | $1$ |
>
> Over all $s$ the least $n$ is $d$ if $d$ is even and $d+1$ is a square, if $d\equiv3\pmod4$, or if $d\equiv1\pmod4$ and $d+1$ is a sum of two squares, and $d+1$ otherwise.

The last sentence of D2 is Schoenberg's theorem of 1937.

## 3. Classical facts used

All are in J.-P. Serre, *A Course in Arithmetic*, Graduate Texts in Mathematics 7, Springer 1973, [doi:10.1007/978-1-4684-9884-4](https://doi.org/10.1007/978-1-4684-9884-4).

- **(F1)** (Ch. III, §1, with Theorems 1 and 2.) $(a,b)_v$ depends only on the square classes of $a$ and $b$, is symmetric and bimultiplicative, and $(a,1-a)_v=1$ for $a\ne0,1$, hence $(a,-a)_v=1$ and $(a,a)_v=(a,-1)_v$. It is nondegenerate: if $a$ is not a square in $\mathbb Q_v$, then $(a,b)_v=-1$ for some $b$. For an odd prime $p$, $a=p^\alpha u$ and $b=p^\beta w$ with units $u,w$,
  $$(a,b)_p=(-1)^{\alpha\beta(p-1)/2}\Bigl(\frac up\Bigr)^{\beta}\Bigl(\frac wp\Bigr)^{\alpha},$$
  and for $p=2$, $(a,b)_2=(-1)^{\epsilon(u)\epsilon(w)+\alpha\omega(w)+\beta\omega(u)}$ with $\epsilon(x)=\frac{x-1}2$ and $\omega(x)=\frac{x^2-1}8$ modulo $2$. So $(a,b)_p=1$ when $p$ is odd and $a,b$ are $p$-adic units, and $(-1,-1)_p=-1$ only for $p=2$ among the primes.
- **(F2)** (Ch. III, Theorem 3.) For $a,b\in\mathbb Q^\times$, $(a,b)_v=1$ for almost all places $v$, and $\prod_v(a,b)_v=1$ over all primes and $\infty$.
- **(F3)** (Ch. IV, §2.1, including Theorem 5.) $d$ and $c_p$ are invariants of the isometry class, and $d(q\perp q')=d(q)d(q')$, $c_p(q\perp q')=c_p(q)c_p(q')(d(q),d(q'))_p$. The second formula follows from bimultiplicativity: the mixed pairs contribute $\prod_{i,j}(a_i,b_j)=(\prod a_i,\prod b_j)$.
- **(F4)** (Ch. IV, Theorem 7 and Theorem 9.) Over $\mathbb Q_p$ two forms are isometric iff they have the same rank, discriminant and Hasse symbol. Over $\mathbb Q$ two forms are isometric iff they have the same rank, discriminant, signature and Hasse symbols at all places (Hasse–Minkowski).
- **(F5)** (Ch. IV, Proposition 7.) Let $n\ge1$, $d\in\mathbb Q^\times/\mathbb Q^{\times2}$, signs $\varepsilon_v$ for all places, and $r',s'\ge0$. A form over $\mathbb Q$ of rank $n$, discriminant $d$, signature $(r',s')$ and Hasse symbols $\varepsilon_v$ exists iff (1) $\varepsilon_v=1$ for almost all $v$ and $\prod_v\varepsilon_v=1$; (2) $\varepsilon_v=1$ if $n=1$, and $\varepsilon_v=1$ if $n=2$ and $-d$ is a square in $\mathbb Q_v$; (3) $r'+s'=n$; (4) $d$ has sign $(-1)^{s'}$; (5) $\varepsilon_\infty=(-1)^{s'(s'-1)/2}$.
- **(F6)** (Ch. III, §2.2, Theorem 4, for one number $a$.) Let $a\in\mathbb Q^\times$ and let $\varepsilon_v$ be signs with $\varepsilon_v=1$ for almost all $v$ and $\prod_v\varepsilon_v=1$. If for every $v$ some $x_v\in\mathbb Q_v^\times$ has $(x_v,a)_v=\varepsilon_v$, then some $x\in\mathbb Q^\times$ has $(x,a)_v=\varepsilon_v$ for all $v$. By (F1) the local hypothesis only says that $\varepsilon_v=1$ wherever $a$ is a square in $\mathbb Q_v$.

(F6) is used only for Corollary C6 and Theorem D. The second proof of Corollary C2 uses none of these facts.

## 4. Proof of Theorem A

**Lemma 1 (Gram factors are embeddings).** For $n\ge0$, $G=XX^{\mathsf T}$ with $X\in\mathbb Q^{N\times n}$ iff $q_G\hookrightarrow I_n$.

*Proof.* If $G=XX^{\mathsf T}$, let $\varphi(u)=X^{\mathsf T}u$. Then $\varphi(u)\cdot\varphi(v)=u^{\mathsf T}Gv$. If $\varphi(u)=0$ then $Gu=X\varphi(u)=0$, and if $Gu=0$ then $|\varphi(u)|^2=u^{\mathsf T}Gu=0$. So $\ker\varphi=\ker G$, and $\varphi$ induces an injective isometry $\mathbb Q^N/\ker G\to\mathbb Q^n$. Conversely, for an injective isometry $\sigma$, the matrix $X$ with rows $\sigma(e_i+\ker G)$ satisfies $(XX^{\mathsf T})_{ij}=e_i^{\mathsf T}Ge_j=G_{ij}$. $\square$

**Lemma 2 (complements).** Let $q$ be positive definite of rank $r$ and $n\ge r$. Then $q\hookrightarrow I_n$ iff $q\perp q'\cong I_n$ for some positive definite $q'$ of rank $n-r$ (for $n=r$: iff $q\cong I_r$).

*Proof.* Let $U\subseteq\mathbb Q^n$ be the image of an embedding. The dot product is anisotropic, so $U\cap U^\perp=0$, and $\dim U^\perp=n-r$. Hence $\mathbb Q^n=U\oplus U^\perp$ and $I_n\cong q\perp q'$ with $q'$ the dot product on $U^\perp$. The converse restricts an isometry $q\perp q'\to I_n$ to the first summand. $\square$

**Lemma 3 (invariants of the complement).** Let $q$ be positive definite of rank $r$ with discriminant $d$ and let $q'$ be positive definite of rank $m\ge1$. Then $q\perp q'\cong I_{r+m}$ iff $d(q')=d$ and $c_p(q')=\eta_p=c_p(q)(d,-1)_p$ for every prime $p$.

*Proof.* If $q\perp q'\cong I_{r+m}$, then (F3) gives $1=d\thinspace d(q')$, so $d(q')=d$ modulo squares, and $1=c_p(q)c_p(q')(d,d)_p=c_p(q)c_p(q')(d,-1)_p$. Conversely, under the two conditions $q\perp q'$ has rank $r+m$, discriminant $d^2=1$, signature $(r+m,0)$, $c_p(q\perp q')=c_p(q)\eta_p(d,d)_p=1$ at every prime, and $c_\infty=1$ because all entries are positive. These are the invariants of $I_{r+m}$, so (F4) gives the isometry. $\square$

For $m=0$, (F4) gives directly that $q\cong I_r$ iff $d=1$ and $c_p(q)=1$ for all $p$.

**Lemma 4.** $\eta_p=1$ for almost all $p$, and $\prod_p\eta_p=1$. Hence $T$ is finite and even.

*Proof.* At an odd prime that divides no numerator or denominator of the $a_i$, all $a_i$ and $d$ are units and every symbol in $\eta_p$ is $1$ by (F1). By (F2) and $(x,y)_\infty=1$ for $x>0$, $\prod_p(a_i,a_j)_p=1$ and $\prod_p(d,-1)_p=1$. Multiply. $\square$

**Lemma 5 (existence of the complement).** Let $m\ge1$. A positive definite $q'$ of rank $m$ with $d(q')=d$ and $c_p(q')=\eta_p$ for all $p$ exists iff
- $C_1$ ($m=1$): $\eta_p=1$ for every $p$;
- $C_2$ ($m=2$): $\eta_p=1$ at every $p$ at which $-d$ is a square in $\mathbb Q_p$;
- $C_m$ ($m\ge3$): always.

*Proof.* Apply (F5) with rank $m$, signature $(m,0)$, $\varepsilon_p=\eta_p$ and $\varepsilon_\infty=1$. Conditions (3) to (5) hold because $d>0$. Condition (1) is Lemma 4. Condition (2) at $\infty$ is void because $-d<0$ and $\varepsilon_\infty=1$. At the primes it is $C_1$ for $m=1$, $C_2$ for $m=2$, and void for $m\ge3$. $\square$

**Proof of Theorem A.** Let $C_0$ be the condition "$d=1$ and $c_p=1$ for all $p$". By Lemmas 1, 2, 3 and 5, for every $m\ge0$,

$$
G=XX^{\mathsf T}\text{ with }X\in\mathbb Q^{N\times(r+m)}\iff C_m .
$$

If $d=1$ then $\eta_p=c_p$, so $C_0$ says "$d=1$ and $T=\varnothing$" and implies $C_1$, which says "$T=\varnothing$". $C_1$ implies $C_2$, which says that no $p\in T$ has $-d$ square in $\mathbb Q_p$, and $C_m$ holds for $m\ge3$. So the admissible $m$ are those with $m\ge e=\min\lbrace m:C_m\rbrace\le3$. Fewer than $r$ columns are impossible because $\operatorname{rank}XX^{\mathsf T}\le n$. The two forms of the statement are $C_0$, $C_1$, $C_2$ written with $T$ and with $c_p$. Finally, for $p=2$ and $d>0$ with squarefree part $s$, $-d$ is a square in $\mathbb Q_2$ iff $s$ is odd and $-s\equiv1\pmod8$. $\blacksquare$

## 5. Orthogonal sums and the rank-one case

*Proof of Proposition B.* (i) By (F3), $\eta(q_1\perp q_2)=c(q_1)c(q_2)(d_1,d_2)(d_1d_2,-1)=\eta(q_1)\eta(q_2)(d_1,d_2)$. For $q_2=I_k$, $d_2=1$ and $\eta(I_k)=1$, so $d$ and $\eta$ do not change.
(ii) $q=I_{r-1}\perp\langle c\rangle$ has $d=c$, $c_p(q)=1$ and $\eta_p=(c,-1)_p$. For $c=1$, $e=0$. For $c=2$, $2\cdot1^2-1\cdot1^2=1$ gives $(2,-1)_v=1$ everywhere, and $2$ is not a square: $e=1$. For $c=3$, (F1) gives $(3,-1)_3=\bigl(\frac{-1}3\bigr)=-1$ and $(3,-1)_2=(-1)^{\epsilon(3)\epsilon(-1)}=-1$, and the other primes give $1$, so $T=\lbrace2,3\rbrace$. $-3$ has odd valuation at $3$ and $-3\equiv5\pmod8$, so $e=2$. For $c=7$, in the same way $T=\lbrace2,7\rbrace$, and $-7\equiv1\pmod8$ is a square in $\mathbb Q_2$: $e=3$. $\square$

*Rank one.* For $q=\langle a\rangle$, $c=1$ and $\eta_p=(a,-1)_p$. So $g=1$ iff $a$ is a square, and $g\le2$ iff $(a,-1)_p=1$ for all $p$, that is, iff $a$ is a sum of two rational squares. If $-a$ is a square in $\mathbb Q_p$, then $(a,-1)_p=(-1,-1)_p$, which is $-1$ only for $p=2$. So $g\le3$ iff $-a$ is not a square in $\mathbb Q_2$, that is, iff for $a=u/v$ the integer $uv$ is not of the form $4^k(8b+7)$. This is the rational form of the three-square theorem of Gauss and Legendre. Below, "$x$ is a sum of three rational squares" is used in this sense.

## 6. The dilation dimension

**The projection.** Let $R=\begin{pmatrix}A&B\cr B^{\mathsf T}&C\end{pmatrix}$ be symmetric on $\mathbb Q^N\oplus\mathbb Q^n$. If $R^2=R$, the upper left block gives $A^2+BB^{\mathsf T}=A$, so $BB^{\mathsf T}=A(I-A)$. Conversely, let $BB^{\mathsf T}=A(I-A)$ with $B$ rational. Let $P$ be the orthogonal projection onto $\operatorname{ran}A$, and let $A^+$ be the symmetric matrix that inverts $A$ on $\operatorname{ran}A$ and vanishes on $\ker A=(\operatorname{ran}A)^\perp$. Both are rational, since $A^+=(A+I-P)^{-1}-(I-P)$, and $AA^+=A^+A=P$, $A^+AA^+=A^+$, $PA=A$. Put $C=B^{\mathsf T}A^+B$. Since $\operatorname{ran}B=\operatorname{ran}BB^{\mathsf T}\subseteq\operatorname{ran}A$, $PB=B$. Then $AB+BC=AB+(I-A)AA^+B=AB+(I-A)B=B$, and $C^2=B^{\mathsf T}A^+A(I-A)A^+B=B^{\mathsf T}(A^+-P)B=C-B^{\mathsf T}B$, because $A^+AAA^+=(A^+A)(AA^+)=P$. So the three blocks of $R^2$ are $A$, $B$ and $C$, and $R^2=R$. This is the construction of Section 38.12.6, and the equivalence is the frozen theorem `compression_gram_iff`. It gives $n_{\mathbb Q}(A)=g(A(I-A))$. If $A(I-A)=0$, then $R=A$ itself works and $n_{\mathbb Q}(A)=0$.

*Proof of Corollary C1.* Let $D=A(I-A)\ne0$ and $V=\operatorname{ran}D$. $D$ is positive semidefinite because $A$ and $I-A$ commute and are positive semidefinite. Since $AD=DA$, $A(V)\subseteq V$. If $v\in V$ and $Av=0$, then $Dv=0$, so $v\in V\cap\ker D=0$, because $V$ is the orthogonal complement of $\ker D$ and the dot product is anisotropic. So $A|_V$ is invertible with rational inverse. The map $V\to\mathbb Q^N/\ker D$ is bijective and preserves the form of $D$. For $y\in V$ put $x=(A|_V)^{-1}y$. Then $x^{\mathsf T}A(I-A)x=(Ax)^{\mathsf T}(I-A)x=y^{\mathsf T}((A|_V)^{-1}-I)y$, so $x\mapsto Ax$ is an isometry from $(V,D)$ onto $(V,(A|_V)^{-1}-I)$. Theorem A finishes the proof. For diagonal $A$, $\alpha(1-\alpha)=\alpha^2(\alpha^{-1}-1)$. $\square$

*Proof of Corollary C2 from Theorem A.* By C1 the form is $I_a\perp7I_m$, and by Proposition B(i) $e=e(7I_m)$. For $7I_m$, $d=7^m$, $c_p=(7,7)_p^{\binom m2}=(7,-1)_p^{\binom m2}$ and $\eta_p=(7,-1)_p^{m(m+1)/2}$. By (F1), $(7,-1)_p=-1$ exactly for $p=7$ and $p=2$, and $m(m+1)/2$ is odd iff $m\equiv1,2\pmod4$.
- $m\equiv0$: $T=\varnothing$ and $d$ is a square, so $e=0$.
- $m\equiv3$: $T=\varnothing$ and $d\equiv7$, so $e=1$.
- $m\equiv2$: $T=\lbrace2,7\rbrace$ and $d\equiv1$; $-1$ is a square neither in $\mathbb Q_2$ nor in $\mathbb Q_7$, so $e=2$.
- $m\equiv1$: $T=\lbrace2,7\rbrace$ and $d\equiv7$; $-7\equiv1\pmod8$ is a square in $\mathbb Q_2$, so $e=3$.

So $n_{\mathbb Q}=a+m+e=a+4\lceil m/4\rceil$. $\square$

**A second proof of Corollary C2, without Hasse–Minkowski.** It uses reflections, one $4\times4$ integer matrix and the fact that $7$ is not a sum of three rational squares. It extends the argument of the book for $m=1$.

*Three squares.* If $7=x^2+y^2+z^2$ with rational $x,y,z$, clearing denominators gives $7w^2=X^2+Y^2+Z^2$ with integers, $\gcd(X,Y,Z,w)=1$ and $w\ge1$. Then for odd $w$ the left side is $7$ modulo $8$, but squares are $0,1,4$ modulo $8$ and no three of them add up to $7$. For even $w$ the right side is divisible by $4$; squares are $0,1$ modulo $4$, so $X,Y,Z$ are even, contradicting the gcd.

*Reflections.* For $u\ne0$, $\tau_u(x)=x-\frac{2u\cdot x}{u\cdot u}u$ is a rational isometry fixing $u^\perp$. If $f\ne e$ and $f\cdot f=e\cdot e$, then $(f-e)\cdot(f-e)=2(f-e)\cdot f\ne0$ and $\tau_{f-e}(f)=e$. Hence a rational isometry moves any rational orthonormal family $f_1,\dots,f_k$ onto $e_1,\dots,e_k$: if $f_1,\dots,f_{i-1}$ already sit at $e_1,\dots,e_{i-1}$, the current image $f$ of $f_i$ is orthogonal to them. If $f=e_i$, nothing is to be done. Otherwise $f-e_i\perp e_1,\dots,e_{i-1}$, so $\tau_{f-e_i}$ fixes $e_1,\dots,e_{i-1}$ and sends $f$ to $e_i$.

*A quaternion frame.* The matrix of left multiplication by $2+i+j+k$ in the basis $1,i,j,k$ is

$$
L=\begin{pmatrix}2&-1&-1&-1\\1&2&-1&1\\1&1&2&-1\\1&-1&1&2\end{pmatrix},\qquad LL^{\mathsf T}=7I_4 .
$$

If $v_1,\dots,v_4\in\mathbb Q^n$ are pairwise orthogonal with $v_l\cdot v_l=7$, then $f_i=\frac17\sum_lL_{il}v_l$ satisfy $f_i\cdot f_{i'}=\frac1{49}\sum_lL_{il}L_{i'l}\cdot7=\delta_{ii'}$, and they span the same space because $L$ is invertible.

*Lower bound.* Let $BB^{\mathsf T}=\operatorname{diag}(\frac14I_a,\frac7{64}I_m)$ with $B\in\mathbb Q^{(a+m)\times n}$, and $m=4k+j$ with $0\le j\le3$. For $j=0$, $n\ge a+m$ by rank. Let $j\ge1$. The first $a$ rows times $2$ are orthonormal, and the other rows times $8$ are pairwise orthogonal of norm $7$. The quaternion frame turns $k$ disjoint quadruples of the latter into $4k$ orthonormal vectors with the same span. With the first $a$ vectors this is an orthonormal family of size $a+4k$, orthogonal to the remaining rows. Move it onto $e_1,\dots,e_{a+4k}$. The image of one more row, times $8$, has norm $7$ and lives on the last $n-a-4k$ coordinates. If $n\le a+4k+3$, this writes $7$ as a sum of at most three rational squares. So $n\ge a+4k+4=a+4\lceil m/4\rceil$.

*Upper bound.* Take $B$ block diagonal: $\frac12$ in its own column for each of the first $a$ rows, $\frac18L$ for each full quadruple, and the first $j$ rows of $\frac18L$ on four further columns. It has $a+4\lceil m/4\rceil$ columns and the right Gram matrix. For $m=2$ the rows $(2,1,1,1)/8$ and $(1,-2,1,-1)/8$ suffice. $\square$

*Reading.* One window $1/8$ needs three extra rational coordinates, two windows need two, three need one and four need none. The obstruction belongs to the windows together, not to each window: by Proposition B(i) the invariant of an orthogonal sum is twisted by $(d_1,d_2)$, and $7I_4\cong I_4$ because the rows of $L$ are an orthogonal basis of $\mathbb Q^4$ of squared length $7$.

**The worst case.** $n_{\mathbb Q}(A)\le r+3$ always, and $n_{\mathbb Q}(A)=r+3$ iff some $p\in T$ has $-d$ square in $\mathbb Q_p$. For the family $\operatorname{diag}(\frac12,\dots,\frac12,\frac18)$ of the book, the form is $I_{r-1}\perp\langle7\rangle$, $T=\lbrace2,7\rbrace$, and $-7$ is a $2$-adic square.

## 7. Unit vectors

*Proof of Corollary C3.* In this section $d$ is the dimension of the simplex and $d(\cdot)$ the discriminant. The vectors $w_i=e_i-\frac1{d+1}\mathbf 1\in\mathbb Q^{d+1}$ satisfy $w_i\cdot w_i=\frac d{d+1}$ and $w_i\cdot w_j=-\frac1{d+1}$, so $G_d=a\operatorname{Gram}(w)$ with $a=\frac{d+1}d$. They span $H=\mathbf 1^\perp\subset I_{d+1}$, so by Lemma 1 $q_{G_d}\cong aH$. Since $I_{d+1}\cong H\perp\langle d+1\rangle$, (F3) gives $d(H)=d+1$ and $c(H)=(d+1,-1)$.

*Scaling.* For $q=\langle h_1,\dots,h_n\rangle$, $(\lambda h_i,\lambda h_j)=(\lambda,-1)(\lambda,h_ih_j)(h_i,h_j)$, and each $h_i$ occurs $n-1$ times in $\prod_{i<j}h_ih_j$. Hence

$$
d(\lambda q)=\lambda^nd(q),\qquad c(\lambda q)=c(q)(\lambda,-1)^{n(n-1)/2}(\lambda,d(q))^{n-1},\qquad \eta(\lambda q)=\eta(q)(\lambda,-1)^{n(n+1)/2}(\lambda,d(q))^{n-1}. \tag{S}
$$

Take $n=d$, $\lambda=a\equiv d(d+1)$. We also use $(d,d+1)=(-1,d+1)(-d,1+d)=(-1,d+1)$.
- $d\equiv0\pmod4$: $\binom d2$ is even and $d-1$ odd, and $(a,d+1)=(d,d+1)(d+1,-1)=1$. So $c=(d+1,-1)$, $d(aH)\equiv d+1$ and $\eta=1$: $e=0$ if $d+1$ is a square and $1$ otherwise.
- $d\equiv2\pmod4$: $\binom d2$ and $d-1$ are odd, so $c=(d+1,-1)(a,-(d+1))$, $d(aH)\equiv d+1$, and $\eta_p=(a,-(d+1))_p=(d,-(d+1))_p$. At $p\in T$ the number $-(d+1)$ is not a square in $\mathbb Q_p$, so $e\le2$. $T$ is not empty: if $d\equiv2\pmod8$, write $d=2u$ with $u\equiv1\pmod4$; then $-(d+1)\equiv5\pmod8$ and $(2u,-(d+1))_2=(-1)^{\omega(5)}=-1$. If $d\equiv6\pmod8$, then $u=d/2\equiv3\pmod4$ has a prime factor $\ell\equiv3\pmod4$ to an odd power, $\ell\nmid d+1$, and $(d,-(d+1))_\ell=\bigl(\frac{-1}\ell\bigr)=-1$. So $e=2$.
- $d\equiv3\pmod4$: $\binom d2$ is odd and $d-1$ even, so $c=(d+1,-1)(a,-1)=(d,-1)$, $d(aH)\equiv d$, $\eta=1$, and $d$ is not a square: $e=1$.
- $d\equiv1\pmod4$: $\binom d2$ and $d-1$ are even, so $c=(d+1,-1)$, $d(aH)\equiv d$ and $\eta_p=(d(d+1),-1)_p$. If $d=s^2$, then $d+1=s^2+1$ is a sum of two squares, $\eta=1$ and $e=0$. Otherwise $e\ge1$. At an odd prime, $(m,-1)_p=-1$ iff $p\equiv3\pmod4$ and $v_p(m)$ is odd; by (F2) the symbol at $2$ follows. So $T=\varnothing$ iff $S(d)$ and $S(d+1)$, as $d$ and $d+1$ are coprime. For $e\le2$: at $p=2$, $-d\equiv3\pmod4$ is not a square; at odd $p\mid d$, $-d$ can be a square only if $v_p(d)$ is even, and then $\eta_p=1$; at odd $p\nmid d(d+1)$, $\eta_p=1$; at odd $p\mid d+1$, $-d\equiv1\pmod p$ is a square and $\eta_p=\bigl(\frac{-1}p\bigr)^{v_p(d+1)}$. So $e\le2$ iff $S(d+1)$. $\square$

So $e(G_d)=0$ exactly for $d=1,8,9,24,25$ among $d\le40$, in agreement with the frozen theorem `rational_unit_simplex_iff`. The triangle and the tetrahedron need four coordinates and the $5$-simplex needs eight.

**The odd-prime matrix.** For the rank-four matrix of `thm-ch39-rational-gram-odd-prime`, the book gives $q\cong\langle1,2,3,3\rangle$. So $d=18$, $c_3=(2,3)_3^2(3,3)_3=(3,-1)_3=-1$ and $(18,-1)_3=1$, so $3\in T$. Since $-18=-2\cdot9$ and $-2\equiv1\pmod3$, $-18$ is a square in $\mathbb Q_3$. So $e=3$ and seven coordinates are needed, as frozen.

*Proof of Corollary C4.* The vectors $(1,1,1,1)$, $(1,-1,-1,1)$, $(1,0,0,-1)$, $(0,1,-1,0)$ are pairwise orthogonal eigenvectors of $P(t)$ with eigenvalues $1+4t,1,1-2t,1-2t$ and squared lengths $4,4,2,2$. The vectors $e_1$, $(0,1,1,1)$, $(0,1,-1,0)$, $(0,1,1,-2)$ are pairwise orthogonal eigenvectors of $T(t)$ with eigenvalues $1,1+4t,1-2t,1-2t$ and squared lengths $1,3,2,6$. For an orthogonal eigenbasis $p_i$ of $G$, $p_i^{\mathsf T}Gp_j=\lambda_i|p_i|^2\delta_{ij}$. Hence

$$
q_P\cong\langle\alpha,1,\beta,\beta\rangle,\qquad q_T\cong\langle1,3\alpha,\beta,3\beta\rangle .
$$

For $-\frac14<t<\frac12$ all entries are positive. $c(q_P)=(\alpha,\beta)^2(\beta,\beta)=(\beta,-1)$ and $d(q_P)=\alpha\beta^2$, so $\eta(P)=(\beta,-1)(\alpha,-1)=(\alpha\beta,-1)$. For $q_T$ the pairs with $1$ are trivial, and $(3\alpha,\beta)(3\alpha,3\beta)(\beta,3\beta)=(3\alpha,3)(\beta,3)(\beta,-1)=(3,-1)(\alpha\beta,3)(\beta,-1)$; with $d(q_T)=9\alpha\beta^2$, $\eta(T)=(3,-1)(\alpha\beta,3)(\alpha\beta,-1)=(3,-1)(\alpha\beta,-3)$.

At $t=-\frac3{16}$: $\alpha=\frac14$ and $\beta=\frac{11}4$, so $q_P\cong\langle1,1,11,11\rangle$ and $q_T\cong\langle1,3,11,33\rangle$, both with $d\equiv1$. $\eta(P)=(11,-1)$ is $-1$ at $11$ and at $2$. $\eta(T)=(3,-1)(11,-3)$: $(3,-1)$ is $-1$ at $2$ and $3$, and $(11,-3)$ is $-1$ at $3$ ($\bigl(\frac{11}3\bigr)=-1$) and at $11$ ($\bigl(\frac{-3}{11}\bigr)=\bigl(\frac{8}{11}\bigr)=-1$) and $1$ at $2$. So both have $T=\lbrace2,11\rbrace$, and $-1$ is a square in neither $\mathbb Q_2$ nor $\mathbb Q_{11}$. So $e=2$ and both need exactly $6$ coordinates.

At the endpoints one eigenvalue vanishes. At $t=-\frac14$, $q_P\cong\langle1,3,3\rangle$ with $d\equiv1$, $\eta=(3,-1)$, $T=\lbrace2,3\rbrace$ and $-1$ a square in neither field, and $q_T\cong\langle1,3,9\rangle\cong\langle1,1,3\rangle$ with $d=3$, $\eta=(3,-1)$, $T=\lbrace2,3\rbrace$, $-3\equiv5\pmod8$ and $v_3(-3)$ odd. Both have $e=2$ and need $3+2=5$ coordinates. At $t=\frac12$, $q_P\cong\langle3,1\rangle$ with $T=\lbrace2,3\rbrace$ and $e=2$, so $4$ coordinates, and $q_T\cong\langle1,9\rangle\cong I_2$, so $2$. $\square$

The same formulas give the frozen values: at $t=\frac1{16}$, $(\alpha,\beta)\equiv(5,7)$ and $d\equiv5$. The primes with $\eta_p=-1$ are $2,7$ for the matrix $P(t)$, and $\bigl(\frac{-5}7\bigr)=1$, so it needs $7$ coordinates. For the matrix $T(t)$ they are $2,5$, and $-5$ is a square in neither $\mathbb Q_2$ nor $\mathbb Q_5$, so it needs $6$. The program also replays $t=\frac16$ (needing $5,7$), $t=-\frac15$ ($7,5$), $t=-\frac6{25}$ ($4,4$) and $t=0$ ($4,4$).

**The triple $(0,0,\frac34)$.** The unit Gram matrix with inner products $0,0,\frac34$ has $q\cong\langle1,1,\frac7{16}\rangle\cong\langle1,1,7\rangle$, so $e=3$ and $g=6$, as the book shows by hand.

## 8. Window shares and the payload table

*Proof of Corollary C5.* By the hand derivation of Section 38.12.4, such $W$ exists iff some $z\in\mathbb Q^D$ has $z\perp\psi$ and $z\cdot z=cN$. (For necessity take $z=P_W\psi-\kappa\psi$. For sufficiency, $w=\kappa\psi+z$ has $w\cdot\psi=w\cdot w=\kappa N$, and $W=\mathbb Qw+U$ with $U\subseteq\lbrace\psi,w\rbrace^\perp$ of dimension $M-1$ has $P_W\psi=w$.) If $z$ exists, $(\psi,z)$ gives a Gram factor of $\operatorname{diag}(N,cN)$ with $D$ columns. Conversely, if $x\perp y$ in $\mathbb Q^D$ have norms $N$ and $cN$, the reflection $\tau_{x-\psi}$ (the identity if $x=\psi$) sends $x$ to $\psi$, and $z=\tau_{x-\psi}(y)$ works. Now apply Theorem A to $q=\langle N,cN\rangle$: $d\equiv c$, $c_p(q)=(N,cN)_p=(N,-c)_p$ and $\eta_p=(N,-c)_p(c,-1)_p=(N,-1)_p(c,-N)_p$.
- $D=2$, $e=0$: $c$ is a square, and then $(N,-c)=(N,-1)=1$ holds automatically because $N=\psi\cdot\psi$ is a sum of two squares.
- $D=3$, $e\le1$: $\eta_p=1$ for all $p$.
- $D=4$, $e\le2$: where $-c$ is a square in $\mathbb Q_p$, $\eta_p=(N,-1)_p(-1,-N)_p=(-1,-1)_p$, which is $-1$ only at $p=2$. So the condition is that $-c$ is not a $2$-adic square.
- $D\ge5$: $e\le3$. $\square$

The condition for $D=3$ agrees with the one printed in the book. For $z_0\perp\psi$ with $s=z_0\cdot z_0$, $\psi^\perp\cong\langle s,sN\rangle$; then $\langle N,s,sN\rangle\cong I_3$ gives $(s,-N)=(N,-1)$, and the book's condition, that $cs=x^2+Ny^2$ is solvable, is $(cs,-N)_p=1$ for all $p$, where $(cs,-N)_p=(c,-N)_p(N,-1)_p$. For dyadic $\kappa$ and $D=4$ exactly $0,\frac14,\frac12,\frac34,1$ are readable, as the book states. For $D=4$ and $M=1$ the corollary agrees with Lemma B8.1 of the note [order-free-innovation-sums.md](order-free-innovation-sums.md). For the window $W=\mathbb Qx$, the innovation $t=\lvert x-P_{\mathbb Q\psi}x\rvert^2/\lvert x\rvert^2$ of $x$ over the line $\mathbb Q\psi$ is $1-\kappa$, and $\kappa(1-\kappa)=t^2c'$ with $c'=(1-t)/t$. So the corollary says that the innovations with $0<t<1$ are exactly the numbers $t=1/(1+c')$ with $c'>0$ a sum of three rational squares. With $t=1$ ($x\perp\psi$, $c'=0$) this is the set that the lemma finds for all subspaces containing the seed.

*Proof of Corollary C6.* For $a,b\in\mathbb Q^k$ with $L=|a|^2+|b|^2>0$, the readout conditions say exactly that the Gram matrix of $(a,b)$ is $L\thinspace S(x,z)$, where $S(x,z)=\frac12\begin{pmatrix}1+z&x\cr x&1-z\end{pmatrix}$. Conversely, a Gram factor $(a,b)$ of $\lambda S$ with $\lambda>0$ has $L=\lambda\operatorname{tr}S=\lambda$ and the right readout. So the question is whether $g(\lambda S)\le k$ for some $\lambda>0$. Since $\Delta>0$ forces $z>-1$, $\alpha=\frac{1+z}2>0$, and $\det S=\Delta/4$ gives $S\cong\langle\alpha,\Delta/(4\alpha)\rangle\cong\alpha\langle1,\Delta\rangle$. With $\mu=\lambda\alpha$, which runs over all positive rationals, the question is whether $g(\langle\mu,\mu\Delta\rangle)\le k$ for some $\mu>0$. For $q=\langle\mu,\mu\Delta\rangle$, $d\equiv\Delta$, $c_p=(\mu,-\Delta)_p$ and $\eta_p=(\mu,-\Delta)_p(\Delta,-1)_p$.
- $k=2$: $e=0$ needs $\Delta$ square, and then $\mu=1$ works.
- $k=4$: where $-\Delta$ is a square in $\mathbb Q_p$, $\eta_p=(\Delta,-1)_p=(-1,-1)_p$. So $e\le2$ iff $-\Delta$ is not a $2$-adic square, for every $\mu$.
- $k=3$: we need $\mu>0$ with $(\mu,-\Delta)_p=(\Delta,-1)_p$ for all $p$. If $-\Delta$ is a square in $\mathbb Q_2$, this fails at $2$, where the right side is $(-1,-1)_2=-1$. Otherwise take $\varepsilon_p=(\Delta,-1)_p$ and $\varepsilon_\infty=1$. They are $1$ for almost all $v$ and their product is $1$ by (F2). Where $-\Delta$ is a square at an odd $p$, $\varepsilon_p=(-1,-1)_p=1$, and $-\Delta<0$ is not a square at $\infty$. So (F6) gives $\mu$ with $(\mu,-\Delta)_v=\varepsilon_v$ everywhere, and $(\mu,-\Delta)_\infty=1$ with $-\Delta<0$ forces $\mu>0$.
- $k\ge5$: $e\le3$. $\square$

The frozen theorem `pure_image_classification` states the same table, including the boundary $\Delta=0$, where $S$ has rank one and one coordinate suffices. Theorem D explains the coincidence of the rows $k=3$ and $k=4$ in every rank (Corollary D1).

## 9. A free common factor: proof of Theorem D

By (S) with $n=r$, $d(\lambda q)=\lambda^rd$ and $\eta(\lambda q)=\eta(q)(\lambda,-1)^{r(r+1)/2}(\lambda,d)^{r-1}$, the second because $\eta(\lambda q)=c(\lambda q)(\lambda^rd,-1)$ and $\frac{r(r-1)}2+r=\frac{r(r+1)}2$. Recall that $-1$ is a square in $\mathbb Q_p$ iff $p\equiv1\pmod4$. The signs $\eta_p$ and $c_p$ are $1$ for almost all $p$ and have product $1$ (Lemma 4 and its proof), and we put $\eta_\infty=c_\infty=1$. By §4, $e(\lambda q)\le m$ iff $C_m$ holds for $\lambda q$.

*$r\equiv1\pmod4$.* Here $r(r+1)/2$ is odd and $r-1$ even. Put $\mu=\lambda d$, which runs over all positive classes. Then $d(\lambda q)\equiv\mu$ and $\eta(\lambda q)=\eta(q)(\lambda,-1)=c(q)(\mu,-1)$. $C_0$ needs $\mu$ square and then $\eta(\lambda q)=c(q)$; so $\bar e=0$ iff $c\equiv1$. $C_1$ asks for $(\mu,-1)_p=c_p$ at all $p$. At $p\equiv1\pmod4$ the left side is $1$, so $c_p=1$ there is necessary. It is sufficient: (F6) with $a=-1$, $\varepsilon_p=c_p$, $\varepsilon_\infty=1$ gives $\mu$, and $(\mu,-1)_\infty=1$ means $\mu>0$. $C_2$ can always be met: let $P$ be the finite set of primes with $c_p(-1,-1)_p=-1$ and $\mu=\prod_{p\in P}p$. If $-\mu$ is a square in $\mathbb Q_p$, then $v_p(\mu)$ is even, so $p\notin P$, and $(\mu,-1)_p=(-1,-1)_p(-\mu,-1)_p=(-1,-1)_p$, so $\eta_p(\lambda q)=c_p(-1,-1)_p=1$.

*$r\equiv3\pmod4$.* Here $r(r+1)/2$ and $r-1$ are even, so $\eta(\lambda q)=\eta(q)$ and $T$ does not change, while $\mu=d(\lambda q)=\lambda d$ is an arbitrary positive class. If $T=\varnothing$, $\mu=1$ gives $C_0$. If $T\ne\varnothing$, $C_1$ fails for every $\lambda$, and $\mu=\prod_{p\in T}p$ makes $-\mu$ a non-square at every $p\in T$, which is $C_2$.

*$r\equiv2\pmod4$.* Here $r(r+1)/2$ and $r-1$ are odd, so $d(\lambda q)\equiv d$ and $\eta(\lambda q)=\eta(q)(\lambda,-d)$. Where $-d$ is a square in $\mathbb Q_p$ the factor is $1$, so $C_2$ for $\lambda q$ is $C_2$ for $q$, and $e(q)=3$ implies $e(\lambda q)=3$ for all $\lambda$. If $e(q)\le2$, then $\eta_p=1$ wherever $-d$ is a local square, so (F6) with $a=-d$ and $\varepsilon=\eta$ gives $\lambda$ with $(\lambda,-d)_v=\eta_v$ everywhere; $\lambda>0$ because $-d<0$ and $\varepsilon_\infty=1$. Then $\eta(\lambda q)\equiv1$ and $e(\lambda q)$ is $0$ or $1$ as $d$ is a square or not. Since $d(\lambda q)\equiv d$, $e\ge1$ at every scale when $d$ is not a square.

*$r\equiv0\pmod4$.* Here $r(r+1)/2$ is even and $r-1$ odd, so $d(\lambda q)\equiv d$ and $\eta(\lambda q)=\eta(q)(\lambda,d)$. If $d$ is a square nothing changes, and $e=1$ is impossible because $T=\varnothing$ and $d=1$ give $e=0$. Let $d$ be a non-square; then $e(\lambda q)\ge1$ for all $\lambda$. *Sign remark:* if $(\lambda,d)_v=\varepsilon_v$ for all $v$, then also $(-d\lambda,d)_v=\varepsilon_v$ because $(-d,d)_v=1$, and one of $\lambda,-d\lambda$ is positive; so positivity costs nothing.

$C_1$ asks for $(\lambda,d)_p=\eta_p$ at all $p$. Where $d$ is a square in $\mathbb Q_p$ the left side is $1$, so $B=\varnothing$ is necessary. It is sufficient by (F6) with $a=d$, $\varepsilon=\eta$, and the sign remark.

$C_2$ asks for $\eta_p(\lambda,d)_p=1$ wherever $-d$ is a square in $\mathbb Q_p$. If $p\in B$ and $p\equiv1\pmod4$, then $d$ and $-1$, hence $-d$, are squares in $\mathbb Q_p$ and $\eta_p(\lambda,d)_p=\eta_p=-1$, so $C_2$ fails for all $\lambda$. Conversely, let $B$ contain no $p\equiv1\pmod4$ and put $T'=\lbrace p\in T:-d\text{ is a square in }\mathbb Q_p\rbrace$. At $p\in T'$, $d$ is not a square, for otherwise $-1$ would be a square, which needs $p\equiv1\pmod4$, and $p\in B$. Let $p_0$ be a prime dividing the squarefree part of $d$, which is greater than $1$. Then $d$ and $-d$ have odd valuation at $p_0$, so $p_0\notin T'$. Put $\varepsilon_p=-1$ for $p\in T'$, $\varepsilon_{p_0}=(-1)^{|T'|}$ and $\varepsilon_v=1$ at all other places. The product is $1$, and $\varepsilon_v=-1$ only where $d$ is not a square, so (F6) and the sign remark give $\lambda>0$ with $(\lambda,d)_v=\varepsilon_v$. At a prime $p$ with $-d$ a square, $p\ne p_0$, and $(\lambda,d)_p=-1$ iff $p\in T'$ iff $\eta_p=-1$; so $\eta_p(\lambda,d)_p=1$.

*All values occur.* $q\perp I_4$ has the same residue of $r$ modulo $4$, the same $d$, $c$ and $\eta$ as $q$, hence the same $\bar e$, so one example in the smallest rank of each class suffices. For $r=1$, $c=1$ and $\bar e=0$. The examples are:

| $r$ | $\bar e=0$ | $\bar e=1$ | $\bar e=2$ | $\bar e=3$ |
| --- | --- | --- | --- | --- |
| $5$ | $I_5$ | $I_3\perp\langle3,3\rangle$ | $I_3\perp\langle2,5\rangle$ | does not occur |
| $2$ | $I_2$ | $\langle1,2\rangle$ | does not occur | $\langle1,7\rangle$ |
| $3$ | $I_3$ | does not occur | $\langle1,3,3\rangle$ | does not occur |
| $4$, $d$ square | $I_4$ | does not occur | $\langle1,1,3,3\rangle$ | $\langle1,2,5,10\rangle$ |
| $4$, $d$ non-square | does not occur | $\langle1,1,1,2\rangle$ | $\langle1,3,3,7\rangle$ | $\langle1,2,5,110\rangle$ |

The nontrivial entries are checked as follows. $(3,3)=(3,-1)$ is $-1$ exactly at $2$ and $3$; this gives $T=\lbrace2,3\rbrace$ for $\langle1,3,3\rangle$ and for $\langle1,1,3,3\rangle$ (with $d=9$ and no prime $\equiv1\pmod4$ in $T$), and $c_p=-1$ only at $2,3$ for $I_3\perp\langle3,3\rangle$. $(2,5)$ is $-1$ exactly at $2$ and $5$, so $c_5=-1$ for $I_3\perp\langle2,5\rangle$. $\langle1,7\rangle$ has $e=3$ by Proposition B. For $\langle1,2,5,10\rangle$, $d=100$ and $c_5=(2,5)_5(2,10)_5(5,10)_5=(-1)(-1)(-1)=-1$, since $(5,10)_5=(5,5)_5(5,2)_5=(5,-1)_5\cdot(-1)=-1$; and $5\equiv1\pmod4$, $d$ is a square, so $e=\bar e=3$. For $\langle1,3,3,7\rangle$, $d=63\equiv7$, $c=(3,3)(3,7)^2=(3,-1)$ and $\eta=(3,-1)(7,-1)$, so $T=\lbrace3,7\rbrace$; $7\equiv1\pmod3$ is a $3$-adic square and $7$ is not a $7$-adic square, so $B=\lbrace3\rbrace$ and $\bar e=2$. For $\langle1,2,5,110\rangle$, $d=1100\equiv11$, a $5$-adic square with $(11,-1)_5=1$, and $c_5=(2,5)_5(2,110)_5(5,110)_5$ with $(2,5)_5=-1$, $(2,110)_5=\bigl(\frac25\bigr)=-1$ and $(5,110)_5=(5,5)_5(5,22)_5=\bigl(\frac{22}5\bigr)=-1$; so $\eta_5=-1$, $5\in B$ and $\bar e=3$. $\blacksquare$

*Proof of Corollary D1.* For $q=\langle1,\Delta\rangle$, $d=\Delta$, $c=1$ and $\eta=(\Delta,-1)$. At an odd $p$ where $-\Delta$ is a square, $(\Delta,-1)_p=(-1,-1)_p=1$, so $e(q)=3$ iff $-\Delta$ is a square in $\mathbb Q_2$. Theorem D for $r=2$ gives $\bar e\in\lbrace0,1,3\rbrace$ with the stated conditions. $\square$

*Proof of Corollary D2.* The edge vectors $x_i-x_0$, $1\le i\le d$, of a regular simplex with squared edge $s$ have Gram matrix $\lambda(I+J)$, $J$ the all-ones matrix, and the vectors $e_i-e_0$ of $H=\mathbf 1^\perp\subset I_{d+1}$ have Gram matrix $I+J$. By §7, $d(H)=d+1$ and $c(H)=(d+1,-1)$, so $\eta(H)=1$, and (S) gives the table. In particular $e\le2$ for every $s$ if $d\equiv2$, because $\eta_p=1$ wherever $-(d+1)$ is a $p$-adic square, and $e\le1$ for every $s$ if $d\equiv3$. For the last sentence apply Theorem D to $H$, which has $T=\varnothing$. For even $d$: if $d\equiv0$, $\bar e=0$ when $d+1$ is a square and otherwise $\bar e=1$ because $B\subseteq T=\varnothing$; if $d\equiv2$, $e(H)\le1$, so $\bar e$ is $0$ or $1$ as $d+1$ is a square or not. For $d\equiv3$, $\bar e=0$. For $d\equiv1$, $c_p(H)=(d+1,-1)_p$ is $1$ at every $p\equiv1\pmod4$, so $\bar e\le1$, and $\bar e=0$ iff $(d+1,-1)_p=1$ for all $p$, iff $S(d+1)$, iff $d+1$ is a sum of two squares. $\square$

With unit vertex vectors (Corollary C3) the radius is fixed, so this shows what that condition costs. The triangle and the tetrahedron need four coordinates with unit vertex vectors, but three when the radius is free (the triangle $e_1,e_2,e_3$ around its centroid, and alternate corners of a cube); the $5$-simplex needs eight and six.

## 10. What the Lean kernel has checked

The following declarations of the formalization repository are frozen and cited by the book; the links point to the commit used by the other notes in this directory.

- [`compression_gram_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/ObserverMemory/Dynamics/RationalCompressionDilation.lean#L447): over any linearly ordered field, the projection $R$ with block $A$ and $n$ auxiliary coordinates exists iff $A(I-A)=BB^{\mathsf T}$ with $n$ columns. [`sharp_projection_dimension`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/ObserverMemory/Dynamics/RationalCompressionDilation.lean#L456) is the case $m=1$ of Corollary C2.
- [`rational_ternary_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/QuadraticForms/LegendreThreeSquares.lean#L763): the rational three-square theorem.
- [`rational_unit_simplex_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/Geometry/EuclideanSimplex/RationalUnitSimplex.lean#L387): the case $e(G_d)=0$ of Corollary C3.
- [`realizable_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/RationalGramOddPrime.lean#L226): the odd-prime matrix needs exactly seven coordinates.
- [`spectrum_and_thresholds`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/RationalGramCospectral.lean#L522), [`five_seven_on_conic`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/RationalGramCospectral.lean#L697) and [`seven_five_on_conic`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/RationalGramCospectral.lean#L829): the cospectral pair needs $(7,6)$, $(5,7)$ and $(7,5)$ coordinates on three conics. [`four_coordinate_criterion`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/RationalGramCospectralFourCoordinates.lean#L338) decides when four coordinates suffice. In the same file the private theorems [`thresholds_at_left_endpoint`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/RationalGramCospectralFourCoordinates.lean#L238) and [`thresholds_at_right_endpoint`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/RationalGramCospectralFourCoordinates.lean#L314) give the exact values $5,5$ at $t=-\frac14$ and $4,2$ at $t=\frac12$.
- [`pure_image_classification`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/RationalPreparation/Klein64PayloadGramImage.lean#L393): the table of Appendix J.7, which is Corollary C6.

Theorems A and D, Proposition B, Corollaries C1 to C5 in general, and the value $6,6$ at $t=-\frac3{16}$ have not been checked by a proof assistant. A text search of the formalization repository at that commit and of the Mathlib version it uses found no definition of the Hilbert symbol over $\mathbb Q_p$, no Hasse invariant of a quadratic form and no Hasse–Minkowski theorem for quadratic forms. The proof of Theorem A needs all three. The second proof of Corollary C2 uses only `rational_ternary_iff`, reflections and the matrix $L$.

## 11. Literature and what is new

- O. T. O'Meara, *Introduction to Quadratic Forms*, Springer 1963 (reprint [doi:10.1007/978-3-642-62031-7](https://doi.org/10.1007/978-3-642-62031-7)). Theorem 63:21 decides when one quadratic space over a local field is represented by another, with separate conditions when the dimensions differ by $0$, $1$, $2$ and at least $3$, and Theorem 66:3 passes from all completions to $\mathbb Q$. Applied to the target $I_n$ they give Theorem A. The proof above derives it instead from the existence theorem (F5).
- J.-P. Serre, *A Course in Arithmetic* (cited in §3), supplies every fact used.
- L. J. Mordell, *On the representation of a binary quadratic form as a sum of squares of linear forms*, Math. Z. 35 (1932), 1–15, [doi:10.1007/BF01186544](https://doi.org/10.1007/BF01186544). For binary forms with rational coefficients he gives the conditions for two, three and four squares of rational linear forms (with five always enough, after Landau), and he proves that every positive definite form in $N$ variables is a sum of at most $N+3$ squares of rational linear forms. The binary case is Theorem A for rank two, and so it contains Corollaries C5 and C6 for a fixed $\mu$; the four-square condition (the determinant is not $4^a(8b+7)$) is the step $k=4$ of C6. The book cites the rational four-square criterion through J. S. Hunsucker, Acta Arith. 19 (1971), 321–325, [doi:10.4064/aa-19-4-321-325](https://doi.org/10.4064/aa-19-4-321-325).
- C. Ko, *Note on the representation of a quadratic form as a sum of squares of linear forms*, Quart. J. Math. 9 (1938), 32–33, [doi:10.1093/qmath/os-9.1.32](https://doi.org/10.1093/qmath/os-9.1.32), shows that $N+3$ is the least number that works for all forms in $N$ variables, using $I_{N-1}\perp\langle b\rangle$ with $b$ not a sum of three squares. This is the sharpness family of the book. The integral analogue is C. Ko, Quart. J. Math. 8 (1937), 81–98, [doi:10.1093/qmath/os-8.1.81](https://doi.org/10.1093/qmath/os-8.1.81).
- I. J. Schoenberg, *Regular simplices and quadratic forms*, J. London Math. Soc. 12 (1937), 48–55, [doi:10.1112/jlms/s1-12.45.48](https://doi.org/10.1112/jlms/s1-12.45.48), determines the $d$ for which a regular $d$-simplex has vertices in $\mathbb Z^d$: the last sentence of Corollary D2. K. J. Swanepoel, *Equilateral simplices over general fields*, [arXiv:2611.14845](https://arxiv.org/abs/2611.14845), restates it and extends it to other fields.
- S. D. Kominers, *Squared edge lengths of regular simplices with rational vertices*, [arXiv:2605.12268v1](https://arxiv.org/abs/2605.12268v1), Theorem 1, classifies for every $d$ and $n$ the squared edge lengths of regular $d$-simplices with vertices in $\mathbb Q^n$, by codimension $0$, $1$, $2$ and at least $3$. This contains the table of Corollary D2 and, through $s=2(d+1)/d$, Corollary C3, which is how the book obtains its table. His Sections 3.2 and 3.4 collect the facts (Hasse symbols of orthogonal sums and of $\langle x,\delta/x\rangle$, prescribed Hilbert symbols) from which the book derives its test for $r+2$ coordinates.
- H. Maehara, *Embedding a polytope in a lattice*, Discrete Comput. Geom. 13 (1995), 585–592, [doi:10.1007/BF02574065](https://doi.org/10.1007/BF02574065), proves that a $(4n-1)$-dimensional polytope similar to a lattice polytope in $\mathbb R^{4n}$ is similar to one in $\mathbb R^{4n-1}$, and that an $n$-dimensional polytope is similar to a lattice polytope in some $\mathbb R^N$ iff this happens for $N=2n+1$. The first statement is the implication $e\le1\Rightarrow\bar e=0$ of Theorem D for $r\equiv3\pmod4$. Through Mordell's bound the second can be sharpened to $N=n+3$, and Theorem D sharpens it to $n+2$ for odd $n$ and gives the exact value.
- The window list of Section 38.12.4 is derived in the book by hand, with the case $M=1$ attributed to M. Beeson, Amer. Math. Monthly 99 (1992), 243–252, and K. Yamamoto, [arXiv:2304.02299](https://arxiv.org/abs/2304.02299).

New relative to these sources and to the book, as far as a limited search shows, are the following consequences of Theorem A: the formula of Corollary C1 for the rational dilation dimension of every rational contraction; the collective formula $a+4\lceil m/4\rceil$ of Corollary C2, with an elementary proof; the closed invariants of the cospectral pair and the exact value $6,6$ at $t=-\frac3{16}$ (Corollary C4); and Theorem D for all ranks, which explains why the rows $k=3$ and $k=4$ of Appendix J.7 coincide. Theorem A itself is classical (O'Meara; for the bound and its sharpness Mordell and Ko), and the simplex statements are Schoenberg's and Kominers's. Theorem D is a short consequence of (F5) and (F6), and its cases $\bar e=0$ are standard facts about forms similar to $I_r$; no source for the full statement was found, so it may be known, and no priority is claimed. All statements here are written proofs.

## 12. Finite checks

The program [rational-gram-coordinates.py](rational-gram-coordinates.py) uses only the Python standard library and exact rational arithmetic, reads no files and uses fixed random seeds. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/rational-gram-coordinates.py
```

It prints one line per check and ends with `48 checks, 0 failures`; the exit status is 1 if a check fails. With Python 3.13 it needs about 12 seconds of processor time.

The program compares the formula of Theorem A with two computations that do not use its case analysis. Where only one of them is done, the table says so. The upper bound is an explicit rational matrix $X$ with $r+e$ columns and $XX^{\mathsf T}=G$, found by a greedy search on LLL-reduced lattices with an exact short-vector enumeration, and verified by exact multiplication. The lower bound is, for every $n<r+e$, a prime $p$ at which no $p$-adic form of rank $n-r$ completes $q_G$ to $I_n$; the program finds it by running through all choices of square classes for the diagonal entries of the complement and comparing discriminants and Hasse symbols (F3). The Hilbert symbol formula is in turn compared with a direct search for solutions of $z^2=ax^2+by^2$ modulo $p^3$ or $2^5$.

| Statement | Range checked |
| --- | --- |
| (F1), (F2) | Hilbert symbol formula against the search for 1580 pairs with $p\le11$; nondegeneracy for $\lvert x\rvert\le40$, $p\le13$; product formula for squarefree $\lvert a\rvert,\lvert b\rvert\le60$ |
| Theorem A, Proposition B(ii) | $I_{r-1}\perp\langle c\rangle$ for $c=1,2,3,7$ and $r\le6$; 120 seeded random Gram matrices of size up to $4$ (15, 38, 48 and 16 of them with $e=0,1,2,3$, and 3 zero matrices) |
| Corollary C1, C2 | $\frac18I_m$ for $m\le9$; $\operatorname{diag}(\frac12I_a,\frac18)$ for $a\le4$; $\operatorname{diag}(\frac12I_a,\frac18I_m)$ for $a\le2$, $m\le5$; 8 rotated $3\times3$ contractions; for each, the projection $R$ is built and $R=R^{\mathsf T}=R^2$ checked, and $A(I-A)$ is compared with $(A\vert_V)^{-1}-I$; a projection $A$ with $n_{\mathbb Q}=0$; the matrix $L$, the witnesses for $m\le4$, and the residues used in the three-square argument |
| Corollary C3 | $d\le40$ against the table of the book and against the closed formula for $\eta$; certificates for every $d$ and explicit factors for $d\le9$ |
| Odd-prime matrix, Corollary C4, triple | the odd-prime matrix ($7$); the pair at $t=\frac1{16},\frac16,-\frac15,-\frac6{25},-\frac3{16},-\frac14,\frac12,0$; seven points on each of the three frozen conics; the closed invariants at 367 values of $t$ with denominator at most 40; the triple ($6$) |
| Corollary C5 | 1106 triples $(D,\psi,\kappa)$ with $D=2,\dots,5$ and denominators of $\kappa$ up to 16 against the printed list and the $D=3$ Hilbert form; a certificate for every share that cannot be read; 423 windows of every dimension built and read back for denominators up to 8; the dyadic shares of $\mathbb Q^4$ |
| Corollary C6 | 505 points $(x,z)$ with common denominator at most 8; lower bounds for every $p$-adic square class of $\mu$; 213 explicit preparations with the readout checked, for denominators at most 6 |
| Theorem D, Corollary D2 | the 15 forms of the table; 295 forms of rank 1 to 7 under 33454 squarefree scalings, with $e(\lambda q)$, computed by Theorem A, never below the formula and the minimum attained; the scaling law (S) against direct evaluation 501 times; the table of Corollary D2 for $d\le12$ and the 19 squarefree $\lambda\le30$; Schoenberg's list for $d\le40$; explicit regular simplices in $\mathbb Q^d$ for $d=1,3,7,8,9$ |

The checks do not cover the general case of any statement. Theorems A and D and their corollaries are proved above for all inputs. The lower bounds in the program use only that isometric $p$-adic forms have the same discriminant and Hasse symbols (F3). The passage from local to global is needed for the upper bounds: that $r+e$ columns suffice for every $G$ rests on the theorem of Hasse–Minkowski, and the program confirms it only for the matrices for which it finds an explicit factor. The scalings in the test of Theorem D are products of the relevant primes and one further prime below 50, so the attained minimum is tested only among these $\lambda$.
