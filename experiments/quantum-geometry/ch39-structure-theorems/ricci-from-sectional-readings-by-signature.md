# How many sectional curvatures determine the Ricci tensor in dimension four: 14, 15 or 16

A curvature tensor in dimension four has 20 components, 10 of them in the Ricci tensor. Each plane $\Pi$ gives one number, the sectional curvature of $\Pi$. How many planes are needed until these numbers determine the Ricci tensor, whatever the other ten components are? The answer depends on the signature of the metric and on the planes that are allowed. In Euclidean signature it is 14. In Lorentzian signature it is 16 if only timelike planes are read, and 15 if spacelike planes may be mixed in. A list of 15 planes works only if it contains at least three planes together with their orthogonal complements, and three can be enough. For signature $(2,2)$ the answer is 15 when all non-null planes are allowed. The question comes from the book *Geometric Intuition for Quantum Computing*, which uses the number 16 for timelike planes. Two questions stay open: signature $(2,2)$ with only one type of plane, and dimensions five and higher (Section 16).

## 1. The question

[Section 39.13.2](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md) of the book reads curvature with clocks. Two future timelike vectors $v,w$ at an event, whose difference $w-v$ is also future timelike, define two nearby events, and the leading correction to the proper time between them is a multiple of $R(v,w,v,w)$. The book states:

> A fixed design that reads leading interval coefficients needs exactly 16 timelike direction pairs to recover all ten Ricci components with arbitrary Weyl curvature.

That 16 pairs suffice is the machine-checked Lean theorem [`sixteen_timelike_ricci_design`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Geometry/Lorentz/TimelikeRicciDesign4D.lean), with the replay in [timelike-ricci-optimal](../timelike-ricci-optimal/README.md). That 15 timelike pairs do not suffice is proved in [timelike-ricci-sixteen](../timelike-ricci-sixteen/README.md). The number splits as $16=10+6$. Ten readings account for the Ricci tensor, and six more are the rank with which the readings also see the Weyl tensor.

Where does the 6 come from? Is it a property of sectional curvatures in dimension four, of the Lorentzian signature, or of the restriction to timelike planes? The answer is: 4 in general, plus 1 for the Lorentzian signature, plus 1 for the restriction to timelike planes.

## 2. Definitions

$V$ is a real vector space of dimension 4 with a nondegenerate symmetric form $g$. $\mathrm{Curv}$ is the 20-dimensional space of algebraic curvature tensors, that is, of the 4-linear forms $R$ on $V$ with the symmetries of a curvature tensor and the first Bianchi identity. $\mathrm{Ric}:\mathrm{Curv}\to\mathrm{Sym}^2V^\ast$ is the contraction, $\mathrm{Ric}(b,d)=\sum_{a,c}g^{ac}R(e_a,b,e_c,d)$. Its kernel $W$ is the space of *Weyl tensors*.

A plane $\Pi=\mathrm{span}(v,w)$ is *non-null* if $D=g(v,v)g(w,w)-g(v,w)^2\ne0$. Its *reading* is the linear form

$$
\ell_\Pi(R)=\frac{R(v,w,v,w)}{D},
$$

which does not depend on the spanning vectors. In Lorentzian signature $(1,3)$ a non-null plane is *timelike* if $D<0$ and *spacelike* if $D>0$. In coordinates we take $g=\mathrm{diag}(-1,1,1,1)$. The number $D$ does not change if $g$ is replaced by $-g$, so signature $(3,1)$ gives the same notions. Two planes are *complementary* if they are $g$-orthogonal complements of each other. The complement of a non-null plane is non-null, and in Lorentzian signature the complement of a timelike plane is spacelike.

A finite list of non-null planes *recovers Ricci* if every $R\in\mathrm{Curv}$ whose readings on the list are all zero has $\mathrm{Ric}(R)=0$. Equivalently, the readings determine $\mathrm{Ric}(R)$. The number

$$
r=\text{rank of the readings of the list restricted to }W
$$

is the *Weyl rank* of the list. "Pair" means a pair of complementary planes contained in the list.

## 3. Results

**Theorem 1.** Let $g$ have any signature. A list recovers Ricci if and only if its readings have rank $10+r$. In particular it has at least $10+r$ planes.

**Theorem 2.** Let $g$ have any signature. Every recovering list has $r\ge4$. If $r=4$, then $g$ is definite, and there are orthonormal bases $u_1,u_2,u_3$ of the self-dual bivectors and $v_1,v_2,v_3$ of the anti-self-dual bivectors such that every plane of the list is one of the 18 planes $\Pi_{ab}^\pm$ of the bivectors $u_a\pm v_b$.

**Theorem 3 (Euclidean signature).** The least number of planes in a recovering list is 14. A list of 14 planes recovers Ricci if and only if, for some pair of bases as in Theorem 2, it contains $\Pi^+_{ab}$ or $\Pi^-_{ab}$ for each of the nine cells $(a,b)$, and the cells for which it contains both form a spanning tree of the complete bipartite graph $K_{3,3}$ with the vertices $u_1,u_2,u_3$ and $v_1,v_2,v_3$. For each pair of bases there are $81\cdot2^4=1296$ such lists. Up to rotation there is one configuration of 18 planes. In an orthonormal basis $e_0,\dots,e_3$ it consists of the six coordinate planes and the twelve planes $\mathrm{span}(e_0+\sigma e_c,e_a+\tau e_b)$ with $\lbrace a,b,c\rbrace=\lbrace1,2,3\rbrace$ and $\sigma,\tau=\pm1$.

**Theorem 4 (Lorentzian signature, all non-null planes).** Every recovering list has $r\ge5$, and the least number of planes is 15. The following list of 15 planes recovers Ricci.

- Ten timelike planes: $\mathrm{span}(e_0,e_1+se_2+te_3)$ for $s,t=\pm1$, and $\mathrm{span}(2e_0-se_c,e_a+se_b)$ for $s=\pm1$ and $(a,b,c)=(1,2,3),(2,3,1),(3,1,2)$.
- Five spacelike planes: the planes in $\langle e_1,e_2,e_3\rangle$ orthogonal to $e_1+e_2+e_3$, to $e_1+e_2-e_3$ and to $e_1-e_2+e_3$, and the planes $\mathrm{span}(e_0-2e_3,e_1-e_2)$ and $\mathrm{span}(e_0-2e_1,e_2-e_3)$. They are the complements of five of the ten timelike planes.

**Theorem 5 (complementary planes are forced).** Let $g$ be Lorentzian.

- (a) Every recovering list with $r=5$ contains at least three pairs of complementary planes. So a recovering list with at most two such pairs has $r\ge6$ and at least 16 planes.
- (b) The number of pairs in a recovering list of 15 planes is 3, 4, 5 or 6, and the number of its timelike planes lies between 3 and 12. All these values occur. With exactly three pairs every number of timelike planes from 3 to 12 occurs.

**Theorem 6 (one type of plane).** Let $g$ be Lorentzian. If only timelike planes are allowed, the least number is 16. The same holds if only spacelike planes are allowed.

**Theorem 7 (signature $(2,2)$, all non-null planes).** Every recovering list has $r\ge5$, and the least number is 15.

| Signature and allowed planes | least $r$ | least number of planes |
| --- | ---: | ---: |
| $(4,0)$ | 4 | 14 |
| $(2,2)$, all non-null planes | 5 | 15 |
| $(1,3)$, all non-null planes | 5 | 15 |
| $(1,3)$, at most two pairs of complementary planes | 6 | 16 |
| $(1,3)$, only timelike or only spacelike planes | 6 | 16 |

The minimum number is always the least $r$ plus 10. The sentence of the book is correct for timelike pairs. The number 16 is not forced by the Lorentzian signature alone.

## 4. Coordinates: bivectors as pairs of vectors in $\mathbb C^3$

The rank of a real matrix does not change over $\mathbb C$. So a list of real planes recovers Ricci over $\mathbb R$ if and only if it does so for the complexified space, with the same $r$. We work in $V_{\mathbb C}$ with the bilinear extension of $g$, and all dimensions of spans are complex unless stated otherwise.

**Self-dual and anti-self-dual bivectors.** Extend $g$ to $\Lambda^2=\Lambda^2V_{\mathbb C}$ by $g(a\wedge b,c\wedge d)=g(a,c)g(b,d)-g(a,d)g(b,c)$, and similarly to $\Lambda^4$. Choose $\omega\in\Lambda^4$ with $g(\omega,\omega)=1$ and define $\star$ on $\Lambda^2$ by $\alpha\wedge\beta=g(\star\alpha,\beta)\omega$. In an orthonormal basis $e_0,\dots,e_3$ of $V_{\mathbb C}$ with $\omega=e_0\wedge e_1\wedge e_2\wedge e_3$ put

$$
f_a=e_b\wedge e_c\qquad\text{for }(a,b,c)=(1,2,3),(2,3,1),(3,1,2).
$$

Then $\star(e_0\wedge e_a)=f_a$ and $\star f_a=e_0\wedge e_a$. So $\star^2=1$, and $\Lambda^2=\Lambda^+\oplus\Lambda^-$ is the orthogonal sum of the two eigenspaces, with orthonormal bases

$$
u_a=\frac{e_0\wedge e_a+f_a}{\sqrt2},\qquad v_a=\frac{e_0\wedge e_a-f_a}{\sqrt2}\qquad(a=1,2,3).
$$

Identify $\Lambda^+$ and $\Lambda^-$ with $\mathbb C^3$ by orthonormal bases and write $x\cdot x$ for the bilinear square.

**Planes.** Let $b=x+y$ with $x\in\Lambda^+$, $y\in\Lambda^-$. Then $b\wedge b=(x\cdot x-y\cdot y)\omega$ and $g(b,b)=x\cdot x+y\cdot y$. The bivector $b\ne0$ belongs to a plane if and only if $b\wedge b=0$. For $b=v\wedge w$ we have $g(b,b)=D$. So a non-null plane has, after a complex rescaling, a bivector $x+y$ with

$$
x\cdot x=y\cdot y=1.\qquad(1)
$$

The plane determines $(x,y)$ up to a common sign, and every pair with (1) comes from exactly one non-null plane of $V_{\mathbb C}$. In an orthonormal basis adapted to the plane, $b$ is a multiple of $e_0\wedge e_1$ and $\star b$ the same multiple of $e_2\wedge e_3$. So the complement of the plane of $x+y$ is the plane of $\star(x+y)=x-y$.

**Curvature.** Regard $R$ as a symmetric form on $\Lambda^2$, $R(a\wedge b,c\wedge d)=R(a,b,c,d)$. It has blocks $A$ on $\Lambda^+$, $C$ on $\Lambda^-$ and $Z$ between them: $R(x+y,x+y)=x^TAx+2x^TZy+y^TCy$. In the bases $u_a,v_a$,

$$
\mathrm{tr}(A)-\mathrm{tr}(C)=2\sum_aR(e_0\wedge e_a,f_a),
$$

so the first Bianchi identity says $\mathrm{tr}(A)=\mathrm{tr}(C)$. The dimension is $6+6-1+9=20$.

**Ricci.** *$\mathrm{Ric}(R)=0$ if and only if $Z=0$ and $\mathrm{tr}(A)=\mathrm{tr}(C)=0$.* This is due to Singer and Thorpe. Here is a direct proof. Put $U_{ac}=R(e_0\wedge e_a,e_0\wedge e_c)$, $B_{ac}=R(e_0\wedge e_a,f_c)$ and $V_{ac}=R(f_a,f_c)$ in a complex orthonormal basis. Contraction gives $\mathrm{Ric}_{00}=\mathrm{tr}(U)$ and $\mathrm{Ric}_{ac}=U_{ac}-V_{ac}+\mathrm{tr}(V)\delta_{ac}$, and the numbers $\mathrm{Ric}_{0a}$ are, up to sign, the entries of $B-B^T$. If $\mathrm{Ric}=0$, the trace of the middle equation gives $\mathrm{tr}(V)=0$, and then $U=V$. So $\mathrm{Ric}=0$ if and only if $U=V$, $B=B^T$ and $\mathrm{tr}(U)=0$. On the other hand

$$
Z=\tfrac12(U-V-B+B^T),\qquad \mathrm{tr}(A)+\mathrm{tr}(C)=\mathrm{tr}(U)+\mathrm{tr}(V) .
$$

The symmetric part of $Z$ is zero if and only if $U=V$ and the skew part if and only if $B=B^T$. This proves the claim. In particular $\dim W=5+5=10$ and $\mathrm{Ric}$ is onto.

**Readings.** For a non-null plane with $(x,y)$ as in (1) put

$$
P=xx^T,\qquad Q=yy^T,\qquad H=xy^T.
$$

Then $g(b,b)=2$ and

$$
\ell(R)=\tfrac12\langle A,P\rangle+\tfrac12\langle C,Q\rangle+\langle Z,H\rangle,\qquad(2)
$$

where $\langle M,N\rangle=\mathrm{tr}(M^TN)$. Complementary planes have the same $P$ and $Q$ and opposite $H$. Conversely, two different planes with the same $(P,Q)$ are complementary. For a list of planes with data $(x_i,y_i)$ we call $(P_i,Q_i,H_i)$ the *rows* and put

$$
L=\mathrm{span}\lbrace(P_i,Q_i)\rbrace\subset\mathrm{Sym}^2\Lambda^+\oplus\mathrm{Sym}^2\Lambda^-,\qquad \mathcal H=\mathrm{span}\lbrace H_i\rbrace\subset\mathbb C^{3\times3}.
$$

$L_+$ and $L_-$ are the projections of $L$ to the two summands. Every $(S,T)\in L$ has $\mathrm{tr}(S)=\mathrm{tr}(T)$.

**Reality.** Let $\nu$ be a real element of $\Lambda^4$ with $g(\nu,\nu)=\pm1$. In signatures $(4,0)$ and $(2,2)$ we have $g(\nu,\nu)=1$. So $\omega=\pm\nu$ is real, and complex conjugation preserves $\Lambda^+$ and $\Lambda^-$. Their real parts $\Lambda^\pm_{\mathbb R}$ are positive definite in signature $(4,0)$. In signature $(2,2)$, with $e_1,e_2$ positive and $e_3,e_4$ negative, they contain $e_1\wedge e_2\pm e_3\wedge e_4$ with positive square and two further orthogonal vectors with negative square, so they have signature $(1,2)$.

In Lorentzian signature $g(\nu,\nu)=-1$, so $\omega=\pm i\nu$ changes sign under conjugation, and conjugation exchanges $\Lambda^+$ and $\Lambda^-$. Use the basis of $\Lambda^-$ that is conjugate to the basis of $\Lambda^+$. A real bivector is then $x+\bar x$ with $g(b,b)=2x\cdot x$ real. For a spacelike plane a real rescaling gives (1) with $y=\bar x$. For a timelike plane $x\cdot x<0$, an imaginary rescaling gives (1), and then $y=-\bar x$. Thus in Lorentzian signature

$$
y=\varepsilon\bar x,\qquad Q=\overline P,\qquad H=\varepsilon x\bar x^T,\qquad \varepsilon=-1\text{ for timelike and }\varepsilon=1\text{ for spacelike planes.}\qquad(3)
$$

Conversely, every $x$ with $x\cdot x=1$ gives one real timelike plane and its complement.

In real coordinates for $g=\mathrm{diag}(-1,1,1,1)$ this looks as follows. Write a real bivector as $\sum_ap_ae_0\wedge e_a+\sum_aq_af_a$, or $(p,q)$ for short, with $p,q\in\mathbb R^3$. It belongs to a plane if and only if $p\cdot q=0$. Here $D=\lvert q\rvert^2-\lvert p\rvert^2$. The complement has the bivector $(-q,p)$. For the basis vector $ie_0$ of square 1 the component in $\Lambda^+$ is a constant multiple of $p+iq$. So the plane of $(p,q)$ has the projective point $[x]=[p+iq]$, and passing to the complement multiplies $p+iq$ by $i$. If $x\cdot x=1$ and $x=p+iq$, then $\lvert p\rvert^2-\lvert q\rvert^2=1$ and $(p,q)$ is the timelike plane. For $p\ne0$ the plane of $(p,q)$ is spanned by $\lvert p\rvert^2e_0+p\times q$ and $p$.

## 5. Theorem 1 and the conditions for recovery

*Proof of Theorem 1.* Let $\mathcal A$ be the map that sends $R$ to its readings. Then $\dim\ker\mathcal A=20-\mathrm{rank}(\mathcal A)$ and $\dim(\ker\mathcal A\cap W)=10-r$. The list recovers Ricci if and only if these spaces coincide, that is, if and only if $\mathrm{rank}(\mathcal A)=10+r$. The rank is at most the number of planes. ∎

The same proof in dimension $n\ge3$ gives at least $n(n+1)/2+r$ planes, since $\mathrm{Ric}$ is onto $\mathrm{Sym}^2V^\ast$ there.

**Lemma 1.** A list recovers Ricci if and only if

- (i) $\mathcal H=\mathbb C^{3\times3}$,
- (ii) $(I,I)\in L$,
- (iii) the rows $(P_i,Q_i,H_i)$ span $L\oplus\mathcal H$.

In this case

$$
r=\dim L-1,\qquad\text{rank of the rows}=\dim L+9.\qquad(4)
$$

*Proof.* Let the list recover Ricci. If some $Z\ne0$ annihilated all $H_i$, the tensor with $A=C=0$ and this $Z$ would have zero readings and nonzero Ricci tensor. This gives (i). If $(I,I)\notin L$, there is $(A,C)$ annihilating $L$ with $\mathrm{tr}(A)+\mathrm{tr}(C)\ne0$. Since $(I,-I)$ also annihilates $L$, we may add a multiple of it and get $\mathrm{tr}(A)=\mathrm{tr}(C)\ne0$. With $Z=0$ this is a curvature tensor with zero readings and nonzero Ricci tensor. This gives (ii). The number $r$ is the dimension of the image of $L$ in the dual of $W=\lbrace(A,C):\mathrm{tr}(A)=\mathrm{tr}(C)=0\rbrace$. The kernel of $L\to W^\ast$ is $L\cap(\mathbb C(I,0)+\mathbb C(0,I))=\mathbb C(I,I)$, because traces agree on $L$. So $r=\dim L-1$. By (2), a row with equal traces acts as the zero functional on $\mathrm{Curv}$ only if it is zero. So the rows have the rank of the readings, which is $10+r=\dim L+9=\dim(L\oplus\mathcal H)$ by Theorem 1. This gives (iii).

Conversely, let (i) to (iii) hold and let all readings of $R$ vanish. Then the functional (2) vanishes on $L\oplus\mathcal H$. So $Z=0$ by (i) and $\mathrm{tr}(A)+\mathrm{tr}(C)=0$ by (ii). As $\mathrm{tr}(A)=\mathrm{tr}(C)$, both are zero, and $\mathrm{Ric}(R)=0$. ∎

By (i) the $x_i$ span $\Lambda^+$ and the $y_i$ span $\Lambda^-$. So $\dim L_\pm\ge3$. The three conditions depend only on the span of the rows. So rows that form a basis of this span belong to a recovering sublist with the same $r$.

## 6. Theorem 2

**Lemma 2.** Let $M\ne0$ be a symmetric $3\times3$ matrix whose entries are forms of one degree $k$ in several variables over $\mathbb C$, with all $2\times2$ minors zero. Then $M=\kappa ff^T$ with a form $\kappa$ and a vector $f$ of forms of one degree that have no common factor. In particular $\deg\kappa+2\deg f=k$.

*Proof.* Divide a nonzero column by the greatest common divisor of its entries to get $f$. Over the field of fractions every column is a multiple $\rho_jf$. A denominator of $\rho_j$ in lowest terms would divide all entries of $f$, so $\rho_j$ is a polynomial, and $M=f\rho^T$. By symmetry $f\rho^T=\rho f^T$, so $\rho=\kappa f$, and $\kappa$ is a polynomial for the same reason. All factors of forms are forms. ∎

**Lemma 3.** Let $q:\mathbb C^2\to\mathbb C^3$ be a vector of forms of degree $e\in\lbrace1,2\rbrace$ and $\varphi$ a linear map from $\mathrm{span}\lbrace q(p)q(p)^T\rbrace$ to $\mathrm{Sym}^2\mathbb C^3$. Let $p_i\in\mathbb C^2$ be points with $\varphi(q(p_i)q(p_i)^T)=c_iy_iy_i^T\ne0$. Then the matrices $q(p_i)y_i^T$ span at most $4e$ dimensions.

*Proof.* Up to a factor, $q(p_i)y_i^T$ is determined by the projective point $[p_i]$. If there are at most $4e$ different $[p_i]$, the claim is clear. Otherwise put $M(p)=\varphi(q(p)q(p)^T)$, which has degree $2e$. Its $2\times2$ minors are binary forms of degree $4e$ with more than $4e$ zeros, so they vanish. By Lemma 2, $M=\kappa ff^T$ with $\deg f\le e$. Since $M(p_i)\ne0$, $y_i$ is a multiple of $f(p_i)$. So $q(p_i)y_i^T$ is a multiple of a value of $qf^T$. The entries of $qf^T$ are binary forms of degree at most $2e$, so its values span at most $2e+1\le4e$ dimensions. ∎

**Proposition 4.** Let a list of pairs $(x_i,y_i)$ satisfy (1) and $\mathcal H=\mathbb C^{3\times3}$. Then $\dim L\ge5$. If $\dim L=5$, there are linearly independent $u_1,u_2,u_3\in\Lambda^+$ and linearly independent $v_1,v_2,v_3\in\Lambda^-$ with $u_a\cdot u_a=v_b\cdot v_b=1$ such that every pair of the list is $(\pm u_a,\pm v_b)$ for some $(a,b)$, and all nine cells $(a,b)$ occur.

*Proof.* Assume $\dim L\le5$.

*Case $\dim L_+=3$.* Choose independent $u_1,u_2,u_3$ among the $x_i$. Then $L_+=\mathrm{span}\lbrace u_au_a^T\rbrace$. In the basis $u_a$ the elements of $L_+$ are diagonal, and those of rank one are multiples of some $u_au_a^T$. So every $x_i$ is $\pm u_a$ for some $a$. Let $Y_a$ be the set of all $y$ that occur with $u_a$. Since $\mathcal H=\bigoplus_au_a\otimes\mathbb C^3$, each $Y_a$ spans $\mathbb C^3$. Let $K=\lbrace T:(0,T)\in L\rbrace$, so $\dim K=\dim L-3\le2$. Take independent $y_1,y_2,y_3\in Y_a$ and $Q_j=y_jy_j^T$. Then $Q_1-Q_2$ and $Q_2-Q_3$ are independent elements of $K$. Hence $\dim K=2$, $\dim L=5$ and $K=\lbrace\sum c_jQ_j:\sum c_j=0\rbrace$. For $y\in Y_a$ we have $yy^T\in Q_1+K\subset\mathrm{span}(Q_1,Q_2,Q_3)$, so $y=\pm y_j$ for some $j$, again by the argument with diagonal matrices. Thus $Y_a$ consists of exactly three vectors up to sign. They are determined by $K$. Indeed a nonzero $\sum c_jQ_j\in K$ is singular only if exactly one $c_j$ is zero. So the singular elements of $K$ are the multiples of $Q_1-Q_2$, $Q_2-Q_3$ and $Q_1-Q_3$. Their images are the planes $\langle y_i,y_j\rangle$, which meet in pairs in the lines $\mathbb Cy_j$. As $K$ does not depend on $a$, the three lines are the same for $a=1,2,3$. This is the claimed form.

*Case $\dim L_+=4$.* Then $\dim K\le1$. For a fixed $x$ up to sign, the matrices $yy^T$ that occur with $x$ lie on an affine line. If $y_1y_1^T\ne y_2y_2^T$ are two of them, then $y_1,y_2$ are independent because $y_j\cdot y_j=1$, and $(1-t)y_1y_1^T+ty_2y_2^T$ has rank two for $t\ne0,1$. So each $x$ occurs with at most two $y$ up to sign. The $x_i$ lie in the common zero set of two independent quadratic forms $F_1,F_2$ that span the annihilator of $L_+$. If $F_1,F_2$ are coprime, there are at most four projective points $[x_i]$, so $\dim\mathcal H\le8$, a contradiction. Otherwise $F_j=\lambda\mu_j$ with linear forms and $\mu_1,\mu_2$ independent. So all $x_i$ lie in the plane $U=\lbrace\lambda=0\rbrace$ or on the line $\mathbb Cp=\lbrace\mu_1=\mu_2=0\rbrace$. The image of $\mathcal H$ in $(\mathbb C^3/U)\otimes\mathbb C^3$ has dimension 3, but it is spanned by at most two elements $p\otimes y$, a contradiction.

*Case $\dim L_+\ge5$.* Then $\dim L=\dim L_+=5$, and $L$ is the graph of a linear map $\varphi:L_+\to\mathrm{Sym}^2\Lambda^-$ with $\varphi(P_i)=Q_i$. The $x_i$ lie on the conic $F=0$, where $F$ spans the annihilator of $L_+$. If $F$ is nondegenerate, the conic has a parametrisation $q$ of degree 2 with $q(p)q(p)^T\in L_+$, and Lemma 3 gives $\dim\mathcal H\le8$. If $F$ is degenerate, its zero set is a union of at most two planes. For $x$ in one of them $xx^T\in L_+$, and Lemma 3 with $e=1$ gives at most $4+4=8$ dimensions. Both contradict $\dim\mathcal H=9$. ∎

*Proof of Theorem 2.* By Lemma 1 and Proposition 4, $r=\dim L-1\ge4$. Let $r=4$. Then $\dim L=5$, the list lies in a grid $(\pm u_a,\pm v_b)$, and $(I,I)\in L$. So $I=\sum_a\alpha_au_au_a^T$. With the matrix $X=(u_1,u_2,u_3)$ this reads $X\mathrm{diag}(\alpha)X^T=I$. So $X^TX=\mathrm{diag}(\alpha)^{-1}$, and the $u_a$ are orthogonal. Since $u_a\cdot u_a=1$, they are orthonormal. The same holds for the $v_b$.

It remains to exclude indefinite $g$. In Lorentzian signature (3) shows that $x$ determines $y$ up to sign. So at most three cells could occur, not nine. In signature $(2,2)$ a real plane has a real bivector $cx+cy$ with $cx\in\Lambda^+_{\mathbb R}$, $cy\in\Lambda^-_{\mathbb R}$ and $g(cx,cx)=g(cy,cy)=c^2$, a real number different from 0. So for every cell $(a,b)$ that occurs, the real multiples of $u_a$ and the real multiples of $v_b$ have squares of the same sign. All nine cells occur, so real multiples of $u_1,u_2,u_3$ form an orthogonal basis of $\Lambda^+_{\mathbb R}$ with three squares of one sign. This contradicts signature $(1,2)$. For definite $g$ the same argument gives $c^2>0$, so the $u_a$ and $v_b$ are real. ∎

## 7. Theorem 3: Euclidean signature

By Theorems 1 and 2 every recovering list has at least 14 planes, and a recovering list of 14 planes has $r=4$ and lies in a grid as in Theorem 2. It remains to decide which sublists of a grid recover Ricci. Let $\mathcal D$ be the set of cells for which both planes are in the list, regarded as a graph on the six vertices $u_1,u_2,u_3,v_1,v_2,v_3$.

*Claim. A sublist of a grid recovers Ricci if and only if it meets all nine cells and $\mathcal D$ is connected on all six vertices.*

Put $\alpha_a=A(u_a,u_a)$, $\gamma_b=C(v_b,v_b)$ and $Z_{ab}=Z(u_a,v_b)$. The readings of $\Pi_{ab}^\pm$ are $\frac12(\alpha_a+\gamma_b)\pm Z_{ab}$, and $\sum_a\alpha_a=\mathrm{tr}(A)=\mathrm{tr}(C)=\sum_b\gamma_b$.

Let all cells occur, let $\mathcal D$ be connected and let all readings vanish. On $\mathcal D$ we get $\alpha_a+\gamma_b=0$. As $\mathcal D$ is connected, $\alpha_a=c$ and $\gamma_b=-c$ for all $a,b$. The trace condition gives $3c=-3c$, so $c=0$. Then $Z_{ab}=0$ in every cell and $\mathrm{tr}(A)=0$, so $\mathrm{Ric}=0$.

Conversely, all nine cells are necessary because of Lemma 1(i). Suppose that $\mathcal D$ is not connected. The solutions of $\alpha_a+\gamma_b=0$ on $\mathcal D$ form a space of dimension at least 2, one parameter for each component. So there is a nonzero solution with $\sum\alpha_a=\sum\gamma_b$. It does not satisfy $\alpha_a+\gamma_b=0$ in all nine cells, since this would give $\alpha_a=c=-\gamma_b$ and $c=0$ as before. For a cell outside $\mathcal D$ choose $Z_{ab}=\mp\frac12(\alpha_a+\gamma_b)$ so that its single reading vanishes, and put $Z_{ab}=0$ on $\mathcal D$. Then all readings vanish and $Z\ne0$. So Ricci is not recovered. This proves the claim.

A recovering list of 14 planes has 14 different planes, because its rank is 14. If it meets all nine cells, $\mathcal D$ has exactly five edges. A graph with five edges on six vertices is connected if and only if it is a tree. This proves the characterisation. $K_{3,3}$ has $3^2\cdot3^2=81$ spanning trees, and each of the other four cells has two choices of sign, so there are $81\cdot16=1296$ lists for a grid.

The map $SO(4)\to SO(\Lambda^+_{\mathbb R})\times SO(\Lambda^-_{\mathbb R})$ is onto, and changing signs of basis vectors does not change the set of 18 planes. So the grid is unique up to rotation. For the bases $u_a,v_a$ of Section 4 the planes of the cells $(a,a)$ are the coordinate planes. For $(a,b,c)$ cyclic,

$$
\sqrt2(u_a\pm v_b)=(e_0\mp e_c)\wedge(e_a\pm e_b),\qquad\sqrt2(u_b\pm v_a)=(e_0\pm e_c)\wedge(e_b\pm e_a),
$$

which gives the twelve other planes. ∎

## 8. Theorem 4: 15 planes in Lorentzian signature

*Lower bound.* By Theorem 2, $r\ge5$ for indefinite $g$. Theorem 1 gives at least 15 planes.

*The list.* Use real bivectors $(p,q)$ as in Section 4, now with $g(e_0,e_0)=-1$, and the matrices $U,B,V$ formed with the real basis. Then $\mathrm{tr}(B)=0$ and $R((p,q),(p,q))=p^TUp+2p^TBq+q^TVq$. Contraction gives $\mathrm{Ric}_{00}=\mathrm{tr}(U)$ and $\mathrm{Ric}_{ac}=-U_{ac}-V_{ac}+\mathrm{tr}(V)\delta_{ac}$, and the $\mathrm{Ric}_{0a}$ are the entries of $B-B^T$ up to sign. As in Section 4,

$$
\mathrm{Ric}=0\iff U+V=0,\quad B=B^T,\quad\mathrm{tr}(U)=0.\qquad(5)
$$

Put $z=p+iq$. Let $b=(p,q)$ and let $b^\ast=(-q,p)$ be the bivector of the complement. Define

$$
\mathsf f(z)=\tfrac12\bigl(R(b,b)-R(b^\ast,b^\ast)\bigr)=\tfrac12p^T(U-V)p-\tfrac12q^T(U-V)q+p^T(B+B^T)q,
$$

$$
\mathsf h(z)=\tfrac12\bigl(R(b,b)+R(b^\ast,b^\ast)\bigr)=\tfrac12p^T(U+V)p+\tfrac12q^T(U+V)q+p^T(B-B^T)q.
$$

Since $zz^T=pp^T-qq^T+i(pq^T+qp^T)$ and $z\bar z^T=pp^T+qq^T+i(qp^T-pq^T)$, $\mathsf f$ is a real-linear function of $zz^T$, and $\mathsf h$ is a real-linear function of the Hermitian matrix $z\bar z^T$. The function $\mathsf h$ vanishes on all Hermitian matrices if and only if $U+V=0$ and $B=B^T$.

The ten timelike planes of the theorem have $z$ equal to

$$
O_{st}=(1,s,t),\qquad B_k^s:\quad z_a=2+i,\quad z_b=s(2-i),\quad z_c=0,
$$

where $k=1,2,3$ stands for $(a,b,c)=(1,2,3),(2,3,1),(3,1,2)$. Indeed $(2e_0-se_c)\wedge(e_a+se_b)=2e_0\wedge e_a+2se_0\wedge e_b+f_a-sf_b$. They are timelike because $\lvert p\rvert>\lvert q\rvert$. The complement of $B_k^s$ is $\mathrm{span}(e_0-2se_c,e_a-se_b)$, and the complement of $O_{st}$ is the plane in $\langle e_1,e_2,e_3\rangle$ orthogonal to $e_1+se_2+te_3$. So the five spacelike planes of the theorem are the complements for

$$
T=\lbrace O_{++},O_{+-},O_{-+},B_1^+,B_2^+\rbrace.
$$

Let $\tau=(2+i)^2=3+4i$, and let $E_k$ be the symmetric matrix with entries 1 in the places $(a,b)$ and $(b,a)$ and 0 elsewhere. Put $\sigma_1=s$, $\sigma_2=st$, $\sigma_3=t$. For $zz^T$ one finds

$$
\sum O_{st}=4I,\qquad\sum_{k,s}B_k^s=2(\tau+\bar\tau)I=12I,\qquad B_k^+-B_k^-=10E_k,\qquad\sum_{s,t}\sigma_kO_{st}=4E_k.
$$

For $z\bar z^T$ the matrix of $B_k^s$ has diagonal entries 5, 5, 0 in the places $a,b,c$ and the entry $s\tau$ in the place $(a,b)$, so

$$
\sum O_{st}=4I,\qquad\sum_{k,s}B_k^s=20I.
$$

Therefore

$$
\sum\mathsf f(B)=3\sum\mathsf f(O),\qquad2\bigl(\mathsf f(B_k^+)-\mathsf f(B_k^-)\bigr)=5\sum_{s,t}\sigma_k\mathsf f(O_{st}),\qquad\sum\mathsf h(B)=5\sum\mathsf h(O).\qquad(6)
$$

Suppose that all 15 readings vanish. For a timelike plane of the list $\mathsf f+\mathsf h=R(b,b)=0$, so $\mathsf f=-\mathsf h$ at all ten $z$. For $z\in T$ also $\mathsf h-\mathsf f=R(b^\ast,b^\ast)=0$, so $\mathsf f(z)=\mathsf h(z)=0$. The first and the third equation of (6) give $\sum\mathsf f(B)=3\sum\mathsf f(O)$ and $\sum\mathsf f(B)=5\sum\mathsf f(O)$, so both sums are zero. From $\sum\mathsf f(O)=0$ we get $\mathsf f(O_{--})=0$. Now the middle equations give $\mathsf f(B_k^+)=\mathsf f(B_k^-)$ for each $k$. So $\mathsf f(B_1^-)=\mathsf f(B_2^-)=0$, and then $0=\sum\mathsf f(B)=2\mathsf f(B_3^+)$. Hence $\mathsf f$ and $\mathsf h$ vanish at all ten $z$.

The ten matrices $z\bar z^T$ span the Hermitian matrices. The sums $B_k^++B_k^-$ are $10\mathrm{diag}(1,1,0)$ and its cyclic images, which span the diagonal matrices. The matrix $4E_k$ and the matrix $B_k^+-B_k^-$, with entry $2\tau$ in the place $(a,b)$ and $\mathrm{Im}(\tau)\ne0$, span the Hermitian matrices supported on $(a,b),(b,a)$. Hence $\mathsf h=0$ identically, so $U+V=0$ and $B=B^T$. Finally $\sum\mathsf f(O)$ is the value of $\mathsf f$ on $4I$, which is $2\mathrm{tr}(U-V)$. So $\mathrm{tr}(U)=\mathrm{tr}(V)$, and with $U+V=0$ this gives $\mathrm{tr}(U)=0$. By (5), $\mathrm{Ric}=0$. The rank is $10+r\ge15$, so $r=5$ and the 15 readings are independent. ∎

## 9. Theorem 5: at least three pairs of complementary planes

### 9.1 Reduction

Let $g$ be Lorentzian and consider a recovering list with $r=5$. By Lemma 1 we may pass to 15 planes with linearly independent rows. The sublist still recovers Ricci with $r=5$, and its pairs of complementary planes are pairs of the original list. So $\dim L=6$ and $\mathcal H=\mathbb C^{3\times3}$. By (3) two planes with the same projective point $[x]\in\mathbb P(\Lambda^+)$ are a plane and its complement. Let $N$ be the number of different points $[x_i]$ and $t$ the number of pairs. Then

$$
N+t=15.\qquad(7)
$$

Up to sign $H_i$ depends only on $[x_i]$, so $N\ge9$ and $t\le6$. We show $t\ge3$. By (3), $L_-$ is the complex conjugate of $L_+$, so $\dim L_-=\dim L_+\in\lbrace3,4,5,6\rbrace$.

### 9.2 The cases $\dim L_+\le5$

*$\dim L_+=3$.* As in the proof of Proposition 4 there are only three points $[x_i]$, so $\dim\mathcal H\le3$, a contradiction.

*$\dim L_+=4$.* Again as in Proposition 4, there are at most four points $[x_i]$, or all $x_i$ lie in a plane $U$ or on a line $\mathbb Cp$. In the second case $\mathcal H\subset U\otimes\overline U+\mathbb Cp\bar p^T$ has dimension at most 5. Both contradict $\dim\mathcal H=9$.

*$\dim L_+=5$.* The $x_i$ lie on a conic $F=0$. If $F$ is degenerate, they lie in $U_1\cup U_2$ with planes $U_1,U_2$, and $\mathcal H\subset U_1\otimes\overline U_1+U_2\otimes\overline U_2$ has dimension at most 8, a contradiction. Let $F$ be nondegenerate, and let $q:\mathbb C^2\to\mathbb C^3$ be a parametrisation of the conic whose three components are a basis of the binary quadratic forms. Write $x_i=q(p_i)$ and $\bar x_i=q'(p_i')$ with $p_i'=\bar p_i$ and $q'(p')=\overline{q(\overline{p'})}$.

*Claim: $N\le10$, so $t\ge5$.* Let $\mathcal B$ be the space of pairs $(F_1,G_1)$ of quadratic forms with $F_1(x_i)+G_1(\bar x_i)=0$ for all $i$. It is the annihilator of $L$ and has dimension $12-6=6$. For $(F_1,G_1)\in\mathcal B$ put $f=F_1(q(p))$ and $h=G_1(q'(p'))$. These are binary quartic forms with

$$
f(p_i)+h(p_i')=0\qquad\text{for all }i.\qquad(8)
$$

Let $\mathcal B'$ be the space of the pairs $(f,h)$. The kernel of $\mathcal B\to\mathcal B'$ is $\mathbb CF\oplus\mathbb C\overline F$, so $\dim\mathcal B'=4$. If $(0,h)\in\mathcal B'$, then $h(p_i')=0$ for all $i$, so $G_1$ annihilates $L_-$, $G_1\in\mathbb C\overline F$ and $h=0$. Thus $(f,h)\mapsto f$ is injective, and likewise $(f,h)\mapsto h$.

Fix two indices $i\ne j$ with $[p_i]\ne[p_j]$. The pairs in $\mathcal B'$ with $f(p_i)=f(p_j)=0$ form a space of dimension at least 2, and by (8) they satisfy $h(p_i')=h(p_j')=0$. Take two independent such pairs $(f_1,h_1)$ and $(f_2,h_2)$. Let $\delta(p)$ be the product of the two linear forms that vanish at $p_i$ and at $p_j$, and $\delta'(p')$ the product for $p_i',p_j'$. Then $f_m=\delta\hat f_m$ and $h_m=\delta'\hat h_m$ with quadratic forms $\hat f_m,\hat h_m$. The forms $\hat f_1,\hat f_2$ are independent, and so are $\hat h_1,\hat h_2$. Hence

$$
\Phi(p,p')=\hat f_1(p)\hat h_2(p')-\hat f_2(p)\hat h_1(p')
$$

is a nonzero form of bidegree $(2,2)$. For a point $[p_k]$ different from $[p_i],[p_j]$ the numbers $\delta(p_k)$ and $\delta'(p_k')$ are nonzero, and (8) says $\delta(p_k)\hat f_m(p_k)=-\delta'(p_k')\hat h_m(p_k')$ for $m=1,2$. So $\Phi(p_k,p_k')=0$. Since the components of $q$ and of $q'$ are bases of the quadratic forms, $\Phi(p,p')=q(p)^TZq'(p')$ with a matrix $Z\ne0$. Therefore $\langle Z,H_k\rangle=0$ for all $k$ with $[x_k]\ne[x_i],[x_j]$.

If $N\ge11$, choose nine points whose matrices $H$ form a basis of $\mathbb C^{3\times3}$ and take $[x_i],[x_j]$ among the others. Then $Z\ne0$ annihilates a basis, a contradiction. This proves the claim.

### 9.3 The case $\dim L_+=6$: the matrix $M(x)$

From now on $\dim L_+=\dim L_-=6=\dim L$. So $L$ is the graph of a linear isomorphism $\varphi:\mathrm{Sym}^2\Lambda^+\to\mathrm{Sym}^2\Lambda^-$ with $\varphi(P_i)=Q_i$. For $x\in\mathbb C^3$ put

$$
M(x)=\varphi(xx^T).
$$

This is a symmetric matrix whose six entries are linearly independent quadratic forms. We have $M(x)\ne0$ for $x\ne0$ and $M(x_i)=y_iy_i^T$. Let $J$ be the span of the $2\times2$ minors of $M$, a space of quartic forms, and let $V(J)\subset\mathbb P^2$ be the set of its common zeros, that is, of the points where $M(x)$ has rank one. It contains all $[x_i]$.

**Lemma 5.** $\dim J\ge3$.

*Proof.* If $J=0$, Lemma 2 gives $M=\kappa ff^T$ with $\deg\kappa+2\deg f=2$. If $\deg f=0$, all entries of $M$ are multiples of $\kappa$, which contradicts their independence. So $f$ is linear and $\kappa$ constant, and $H_i$ is a multiple of $x_if(x_i)^T$. These matrices depend linearly on $x_ix_i^T$ and span at most six dimensions, a contradiction.

Now let $1\le\dim J\le2$ and write $\mathrm{adj}(M)=q_1S_1+q_2S_2$ with quartic forms $q_1,q_2$ and constant symmetric matrices. If $\det M\ne0$ as a polynomial, use $\mathrm{adj}(\mathrm{adj}(M))=\det(M)M$. The entries of the left side lie in the span of $q_1^2,q_1q_2,q_2^2$, and those of the right side span six dimensions, a contradiction. If $\det M=0$, then $\mathrm{adj}(M)$ has rank at most one everywhere. Let $\dim J=2$ and let $q_1,q_2$ be a basis of $J$. Then $S_1,S_2$ are independent, since otherwise the entries of $\mathrm{adj}(M)$ would span one dimension. The $2\times2$ minors of $q_1S_1+q_2S_2$ vanish. A nonzero binary quadratic form in $q_1,q_2$ is a product of two nonzero linear combinations of $q_1,q_2$, hence not zero. So all $sS_1+tS_2$ have rank at most one. But then $S_1=aa^T$ and $S_2=bb^T$ with independent $a,b$, and $S_1+S_2$ has rank two, a contradiction. Let $\dim J=1$. Then $\mathrm{adj}(M)=q_1aa^T$ with $a\ne0$, and $M\mathrm{adj}(M)=\det(M)I=0$ gives $M(x)a=0$ for all $x$. This is a linear relation among the entries of a row of $M$, a contradiction. ∎

### 9.4 Counting common zeros

We use one standard fact, due to Macaulay. *Let $g_1,\dots,g_k$ be forms of degrees $d_1,\dots,d_k\ge1$ in $k$ variables without a common zero in $\mathbb P^{k-1}$. Then they form a regular sequence. The quotient $\overline T$ of the polynomial ring by them has the Hilbert series $\prod_j(1+X+\dots+X^{d_j-1})$. Its component $\overline T_s$ of the top degree $s=\sum(d_j-1)$ has dimension 1, and multiplication $\overline T_i\times\overline T_{s-i}\to\overline T_s$ is a perfect pairing.*

Let $S$ be the polynomial ring in $k$ variables, $g_1,\dots,g_{k-1}$ forms of degrees $d_j$ with finitely many common zeros, $T=S/(g_1,\dots,g_{k-1})$, and $\lambda$ a linear form that is nonzero at all these zeros. By the fact, $\lambda$ is not a zero divisor on $T$, $\overline T=T/\lambda T$ is as described, and $\dim T_j=\prod d_i$ for large $j$. Let $\mathcal Z$ be a set of common zeros of the $g_j$, $I(\mathcal Z)$ its ideal and $\mathcal K=I(\mathcal Z)/(g_1,\dots,g_{k-1})\subset T$. If $\lambda\theta\in\mathcal K$ and $\theta$ is the class of a form $h$, then $\lambda h$ vanishes on $\mathcal Z$, so $h$ does, and $\theta\in\mathcal K$. So $\mathcal K\cap\lambda T=\lambda\mathcal K$, and $\mathfrak a=\mathcal K/\lambda\mathcal K$ is an ideal of $\overline T$. Since $\dim(S/I(\mathcal Z))_j=\lvert\mathcal Z\rvert$ for large $j$, the sum over all degrees telescopes:

$$
\sum_j\dim\mathfrak a_j=\prod_jd_j-\lvert\mathcal Z\rvert.\qquad(9)
$$

**Lemma 6.** Let $\mathcal W$ be a space of ternary forms of degree $m\ge1$ without a common factor, $\dim\mathcal W\ge3$. The number $N$ of its common zeros in $\mathbb P^2$ is 0 for $m=1$ and at most $m^2-m+1$ for $m\ge2$. For $m=2,3$ the bounds are 3 and 7.

*Proof.* The case $m=1$ is clear. Let $m\ge2$ and $0\ne g_1\in\mathcal W$. For each irreducible factor of $g_1$ its multiples in $\mathcal W$ form a proper subspace. So some $g_2\in\mathcal W$ is coprime to $g_1$. Then $g_1,g_2$ have finitely many common zeros, and $s=2m-2$. Let $\mathcal Z$ be the set of common zeros of $\mathcal W$. A third independent element of $\mathcal W$ is nonzero in $\mathcal K_m$. Let $e\le m$ be the least degree with $\mathcal K_e\ne0$. Then $\mathfrak a_e=\mathcal K_e\ne0$. Take $0\ne\kappa\in\mathfrak a_e$. By the perfect pairing some element of $\overline T_{s-e}$ has a nonzero product with $\kappa$. So $\kappa$ has nonzero multiples in every degree from $e$ to $s$. By (9), $m^2-N\ge s-e+1\ge m-1$. ∎

### 9.5 $V(J)$ finite: $N\le10$ and $t\ge5$

Let $\mathcal Q$ be the space of the quadratic forms $x^TAx+y^TCy$ on $\Lambda^+\oplus\Lambda^-=\mathbb C^6$ with $(A,C)$ in the annihilator $L^\perp$ of $L$. Its dimension is $12-6=6$. A point $(x,y)\ne0$ is a common zero of $\mathcal Q$ if and only if $(xx^T,yy^T)\in L$, that is, $yy^T=M(x)$. Then $x\ne0$, $[x]\in V(J)$, and $y$ is determined up to sign. So $\mathcal Q$ has finitely many common zeros in $\mathbb P^5$. Among them are the $2N$ different points

$$
\mathcal Z=\lbrace[x_i:y_i],[x_i:-y_i]\rbrace.
$$

*The forms of degree 1 and 2 that vanish on $\mathcal Z$.* A linear form $a\cdot x+c\cdot y$ that vanishes on $\mathcal Z$ satisfies $a\cdot x_i=c\cdot y_i=0$ for all $i$, so it is zero. A quadratic form $x^TAx+2x^TZy+y^TCy$ that vanishes on $\mathcal Z$ satisfies $x_i^TAx_i+y_i^TCy_i=0$ and $x_i^TZy_i=0$ for all $i$. So $(A,C)\in L^\perp$, and $Z$ annihilates $\mathcal H=\mathbb C^{3\times3}$, so $Z=0$. Hence $I(\mathcal Z)_1=0$ and $I(\mathcal Z)_2=\mathcal Q$.

*Choice of five forms.* Since $\mathcal Q$ has finitely many common zeros, we can choose $q_1,\dots,q_5\in\mathcal Q$ one after the other such that $q_{j+1}$ vanishes identically on no component of positive dimension of $\lbrace q_1=\dots=q_j=0\rbrace$. Then $q_1,\dots,q_5$ have finitely many common zeros. Let $q_6$ complete them to a basis of $\mathcal Q$. Use Section 9.4 with $k=6$ and this set $\mathcal Z$. Here $\overline T$ has dimensions $1,5,10,10,5,1$ in the degrees $0,\dots,5$, and (9) reads $\sum_j\dim\mathfrak a_j=32-2N$.

*The ideal generated by $q_6$.* Let $\kappa\in\mathfrak a_2$ be the image of $q_6$. It is nonzero, because $\mathcal K_1=0$ and $q_6\notin\mathrm{span}(q_1,\dots,q_5)$. Let $\beta=\dim(\overline T_1\kappa)$. By the perfect pairing, multiplication by $\kappa$ from $\overline T_2$ to $\overline T_4$ is the transpose of multiplication by $\kappa$ from $\overline T_1$ to $\overline T_3$, so $\dim(\overline T_2\kappa)=\beta$, and $\overline T_3\kappa=\overline T_5$. So $\sum_j\dim\mathfrak a_j\ge1+\beta+\beta+1$.

*Claim: $\beta=5$.* Otherwise there is a linear form $\ell\notin\mathbb C\lambda$ with $\ell q_6=\sum_{m\le5}\ell_mq_m+\lambda R$, where the $\ell_m$ are linear forms and $R$ is a quadratic form. All terms except $\lambda R$ vanish on $\mathcal Z$, and $\lambda$ is nonzero there. So $R\in I(\mathcal Z)_2=\mathcal Q$. Inserting $R=\sum_mr_mq_m$ gives a relation $\sum_{m\le6}\ell'_mq_m=0$ with linear forms $\ell_m'$ and $\ell_6'=\ell-r_6\lambda\ne0$. Write $q_m=F_m(x)+G_m(y)$ and $\ell'_m=a_m(x)+c_m(y)$. Since $\varphi$ is an isomorphism, both projections of $L^\perp$ to $\mathrm{Sym}^2$ are bijective. So $F_1,\dots,F_6$ is a basis of the quadratic forms in $x$, and $G_1,\dots,G_6$ is one of those in $y$. The part of the relation of degree 1 in $x$ and 2 in $y$ is $\sum_ma_m(x)G_m(y)=0$, so all $a_m=0$. In the same way all $c_m=0$, a contradiction.

So $32-2N\ge12$, that is $N\le10$, and $t\ge5$ by (7).

### 9.6 $V(J)$ contains a curve but no line: impossible

Let $D$ be the greatest common divisor of $J$ and $d=\deg D$, so $J=DJ'$. By Lemma 5 $\dim J'\ge3$, so the forms in $J'$ have degree $4-d\ge1$ and $d\le3$. They have no common factor, so $V(J)$ is the union of $\lbrace D=0\rbrace$ and a finite set. If $V(J)$ is infinite and contains no line, $D$ is an irreducible conic or an irreducible cubic.

*Conic.* Parametrise it by $q$ of degree 2 as in Section 9.2. The matrix $M(q(p))$ has degree 4 in $p$ and rank one for all $p\ne0$. By Lemma 2 it equals $\kappa ff^T$. Since $\kappa$ has no zero, it is constant, and $\deg f=2$. The matrices $H_i$ with $x_i=q(p_i)$ are multiples of values of $qf^T$ and span at most 5 dimensions. The other points $[x_i]$ are common zeros of $J'$, a space of quadratic forms, so there are at most 3 of them by Lemma 6. Hence $\dim\mathcal H\le8$, a contradiction.

*Cubic.* Now $J'$ consists of all linear forms, so $D(x_i)=0$ for all $i$, and the next lemma gives a contradiction.

**Lemma 7.** If all points of an irreducible cubic $D=0$ lie in $V(J)$, then the matrices $H_i$ with $D(x_i)=0$ span at most 8 dimensions.

*Proof.* For $x\ne0$ with $D(x)=0$ we have $M(x)=y(x)y(x)^T$ with $y(x)\ne0$, unique up to sign. Choose $c\in\mathbb C^3$ such that $c^TM(x)c=(y(x)\cdot c)^2$ does not vanish identically on $\lbrace D=0\rbrace$. The quadratic form $c^TM(x)c$ and $D$ have a common zero $x_0$ in $\mathbb P^2$. There $y(x_0)\cdot c=0$, so $M(x_0)c=0$. Let $S_3$ be the space of ternary cubic forms, of dimension 10, and consider the linear map

$$
\Psi:\mathbb C^{3\times3}\to S_3/\mathbb CD,\qquad Z\mapsto x^TZM(x)c.
$$

All elements of its image vanish at $x_0$. Evaluation at $x_0$ is a well-defined nonzero linear form on $S_3/\mathbb CD$. So the image has dimension at most 8. Let $Z\in\ker\Psi$. On $\lbrace D=0\rbrace$ we have $0=x^TZM(x)c=(x^TZy(x))(y(x)\cdot c)$. The second factor is nonzero on a dense subset. There the quartic form $x^TZM(x)Z^Tx=(x^TZy(x))^2$ vanishes, so it vanishes on all of $\lbrace D=0\rbrace$. Hence $\langle Z,H_i\rangle=0$ for all $i$ with $D(x_i)=0$. So these $H_i$ span at most $9-\dim\ker\Psi=\dim\mathrm{im}(\Psi)\le8$ dimensions. ∎

### 9.7 $V(J)$ contains a line: $t\ge3$

Let $V(J)$ contain the line of a plane $U\subset\mathbb C^3$. For $u\in U$ the matrix $\varphi(uu^T)$ has rank one if $u\ne0$. By Lemma 2 it is $\kappa f(u)f(u)^T$. Since it has no zero, $\kappa$ is constant and $f$ is linear, and we may take $\kappa=1$. If $f(u)=0$, then $\varphi(uu^T)=0$ and $u=0$. So $f$ is an isomorphism of $U$ onto a plane $U'$, and $\varphi(\mathrm{Sym}^2U)=\mathrm{Sym}^2U'$.

Let $n(x)=n\cdot x$ and $n'(y)=n'\cdot y$ be linear forms with the kernels $U$ and $U'$. The map $S\mapsto Sn$ from symmetric matrices to $\mathbb C^3$ is onto and has the kernel $\mathrm{Sym}^2U$. The map $S\mapsto\varphi(S)n'$ is onto and has the kernel $\varphi^{-1}(\mathrm{Sym}^2U')=\mathrm{Sym}^2U$. So there is an invertible matrix $A$ with $\varphi(S)n'=A(Sn)$ for all $S$. For $S=xx^T$ this says

$$
M(x)n'=n(x)Ax.\qquad(10)
$$

For $x_i\notin U$ it gives $y_i(y_i\cdot n')=n(x_i)Ax_i\ne0$, so $y_i$ is a multiple of $Ax_i$. Put $a(x)=n'\cdot Ax$.

*Case $a=0$ on $U$.* Then $A$ maps $U$ onto $U'$, and $g=A^{-1}f$ is a linear map of $U$ to itself. For $x_i\in U$ the matrix $H_i$ is a multiple of $x_if(x_i)^T=x_i(gx_i)^TA^T$. So it lies in $\mathcal H_1=\lbrace(1\otimes g)(S)A^T:S\in\mathrm{Sym}^2U\rbrace$, of dimension 3. For $x_i\notin U$ it is a multiple of $x_i(Ax_i)^T$ and lies in $\mathcal H_2=\lbrace SA^T:S\in\mathrm{Sym}^2\mathbb C^3\rbrace$, of dimension 6. The elements $(1\otimes g)(S)$ lie in $U\otimes U$, and being symmetric is one linear condition there, because $\dim\Lambda^2U=1$. So $\dim(\mathcal H_1\cap\mathcal H_2)\ge2$ and $\dim\mathcal H\le3+6-2=7$, a contradiction.

*Case $a\ne0$ on $U$.* Then $a$ has exactly one zero $[p_0]$ on the line of $U$. Put

$$
E(x)=a(x)M(x)-n(x)Ax(Ax)^T.
$$

By (10), $E(x)n'=a(x)n(x)Ax-n(x)a(x)Ax=0$. So $E(x)\in\mathrm{Sym}^2U'$, and $E$ consists of three cubic forms. On $U$ it equals $a(u)f(u)f(u)^T$. The three components of $ff^T$ are a basis of the quadratic forms on $U$, so the three cubic forms are independent. They vanish at $p_0$. They also vanish at every $x_i\notin U$. Indeed $y_i=cAx_i$ with a number $c$, and (10) gives $c^2a(x_i)=n(x_i)$, so $E(x_i)=(c^2a(x_i)-n(x_i))Ax_i(Ax_i)^T=0$.

Suppose first that the three cubic forms have a common factor. Let $G$ be their greatest common divisor. On $U$ it divides $a$ times all quadratic forms and is not zero, so it divides $a$ there. So $G$ is linear, and it is not a multiple of $n$. The three quadratic forms $E/G$ have no common factor and at most three common zeros by Lemma 6. Let $U_2=\lbrace G=0\rbrace$. At a point $x\in U_2\setminus U$ we have $E(x)=0$, so $a(x)M(x)=n(x)Ax(Ax)^T\ne0$, and $M(x)$ has rank one. So the line of $U_2$ also lies in $V(J)$, and there is a linear map $f_2$ on $U_2$ with $\varphi(uu^T)=f_2(u)f_2(u)^T$. The matrices $H_i$ with $x_i\in U$ lie in the image of $\mathrm{Sym}^2U$ under $uu^T\mapsto uf(u)^T$, those with $x_i\in U_2$ in the image of $\mathrm{Sym}^2U_2$ under $uu^T\mapsto uf_2(u)^T$. Both images have dimension at most 3. If $u_0\ne0$ spans $U\cap U_2$, then $f_2(u_0)=\pm f(u_0)$, so both contain $u_0f(u_0)^T\ne0$. Every other $[x_i]$ is one of the at most three common zeros of $E/G$. Hence $\dim\mathcal H\le3+3-1+3=8$, a contradiction.

So the three cubic forms have no common factor. By Lemma 6 they have at most 7 common zeros. One of them is $p_0\in U$, so at most 6 points $[x_i]$ lie outside $U$. The rows $(P_i,Q_i,H_i)$ with $x_i\in U$ depend linearly on two elements of three-dimensional spaces: $P_i\in\mathrm{Sym}^2U$ determines $Q_i=\varphi(P_i)$, and $H_i$ lies in the image of $\mathrm{Sym}^2U$ under $uu^T\mapsto uf(u)^T$. So these rows span at most 6 dimensions. The 15 rows are independent, so at least 9 of them have $x_i\notin U$. They belong to at most 6 points, and a point carries at most two rows. So at least three points carry two rows, and $t\ge3$.

This completes the proof that $t\ge3$ in all cases. The second sentence of Theorem 5(a) follows with Theorems 1 and 4.

## 10. Theorem 5: lists with three to six pairs

By Theorems 1 and 4 a recovering list of 15 planes has $r=5$ and independent rows. So Section 9 applies to it directly and gives $3\le t\le6$. Each pair contains a timelike and a spacelike plane, so there are at least 3 of each type and the number of timelike planes lies between 3 and 12. It remains to construct lists.

**The points.** Let $\alpha,\beta$ be nonzero real numbers, $\gamma=\alpha+i\beta$ and

$$
S=\begin{pmatrix}\alpha&\beta&0\cr\beta&i\beta&0\cr0&0&-\bar\gamma\end{pmatrix},\qquad\det S=-i\beta(\alpha^2+\beta^2)\ne0 .
$$

Choose a complex matrix $G$ with $S=G^TG$ and write $S(w)=w^TSw$. For $w\in\mathbb C^3$ with $S(w)\ne0$ put $x=Gw/\sqrt{S(w)}$. Then $x\cdot x=1$, so $x=p+iq$ gives the timelike plane of the bivector $(p,q)$ and its spacelike complement $(-q,p)$. We use two families of $w$.

- The six points $(1,0,0)$, $(0,1,0)$, $(1,1,1)$, $(1,1,-1)$, $(1,-1,1)$, $(1,-1,-1)$. In this order $S(w)$ is $\alpha$, $i\beta$, $2\beta(1+i)$, $2\beta(1+i)$, $2\beta(i-1)$, $2\beta(i-1)$. The first and the second, the third and the fourth, the fifth and the sixth are the pairs of opposite vertices of a complete quadrilateral.
- The *circle points* $u_z=(1,i,z)$ with $\lvert z\rvert=1$ and $\mathrm{Im}(\gamma\bar z)\ne0$. Here $S(u_z)=\gamma-\bar\gamma z^2=2iz\mathrm{Im}(\gamma\bar z)$.

**The map $\varphi$.** Write $s_{jk}=e_je_k^T+e_ke_j^T$ and $E_{jj}=e_je_j^T$. Let $\varphi$ be the linear map of the symmetric matrices with

$$
E_{11}\mapsto E_{11},\quad E_{22}\mapsto-E_{22},\quad E_{33}\mapsto is_{12}-E_{11}+E_{22},\quad s_{12}\mapsto iI,\quad s_{13}\mapsto is_{23},\quad s_{23}\mapsto is_{13}.
$$

It is an isomorphism. In the coordinates $w$ it plays the role that $\varphi$ has in Section 9. For all points $w$ of the two families and for $S^{-1}$ we have

$$
\varphi\Bigl(\frac{ww^T}{S(w)}\Bigr)=\frac{\bar w\bar w^T}{\overline{S(w)}},\qquad\varphi(S^{-1})=\overline S^{-1}.\qquad(11)
$$

Proof of (11). For $w=(1,0,0)$ and $(0,1,0)$ this is clear. For $w=(1,\eta,\eta')$ with $\eta,\eta'=\pm1$ we have $ww^T=I+\eta s_{12}+\eta's_{13}+\eta\eta's_{23}$ and $\varphi(I)=is_{12}$, so $\varphi(ww^T)=i\eta ww^T$. This agrees with $S(w)/\overline{S(w)}=i\eta$. For $u=u_z$,

$$
uu^T=E_{11}-E_{22}+z^2E_{33}+is_{12}+zs_{13}+izs_{23},
$$

and $\varphi(uu^T)=-E_{33}+z^2(is_{12}-E_{11}+E_{22})+izs_{23}-zs_{13}=-z^2\bar u\bar u^T$. This agrees with $S(u)/\overline{S(u)}=-z/\bar z=-z^2$. Finally

$$
S^{-1}=\frac1\gamma E_{11}+\frac{\alpha}{i\beta\gamma}E_{22}-\frac1{i\gamma}s_{12}-\frac1{\bar\gamma}E_{33},
$$

and $\varphi(S^{-1})=\frac1\gamma E_{11}-\frac{\alpha}{i\beta\gamma}E_{22}-\frac1\gamma I-\frac1{\bar\gamma}(is_{12}-E_{11}+E_{22})$. The coefficient of $E_{11}$ is $\frac1{\bar\gamma}$, that of $E_{33}$ is $-\frac1\gamma$, that of $s_{12}$ is $-\frac i{\bar\gamma}$, and that of $E_{22}$ is $-\frac{\alpha+i\beta}{i\beta\gamma}-\frac1{\bar\gamma}=-\frac{\bar\gamma+i\beta}{i\beta\bar\gamma}=-\frac{\alpha}{i\beta\bar\gamma}$. These are the complex conjugates of the coefficients of $S^{-1}$. ∎

**The rows.** By (3) and (11) the planes of $w$ have the rows

$$
P=GXG^T,\quad Q=\overline G\varphi(X)\overline G^T,\quad H=\varepsilon\frac{Gw\bar w^T\overline G^T}{\lvert S(w)\rvert},\qquad X=\frac{ww^T}{S(w)}.
$$

So all $(P,Q)$ lie in the space $\Gamma=\lbrace(GXG^T,\overline G\varphi(X)\overline G^T):X\in\mathrm{Sym}^2\mathbb C^3\rbrace$ of dimension 6. It contains $(I,I)$, because $GS^{-1}G^T=I$. We drop $G$ and $\overline G$ and write rows as $(X,\varphi(X),H)$ with $H=\varepsilon w\bar w^T/\lvert S(w)\rvert$. By Lemma 1 a list of these planes recovers Ricci if its rows span the 15-dimensional space $\lbrace(X,\varphi(X),H)\rbrace$ with arbitrary $X$ and $H$.

*Circle points.* The $u_z$ lie in the plane $U=\lbrace w_1+iw_2=0\rbrace$. Let $f$ be the linear map on $U$ with $f(w_1,iw_1,w_3)=i(w_3,-iw_3,w_1)$. Then $f(u_z)=iz\bar u_z$, and the proof of (11) gives $\varphi(uu^T)=f(u)f(u)^T$ for $u=u_z$. Both sides are quadratic in $u$, and the points $u_z$ give infinitely many lines in $U$. So $\varphi(uu^T)=f(u)f(u)^T$ for all $u\in U$. Let $\Lambda$ be the injective linear map on $\mathrm{Sym}^2U$ with $\Lambda(uu^T)=uf(u)^T$. Then $\Lambda(u_zu_z^T/S(u_z))=u_z\bar u_z^T/(2\mathrm{Im}(\gamma\bar z))$. So a plane at $u_z$ has the row

$$
(X,\varphi(X),\eta\Lambda(X)),\qquad\eta=\varepsilon\cdot\mathrm{sign}(\mathrm{Im}(\gamma\bar z)),\quad X\in\mathrm{Sym}^2U.\qquad(12)
$$

*The six points.* A pair of complementary planes at $w$ gives the rows $(X_w,\varphi(X_w),0)$ and $(0,0,H_w)$. Let $n=(1,i,0)$, so $n\cdot w=w_1+iw_2$. This number is nonzero at the six points, and the map $S\mapsto Sn$ sends $ww^T$ to $(n\cdot w)w$ and has the kernel $\mathrm{Sym}^2U$. The six matrices $ww^T$ are linearly independent.

**The lists.** Let $3\le t\le6$. Choose $t$ of the six points, among them three that are linearly independent, and take both planes at each of them. At the other $6-t$ points take one plane, of either type. Take three planes at circle points with $\eta=1$ and $6-t$ planes at circle points with $\eta=-1$. This gives $2t+(6-t)+3+(6-t)=15$ planes. The span $\mathcal R$ of the rows contains the following elements.

- $(X,\varphi(X),\Lambda(X))$ for all $X\in\mathrm{Sym}^2U$, because three different $u_zu_z^T$ span $\mathrm{Sym}^2U$.
- $(X,\varphi(X),0)$ for all $X$ in the span $\mathcal X$ of the $t$ matrices $ww^T$ at the pairs. As $\mathcal X$ maps onto $\mathrm{Sym}^2\mathbb C^3/\mathrm{Sym}^2U$, the space $\mathcal X_0=\mathcal X\cap\mathrm{Sym}^2U$ has dimension $t-3$.
- $(X,\varphi(X),-\Lambda(X))$ for the $6-t$ matrices $X=u_zu_z^T$ with $\eta=-1$.

If these $6-t$ matrices together with $\mathcal X_0$ span $\mathrm{Sym}^2U$, then $\mathcal R$ contains $(0,0,\Lambda(X))$ and $(X,\varphi(X),0)$ for all $X\in\mathrm{Sym}^2U$. Then it contains $(X,\varphi(X),0)$ for all $X\in\mathrm{Sym}^2\mathbb C^3$ and $(0,0,H_w)$ for all six $w$. This condition can always be met. A proper subspace of $\mathrm{Sym}^2U$ contains $uu^T$ for at most two lines $\mathbb Cu$. So we can choose the $6-t$ circle points one after the other, different from all points used before. Each time all but finitely many of the points $z$ with the required sign are suitable.

It remains to see that $\mathcal R$ contains $(0,0,H)$ for all $H$. The six $H_w$ are multiples of the independent real symmetric matrices $ww^T$ and span the symmetric matrices. The three points with $\eta=1$ give the matrices $u_z\bar u_z^T$, whose skew parts have the entries $-i$, $-i\mathrm{Im}(z)$, $i\mathrm{Re}(z)$ in the places $(1,2),(1,3),(2,3)$. For three different points $z$ of a circle these vectors are linearly independent, because the three points are not on a line. So the $H$ span $\mathbb C^{3\times3}$, and the list recovers Ricci. Different $w$ give different projective points, so the list has exactly $t$ pairs.

**Numbers of timelike planes.** Let $t=3$. At the three single points $w$ the type of the plane is free. At a circle point we may prescribe the type and then choose $z$ on the side of the line $\mathbb R\gamma$ that gives the required $\eta$. So of the 9 planes that are not in a pair any number can be timelike, and the number of timelike planes takes all values from 3 to 12. This proves Theorem 5. ∎

**An explicit list.** Take $\alpha=\beta=1$. One can choose

$$
G=\begin{pmatrix}1&1&0\cr0&\zeta&0\cr0&0&\zeta\end{pmatrix},\qquad\zeta^2=i-1 .
$$

The timelike planes at the six points $w$ and at the circle points with

$$
z=1,\ \tfrac{7-24i}{25},\ \tfrac{-7-24i}{25},\ -1,\ \tfrac{7+24i}{25},\ \tfrac{-7+24i}{25},
$$

together with the spacelike planes at $(1,0,0)$, $(0,1,0)$, $(1,1,1)$ recover Ricci. For the first three $z$ the number $\mathrm{Im}(\gamma\bar z)$ is positive, for the last three it is negative. This list has 12 timelike and 3 spacelike planes.

## 11. Theorem 6: only one type of plane

*Lower bound.* A list of timelike planes, or of spacelike planes, contains no pair of complementary planes. By Theorem 5(a) it has at least 16 planes.

*Upper bound.* The following 16 bivectors $(p,q)$ of timelike planes are those of the Lean theorem `sixteen_timelike_ricci_design`.

| $p$ | $q$ | signs |
| --- | --- | --- |
| $(2,9,14)$ | $(8,6,-5)$ | change the signs of the second and of the third coordinate of $p$ and $q$ independently, 4 planes |
| $(32,81,154)$ | $(128,54,-55)$ | 1 plane |
| $(-48,-6,15)$ | $(12,9,42)$ | as in the first row, 4 planes |
| $(-312,-66,105)$ | $(78,99,294)$ | 1 plane |
| $(24,-4,0)$ | $(3,18,0)$ | also with the second coordinates negated, 2 planes |
| $(24,0,6)$ | $(-3,0,12)$ | also with the third coordinates negated, 2 planes |
| $(0,9,6)$ | $(0,-2,3)$ | also with the third coordinates negated, 2 planes |

With $z=p+iq$ and $c=(2-8i,9-6i,14+5i)$ all of them satisfy the four real equations

$$
\mathrm{Im}(c_1c_2z_1z_2)=\mathrm{Im}(c_1c_3z_1z_3)=\mathrm{Im}(c_2c_3z_2z_3)=0,\qquad\mathrm{Im}(c_1^2z_1^2+c_2^2z_2^2+c_3^2z_3^2)=0 .
$$

These equations are from [timelike-ricci-optimal](../timelike-ricci-optimal/README.md). Since $z\cdot z$ and $c_1^2+c_2^2+c_3^2=156$ are real, they are four real-linear conditions on the trace-free part of $zz^T$. They are independent, because the first three involve different off-diagonal entries and the numbers $c_k^2$ are not all equal. The trace-free symmetric matrices have real dimension 10, and by (2) and (3) the trace-free parts of the $zz^T$ span a real space of dimension $r$. So $r\le6$. The readings have rank 16. This is an exact computation with integers, done in the program and, by the inverse of a $16\times16$ minor modulo 19, in the Lean proof. The rank is at most $10+r$ for every list, so $r=6$, and Theorem 1 shows that the list recovers Ricci.

*Spacelike planes.* The map $R\mapsto R(\star\cdot,\star\cdot)$ sends $(A,Z,C)$ to $(A,-Z,C)$. It preserves $\mathrm{Curv}$ and $W$ and exchanges the readings of complementary planes. So the 16 complements recover Ricci as well. ∎

## 12. Theorem 7: signature $(2,2)$

*Lower bound.* By Theorem 2, $r\ge5$ for indefinite $g$, so Theorem 1 gives at least 15 planes.

*Example.* Let $e_1,e_2$ be positive and $e_3,e_4$ negative. Then

$$
E_1^\pm=e_1\wedge e_2\pm e_3\wedge e_4,\qquad E_2^\pm=e_1\wedge e_3\pm e_2\wedge e_4,\qquad E_3^\pm=e_1\wedge e_4\mp e_2\wedge e_3
$$

are orthogonal bases of $\Lambda^\pm_{\mathbb R}$ with the squares $2,-2,-2$. For $x,y\in\mathbb R^3$ put $\langle x,x\rangle=-x_1^2+x_2^2+x_3^2$. If $\langle x,x\rangle=\langle y,y\rangle\ne0$, then $\sum_ax_aE_a^++\sum_ay_aE_a^-$ belongs to a non-null plane, and $(x,-y)$ gives the complement. The normalisation (1) only changes $P,Q,H$ by a common factor. Take the ten pairs with $s,t'=\pm1$

| | $x$ | $y$ | $\langle x,x\rangle=\langle y,y\rangle$ |
| --- | --- | --- | ---: |
| (i) | $(5,s,0)$ | $(7,5s,0)$ | $-24$ |
| (ii) | $(7,0,5s)$ | $(5,0,s)$ | $-24$ |
| (iii) | $(0,5,s\sqrt{33})$ | $(0,\sqrt{33},5s)$ | $58$ |
| (iv) | $(\sqrt{149},s,7t')$ | $(\sqrt{149},7s,t')$ | $-99$ |

and with each also $(x,-y)$. This gives 20 planes. The set of the $(x,y)$ up to common sign is invariant under $y\mapsto-y$ and under changing the sign of one coordinate of $x$ and $y$ at the same time. So the span of the rows $(P,Q,H)$ is the direct sum of its projections to the following parts.

- *Off-diagonal parts of $(P,Q)$*, with coordinates $(x_ax_b,y_ay_b)$. The vectors are multiples of $(1,7)$ for $(a,b)=(1,2)$, of $(7,1)$ for $(1,3)$ and of $(1,1)$ for $(2,3)$. Each part has dimension 1.
- *Diagonal part of $(P,Q)$*, with coordinates $(x_1^2,x_2^2,x_3^2;y_1^2,y_2^2,y_3^2)$. Rows (i) and (ii) give $\beta_1=(25,1,0;49,25,0)$ and $\beta_2=(49,0,25;25,0,1)$. Put $\hat\eta=(-1,1,1;-1,1,1)$. Row (iii) gives $(0,25,33;0,33,25)=\frac13(\beta_1+\beta_2+74\hat\eta)$ and row (iv) gives $(149,1,49;149,49,1)=2(\beta_1+\beta_2)-\hat\eta$. So this part is spanned by $\beta_1,\beta_2,\hat\eta$ and has dimension 3. The vector $\hat\eta$ is a multiple of the element $(I,I)$, written in the bases $E_a^\pm$.
- *Diagonal part of $H$*, with coordinates $(x_1y_1,x_2y_2,x_3y_3)$. The vectors are multiples of $(7,1,0)$, $(7,0,1)$, $(0,1,1)$ and $(149,7,7)$. The first three have determinant $-14$, so the dimension is 3.
- *Off-diagonal parts of $H$*, with coordinates $(x_ay_b,x_by_a)$. For $(1,2)$ they contain multiples of $(25,7)$ and $(7,1)$, for $(1,3)$ of $(7,25)$ and $(1,7)$, for $(2,3)$ of $(25,33)$ and $(1,49)$. Each has dimension 2.

So $\dim L=6$, $(I,I)\in L$, $\mathcal H=\mathbb C^{3\times3}$, and the rows span $L\oplus\mathcal H$ of dimension 15. By Lemma 1 the 20 planes recover Ricci, and so do any 15 of them with independent rows. For example, the ten planes of the table together with the complements of the planes in (i) for $s=\pm1$, in (ii) and (iii) for $s=1$ and in (iv) for $s=t'=1$ have rank 15. This last statement is an exact computation in the field $\mathbb Q(\sqrt{149},\sqrt{33})$, done in the program. ∎

## 13. What the numbers mean

A reading is a sum of a Weyl part, which depends on $(P,Q)=(xx^T,yy^T)$, and a Ricci part with $H=xy^T$. To recover Ricci one has to fill all nine entries of $H$ while the $(P,Q)$ span as little as possible.

- In Euclidean signature $x$ and $y$ are chosen independently. The cheapest choice is a grid of two orthonormal frames. It has Weyl rank 4 and gives $10+4=14$.
- In Lorentzian signature $y=\pm\bar x$, so each direction $x$ meets only one $y$ up to sign. The grid is impossible, and the Weyl rank is at least 5. A plane and its complement have the same $(P,Q)$ and opposite $H$. Reading both separates the two parts. Lists with such pairs can reach Weyl rank 5, and three pairs are the least number with which this is possible. This gives $10+5=15$.
- With timelike planes only, a plane and its complement are never both available. The Weyl rank is at least 6, and the number is $10+6=16$.

So of the difference $16-14=2$ one unit comes from the Lorentzian real structure and one from the restriction to timelike planes. For the clock model of the book the restriction is natural: two future timelike directions always span a timelike plane. Reading a spacelike plane needs another instrument, and this note says nothing about how to build one. A different way to read the Ricci tensor with fewer numbers is in [timelike-ricci-volume](../timelike-ricci-volume/README.md): ten volume coefficients of geodesic bundles suffice, because each of them is itself a value of the Ricci tensor.

*Dimension 3.* There $W=0$, and the least number is 6 in every signature and for every type of non-null plane that exists in it. The lower bound is Theorem 1. For the upper bound, every bivector in dimension 3 belongs to a plane, and the squares $b\otimes b$ for $b$ in a nonempty open cone span $\mathrm{Sym}^2\Lambda^2V$, which has dimension 6.

## 14. Earlier work and what is new

*Classical ingredients.*

- The decomposition of the curvature operator in dimension four and the characterisation of $\mathrm{Ric}=0$ by the blocks $A,Z,C$: I. M. Singer, J. A. Thorpe, *The curvature of 4-dimensional Einstein spaces*, in: Global Analysis (Papers in Honor of K. Kodaira), University of Tokyo Press and Princeton University Press 1969, 355–365. See also A. L. Besse, *Einstein Manifolds*, Springer 1987, Chapter 1. That conjugation exchanges self-dual and anti-self-dual bivectors in Lorentzian signature is standard in the Petrov classification.
- All sectional curvatures together determine the curvature tensor. In dimension four 20 planes in general position suffice. Explicit 20 timelike pairs are in [timelike-riemann-fan](../timelike-riemann-fan/README.md).
- The fact on regular sequences and the perfect pairing in Section 9.4: F. S. Macaulay, *The Algebraic Theory of Modular Systems*, Cambridge University Press 1916. A modern account is in D. Eisenbud, *Commutative Algebra with a View Toward Algebraic Geometry*, Springer 1995, Chapters 18 and 21. Lemma 6 for $m=3$ is a form of the theorem that cubics through eight of the nine points of intersection of two cubics pass through the ninth.
- The number $m^{n-1}n^{m-1}$ of spanning trees of $K_{m,n}$ is classical. The program recounts the 81 trees of $K_{3,3}$.

*Closest known results.*

- D. Eisenbud, K. Hulek, S. Popescu, *A note on the intersection of Veronese surfaces*, [arXiv:math/0302167](https://arxiv.org/abs/math/0302167), Theorem 0.1: two Veronese surfaces in $\mathbb P^5$ that meet in finitely many points meet in at most 10 points, counted with multiplicity. They trace the case of a smooth quadric to Kummer and Reye. In Section 9.5 the matrices $P_i$ lie in the intersection of the surface $\lbrace xx^T\rbrace$ with the preimage under $\varphi$ of the surface $\lbrace yy^T\rbrace$. So the bound $N\le10$ follows from their theorem. The proof above does not use it. It needs the extra information $\mathcal H=\mathbb C^{3\times3}$, which their theorem does not assume. The list of Theorem 4 attains the bound. For this list $\dim L_+=6$, and no three of its ten points $[x_i]$ lie on a line. If $V(J)$ contained a line, at least four of the ten points would lie on it by Section 9.7. So $V(J)$ is finite by Section 9.6.
- I. Ciufolini, M. Demiański, *How to measure the curvature of space-time*, Phys. Rev. D 34 (1986), 1018, [doi:10.1103/PhysRevD.34.1018](https://doi.org/10.1103/PhysRevD.34.1018): least numbers of test particles, six in general and four in vacuum, for a measurement of the full curvature tensor. There a particle pair gives a vector of relative accelerations. The count is a different one from the count of single sectional curvatures here.
- In this repository: [timelike-ricci-fan](../timelike-ricci-fan/README.md) has 17 timelike pairs, [timelike-ricci-optimal](../timelike-ricci-optimal/README.md) has 16, [timelike-ricci-conic](../timelike-ricci-conic/README.md) excludes 14 and [timelike-ricci-sixteen](../timelike-ricci-sixteen/README.md) excludes 15 timelike pairs. The minimum 16 for timelike planes is therefore known. Section 9 contains a second proof of it. It replaces the theorem of Eisenbud, Hulek and Popescu, the normalisation of curves and the projections of the rational normal quartic by Lemmas 2 to 7, and it shows which hypothesis is needed: not that all planes are timelike, but that fewer than three pairs of complementary planes occur.

*New relative to the book and to these notes:* the Euclidean minimum 14 with the classification of all minimal lists by spanning trees of $K_{3,3}$ (Theorem 3), the bound $r\ge4$ in every signature with its equality case (Theorem 2), the minimum 15 in Lorentzian signature with both types of planes (Theorem 4), the exact range of the number of complementary pairs and of timelike planes (Theorem 5), the minimum for spacelike planes (Theorem 6) and signature $(2,2)$ (Theorem 7). No source was found that states these results. The search was short, and no claim of priority is made. The theorems of this note are written proofs. The only part checked by the Lean kernel is that the 16 timelike planes of Section 11 suffice.

## 15. Finite checks

The program [ricci-from-sectional-readings-by-signature.py](ricci-from-sectional-readings-by-signature.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/ricci-from-sectional-readings-by-signature.py
```

It prints one line per check, `ok   <claim>` or `FAIL <claim>: got ..., expected ...`, and ends with `49 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 6 seconds of processor time.

Curvature tensors are built from four indices, with the Bianchi identity and the contraction written out. All ranks are exact, over the integers, over $\mathbb Q(i)$, over $\mathbb Q(\sqrt{149},\sqrt{33})$ and over the real field $\mathbb Q(2^{1/4},\cos\frac\pi8)$ of degree 8.

| Statement | Range checked |
| --- | --- |
| Section 4: conditions for $\mathrm{Ric}=0$; Theorem 1 | both signatures on all of $\mathrm{Curv}$; 180 sampled lists in three signatures |
| Theorem 3 | the 18 planes; all $8568+3060+816+153+18+1$ sublists with 13 to 18 planes, of which $0,1296,624,144,18,1$ recover Ricci, in agreement with the criterion of Section 7 |
| Theorem 4 | the printed list, a rational matrix that computes $\mathrm{Ric}$ from the 15 readings, the matrix identities behind (6). No sublist of 14 planes recovers Ricci. Of the 252 ways to add five complements to the ten timelike planes 162 work. Of the 1024 lists with one plane from each of the ten pairs none works |
| Theorem 5(b) | explicit lists with 3, 4, 5 and 6 pairs, and with 3 pairs and 3 to 12 timelike planes, all for $\alpha=\beta=1$. With the 12 timelike planes of the explicit list, three complements at the six points $w$ work exactly when the three points are not on a line, 16 of 20 choices. With at most two complements there, 22 choices, the rank is at most 14, even if both planes are read at every circle point |
| equations (10), (11) | (10) for the map $\varphi$ of Section 10, (11) for $(\alpha,\beta)=(1,1),(2,-3),(-5,7)$ |
| Section 9 | the case of a line for the explicit list: three independent cubic forms with 7 common zeros, so Lemma 6 is sharp there. The case of a finite set for the list of Theorem 4: $\dim L_+=6$ and no three of the ten points on a line, no relation with linear coefficients between the six quadratic forms, and codimension 20 in degree 4. Lemma 5 on 300 sampled maps |
| Theorem 6 | the 16 timelike planes and their 16 complements, and the 15-plane sublists of the first list |
| Theorem 7 | the 20 planes and the list of 15 planes |
| Dimension 3 | six planes of each type |

The checks do not touch the lower bounds for arbitrary planes in Theorems 2, 4, 5, 6 and 7. No finite computation covers them. They rest on the proofs in Sections 6 and 9.

## 16. What is open

- *Signature $(2,2)$ with one type of plane.* A non-null plane is then definite or indefinite, and its complement has the same type. The list in Section 12 uses both types. The minimum for only definite or only indefinite planes is at least 15 by Theorem 7. Its value is not determined here.
- *Dimension $n\ge5$.* Theorem 1 gives at least $n(n+1)/2+r$ planes. The least possible $r$ is not determined here for any $n\ge5$ and any signature.
- *Null planes.* If $D=0$, the reading is not defined. The number $R(v,w,v,w)$ still makes sense up to a positive factor. Lists that also contain such numbers are not covered by the lower bounds, because the normalisation (1) fails.
