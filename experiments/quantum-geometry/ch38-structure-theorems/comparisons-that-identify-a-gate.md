# How many comparisons identify a gate

A gate $G$ on $\mathbb R^4$ gives a number $\langle x,Gx\rangle$ for every unit vector $x$. A comparison takes two vectors and asks only whether the two numbers have the same absolute value. Chapter 38 of *Geometric Intuition for Quantum Computing* lists five such comparisons that single out one gate among all its rotated copies, with an error that is at most proportional to the mismatch in the comparisons. This note answers the question whether fewer are enough. Four comparisons can single out the gate, but then the best possible error bound is of the order of the square root of the mismatch. Three comparisons always leave uncountably many gates. So five is the smallest number with a linear error bound. The reason is a parity argument. The rotated copies form a closed space of dimension 4, and a map from a closed space of dimension $n$ to $\mathbb R^n$ cannot pass through zero cleanly exactly once. The same argument, together with a count from above, gives the exact number for every self-adjoint gate on $\mathbb R^n$, $n\ge3$, and $\mathbb C^n$, $n\ge2$, that is not a multiple of the identity. The number depends only on the eigenvalue multiplicities, except for one class of gates in which two values are possible.

## 1. The question

[Section 38.12.6](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s12-spacetime-motion-equivalence-and-memory-schur-split.md#sec-ch38-12-memory-native-five-folded) of the book considers the gate $x\mapsto uxu^{-1}$ on the quaternions, with $u=(1+i+j+k)/2$. It is one of the 64 letters $x\mapsto gxh$ of Section 38.18, in which $g$ and $h$ are among the eight units $(1\pm i\pm j\pm k)/2$. The section gives five pairs of rational vectors $(x,y)$ and a computer-assisted proof of two facts. Only the reference gate gives equal absolute readings at $x$ and $y$ for all five pairs. The distance of any other rotated copy from the reference is at most a constant times the largest mismatch.

Four questions follow.

1. Can five be replaced by four?
2. What happens if the error bound may be weaker than linear?
3. Is five special to this gate, or does it follow from the dimension of a space of gates?
4. Which of the gates built from the 64 letters can be identified by comparisons at all?

## 2. Definitions

**Readings and comparisons.** Let $\mathbb K$ be $\mathbb R$ or $\mathbb C$. The *reading* of a linear operator $H$ on $\mathbb K^n$ at a vector $x\ne0$ is $r_H(x)=x^\ast Hx/x^\ast x$. It does not change when $x$ is multiplied by a nonzero scalar, so integer vectors can be used. A real operator and its transpose have the same readings, and the reading depends only on the symmetric part. All statements below are therefore about self-adjoint $H$. A *pair* consists of two nonzero vectors $x,y$. The operator $H$ *satisfies* the pair if $\lvert r_H(x)\rvert=\lvert r_H(y)\rvert$. The *mismatch* of $H$ at the pair is

$$
\delta_{x,y}(H)=\bigl\lvert\,\lvert r_H(x)\rvert-\lvert r_H(y)\rvert\,\bigr\rvert .
$$

**Identification.** Let $\mathcal M$ be a compact set of self-adjoint operators and $H_0\in\mathcal M$ the *reference*. Finitely many pairs $(x_1,y_1),\dots,(x_k,y_k)$ *identify* $H_0$ in $\mathcal M$ if $H_0$ is the only element of $\mathcal M$ that satisfies all of them. They do so *with exponent* $\alpha>0$ if there is a constant $C$ with

$$
\lVert H-H_0\rVert\le C\max_i\delta_{x_i,y_i}(H)^\alpha\qquad\text{for all }H\in\mathcal M. \tag{1}
$$

Exponent 1 is also called a *linear inverse*. Any norm may be used in (1), because all norms on a finite-dimensional space are equivalent.

**Quaternions.** Identify $\mathbb R^4$ with the quaternions $\mathbb H$ and $\mathbb R^3$ with the pure quaternions. For $x\ne0$ let $U_x$ be the rotation $v\mapsto xvx^{-1}$ of $\mathbb R^3$. Let $L_a$ and $R_b$ be multiplication by $a$ from the left and by $b$ from the right. For $3\times3$ matrices let $\langle Z,W\rangle=\mathrm{tr}(Z^{\mathsf T}W)$. Put $\nu=(1,1,1)/\sqrt3$, which is the pure quaternion $(i+j+k)/\sqrt3$.

**The gates of Section 38.12.6.** For pure $a,b$ the operators $L_a$ and $R_b$ are antisymmetric and commute. So the symmetric part of $x\mapsto(g_0+g')x(h_0+h')$ with real $g_0,h_0$ and pure $g',h'$ is $g_0h_0+L_{g'}R_{h'}$. For the reference gate we have $u=\frac12+\frac{\sqrt3}2\nu$ and $u^{-1}=\frac12-\frac{\sqrt3}2\nu$, so the symmetric part is $H_0=\frac14-\frac34L_\nu R_\nu$. A rotation $x\mapsto px\bar q$ of $\mathbb R^4$ carries $L_aR_b$ to $L_{pap^{-1}}R_{qbq^{-1}}$. So the rotated copies of $H_0$ are

$$
\mathcal M=\lbrace\tfrac14I-\tfrac34L_aR_b:\ a,b\in\mathbb R^3,\ \lvert a\rvert=\lvert b\rvert=1\rbrace .
$$

For $\lvert x\rvert=1$ we have $\langle x,axb\rangle=\mathrm{Re}(\bar xaxb)=\mathrm{Re}(a\thinspace xbx^{-1})=-\langle a,U_xb\rangle$. With $Z=ab^{\mathsf T}$ the reading is

$$
r_Z(x)=\tfrac14+\tfrac34\langle Z,U_x\rangle . \tag{2}
$$

The matrices $U_x$ span all $3\times3$ matrices, so the operator determines $Z$ and conversely. $Z$ determines the pair $(a,b)$ up to a common sign. So $\mathcal M$ is a copy of $(S^2\times S^2)/((a,b)\sim(-a,-b))$, a closed manifold of dimension 4. Its elements have the eigenvalues $1$ and $-\frac12$, each with multiplicity 2.

## 3. Results

**Theorem 1 (parity bound).** Let $M$ be a closed topological manifold of dimension $n\ge1$, that is, compact and without boundary. Let $p\in M$.

- (a) Let $F:M\to\mathbb R^k$ be continuous with $F^{-1}(0)=\lbrace p\rbrace$. If $F$ is injective on a neighbourhood of $p$, then $k\ge n+1$. This applies in particular if $M$ and $F$ are smooth and the differential $dF_p$ is injective.
- (b) If $M$ is smooth and $0$ is a regular value of a smooth map $F:M\to\mathbb R^n$, then the number of zeros of $F$ is even.
- (c) On every closed smooth manifold and for every $p$ there is a smooth $F:M\to\mathbb R^{n+1}$ with $F^{-1}(0)=\lbrace p\rbrace$ and $dF_p$ injective.

**Theorem 2 (the gate of Section 38.12.6).** Let $\mathcal M$ and $H_0$ be as in Section 2.

- (a) For any three pairs uncountably many elements of $\mathcal M$ satisfy all three.
- (b) If four pairs identify $H_0$ with exponent $\alpha$, then $\alpha\le\frac12$. In particular no four pairs have a linear inverse.
- (c) Five pairs with a linear inverse exist. One set compares the vector $i-j$ with each of the vectors $i+j$, $1+2i+k$, $2+i-j$, $2-i+j$ and $1+i$. At the reference the reading is $-\frac12$ at $i-j$ and $\frac12$ at the other five. The five pairs of Section 38.12.6 are another set.
- (d) The following four pairs identify $H_0$ with exponent $\frac12$:

$$
(-1+5i-5j-k,\ 5+i-j+5k),\quad(1+5i-5j-k,\ -5+i-j+5k),\quad(3i-2j,\ 2i+3j),\quad(i-3j+2k,\ 2i-3j+k).
$$

So the least number of pairs that identify the gate is four, and the least number with a linear inverse is five. All elements of $\mathcal M$ are rotated copies of one another, so the same numbers hold for every reference in $\mathcal M$, with rotated vectors.

For the general theorem let $H$ be a self-adjoint operator on $\mathbb K^n$ that is not a multiple of the identity, with $n\ge3$ if $\mathbb K=\mathbb R$ and $n\ge2$ if $\mathbb K=\mathbb C$. Let $\lambda_1<\dots<\lambda_r$ be its different eigenvalues, $m_1,\dots,m_r$ their multiplicities, and $m=\mathrm{tr}(H)/n$ the mean of the eigenvalues. The *orbit* $\mathcal O_H$ is the set of all $gHg^{-1}$ with $g\in O(n)$ or $g\in U(n)$. It is a closed connected manifold of dimension

$$
D=\dim_{\mathbb R}(\mathbb K)\sum_{i<j}m_im_j .
$$

The *mirror image* of $H$ is $H^\sigma=2m-H$. It lies in $\mathcal O_H$ exactly when the spectrum with its multiplicities is symmetric about $m$. We call $H$ *mirror-blind* if the spectrum is symmetric about $m$ and in addition $m=0$ or $0\notin(\lambda_1,\lambda_r)$. If the spectrum is symmetric about $m$, let $Q$ be the quotient of $\mathcal O_H$ by the free involution $H'\mapsto2m-H'$, and let $\omega\in H^1(Q;\mathbb F_2)$ be the class of the double cover $\mathcal O_H\to Q$.

**Theorem 3 (all self-adjoint gates).**

- (a) If $H$ is not mirror-blind, then the least number of pairs that identify $H$ in $\mathcal O_H$ with a linear inverse is exactly $D+1$.
- (b) If $H$ is mirror-blind, then every pair satisfied by $H$ is also satisfied by $H^\sigma$. Consider sets of pairs that are satisfied in $\mathcal O_H$ only by $H$ and $H^\sigma$, with the bound $\min(\lVert H'-H\rVert,\lVert H'-H^\sigma\rVert)\le C\max_i\delta_{x_i,y_i}(H')$ on $\mathcal O_H$. The least number of pairs in such a set is $D$ or $D+1$. If $\omega^D=0$, it is $D+1$. If $m=0$, then $D+1$ pairs are needed whenever all readings $r_H(x_i)$ are different from zero.
- (c) Both values in (b) occur. The number is $D=2$ for every mirror-blind $H$ on $\mathbb C^2$. It is $D=3$ for real $3\times3$ matrices with eigenvalues $m-d,m,m+d$ and $\lvert m\rvert\ge d>0$. It is $D+1=5$ for $pI-qL_aR_b$ on $\mathbb R^4$ with $p=0$ or $\lvert p\rvert\ge\lvert q\rvert>0$.
- (d) In (a) and (b) a suitable set of $D+1$ pairs can be found by a random choice. There is a connected manifold of pairs satisfied by $H$ such that almost every choice of $D+1$ pairs from it has the required properties.

The gate of Section 38.12.6 has the eigenvalues $1,1,-\frac12,-\frac12$. They are symmetric about $m=\frac14\ne0$, and $0$ lies strictly between $-\frac12$ and $1$. So it is not mirror-blind. With $D=2\cdot2=4$ Theorem 3(a) gives 5 again. Section 9 treats all gates $pI-qL_aR_b$ and the 288 products of the letters.

## 4. The parity bound and linear inverses

**The idea.** On a circle a smooth function with exactly one zero cannot change its sign there, since it would have to change it back somewhere else. So its derivative at the zero is $0$. Theorem 1 is this remark in dimension $n$.

**Proof of Theorem 1.** Coefficients are in $\mathbb F_2$.

*(a), $k<n$.* Regard $\mathbb R^k$ as a proper subspace of $\mathbb R^n$. On a small ball around $p$ the map $F$ becomes an injective continuous map from an open subset of $\mathbb R^n$ to $\mathbb R^n$. By invariance of domain its image is open. But it lies in a proper subspace, a contradiction.

*(a), $k=n$.* We may replace $M$ by its connected component containing $p$. By invariance of domain $F$ maps an open neighbourhood $U$ of $p$ homeomorphically onto an open neighbourhood $V$ of $0$. Since $p$ is the only zero, $F$ is a map of pairs $(M,M\setminus p)\to(\mathbb R^n,\mathbb R^n\setminus0)$. In the commutative square

```math
\begin{array}{ccc}
H_n(M)&\longrightarrow&H_n(M,M\setminus p)\\
\downarrow&&\downarrow\\
H_n(\mathbb R^n)&\longrightarrow&H_n(\mathbb R^n,\mathbb R^n\setminus0)
\end{array}
```

the upper map is an isomorphism $\mathbb F_2\to\mathbb F_2$, because a closed connected manifold has a fundamental class modulo 2. By excision the right map is the map $H_n(U,U\setminus p)\to H_n(V,V\setminus0)$ induced by a homeomorphism, so it is an isomorphism. The path through the upper right corner is therefore not zero. But $H_n(\mathbb R^n)=0$ since $n\ge1$. This is a contradiction.

If $M$ and $F$ are smooth and $dF_p$ is injective, choose a linear map $A$ such that $A\thinspace dF_p$ is the identity. Then $A\circ F$ is a local diffeomorphism at $p$, so $F$ is injective near $p$.

*(b)* The set $S$ of zeros is finite. Use the same square with $M\setminus S$ in place of $M\setminus p$. The upper right group is now $\mathbb F_2^S$, the fundamental class goes to $(1,\dots,1)$, and every summand is mapped isomorphically to $\mathbb F_2$. So the path through the upper right corner sends the fundamental class to $\lvert S\rvert$ modulo 2. It is zero because the path through the lower left corner is.

*(c)* Let $(t_1,\dots,t_n)$ be coordinates near $p$ with $t(p)=0$, and let $\varphi:M\to[0,1]$ be smooth, supported in the coordinate neighbourhood and equal to 1 near $p$. The map $F=(\varphi t_1,\dots,\varphi t_n,1-\varphi)$ has the required properties, since $F(q)=0$ forces $\varphi(q)=1$ and $t(q)=0$. $\square$

Some condition near $p$ is needed. With $t$ and $\varphi$ as in (c), the single smooth function $\varphi\lvert t\rvert^2+1-\varphi$ vanishes only at $p$. Near $p$ the distance to $p$ is of the order of the square root of this function. So on every closed manifold one function identifies a point with exponent $\frac12$. The next lemma shows that nothing lies between $\frac12$ and $1$.

**Lemma 4.** Let $M$ be a compact smooth submanifold without boundary of a Euclidean space, $L:M\to\mathbb R^k$ smooth and $L(p)=0$.

- (a) If $p$ is the only zero of $L$ and $dL_p$ is injective, then $\lvert q-p\rvert\le C\lvert L(q)\rvert$ on $M$ for some $C$.
- (b) If $\lvert q-p\rvert\le C\lvert L(q)\rvert^\alpha$ for all $q\in M$ near $p$ and some $\alpha>\frac12$, then $dL_p$ is injective.

*Proof.* (a) Near $p$ we have $\lvert L(q)\rvert\ge c\lvert q-p\rvert$ with $c>0$. Outside a neighbourhood of $p$ the function $\lvert L\rvert$ has a positive minimum, and $\lvert q-p\rvert$ is bounded. (b) Suppose that $dL_p\xi=0$ for a unit tangent vector $\xi$. Take a smooth curve $q_t$ in $M$ with $q_0=p$ and velocity $\xi$. Then $\lvert L(q_t)\rvert\le Kt^2$ and $\lvert q_t-p\rvert\ge t/2$ for small $t>0$. So $t/2\le CK^\alpha t^{2\alpha}$, which fails for $t\to0$ because $2\alpha>1$. $\square$

**Lemma 5.** Let $\mathcal M$ be a compact smooth manifold of self-adjoint operators, without boundary and of dimension $n\ge1$. Let $H_0\in\mathcal M$ and let $k$ pairs be satisfied by $H_0$. Choose signs $e_i$ with $r_{H_0}(x_i)=e_ir_{H_0}(y_i)$ and put $L_i(H)=r_H(x_i)-e_ir_H(y_i)$.

- (a) If the pairs identify $H_0$ with an exponent $\alpha>\frac12$, then $k\ge n+1$.
- (b) Suppose that the pairs identify $H_0$, that all readings $r_{H_0}(x_i)$ are nonzero, and that the differential of $L=(L_1,\dots,L_k)$ at $H_0$ is injective on the tangent space of $\mathcal M$. Then they identify $H_0$ with a linear inverse.

*Proof.* For real numbers $\lvert\lvert s\rvert-\lvert t\rvert\rvert=\min(\lvert s-t\rvert,\lvert s+t\rvert)$. So $\delta_{x_i,y_i}\le\lvert L_i\rvert$, and every zero of $L$ satisfies all pairs. (a) Under the hypothesis $H_0$ is the only zero of $L$, and $\lVert H-H_0\rVert\le C\max_i\lvert L_i(H)\rvert^\alpha$. By Lemma 4(b) the differential of $L$ at $H_0$ is injective. By Theorem 1(a) $k\ge n+1$. (b) At $H_0$ we have $L_i=0$ and $r_{H_0}(x_i)+e_ir_{H_0}(y_i)=2r_{H_0}(x_i)\ne0$. So $\delta_{x_i,y_i}=\lvert L_i\rvert$ near $H_0$, and near $H_0$ the bound is that of Lemma 4(a). Outside a neighbourhood of $H_0$ the largest mismatch has a positive minimum. $\square$

If the differences $r_H(x_i)^2-r_H(y_i)^2$ are used instead of the mismatches, the lower bounds remain true, since these differences are at most a constant times the mismatches. If all reference readings are nonzero, the two measures agree near the reference up to constant factors.

## 5. Proof of Theorem 2(a), (b) and (c)

**(a)** Let $(x_i,y_i)$, $i=1,2,3$, be three pairs and $N_i=U_{x_i}-U_{y_i}$. If unit vectors $a,b$ satisfy $a^{\mathsf T}N_ib=0$ for all $i$, then by (2) the operator with $Z=ab^{\mathsf T}$ has equal readings at $x_i$ and $y_i$, so it satisfies the three pairs. Consider the cubic form $\Delta(b)=\det(N_1b,N_2b,N_3b)$. If $\Delta(b)=0$, then $N_1b,N_2b,N_3b$ lie in a plane, and a unit vector $a$ orthogonal to all three exists. So it is enough that $\Delta$ has uncountably many zeros on $S^2$. Suppose it has only countably many. The complement of a countable subset of $S^2$ is path connected, so $\Delta$ has the same sign at all points of the complement. This contradicts $\Delta(-b)=-\Delta(b)$. Every zero $b$ gives a solution $Z=ab^{\mathsf T}$, and $Z$ determines $b$ up to sign. $\square$

**(b)** This is Lemma 5(a) with $n=4$ and $k=4$. $\square$

**(c)** Let $e_i=\pm1$ and consider the operators with $r(x_i)=e_ir(y_i)$ for $i=1,\dots,5$. By (2) these are linear equations for $Z$,

$$
\langle Z,U_{x_i}-U_{y_i}\rangle=0\quad(e_i=1),\qquad3\langle Z,U_{x_i}+U_{y_i}\rangle+2s=0\quad(e_i=-1),
$$

with $s=1$. There are 32 choices of signs, called *branches*. For each branch let $J$ be the homogeneous ideal in the ten variables $Z_{11},\dots,Z_{33},s$ generated by the five linear forms, the nine $2\times2$ minors of $Z$, and $\lvert Z\rvert^2-s^2$. A solution in $\mathcal M$ gives a projective zero of $J$ with $s\ne0$. The solutions are found by linear algebra in one degree $d$.

- If every monomial of degree $d$ lies in $J$, then $J$ has no projective zero, not even a complex one.
- If the forms of degree $d$ modulo $J$ have dimension 1, then $J$ has at most one projective zero. Indeed, for two different projective points $v,w$ there are linear forms with $\ell(v)=0\ne\ell(w)$ and $\ell'(w)=0\ne\ell'(v)$. The powers $\ell^d$ and $\ell'^d$ show that the evaluations at $v$ and $w$ are linearly independent on the quotient.
- After clearing denominators, the part of $J$ of degree $d$ is spanned by integer vectors, namely the products of the generators with monomials. Their rank modulo a prime is at most their rank over $\mathbb Q$. So a dimension computed modulo a prime is an upper bound for the true dimension.

The computation modulo $2^{31}-1$ gives the same result for both sets of five pairs. For the 31 branches with at least one sign $+1$ the quotient is $0$ in degree 4, so these branches are empty. In the branch with all signs $-1$ the five linear forms are independent and the quotient has dimension 1 in degree 3. The reference lies in this branch, so it is the only solution. In terms of $Z$, the tangent space of $\mathcal M$ at the reference is spanned by the matrices $c\nu^{\mathsf T}$ and $\nu c^{\mathsf T}$ with $c\perp\nu$. On this space the five linear forms $\langle Z,U_{x_i}+U_{y_i}\rangle$ have rank 4. The reference readings are nonzero, so Lemma 5(b) gives a linear inverse. $\square$

For the five pairs of the book this is the certificate of Section 38.12.6, recomputed with another prime. The set of five vectors against $i-j$ has smaller entries.

## 6. Four comparisons

This section proves Theorem 2(d). The proof can be checked by hand, and the program checks every identity.

**Simpler coordinates.** Up to real factors, the four pairs in (d) are the pairs

$$
(5+i,\,1-5i),\quad(5+j,\,1-5j),\quad(5+k,\,1-5k),\quad(2-i-j-k,\,5-i-j-k)
$$

in this order, with every vector multiplied from the right by $w=i-j$. Now $U_{xw}=U_xU_w$, and $-U_w$ exchanges the first two coordinates of $\mathbb R^3$. So (2) reads $r_Z(xw)=\frac14-\frac34\langle a,U_xb'\rangle$, where $b'$ is $b$ with its first two coordinates exchanged. The reference $a=b=\pm\nu$ becomes $a=b'=\pm\nu$. We write $b$ for $b'$ from now on. We have to find all unit vectors $a,b$ such that

$$
h(x)=\tfrac14\bigl(1-3\langle a,U_xb\rangle\bigr) \tag{3}
$$

has equal absolute values at the two members of each of the four simpler pairs.

**Notation.** Put $d_i=a_ib_i$ and $\vec n=a\times b$. For $\lbrace i,j,k\rbrace=\lbrace1,2,3\rbrace$ let $g_k=\frac12(a_ib_j+a_jb_i)$. Let $c=d_1+d_2+d_3=\langle a,b\rangle$, $G=g_1+g_2+g_3$ and $N=n_1+n_2+n_3$. For $(i,j,k)$ cyclic we have $a_ib_j=g_k+\frac12n_k$ and $a_jb_i=g_k-\frac12n_k$. The following expressions vanish:

```math
\begin{aligned}
\mathrm I_k&=d_id_j-g_k^2+\tfrac14n_k^2,&\qquad
\mathrm{II}_k&=g_ig_j-d_kg_k+\tfrac14n_in_j,\\
\mathrm{III}_k&=d_kn_k+g_jn_i+g_in_j,&\qquad
\mathrm{IV}&=c^2+n_1^2+n_2^2+n_3^2-1 .
\end{aligned}\tag{4}
```

For $\mathrm I_k$ use $d_id_j=(a_ib_j)(a_jb_i)$. Next, $g_ig_j+\frac14n_in_j=\frac12(a_jb_ka_kb_i+a_kb_ja_ib_k)=d_kg_k$ and $g_jn_i+g_in_j=a_jb_ka_kb_i-a_kb_ja_ib_k=-d_kn_k$. The last one is Lagrange's identity.

**The equations.** Let $e$ be a unit vector and $R$ the rotation about $e$ by the angle $t$. Then $\langle a,Rb\rangle=\cos t\thinspace (c-\pi_e)+\pi_e-\sin t\thinspace \langle\vec n,e\rangle$ with $\pi_e=\langle a,e\rangle\langle b,e\rangle$. For $5+i$ the axis is the first coordinate axis, with $\cos t=\frac{12}{13}$ and $\sin t=\frac5{13}$. For $1-5i$ the angle is $t+\pi$. The same holds for $j$ and $k$. So for $i=1,2,3$ the equation $h(x)=h(y)$ becomes $A_i$ and the equation $h(x)=-h(y)$ becomes $B_i$, where

$$
A_i:\ n_i=\tfrac{12}5(c-d_i),\qquad B_i:\ d_i=\tfrac13 . \tag{5}
$$

For $2-i-j-k$ and $5-i-j-k$ the axis is $\nu$, the angles have the cosines $\frac17,\frac{11}{14}$ and the sines $-\frac{4\sqrt3}7,-\frac{5\sqrt3}{14}$. Moreover $\pi_\nu=\frac13(c+2G)$ and $\langle\vec n,\nu\rangle=N/\sqrt3$. The two equations are

$$
A_4:\ 2c-2G=N,\qquad B_4:\ 54c+30G+39N=28 . \tag{6}
$$

At the reference $d_i=g_i=\frac13$ and $\vec n=0$, so it solves $B_1,B_2,B_3,A_4$. A cyclic permutation of the coordinates of $a$ and $b$ permutes $A_1,A_2,A_3$ and $B_1,B_2,B_3$ in the same way and fixes $A_4$ and $B_4$. A solution satisfies $A_i$ or $B_i$ for each $i$. We distinguish cases by the number of $B$'s among the first three equations.

**Three $B$'s.** Then $\langle a,b\rangle=1$, so $a=b$ and $a_i^2=\frac13$ for all $i$. Hence $c=1$, $N=0$ and $G=\frac12\bigl(3\langle a,\nu\rangle^2-1\bigr)$, which is $1$ if $a=\pm\nu$ and $-\frac13$ otherwise. $A_4$ requires $G=1$ and gives the reference. $B_4$ requires $G=-\frac{13}{15}$ and has no solution.

**Two $B$'s.** By symmetry let them be $B_2$ and $B_3$, together with $A_1$. Then $a_2b_2+a_3b_3=\frac23$ and $a_2b_3-a_3b_2=n_1=\frac{12}5\cdot\frac23$. So

$$
1\ge(a_2^2+a_3^2)(b_2^2+b_3^2)=(a_2b_2+a_3b_3)^2+(a_2b_3-a_3b_2)^2=\tfrac49\Bigl(1+\tfrac{144}{25}\Bigr)=\tfrac{676}{225}>1,
$$

a contradiction.

**No $B$.** The equations $A_1,A_2,A_3$ give $N=\frac{24}5c$. Split the vectors $(d_i)$, $(g_i)$, $(n_i)$ into multiples of $(1,1,1)$ and orthogonal parts,

$$
d=\tfrac c3(1,1,1)+d',\qquad g=\tfrac G3(1,1,1)+g',\qquad\vec n=\tfrac N3(1,1,1)-\tfrac{12}5d' .
$$

Put $T=\lvert d'\rvert^2$, $W=\langle d',g'\rangle$, $R=\lvert g'\rvert^2$ and $\kappa=\frac{12}5$. Then

```math
\begin{aligned}
\textstyle\sum\mathrm I_k&=\tfrac{1+\kappa^2}3c^2-\tfrac13G^2+\bigl(\tfrac{\kappa^2}4-\tfrac12\bigr)T-R,&\quad
\textstyle\sum\mathrm{II}_k&=\tfrac13G^2-\tfrac13cG+\tfrac{\kappa^2}3c^2-\tfrac{\kappa^2}8T-W-\tfrac12R,\\
\textstyle\sum\mathrm{III}_k&=\tfrac{2\kappa}3c^2+\tfrac{4\kappa}3cG-\kappa T+\kappa W,&\quad
\mathrm{IV}&=\bigl(1+\tfrac{4\kappa^2}3\bigr)c^2+\kappa^2T-1 .
\end{aligned}
```

With $A_4$ we have $G=-\frac75c$, and

$$
0=-\sum\mathrm I_k-\sum\mathrm{II}_k-2\sum\mathrm{III}_k=\tfrac{28}{25}c^2+\tfrac{229}{50}T-\tfrac{19}5W+\tfrac32R . \tag{7}
$$

Since $W^2\le TR$ and $(\frac{19}5)^2<4\cdot\frac{229}{50}\cdot\frac32$, the right side is positive unless $c=0$ and $T=R=0$. In that case $d$, $g$ and $\vec n$ vanish, which contradicts $\mathrm{IV}=0$.

With $B_4$ we have $G=\frac{14}{15}-\frac{201}{25}c$, and

$$
0=-\sum\mathrm I_k-3\sum\mathrm{II}_k-3\sum\mathrm{III}_k-\mathrm{IV}=\tfrac{8543}{1875}c^2+\tfrac{742}{375}c+\tfrac{283}{675}+\tfrac{133}{50}T-\tfrac{21}5W+\tfrac52R . \tag{8}
$$

The polynomial in $c$ has negative discriminant, because $(\frac{742}{375})^2<4<4\cdot\frac{8543}{1875}\cdot\frac{283}{675}$. Also $(\frac{21}5)^2<4\cdot\frac{133}{50}\cdot\frac52$. So the right side is positive, a contradiction.

**One $B$.** By symmetry let the equations be $A_1,A_2,B_3$. Then $d_3=\frac13$, $n_1=\frac{12}5(d_2+\frac13)$ and $n_2=\frac{12}5(d_1+\frac13)$. Put $E_1=d_1+d_2$, $\beta=d_1-d_2$, $E_2=g_1+g_2$, $\gamma=g_1-g_2$ and $v=(1,E_1,E_2,n_3)^{\mathsf T}$.

With $A_4$ we have $g_3=-\frac7{15}-\frac15E_1-E_2-\frac12n_3$, and

```math
300\bigl[-4(\mathrm I_1+\mathrm I_2)+\mathrm{II}_3-(\mathrm{III}_1+\mathrm{III}_2)-2\,\mathrm{III}_3+\mathrm{IV}\bigr]
=v^{\mathsf T}M_Av+252\beta^2-720\beta\gamma+525\gamma^2,\tag{9}
```

```math
M_A=\begin{pmatrix}52&78&50&45\\78&192&0&180\\50&0&675&-150\\45&180&-150&300\end{pmatrix},
\qquad\text{leading minors }52,\ 3900,\ 2152500,\ 173250000 .
```

With $B_4$ we have $g_3=-\frac{131}{75}-\frac{123}{25}E_1-E_2-\frac{13}{10}n_3$, and

```math
4500\Bigl[-10(\mathrm I_1+\mathrm I_2)-3\sum\mathrm{II}_k-3\sum\mathrm{III}_k+\mathrm{IV}\Bigr]
=v^{\mathsf T}M_Bv+1620\beta^2-9450\beta\gamma+25875\gamma^2,\tag{10}
```

```math
M_B=\begin{pmatrix}15068&42762&14940&6165\\42762&123408&44685&17010\\14940&44685&32625&2025\\6165&17010&2025&4500\end{pmatrix},
\qquad\text{leading minors }15068,\ 30923100,\ 472039650000,\ 490307459765625 .
```

All leading minors are positive, so $M_A$ and $M_B$ are positive definite. So are the two binary forms, because $720^2<4\cdot252\cdot525$ and $9450^2<4\cdot1620\cdot25875$. The first coordinate of $v$ is 1. So the right sides of (9) and (10) are positive, while the left sides are zero, a contradiction.

This proves that the four pairs identify the reference.

**The exponent.** Let $\eta$ be the largest mismatch. At the reference the readings of the first three pairs are $-\frac6{13}$ and $\frac6{13}$. So near the reference the mismatch is $\lvert h(x)+h(y)\rvert=\frac12\lvert1-3d_i\rvert$, and $\lvert d_i-\frac13\rvert\le\frac23\eta$. Hence $\lvert a-b\rvert^2=2-2c\le4\eta$ and $\lvert a_i^2-\frac13\rvert\le\lvert a_i-b_i\rvert+\lvert d_i-\frac13\rvert\le2\sqrt\eta+\frac23\eta$. Near the reference the three $a_i$ have the same sign and are bounded away from 0, so $a$ and $b$ differ from the same vector $\pm\nu$ by at most a constant times $\sqrt\eta$. This gives (1) with $\alpha=\frac12$ near the reference. Away from it $\eta$ has a positive minimum. $\square$

By Theorem 2(b) the exponent cannot be improved. For these four pairs the differential of $L$ at the reference has rank 2, so there is a plane of directions in which all mismatches grow only quadratically.

## 7. All self-adjoint gates

This section proves Theorem 3(a), (b) and (d). Let $\mathcal S$ be the unit sphere of $\mathbb K^n$, let $\mathcal T$ be the group of scalars of absolute value 1, and let $P_i$ be the orthogonal projection onto the eigenspace $V_i$ of $\lambda_i$. For $s\in\mathbb R$ let $\mathcal S_s=\lbrace x\in\mathcal S:r_H(x)=s\rbrace$. The tangent space of $\mathcal O_H$ at $H$ consists of the commutators $\xi=AH-HA$ with $A^\ast=-A$. They satisfy $P_i\xi P_i=0$.

**Lemma 6.** Let $s\in(\lambda_1,\lambda_r)$ be no eigenvalue. Then $\mathcal S_s$ is a compact hypersurface of $\mathcal S$, and $\mathcal T$ permutes its connected components transitively.

*Proof.* A point $x\in\mathcal S$ is critical for $r_H$ only if it is an eigenvector, and then $r_H(x)$ is an eigenvalue. Write $\mathbb K^n=E_+\oplus E_-$, where $H-s$ is positive on $E_+$ and negative on $E_-$. For $x=(x_+,x_-)$ we have $r_H(x)-s=A(x_+)-B(x_-)$ with positive definite forms $A$ and $B$. On $\mathcal S_s$ the two values are equal and positive. Dividing $x$ by their square root maps $\mathcal S_s$ homeomorphically onto the product $\lbrace A=1\rbrace\times\lbrace B=1\rbrace$ of two spheres, and this map commutes with $\mathcal T$. For $\mathbb K=\mathbb C$ both spheres are connected. For $\mathbb K=\mathbb R$ a sphere is disconnected only if $E_+$ or $E_-$ is a line. Since $n\ge3$, this happens for at most one of them, and then $-1$ exchanges the two components. $\square$

**Lemma 7.** Let $J\subset(\lambda_1,\lambda_r)$ be a nonempty open interval without eigenvalues, and let $K$ be self-adjoint. If $r_K$ is constant on $\mathcal S_s$ for every $s\in J$, then $K=\alpha H+\beta$ with real $\alpha,\beta$.

*Proof.* Let $g$ be an isometry that commutes with $H$. It maps every $\mathcal S_s$ to itself, so $r_K(gx)=r_K(x)$ for all $x$ in the nonempty open set $\lbrace x\in\mathcal S:r_H(x)\in J\rbrace$. Both sides are quadratic forms, so they agree everywhere, and $K$ commutes with $g$. Taking $g=-1$ on one $V_i$ and $1$ on the others shows that $K$ is block diagonal. Taking all isometries of $V_i$ shows that each block is a real scalar $\mu_i$. With $w_i=\lvert P_ix\rvert^2$ we get $r_H(x)=\sum\lambda_iw_i$ and $r_K(x)=\sum\mu_iw_i$, where $(w_i)$ runs over all vectors with $w_i\ge0$ and $\sum w_i=1$. For $\sum\lambda_iw_i\in J$ the sum $\sum\mu_iw_i$ depends only on $\sum\lambda_iw_i$. So $\sum\mu_iv_i=0$ whenever $\sum v_i=0$ and $\sum\lambda_iv_i=0$. Hence $(\mu_i)$ is a combination of $(\lambda_i)$ and $(1,\dots,1)$. $\square$

**Lemma 8.** If $\alpha H+\beta\in\mathcal O_H$, then $\alpha H+\beta$ is $H$ or $H^\sigma$.

*Proof.* The two operators have the same eigenvalues, so the same mean and the same positive variance. So $\alpha m+\beta=m$ and $\alpha^2=1$. $\square$

**Two manifolds of pairs.** Let $J_A$ be the interval $(\lambda_1,\lambda_2)$ if it does not contain $0$, and $(0,\lambda_2)$ otherwise. Let

$$
\mathcal C_A=\lbrace(x,y)\in\mathcal S\times\mathcal S:\ r_H(x)=r_H(y)\in J_A\rbrace .
$$

If $\lambda_1<0<\lambda_r$, choose an open interval $J_B\not\ni0$ such that $J_B$ and $-J_B$ lie in $(\lambda_1,\lambda_r)$ and contain no eigenvalue, and let

$$
\mathcal C_B=\lbrace(x,y)\in\mathcal S\times\mathcal S:\ r_H(x)=-r_H(y)\in J_B\rbrace .
$$

All these pairs are satisfied by $H$, with nonzero readings. Both sets are real-analytic hypersurfaces of $\mathcal S\times\mathcal S$, because the points that occur are not critical for $r_H$. The map $(x,y)\mapsto r_H(x)$ from $\mathcal C_A$ or $\mathcal C_B$ to the interval is a proper submersion with fibres $\mathcal S_s\times\mathcal S_{\pm s}$. By Ehresmann's theorem a proper submersion is a locally trivial fibre bundle, and over an interval such a bundle is a product. So by Lemma 6 the group $\mathcal T\times\mathcal T$ permutes the connected components of $\mathcal C_A$ and those of $\mathcal C_B$ transitively. Readings do not change under $\mathcal T$. Let $\mathcal C$ be one component.

**Lemma 9.** Let $\Phi_{x,y}(H')=r_{H'}(x)^2-r_{H'}(y)^2$.

- (a) If $\mathcal C\subset\mathcal C_A$ and $H'\in\mathcal O_H$ satisfies all pairs in $\mathcal C$, then $H'=H$ or $H'=H^\sigma$.
- (b) If $\mathcal C\subset\mathcal C_B$ and $H'\in\mathcal O_H$ satisfies all pairs in $\mathcal C$, then $H'=H$ or $H'=-H$.
- (c) In both cases only the tangent vector $\xi=0$ of $\mathcal O_H$ at $H$ satisfies $d\Phi_{x,y}(\xi)=0$ for all pairs in $\mathcal C$.

*Proof.* The product of the analytic functions $r_{H'}(x)-r_{H'}(y)$ and $r_{H'}(x)+r_{H'}(y)$ vanishes on the connected analytic manifold $\mathcal C$. So one factor vanishes on $\mathcal C$, and by invariance under $\mathcal T\times\mathcal T$ on the whole of $\mathcal C_A$ or $\mathcal C_B$. In both cases, for fixed $y$, the reading $r_{H'}$ is constant on $\mathcal S_s$ for $s$ in the interval. Lemma 7 gives $H'=\alpha H+\beta$.

(a) Lemma 8 gives the claim.

(b) By Lemma 8 $\alpha=\pm1$. If the first factor vanishes, then $\alpha s+\beta=-\alpha s+\beta$ for all $s\in J_B$, which is impossible. So $\alpha s+\beta=-(-\alpha s+\beta)$, hence $\beta=0$.

(c) We have $d\Phi_{x,y}(\xi)=2r_H(x)r_\xi(x)-2r_H(y)r_\xi(y)$ with $r_H(x)=\pm r_H(y)\ne0$. So $r_\xi(x)=\pm r_\xi(y)$ on $\mathcal C$, with the same sign for all pairs. As above, $r_\xi$ is constant on $\mathcal S_s$ for $s$ in the interval. By Lemma 7 $\xi=\alpha H+\beta$ is block diagonal. Its diagonal blocks $P_i\xi P_i$ are zero, so $\xi=0$. $\square$

**Lemma 10 (one more than the dimension).** Let $\mathcal C$ be one of the connected manifolds above and $P\subset\mathcal O_H$ the finite set of operators that satisfy all pairs in $\mathcal C$. For almost every choice of $D+1$ pairs in $\mathcal C$ the elements of $\mathcal O_H$ that satisfy all $D+1$ pairs are exactly those of $P$, and the $D+1$ differentials $d\Phi_{x_i,y_i}$ at $H$ span the cotangent space of $\mathcal O_H$ at $H$.

*Proof.* $\mathcal O_H$ is a real algebraic set of dimension $D$ in the space of self-adjoint matrices, given by the characteristic polynomial, and $\Phi_{x,y}$ is a polynomial function of $H'$. Real algebraic sets have finitely many irreducible components. If $V$ is irreducible and a polynomial $f$ does not vanish identically on $V$, then $\dim(V\cap\lbrace f=0\rbrace)<\dim V$ (Bochnak, Coste and Roy, Section 2.8).

Let $V$ be an algebraic set with $P\subset V\subset\mathcal O_H$. Each irreducible component of $V$ that is not a point of $P$ contains a point $q\notin P$. The analytic function $(x,y)\mapsto\Phi_{x,y}(q)$ is not identically zero on the connected manifold $\mathcal C$, so its zeros form a null set. So for almost every $(x,y)\in\mathcal C$ the largest dimension of the components of $V\cap\lbrace\Phi_{x,y}=0\rbrace$ that are not points of $P$ is smaller than the corresponding dimension for $V$, or there are no such components. Start with $V=\mathcal O_H$ and repeat this $D+1$ times. For almost every first pair, for almost every second pair, and so on, only $P$ is left.

The set of bad choices is the projection of a closed subset of $\mathcal C^{D+1}\times(\mathcal O_H\setminus P)$. This space is a countable union of compact sets, so the set of bad choices is one too, and it is measurable. By Tonelli's theorem it is a null set.

By Lemma 9(c) there are $D$ pairs in $\mathcal C$ whose differentials are linearly independent. The determinant formed with $D$ pairs is an analytic function on the connected manifold $\mathcal C^D$ and is not identically zero. So for almost every choice the first $D$ differentials are independent. $\square$

**Proof of Theorem 3(a) and (d).** $\mathcal O_H$ is a closed manifold of dimension $D\ge1$, so at least $D+1$ pairs are needed by Lemma 5(a). For the converse let $H$ be not mirror-blind. If the spectrum is not symmetric about $m$, use $\mathcal C\subset\mathcal C_A$. By Lemma 9(a) $P=\lbrace H\rbrace$, because $H^\sigma\notin\mathcal O_H$. If the spectrum is symmetric about $m$, then $m\ne0$ and $\lambda_1<0<\lambda_r$. In this case use $\mathcal C\subset\mathcal C_B$. By Lemma 9(b) $P=\lbrace H\rbrace$, because $-H$ has mean $-m\ne m$. By Lemma 10 almost every choice of $D+1$ pairs identifies $H$ and has differentials $d\Phi$ that span. Since $d\Phi_{x_i,y_i}=2r_H(x_i)\thinspace dL_i$ at $H$ with $r_H(x_i)\ne0$, the differential of $L$ is injective, and Lemma 5(b) gives a linear inverse. $\square$

**Proof of Theorem 3(b) and (d).** Let $H$ be mirror-blind. If $m=0$, then $H^\sigma=-H$ has the same absolute readings as $H$. If $m\ne0$, then $0\notin(\lambda_1,\lambda_r)$, and no two readings of elements of $\mathcal O_H$ have opposite strict signs. So a pair is satisfied exactly if the readings are equal, and $r_{H^\sigma}=2m-r_H$. In both cases $\delta_{x,y}(2m-H')=\delta_{x,y}(H')$ for every $H'\in\mathcal O_H$ and every pair.

*At most $D+1$.* Use $\mathcal C\subset\mathcal C_A$ with $P=\lbrace H,H^\sigma\rbrace$. By Lemma 10 and as in the proof of (a) almost every choice of $D+1$ pairs gives a linear bound near $H$. By the invariance of the mismatches it holds near $H^\sigma$, and elsewhere the largest mismatch has a positive minimum.

*At least $D$.* Let $k$ pairs have the properties in (b). Choose signs with $r_H(x_i)=e_ir_H(y_i)$, where $e_i=1$ if $m\ne0$, and put $L_i(H')=r_{H'}(x_i)-e_ir_{H'}(y_i)$. Then $\delta_{x_i,y_i}\le\lvert L_i\rvert$ and

$$
L_i(2m-H')=-L_i(H'). \tag{11}
$$

By Lemma 4(b) the differential of $L$ at $H$ is injective on a space of dimension $D$, so $k\ge D$.

*If $k=D$, then $\omega^D\ne0$.* Let $\Lambda\to Q$ be the real line bundle whose sections are the functions $f$ on $\mathcal O_H$ with $f(2m-H')=-f(H')$. Its first Stiefel–Whitney class is $\omega$. By (11) $L$ is a section $s$ of the bundle $E=\Lambda\oplus\dots\oplus\Lambda$ with $D$ summands. Its zeros satisfy all pairs, so its only zero is the image $q_0$ of $H$. Near $q_0$ the section is, in a trivialization of $E$, a homeomorphism of a ball onto a neighbourhood of $0\in\mathbb R^D$, because $dL$ is injective at $H$. Let $\tau\in H^D(E,E\setminus0;\mathbb F_2)$ be the Thom class. Then $s^\ast\tau$ is not zero in $H^D(Q,Q\setminus q_0;\mathbb F_2)$. For the closed connected manifold $Q$ this group maps isomorphically to $H^D(Q;\mathbb F_2)$. The image of $s^\ast\tau$ there is the top Stiefel–Whitney class of $E$, which is $\omega^D$ by the Whitney formula. So $\omega^D\ne0$.

*If $m=0$ and all $r_H(x_i)$ are nonzero.* The functions $\Phi_{x_i,y_i}$ are invariant under $H'\mapsto-H'$ and define a smooth map $F:Q\to\mathbb R^k$. Its only zero is $q_0$, and $d\Phi_{x_i,y_i}=2r_H(x_i)\thinspace dL_i$ at $H$, so its differential there is injective. By Theorem 1(a) $k\ge D+1$. $\square$

## 8. Mirror-blind gates for which $D$ pairs are enough

This section proves the first two statements of Theorem 3(c).

**One qubit.** Let $H=m+d\thinspace v_0\cdot\vec\sigma$ on $\mathbb C^2$ with a unit vector $v_0\in\mathbb R^3$, the vector $\vec\sigma$ of Pauli matrices and $d>0$. The reading of $m+d\thinspace v\cdot\vec\sigma$ at $x$ is $m+d\langle v,\hat x\rangle$, where $\hat x\in S^2$ is the Bloch vector of $x$. The orbit is the sphere of all $v$, and $D=2$. $H$ is mirror-blind exactly for $m=0$ or $\lvert m\rvert\ge d$. By Theorem 3(b) at least two pairs are needed.

For $\lvert m\rvert\ge d$ the mismatch is $d\lvert\langle v,\hat x-\hat y\rangle\rvert$. Two pairs for which the vectors $\hat x_i-\hat y_i$ are linearly independent and orthogonal to $v_0$ are satisfied only by $v=\pm v_0$, with a linear bound.

For $m=0$ let $v_0=e_3$, and compare $(1,1)$ with $(1,i)$ and with $(5,3+4i)$. The Bloch vectors are $e_1$, $e_2$ and $\frac15(3e_1+4e_2)$. The mismatches are $d\lvert\lvert v_1\rvert-\lvert v_2\rvert\rvert$ and $d\lvert\lvert v_1\rvert-\frac15\lvert3v_1+4v_2\rvert\rvert$. If both vanish, then $v_1^2=v_2^2$ and $v_1v_2=0$, so $v_1=v_2=0$. Both mismatches are homogeneous of degree 1 in $(v_1,v_2)$, so the larger one is at least a constant times $\lvert(v_1,v_2)\rvert$. This is a linear bound for the distance of $v$ from $\pm e_3$. All readings at the reference are zero here, in agreement with the last statement of Theorem 3(b).

**Real $3\times3$ matrices.** Let the eigenvalues be $m-d,m,m+d$ with $\lvert m\rvert\ge d>0$, and let $H=m+d\thinspace \mathrm{diag}(1,0,-1)$. Here $D=3$. Take the pairs

$$
(e_1+e_2,\ e_1-e_2),\qquad(e_2+e_3,\ e_2-e_3),\qquad\bigl((1,0,-1),\ (1,-4,1)\bigr).
$$

Write an element of the orbit as $m+dK$. These are the matrices with $\mathrm{tr}K=0$, $\det K=0$ and $\mathrm{tr}K^2=2$. A pair is satisfied exactly if the readings of $K$ are equal. For the three pairs this means $K_{12}=0$, $K_{23}=0$ and $4K_{11}-8K_{22}+4K_{33}-10K_{13}+4K_{12}+4K_{23}=0$. With $\mathrm{tr}K=0$ the last equation becomes $K_{13}=-\frac65K_{22}$. Then $\det K=K_{22}(K_{11}K_{33}-\frac{36}{25}K_{22}^2)$. Since $K_{11}K_{33}\le\frac14(K_{11}+K_{33})^2=\frac14K_{22}^2$, the determinant vanishes only for $K_{22}=0$. Then $K_{13}=0$ and $K=\pm\mathrm{diag}(1,0,-1)$. The tangent space at the reference consists of the symmetric matrices with zero diagonal, and on it the three linear forms are independent. The readings $m+\frac d2$, $m-\frac d2$ and $m$ of $H$ at the three pairs are nonzero. So, as in the proof of Lemma 5(b), there is a linear bound near $H$, by symmetry also near $H^\sigma$, and by compactness on the whole orbit. The least number is $D=3$ by Theorem 3(b).

**Bounds without a linear inverse.** Suppose that the spectrum is symmetric about $m$ and that $\omega^e\ne0$. The bundle $\Lambda$ of Section 7 exists for every such $H$. For any $k\le e$ pairs the functions $r_{H'}(x_i)-r_{H'}(y_i)$ are $k$ sections of $\Lambda$. They have a common zero, since otherwise the sum of $k$ copies of $\Lambda$ would have a section without zeros and $\omega^k$ would be 0. With $H'$ also $2m-H'$ is a common zero. So at least $e+1$ pairs are needed to identify any $H$ with symmetric spectrum in $\mathcal O_H$, with whatever exponent. For one qubit with $0<\lvert m\rvert<d$ we have $Q=\mathbb{RP}^2$ and $e=2$, so three pairs are needed even without a linear inverse. For real $3\times3$ matrices with eigenvalues $m-d,m,m+d$ and $0<\lvert m\rvert<d$ four are needed. Indeed three pairs with equal readings impose three linear conditions on the 5-dimensional space of symmetric $K$ with trace 0. On the remaining space of dimension at least 2 the cubic form $\det K$ has a zero $K\ne0$. After scaling, $m\pm dK$ are two solutions.

## 9. Other gates of the same kind on $\mathbb R^4$

Let $H_{p,q}(Z)=pI-qL_aR_b$ with $Z=ab^{\mathsf T}$, unit pure $a,b$ and $q\ne0$. The eigenvalues are $p\pm q$, each with multiplicity 2, the reading is $p+q\langle Z,U_x\rangle$, and $2m-H_{p,q}(Z)=H_{p,q}(-Z)$. Section 38.12.6 has $p=\frac14$, $q=\frac34$. For $p=q=\frac12$ the operators are the orthogonal projections onto planes, and the mirror image is the projection onto the orthogonal complement.

**Theorem 11.** Let $p$ and $q\ne0$ be real numbers and let $\mathcal M_{p,q}$ be the set of all $H_{p,q}(Z)$.

- (a) For any three pairs uncountably many elements of $\mathcal M_{p,q}$ satisfy all three.
- (b) For $0<\lvert p\rvert<\lvert q\rvert$ the least number of pairs that identify an element with a linear inverse is 5. For $p=0$ and for $\lvert p\rvert\ge\lvert q\rvert$ the operators $H_{p,q}(Z)$ and $H_{p,q}(-Z)$ satisfy the same pairs. The least number of pairs that identify an element up to this ambiguity with a linear inverse is again 5.
- (c) Let $p=0$ or $\lvert p\rvert\ge\lvert q\rvert$, and let the reference be $pI-qL_kR_k$. For $p=0$, $q=-1$ this is the gate $x\mapsto kxk$. The four pairs obtained from $(5+i,\thinspace 11+2i-j-2k)$ by conjugation with $1,i,j,k$, namely

$$
(5+i,\,11+2i-j-2k),\quad(5+i,\,11+2i+j+2k),\quad(5-i,\,11-2i-j+2k),\quad(5-i,\,11-2i+j-2k),
$$

are satisfied only by $Z=\pm kk^{\mathsf T}$. The bound (1), with the distance to the nearer of these two operators on the left, holds with $\alpha=\frac12$. No four pairs have it with a larger exponent.

*Proof of (a).* The proof of Theorem 2(a) applies, since it only uses pairs of equal readings.

*Proof of (b).* For $0<\lvert p\rvert<\lvert q\rvert$ the operator is not mirror-blind, and Theorem 3(a) applies with $D=4$. In the other cases it is mirror-blind, and $Q=\mathbb{RP}^2\times\mathbb{RP}^2$. The orbit is $(S^2\times S^2)/\pm$ with a simultaneous sign, so a loop in $Q$ lifts to a closed loop in the orbit exactly if it changes both signs or none. Hence $\omega=\mathsf x+\mathsf y$ in $H^\ast(Q;\mathbb F_2)=\mathbb F_2[\mathsf x,\mathsf y]/(\mathsf x^3,\mathsf y^3)$, and $\omega^4=6\mathsf x^2\mathsf y^2=0$. Theorem 3(b) gives $D+1=5$. This also proves the last statement of Theorem 3(c).

For $p=0$ and the reference $x\mapsto kxk$ an explicit set compares $1-j-k$ with $1+i-j$, $1+i+k$, $2-i-j$, $2+3i+j-k$ and $3-i-2j-k$. The certificate is that of Section 5 without the variable $s$. The 31 other branches are empty in degree 3, and the reference branch has one projective solution and a differential of rank 4.

*Proof of (c), equal readings.* Let $U_x$ and $U_y$ belong to the first pair and let

```math
M=65(U_x-U_y)=\begin{pmatrix}5&-20&15\\24&3&-5\\-7&1&0\end{pmatrix}.
```

Conjugation of both vectors by $i$, $j$ or $k$ replaces $M$ by $\Phi M\Phi$ with $\Phi=\mathrm{diag}(1,-1,-1)$, $\mathrm{diag}(-1,1,-1)$ or $\mathrm{diag}(-1,-1,1)$. So in the four equations $a^{\mathsf T}\Phi M\Phi b=0$ the diagonal terms always have the sign $+$, and the terms with the indices $\lbrace1,2\rbrace$, $\lbrace1,3\rbrace$, $\lbrace2,3\rbrace$ have the signs of three different nontrivial characters of a group of order 4. By the independence of characters the four equations are equivalent to

```math
\begin{gathered}
M_{11}a_1b_1+M_{22}a_2b_2=0,\qquad M_{12}a_1b_2+M_{21}a_2b_1=0,\\
M_{13}a_1b_3+M_{31}a_3b_1=0,\qquad M_{23}a_2b_3+M_{32}a_3b_2=0 .
\end{gathered}\tag{12}
```

We use that all entries except $M_{33}=0$ are nonzero, that $M_{12}M_{23}M_{31}+M_{21}M_{13}M_{32}=-340\ne0$, and that $M_{11}M_{22}M_{12}M_{21}=-7200<0$.

- Let $a_3\ne0$ and $b_3\ne0$, and scale to $a_3=b_3=1$. The last two equations give $b_1=-\frac{M_{13}}{M_{31}}a_1$ and $b_2=-\frac{M_{23}}{M_{32}}a_2$. The second equation becomes $(M_{12}M_{23}M_{31}+M_{21}M_{13}M_{32})a_1a_2=0$, so $a_1a_2=0$. The first one becomes $\frac{M_{11}M_{13}}{M_{31}}a_1^2+\frac{M_{22}M_{23}}{M_{32}}a_2^2=0$, so $a_1=a_2=0$ and $b_1=b_2=0$. This is $Z=\pm kk^{\mathsf T}$.
- If exactly one of $a_3,b_3$ is zero, say $a_3=0$, then the last two equations give $a_1=a_2=0$, which is impossible.
- Let $a_3=b_3=0$. If one of $a_1,a_2,b_1,b_2$ is zero, the first two equations force $a=0$ or $b=0$. Otherwise put $t=a_2/a_1$ and $u=b_2/b_1$. Then $M_{11}+M_{22}tu=0$ and $M_{12}u+M_{21}t=0$, so $t^2=M_{11}M_{12}/(M_{22}M_{21})<0$, which is impossible.

For $\lvert p\rvert\ge\lvert q\rvert$ all readings have one weak sign, and a pair is satisfied exactly if the readings are equal. So this case is complete.

*Proof of (c), opposite readings for $p=0$.* Now a pair may also be satisfied by opposite readings. Number the four pairs by the elements $1,i,j,k$ of a group of order 4 in which the product of two of the letters $i,j,k$ is the third one and every square is 1. A branch is given by $\varepsilon_g\in\lbrace0,1\rbrace$ for each $g$, where $\varepsilon_g=1$ means opposite readings. Let $N_g$ be the matrix $65\thinspace \Phi_g(U_x\mp U_y)\Phi_g$ of the $g$-th equation. The branch with all $\varepsilon_g=0$ is done. For the other 15 use the quadratic form

$$
\mathcal Q(Z)=\mathrm{tr}(Z^2)-(\mathrm{tr}Z)^2=2\sum_{i<j}(Z_{ij}Z_{ji}-Z_{ii}Z_{jj}),
$$

which vanishes on matrices of rank one. It has signature $(5,4)$. Indeed it is $\lvert Z\rvert^2$ on symmetric matrices of trace 0, $-\lvert Z\rvert^2$ on antisymmetric matrices and $-6t^2$ at $tI$, and these three spaces are orthogonal for $\mathcal Q$. The equation $\langle Z,N\rangle=0$ says that $Z$ is $\mathcal Q$-orthogonal to $N^{\mathsf T}-\frac12(\mathrm{tr}N)I$. For these vectors the Gram matrix of $\mathcal Q$ has the entries $\Gamma_{gh}=\mathrm{tr}(N_gN_h)-\frac12\mathrm{tr}(N_g)\mathrm{tr}(N_h)$. If $\Gamma$ is negative definite, then the four vectors span a negative definite space of dimension 4. By the signature its $\mathcal Q$-orthogonal complement is positive definite and contains no matrix of rank one. So the branch is empty.

The number $\frac12\Gamma_{gh}$ depends only on $\varepsilon_g$, $\varepsilon_h$ and the product $gh$:

| $\varepsilon_g,\varepsilon_h$ | $gh=1$ | $gh=i$ | $gh=j$ | $gh=k$ |
| --- | ---: | ---: | ---: | ---: |
| $0,0$ | $-589$ | $581$ | $381$ | $-369$ |
| $1,1$ | $-13694$ | $-12524$ | $-8324$ | $-9074$ |
| $0,1$ or $1,0$ | – | $-966$ | $-466$ | $284$ |

Replacing $(a,b)$ by $(\Phi_ha,\Phi_hb)$ moves the pattern $\varepsilon$ by the group element $h$. So one pattern from each orbit is enough. The leading principal minors of $\frac12\Gamma$, with rows in the order $1,i,j,k$, are

| $\varepsilon$ | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: |
| $1000$ | $-13694$ | $7132610$ | $-2540828800$ | $29228688000$ |
| $1100$ | $-13694$ | $30675060$ | $-10674420300$ | $142426368000$ |
| $1010$ | $-13694$ | $7132610$ | $-51190972300$ | $15003550368000$ |
| $1001$ | $-13694$ | $7132610$ | $-2540828800$ | $15144922368000$ |
| $0111$ | $-589$ | $7132610$ | $-54372884800$ | $68416111728000$ |
| $1111$ | $-13694$ | $30675060$ | $-235616572800$ | $310216531968000$ |

The signs alternate and begin with $-$, so all these matrices are negative definite.

*Proof of (c), the exponent.* Let $\eta$ be the largest mismatch. At the reference all readings are $p+\frac{12}{13}q\ne0$. So near the reference the mismatches are $\frac{\lvert q\rvert}{65}\lvert a^{\mathsf T}\Phi M\Phi b\rvert$, and each left side in (12) is at most $C\eta$. Scale to $a_3=b_3=1$. As in the first case above, $\lvert a_1a_2\rvert\le C\eta$ and $\lvert\mu_1a_1^2+\mu_2a_2^2\rvert\le C\eta$ with $\mu_1,\mu_2\ne0$. The quadratic map $(a_1a_2,\mu_1a_1^2+\mu_2a_2^2)$ vanishes only at $0$, so its norm is at least a positive constant times $a_1^2+a_2^2$. Hence $\lvert a_1\rvert,\lvert a_2\rvert,\lvert b_1\rvert,\lvert b_2\rvert\le C\sqrt\eta$. Away from the two solutions $\eta$ has a positive minimum. If four pairs had the bound with $\alpha>\frac12$, then by Lemma 4(b) the differential of $L$ at the reference would be injective. The argument in Section 7 for $k=D$ would give $\omega^4\ne0$, which is false. $\square$

**The products of the 64 letters.** The compositions of the letters $x\mapsto gxh$ of Section 38.18 are the 288 maps $x\mapsto gxh$ with $g,h$ among the 24 Hurwitz units, where $(g,h)$ and $(-g,-h)$ give the same map. By Section 2 the symmetric part is $\mathrm{Re}(g)\mathrm{Re}(h)I+L_{g'}R_{h'}$ with the pure parts $g',h'$. This gives the following table. The numbers count pairs that identify the symmetric part of the map, up to the ambiguity in Theorem 11 when $p=0$.

| $\lvert\mathrm{Re}\thinspace g\rvert,\lvert\mathrm{Re}\thinspace h\rvert$ | Maps | Type | Least number with linear inverse | Least number |
| --- | ---: | --- | :---: | :---: |
| $\frac12,\frac12$ | 128 | $\lvert p/q\rvert=\frac13$ | 5 | 4 |
| $0$ and $\frac12$ | 96 | $p=0$, up to $\pm Z$ | 5 | 4 |
| $0,0$ | 18 | $p=0$, up to $\pm Z$ | 5 | 4 |
| $1$ and $\frac12$ | 32 | all readings are $\frac12$ or all are $-\frac12$ | impossible | impossible |
| $1$ and $0$ | 12 | all readings are $0$ | impossible | impossible |
| $1,1$ | 2 | $\pm I$, no other rotated copy | – | – |

In the fourth and fifth row all rotated copies have the same constant reading, so no comparison distinguishes them. In the first three rows a rotation of $\mathbb R^4$, whose entries may be irrational, carries the explicit sets above to any other reference of the same type. A reading of the opposite sign does not change any comparison.

## 10. What remains open

- For $0<\lvert p/q\rvert<1$ and $\lvert p/q\rvert\ne\frac13$ the least number of pairs that identify $pI-qL_aR_b$ without a condition on the exponent is 4 or 5. This note does not decide which.
- For mirror-blind gates with $\omega^D\ne0$ the choice between $D$ and $D+1$ in Theorem 3(b) is settled only for $\mathbb C^2$ and for the real $3\times3$ matrices in Theorem 3(c). For real $3\times3$ matrices with eigenvalues $-d,0,d$ it is open whether three pairs with some readings equal to zero are enough.
- The constants $C$ are not computed.

## 11. Relation to earlier work

- **The parity bound.** Theorem 1 is a form of the classical fact that a map from a closed $n$-manifold to $\mathbb R^n$ has degree 0. See J. Milnor, *Topology from the Differentiable Viewpoint* (1965), §4, and V. Guillemin and A. Pollack, *Differential Topology* (1974), Chapter 2, §4. The proof uses invariance of domain and the fundamental class modulo 2, which are Theorems 2B.3 and 3.26 of A. Hatcher, *Algebraic Topology* (2002).
- **Other tools.** The Thom class and the top Stiefel–Whitney class are in J. Milnor and J. Stasheff, *Characteristic Classes* (1974), §§8 and 9. The dimension of real algebraic sets is in J. Bochnak, M. Coste and M.-F. Roy, *Real Algebraic Geometry* (1998), Section 2.8. Choosing one more generic function than the dimension is a standard argument.
- **Identifying quantum states.** The question how many measurements determine a state from a given family has been studied in detail. S. Flammia, A. Silberfarb and C. Caves (*Found. Phys.* 35 (2005), 1985–2006, [doi:10.1007/s10701-005-8658-z](https://doi.org/10.1007/s10701-005-8658-z)) show that $2d$ outcomes are the minimum for determining almost all pure states of a $d$-dimensional system. Theorem 1 gives the same lower bound for a linear inverse at a single pure state. The pure states form a manifold of dimension $2d-2$, so at least $2d-1$ numbers are needed. The probabilities of the outcomes add up to 1, so this means at least $2d$ outcomes. T. Heinosaari, L. Mazzarella and M. Wolf (*Commun. Math. Phys.* 318 (2013), 355–374, [doi:10.1007/s00220-013-1671-8](https://doi.org/10.1007/s00220-013-1671-8)) ask that any two states of the family are distinguished and obtain lower bounds from theorems on embeddings. M. Kech, P. Vrana and M. Wolf (*J. Phys. A* 48 (2015), 265303, [arXiv:1503.00506](https://arxiv.org/abs/1503.00506)) show that a measurement which distinguishes all states of a family keeps this property under small changes exactly when it embeds the family smoothly (Theorem III.3). They also treat states with fixed spectrum, that is, unitary orbits.
- **The book.** Section 38.12.6 gives five pairs for its gate, with a certificate. It does not say whether five can be lowered.

Here only one reference has to be told apart from all others, so the bound comes from a degree and not from an embedding theorem. The measurements are comparisons of absolute values, which are not linear in the gate. We found no source for the exact numbers in Theorems 2, 3 and 11, for the class of mirror-blind gates, or for the explicit sets of four and five pairs. The search was short, and no priority is claimed. All theorems are written proofs, with the finite computations named in Sections 5 and 9. No machine-checked version is cited.

## 12. Finite checks

The program [comparisons-that-identify-a-gate.py](comparisons-that-identify-a-gate.py) uses only the Python standard library and exact arithmetic, reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/comparisons-that-identify-a-gate.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `56 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 2 seconds of processor time.

| Statement | What is checked |
| --- | --- |
| Formula (2) | computed from quaternion products for the reference and one more gate at 255 integer vectors; the change of coordinates in Section 6 |
| Theorem 2(c) | all 32 branches for both sets of five pairs, with ranks modulo $2^{31}-1$; the pairs of Section 38.12.6 are rebuilt from the parameters printed there and compared with their integer vectors; the rank of the differential |
| Theorem 2(d) | the relations (4) as polynomial identities; equations (5) and (6); identities (7) to (10) as identities of quadratic forms, together with the fact that the parameters describe all solutions of the linear equations; all minors and discriminants; the cases with two and three $B$'s; the rank 2 of the differential |
| Theorem 3 | $\mathrm{diag}(-1,-1,2)$ on $\mathbb R^3$ with $D=2$: three explicit pairs that identify it with a linear inverse, all 8 branches; the linear algebra of the two examples in Section 8 |
| Theorem 11 | the five pairs for $p=0$, all 32 branches; for the four pairs the matrix $M$, the two sign conditions, the table of Gram entries, the minors, and that all 15 Gram matrices are negative definite; $(\mathsf x+\mathsf y)^4=0$ |
| Section 9 | the 288 maps, their six classes and their symmetric parts |

Theorem 2(c) and the explicit set of five in Section 9 rest on this computation. The rank computations are complete finite proofs for these sets, because ranks modulo a prime are used only as lower bounds for the ranks over $\mathbb Q$. The existence of five pairs also follows from Theorem 3 without a computer. The example $\mathrm{diag}(-1,-1,2)$ in the table above also rests on it and is not used elsewhere. In all other places the computation repeats steps that are proved in the text.

The program does not check Theorem 1, Lemmas 4 to 10, the lower bounds, the choice of random pairs in Theorem 3(d) or the constants in the error bounds. These rest on the written proofs.
