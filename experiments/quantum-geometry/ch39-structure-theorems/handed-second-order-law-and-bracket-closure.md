# A second-order law on the three-sphere that differs from its mirror image, and Lie algebras in which X, Y, [X,Y] close

On the group $S^3$ of unit quaternions consider a rule that computes the next state from the last two states and a context point: continue the step, then turn by an angle that depends on the context. This note proves that such a rule from Chapter 39 of *Geometric Intuition for Quantum Computing* commutes with all rotations of $S^3$ but with no reflection. Its mirror image is a different rule, obtained by reading all products from right to left. In coordinates one coefficient out of four changes its sign. The reason is the choice of a one-sided translation for transporting the turn. Among the continuous transports that commute with rotations, the Levi-Civita transport is the only one without a preferred hand. A second result concerns the statement "two directions and their commutator make three". Among all real Lie algebras of dimension at least 2 it characterizes $\mathfrak{su}(2)$, and no metric, compactness or finite dimension is assumed. The algebras for which the span is closed, but may be smaller, are listed completely.

## 1. The question

[Section 39.5](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s28-dyad-relation-future-and-second-order-field.md) of the book defines a model in two items.

1. *Closure.* At a point of $S^3$ any two non-collinear tangent directions together with their commutator span the three-dimensional tangent space ("$2+1=3$").
2. *Dynamics.* The future state $x_{t+1}$ is computed from $x_{t-1}$, $x_t$ and a context point by the formula of Section 2 below. The section states that this law commutes with $SO(4)$.

That the commutator is orthogonal to both directions is also used in [Section 39.1](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s24-axiom-omega-origin-free-ternary-comparison-closure.md), where it rules out noncommutative models of dimension 1 and 2. The reading $\kappa(x,y)=\frac{1+\langle x,y\rangle}2$ of the model is invariant under all of $O(4)$. So three questions arise.

- Does the law commute with the reflections in $O(4)$ too? If not, what is its mirror image, and can the axioms of the structure tell the two apart?
- Which ingredient of the law is responsible, and is there a variant without a preferred hand?
- What does the closure $2+1=3$ say about the group, if nothing else is known?

## 2. Definitions

**Quaternions.** $S^3$ is the group of unit quaternions in $\mathbb H=\mathbb R^4$, oriented by $(1,\mathbf i,\mathbf j,\mathbf k)$, with the round metric of radius 1. The *transfer* is $[x,y,z]=xy^{-1}z$ and its *reversal* is $[x,y,z]^{\mathrm{rev}}=[z,y,x]$. We use $SO(4)=\lbrace z\mapsto pzq^{-1}:p,q\in S^3\rbrace$. The map $\iota(z)=z^{-1}=\bar z$ lies in $O(4)$ and has determinant $-1$.

For $g\in SO(4)$ and for $\sigma\in O(4)$ with $\det\sigma=-1$,

$$
g[x,y,z]=[gx,gy,gz],\qquad\sigma[x,y,z]=[\sigma x,\sigma y,\sigma z]^{\mathrm{rev}}. \tag{1}
$$

The first holds because $pxq^{-1}(pyq^{-1})^{-1}pzq^{-1}=pxy^{-1}zq^{-1}$. For $\iota$ the second is $z^{-1}yx^{-1}=[\iota z,\iota y,\iota x]$, and every $\sigma$ is $g\iota$ with $g\in SO(4)$.

**The star of three vectors.** For $a,b,c\in\mathbb R^4$ let $\star(a,b,c)$ be the vector with $\langle\star(a,b,c),v\rangle=\det(a,b,c,v)$ for all $v$. It is orthogonal to $a,b,c$, and

$$
\star(Qa,Qb,Qc)=\det(Q)\,Q\star(a,b,c)\quad(Q\in O(4)),\qquad\lvert\star(a,b,c)\rvert^2=\det\Gamma, \tag{2}
$$

where $\Gamma$ is the Gram matrix of $(a,b,c)$. The first follows from $\det(Qa,Qb,Qc,Qv)=\det Q\det(a,b,c,v)$. For the second put $N=\star(a,b,c)$. Then $\det(a,b,c,N)=\lvert N\rvert^2$. The Gram determinant of $(a,b,c,N)$ is $\det\Gamma\cdot\lvert N\rvert^2$ and also $\lvert N\rvert^4$. If $N=0$, the vectors $a,b,c$ are dependent and $\det\Gamma=0$.

**The law.** Let $x_-,x_0,y\in S^3$ (past, present, context) with $x_-\ne-x_0$ and $y\ne-x_0$, and let $\eta\in\mathbb R$. Put $w=-\operatorname{Log}_{x_0}(x_-)$, $c=\operatorname{Log}_{x_0}(y)$, $\theta=\lvert w\rvert\in[0,\pi)$ and

$$
\Omega=\eta(\lvert w\rvert^2c-\langle w,c\rangle w),\qquad x_{\mathrm{free}}=[x_0,x_-,x_0],\qquad F(x_-,x_0,y)=[x_{\mathrm{free}},x_0,\exp_{x_0}\Omega].
$$

The point $x_{\mathrm{free}}=\exp_{x_0}(w)$ continues the step with the same length and direction. The vector $\Omega$, here called the *kick*, is tangent at $x_0$ and orthogonal to $w$. For $\theta>0$ it is $\eta\theta^2c_\perp$, where $c_\perp$ is the part of $c$ orthogonal to $w$. Put $\varphi=\lvert\Omega\rvert$ and, if $\varphi>0$, $n=\Omega/\varphi$. The triple $(x_-,x_0,y)$ is linearly independent if and only if $\theta>0$ and $c_\perp\ne0$.

The *reversed law* $F^{\mathrm{rev}}$ is $F$ with every transfer replaced by its reversal. Since $x_{\mathrm{free}}$ is symmetric, $F^{\mathrm{rev}}=[\exp_{x_0}\Omega,x_0,x_{\mathrm{free}}]$.

**Closure.** For a real Lie algebra $\mathfrak g$ of any dimension, finite or infinite, consider the conditions

- (C) for all $X,Y\in\mathfrak g$ the span of $X,Y,[X,Y]$ is a subalgebra;
- (C₃) for all linearly independent $X,Y\in\mathfrak g$ the span of $X,Y,[X,Y]$ is a subalgebra of dimension 3.

## 3. Results

**Theorem 1 (the law and its mirror image).** Let $\eta\ne0$, let $x_-,x_0,y$ be linearly independent, $N=\star(x_-,x_0,y)$ and $\nu=\operatorname{sgn}(\eta)N/\lvert N\rvert$.

1. The law and its reversal are

$$
\begin{aligned}
F&=\cos\varphi\,x_{\mathrm{free}}+\sin\varphi\,(\cos\theta\,n+\sin\theta\,\nu),\\
F^{\mathrm{rev}}&=\cos\varphi\,x_{\mathrm{free}}+\sin\varphi\,(\cos\theta\,n-\sin\theta\,\nu).
\end{aligned}
$$

If the triple is dependent or $\eta=0$, then $F=F^{\mathrm{rev}}=x_{\mathrm{free}}$.

2. Let $a=\langle x_-,x_0\rangle=\cos\theta$, $b=\langle x_0,y\rangle=\cos\chi$, $e=\langle x_-,y\rangle$, $D=1-a^2-b^2-e^2+2abe$ and $\psi=\eta\theta^2\frac{\chi}{\sin\chi}\frac{\sqrt D}{\sin\theta}$, so that $\lvert\psi\rvert=\varphi$. Then $F=\alpha x_-+\beta x_0+\gamma y+\delta N$ and $F^{\mathrm{rev}}=\alpha x_-+\beta x_0+\gamma y-\delta N$ with

$$
\delta=\frac{\sin\theta\sin\psi}{\sqrt D},\quad\gamma=a\delta,\quad\alpha=-\cos\psi+\frac{a(ab-e)}{1-a^2}\delta,\quad\beta=2a\cos\psi+\frac{a(ae-b)}{1-a^2}\delta .
$$

3. $gF(x_-,x_0,y)=F(gx_-,gx_0,gy)$ for $g\in SO(4)$, and $\sigma F(x_-,x_0,y)=F^{\mathrm{rev}}(\sigma x_-,\sigma x_0,\sigma y)$ for $\sigma\in O(4)$ with $\det\sigma=-1$.
4. The spherical distance of $F$ from the great 2-sphere through $x_-,x_0,y$ is $\arcsin(\sin\theta\lvert\sin\varphi\rvert)$, and $\lvert F-F^{\mathrm{rev}}\rvert=2\sin\theta\lvert\sin\varphi\rvert$.
5. $\delta=0$ if and only if $\varphi\in\pi\mathbb Z$, and then $F=\pm x_{\mathrm{free}}$. Independent triples with $\varphi\in\pi\mathbb Z$ exist if and only if $\lvert\eta\rvert>1/\pi^2$. So for $0<\lvert\eta\rvert\le1/\pi^2$ the law leaves the great 2-sphere of every independent triple.

**Theorem 2 (what equivariance allows).** Let $\mathcal X$ be the set of linearly independent triples $x=(x_1,x_2,x_3)$ in $S^3$, or a subset that is stable under $O(4)$, and let $G:\mathcal X\to S^3$ be a map.

1. $G$ commutes with $SO(4)$ if and only if $G(x)=\alpha x_1+\beta x_2+\gamma x_3+\delta\star(x_1,x_2,x_3)$ with functions $\alpha,\beta,\gamma,\delta$ of the Gram matrix $\Gamma$ of $x$. These functions are unique. The only constraint on them is $(\alpha,\beta,\gamma)\Gamma(\alpha,\beta,\gamma)^T+\delta^2\det\Gamma=1$.
2. Let $G$ commute with $SO(4)$. On all of $\mathcal X$, and on each single $O(4)$-orbit, the following are equivalent: $G$ commutes with $O(4)$; $\delta=0$; $G(x)$ lies in the great 2-sphere through $x_1,x_2,x_3$. The mirror image $\sigma^{-1}G(\sigma x)$, $\det\sigma=-1$, has the coefficients $(\alpha,\beta,\gamma,-\delta)$.
3. On linearly dependent triples every map that commutes with $SO(4)$ takes values in the span and commutes with $O(4)$.

The same holds for $S^{d-1}$, $SO(d)\subset O(d)$ and $(d-1)$-tuples, for every $d\ge2$.

Two consequences:

- For $\eta\ne0$ the law $F$ commutes with $SO(4)$ but not with $O(4)$.
- A map on triples that commutes with all bijections of $S^3$ preserving $\kappa$ stays in the great 2-sphere of its arguments. So $F$ with $\eta\ne0$ cannot be defined from the reading $\kappa$ alone.

**Proposition 3 (the axioms do not see the hand).** Let $M$ carry a transfer with $[x,x,z]=z$, $[x,z,z]=x$, $[[x,y,z],u,v]=[x,y,[z,u,v]]$, and a symmetric function $\kappa$ that is invariant under $x\mapsto[x,u,v]$ and $x\mapsto[u,v,x]$. Let $o\in M$ and $J(x)=[o,x,o]$.

- (i) $J$ is an isomorphism from $(M,[\cdot,\cdot,\cdot],\kappa)$ to $(M,[\cdot,\cdot,\cdot]^{\mathrm{rev}},\kappa)$. So every condition on a transfer and a reading that is invariant under isomorphism holds for one of the two if and only if it holds for the other. On $S^3$ the law formed from the reversed transfer is $F^{\mathrm{rev}}$.
- (ii) On $S^3$ every $\sigma\in O(4)$ with $\det\sigma=-1$ is an isomorphism from $(S^3,\kappa,F)$ to $(S^3,\kappa,F^{\mathrm{rev}})$. So a condition on the reading and the law that is invariant under isomorphism and does not mention the transfer cannot separate $F$ from $F^{\mathrm{rev}}$.

A condition that mentions both the transfer and the law can separate them, for example the defining formula of $F$ itself. In this sense the choice of $F$ over its mirror image is an additional datum.

**Theorem 4 (transports without a preferred hand).** A *transport* on $S^3$ is a family of linear isometries $P_{q\leftarrow p}:T_pS^3\to T_qS^3$ for $q\ne-p$ that is continuous in $(p,q)$, satisfies $P_{p\leftarrow p}=1$ and commutes with $SO(4)$, that is, $gP_{q\leftarrow p}g^{-1}=P_{gq\leftarrow gp}$. Its reversal is $\sigma^{-1}P_{\sigma q\leftarrow\sigma p}\sigma$ with $\det\sigma=-1$, which does not depend on $\sigma$. Examples are the left translation $L:v\mapsto qp^{-1}v$, the right translation $R:v\mapsto vp^{-1}q$ and the Levi-Civita transport $P^0$ along the shortest geodesic.

1. Transports correspond to continuous functions $\alpha:[0,\pi)\to\mathbb R$ with $\alpha(0)=0$. At distance $\theta>0$ the transport maps the unit direction of the geodesic from $p$ to $q$ to its continuation at $q$, and it turns the plane $\lbrace p,q\rbrace^\perp$ by the angle $\alpha(\theta)$. The transports $L,R,P^0$ have $\alpha(\theta)=\theta,-\theta,0$.
2. Reversal is $\alpha\mapsto-\alpha$. So the Levi-Civita transport is the only transport that equals its reversal, equivalently the only one that commutes with $O(4)$.
3. The transports with $P_{r\leftarrow q}P_{q\leftarrow p}=P_{r\leftarrow p}$ for all $p,q,r$ in this order on a geodesic of length less than $\pi$ are those with $\alpha(\theta)=s\theta$, $s\in\mathbb R$.
4. Moving the kick with $P$ gives the law $F_P=\exp_{x_{\mathrm{free}}}(P_{x_{\mathrm{free}}\leftarrow x_0}\Omega)$. For $\varphi>0$ it is $\cos\varphi\,x_{\mathrm{free}}+\sin\varphi(\cos\alpha(\theta)\,n+\sin\alpha(\theta)\,\nu)$. So $F_L=F$, $F_R=F^{\mathrm{rev}}$ and

$$
F_{P^0}=\cos\varphi\,x_{\mathrm{free}}+\sin\varphi\,n=[x_0,\exp_{x_-}(-\Omega),x_0], \tag{3}
$$

where on the right $\Omega$ is read as the same vector of $\mathbb R^4$, which is tangent to $S^3$ at $x_-$ too. The law $F_{P^0}$ commutes with $O(4)$, stays in the great 2-sphere of its arguments and uses one transfer, while $F$ uses two.

**Theorem 5 (every Lie group).** Let $G$ be a Lie group with $[x,y,z]=xy^{-1}z$ and $\iota(x)=x^{-1}$.

1. $\iota$ is an isomorphism from $(G,[\cdot,\cdot,\cdot])$ to $(G,[\cdot,\cdot,\cdot]^{\mathrm{rev}})$.
2. Let $\nabla^0$ be the connection with $\nabla^0_XY=\frac12[X,Y]$ for left-invariant fields. The affine connections invariant under all left and right translations are $\nabla^0+S$ with $S$ a bi-invariant tensor field of type $(1,2)$, that is, an $\operatorname{Ad}(G)$-invariant bilinear map $\mathfrak g\times\mathfrak g\to\mathfrak g$. Moreover $\iota_\ast(\nabla^0+S)=\nabla^0-S$. So $\nabla^0$ is the only bi-invariant connection that does not change when the transfer is reversed. The connections whose parallel transport is left translation, respectively right translation, are $S=-\frac12[\cdot,\cdot]$ and $S=\frac12[\cdot,\cdot]$, and they are exchanged. If $G$ has a bi-invariant pseudo-Riemannian metric, $\nabla^0$ is its Levi-Civita connection.
3. Let $x_\pm=\exp_{x_0}(\pm w)$ and let $P^0$ be $\nabla^0$-parallel transport along $t\mapsto\exp_{x_0}(tw)$. For $\Omega\in T_{x_0}G$,

$$
\exp_{x_+}(P^0_{x_+\leftarrow x_0}\Omega)=[x_0,\exp_{x_-}(-P^0_{x_-\leftarrow x_0}\Omega),x_0].
$$

**Theorem 6 (closure in dimension three).** Let $\mathfrak g$ be a real Lie algebra of any dimension at least 2. It satisfies (C₃) if and only if $\mathfrak g\cong\mathfrak{su}(2)$. So a connected Lie group of dimension at least 2 has this property at one, equivalently every, point if and only if it is $SU(2)$ or $SO(3)$.

**Theorem 7 (closure).** A real Lie algebra $\mathfrak g$ of any dimension satisfies (C) if and only if it is of one of the following types.

1. $[\mathfrak g,[\mathfrak g,\mathfrak g]]=0$, that is, abelian or two-step nilpotent.
2. $\mathfrak g=\mathbb Rt\ltimes V$ with an abelian ideal $V$ on which $D=\operatorname{ad}_t$ satisfies an equation $D^2=pD+q$ with $p,q\in\mathbb R$.
3. $\mathfrak g=\mathbb Rt\ltimes(V\oplus Z)$ with $[V,V]\subseteq Z$, $[V\oplus Z,Z]=0$, $\operatorname{ad}_t=1$ on $V$ and $\operatorname{ad}_t=2$ on $Z$.
4. $\mathfrak{su}(2)$ or $\mathfrak{sl}(2,\mathbb R)$.

Condition (C) is equivalent to each of the following: any two elements generate a subalgebra of dimension at most 3; $U+[U,U]$ is a subalgebra for every linear subspace $U$.

In particular the only nonsolvable algebras with (C) are $\mathfrak{su}(2)$ and $\mathfrak{sl}(2,\mathbb R)$. Every Lie algebra of dimension at most 3 satisfies (C) and appears in the list. In type 3 the space $Z$ need not be $[V,V]$ and may contain further central vectors of $V\oplus Z$.

**Theorem 8 (with an invariant form).**

1. Let $\mathfrak g$ carry a positive definite inner product with $\langle[X,Y],Z\rangle=-\langle Y,[X,Z]\rangle$. If there is one non-central $X$ with $[X,[X,Y]]\in\operatorname{span}(X,Y,[X,Y])$ for all $Y$, then $\mathfrak g\cong\mathfrak{su}(2)$. Hence $\mathfrak g$ satisfies (C) if and only if it is abelian or isomorphic to $\mathfrak{su}(2)$.
2. Let $\mathfrak g$ be finite-dimensional with a nondegenerate, possibly indefinite, invariant symmetric form. If $\mathfrak g$ satisfies (C), then $[\mathfrak g,[\mathfrak g,\mathfrak g]]=0$ or $\mathfrak g$ is $\mathfrak{su}(2)$ or $\mathfrak{sl}(2,\mathbb R)$.

**Theorem 9 (comparison structures).** Let $M\ne\varnothing$ carry a transfer and a function $\kappa$ as in Proposition 3, with $\kappa(x,y)=1$ if and only if $x=y$, and $\kappa(x,y)=\langle\phi(x),\phi(y)\rangle$ for a map $\phi:M\to\mathbb R^r$ with $r$ finite. Assume that $M$ is

- *reading complete*: if $\kappa(x_m,x_n)\to1$ for $m,n\to\infty$, there is $a\in M$ with $\kappa(x_n,a)\to1$;
- *chain connected*: for every $\varepsilon>0$ any two points are joined by a finite chain with consecutive readings above $1-\varepsilon$.

Then for any base point $M$ is a compact connected Lie group.

- If the transfer is noncommutative, its Lie algebra satisfies (C) if and only if the group is $SU(2)$ or $SO(3)$.
- If $\dim M\ge2$, its Lie algebra satisfies (C₃) if and only if the group is $SU(2)$ or $SO(3)$.
- Both groups occur, with $\kappa=\frac{1+\langle x,y\rangle}2$ and $r=5$, and with $\kappa(x,y)=\frac{1+\operatorname{tr}(xy^{-1})}4$ and $r=10$.
- If in addition each $x$ has exactly one $x'$ with $\kappa(x,x')=0$, only $SU(2)$ remains in the first two statements.

## 4. Proof of Theorem 1

*Part 3.* Elements of $O(4)$ commute with $\operatorname{Log}$, $\exp$ and the inner product. So $\Omega(\sigma x_-,\sigma x_0,\sigma y)=\sigma\Omega(x_-,x_0,y)$ and $\exp_{\sigma x_0}(\sigma\Omega)=\sigma\exp_{x_0}\Omega$. Apply (1) to $x_{\mathrm{free}}=[x_0,x_-,x_0]$ and to $F$.

*Part 1.* Right translation by $x_0^{-1}$ is in $SO(4)$. By Part 3 and (2) both sides of the formulas commute with $SO(4)$, so assume $x_0=1$. Then $w,c,\Omega$ are imaginary, $x_-=e^{-w}$, $x_{\mathrm{free}}=e^w=\cos\theta+\sin\theta\,\hat w$ with $\hat w=w/\theta$, and $\exp_1\Omega=\cos\varphi+\sin\varphi\,n$. As $\hat w\perp n$, the product $\hat wn=\hat w\times n=:\nu'$ is a unit imaginary quaternion orthogonal to $1,\hat w,n$. So

$$
F=e^we^\Omega=\cos\varphi\,e^w+\sin\varphi(\cos\theta\,n+\sin\theta\,\nu'),\qquad F^{\mathrm{rev}}=e^\Omega e^w=\cos\varphi\,e^w+\sin\varphi(\cos\theta\,n-\sin\theta\,\nu').
$$

It remains to show $\nu'=\nu$. Modulo $x_0$ and $w$, $y$ is a positive multiple of $c_\perp$, that is, of $\operatorname{sgn}(\eta)n$. Modulo $x_0$, $x_-$ is $-\sin\theta\,\hat w$. So $\det(x_-,1,y,\nu')$ is a positive multiple of $\operatorname{sgn}(\eta)\det(-\hat w,1,n,\nu')=\operatorname{sgn}(\eta)\det(1,\hat w,n,\hat w\times n)=\operatorname{sgn}(\eta)$. Since $\nu'\perp x_-,x_0,y$, it is $\pm N/\lvert N\rvert$, and the sign is $\operatorname{sgn}(\eta)$. If the triple is dependent or $\eta=0$, then $\Omega=0$.

*Part 2.* For $z=\cos t\,x_0+\dots$ with $\cos t=\langle x_0,z\rangle$ we have $\operatorname{Log}_{x_0}(z)=\frac t{\sin t}(z-\cos t\,x_0)$. So $\hat w=(ax_0-x_-)/\sin\theta$ and $c=\frac\chi{\sin\chi}(y-bx_0)$. Put $y_\perp=y-bx_0-\langle y,\hat w\rangle\hat w$ with $\langle y,\hat w\rangle=(ab-e)/\sin\theta$. Then $c_\perp=\frac\chi{\sin\chi}y_\perp$ and

$$
\lvert y_\perp\rvert^2=1-b^2-\frac{(ab-e)^2}{1-a^2}=\frac D{1-a^2}.
$$

So $\varphi=\lvert\eta\rvert\theta^2\frac\chi{\sin\chi}\frac{\sqrt D}{\sin\theta}=\lvert\psi\rvert$, $n=\operatorname{sgn}(\eta)\frac{\sin\theta}{\sqrt D}y_\perp$, and $\nu=\operatorname{sgn}(\eta)N/\sqrt D$ by (2). Also $x_{\mathrm{free}}=x_0\bar x_-x_0=2\langle x_0,x_-\rangle x_0-x_-$ and $\operatorname{sgn}(\eta)\sin\varphi=\sin\psi$. So Part 1 becomes $F=\cos\psi(2ax_0-x_-)+\delta(a\,y_\perp+N)$. Expanding,

$$
y_\perp=y+\frac{ab-e}{1-a^2}x_-+\frac{ae-b}{1-a^2}x_0,\qquad\text{since}\quad-b-\frac{a(ab-e)}{1-a^2}=\frac{ae-b}{1-a^2}.
$$

This gives the coefficients. For $F^{\mathrm{rev}}$ replace $\nu$ by $-\nu$.

*Part 4.* $x_{\mathrm{free}}$ and $n$ lie in $E=\operatorname{span}(x_-,x_0,y)$, and $\nu\perp E$ is a unit vector. So the component of the unit vector $F$ orthogonal to $E$ has length $\sin\theta\lvert\sin\varphi\rvert$, and this is the sine of its distance from $E\cap S^3$. The second claim follows from Part 1.

*Part 5.* For an independent triple $\sin\theta>0$ and $D>0$. So $\delta=0$ if and only if $\sin\varphi=0$, and then $F=\cos\varphi\,x_{\mathrm{free}}$. We have $\varphi=\lvert\eta\rvert\theta^2\lvert c_\perp\rvert$. On independent triples $(\theta,\lvert c_\perp\rvert)$ takes exactly the values in $(0,\pi)\times(0,\pi)$: $\lvert c_\perp\rvert\le\lvert c\rvert<\pi$, and each pair is attained with $c\perp w$. So $\varphi$ takes exactly the values in $(0,\lvert\eta\rvert\pi^3)$. This interval contains $\pi$ if $\lvert\eta\rvert\pi^2>1$, and no multiple of $\pi$ otherwise. ∎

**Remarks.** (a) The unit vector $\cos\theta\,n+\sin\theta\,\nu$ makes the angle $\theta$ with $n$, so its angle with the 3-space of the great 2-sphere is $\min(\theta,\pi-\theta)$. For $\theta=\pi/2$ the kick is orthogonal to that sphere. For $\theta>\pi/2$ its component along $n$ is reversed.

(b) In the worked example of Section 39.5 the step is $60^\circ$, the context is at $45^\circ$ in a direction orthogonal to the step, and $\eta=1$. Then $\varphi=\pi^3/36$, and the next state is $\arcsin(\frac{\sqrt3}2\sin\frac{\pi^3}{36})\approx41.0743^\circ$ away from the great 2-sphere through the three input states.

(c) For $\lvert\eta\rvert>1/\pi^2$ the coefficient $\delta$ changes its sign where $\varphi$ passes $\pi$. So the law differs from its mirror image, but it does not turn to the same side for all triples.

## 5. Proofs of Theorem 2 and Proposition 3

**Lemma for Theorem 2.** *Let $d\ge2$, $x\in(\mathbb R^d)^k$, $U=\operatorname{span}(x)$, and let $G$ be a map from the orbit $O(d)x$ to $\mathbb R^d$ that commutes with $SO(d)$.*

- *(a) If $\dim U\le d-2$, then $G(x)\in U$, and $G$ commutes with $O(d)$.*
- *(b) If $\dim U=d-1$, then $G$ commutes with $O(d)$ if and only if $G(x)\in U$.*

*Proof.* Let $\dim U\le d-1$, and let $\rho$ be a reflection that fixes $U$ pointwise. If $G(x)\in U$ and $\det Q=-1$, then $Qx=(Q\rho)x$ with $Q\rho\in SO(d)$, so $G(Qx)=Q\rho G(x)=QG(x)$. Hence $G$ commutes with $O(d)$ on the orbit. Conversely, if $G$ commutes with $O(d)$, then $G(x)=G(\rho x)=\rho G(x)$ for each such $\rho$. So $G(x)$ is orthogonal to $U^\perp$, that is, $G(x)\in U$. This proves (b). For (a), $SO(U^\perp)$ fixes $x$ and hence $G(x)$. As $\dim U^\perp\ge2$, it has no nonzero fixed vector in $U^\perp$. So $G(x)\in U$. ∎

*Proof of Theorem 2.* 1. The vectors $x_1,x_2,x_3,\star(x_1,x_2,x_3)$ form a basis of $\mathbb R^4$, so $G(x)$ has unique coefficients. If $G$ commutes with $SO(4)$, then by (2) the coefficients at $x$ and $gx$ agree for $g\in SO(4)$. If $\Gamma(x)=\Gamma(x')$, the linear map $x_i\mapsto x_i'$ is an isometry of the spans. It extends to $\mathbb R^4$ in exactly two ways, with determinants $1$ and $-1$. So $x'\in SO(4)x$, and the coefficients depend on $\Gamma$ only. Conversely, any such functions define a map that commutes with $SO(4)$ by (2). The constraint is $\lvert G\rvert^2=1$.

2. By (2), $\sigma^{-1}G(\sigma x)$ has the coefficients $(\alpha,\beta,\gamma,-\delta)$ at $\Gamma(\sigma x)=\Gamma(x)$. So $G$ commutes with $O(4)$ if and only if $\delta=0$, and this means $G(x)\in\operatorname{span}(x)$.

3. This is part (a) of the Lemma with $d=4$. For general $d$ replace (2) by the same formulas for $d-1$ vectors. ∎

*Proof of the consequences.* By Theorem 1, $F$ commutes with $SO(4)$, and $\delta\ne0$ for every independent triple with $0<\varphi<\pi$. Such triples exist for each $\eta\ne0$. A bijection of $S^3$ that preserves $\kappa$ preserves inner products, and every element of $O(4)$ is one. ∎

*Proof of Proposition 3.* (i) With $xy=[x,o,y]$, $M$ is a group with unit $o$ and inverse $J$, and $[x,y,z]=xy^{-1}z$. So $J$ is a bijection with $J[x,y,z]=z^{-1}yx^{-1}=[J(z),J(y),J(x)]$. Translations preserve $\kappa$. Multiplying by $x$ on the left and by $y$ on the right, $\kappa(x^{-1},y^{-1})=\kappa(o,xy^{-1})=\kappa(y,x)=\kappa(x,y)$. On $S^3$ the maps $\operatorname{Log}$ and $\exp$ depend on the metric only, so the law formed from the reversed transfer is $F^{\mathrm{rev}}$. (ii) This is Theorem 1, Part 3, together with the invariance of $\kappa$ under $O(4)$. ∎

## 6. Proofs of Theorems 4 and 5

*Theorem 4, Part 1.* Let $\theta\in(0,\pi)$ be the distance of $p$ and $q$, $u$ the unit tangent at $p$ towards $q$, $u'=\cos\theta\,u-\sin\theta\,p$ its continuation at $q$, and $E=\lbrace p,q\rbrace^\perp$, oriented such that $(p,u,e_1,e_2)$ is positive for positive bases $(e_1,e_2)$ of $E$. The stabilizer of $(p,q)$ in $SO(4)$ is $SO(E)$. We have $T_p=\mathbb Ru\oplus E$ and $T_q=\mathbb Ru'\oplus E$, and $P=P_{q\leftarrow p}$ commutes with $SO(E)$, which fixes $u,u'$ and has no nonzero fixed vector in $E$. So $Pu=\pm u'$, and since $P$ is an isometry, $P(E)=E$. A linear isometry of the oriented plane $E$ that commutes with all rotations is a rotation by some angle $\alpha\in\mathbb R/2\pi$. The group $SO(4)$ acts transitively on the pairs at distance $\theta$ and respects the orientation of $E$. So the sign and $\alpha$ depend on $\theta$ only, and they are continuous in $\theta$. As $\theta\to0$ with $p,u$ fixed, $P\to1$ and $u'\to u$. So the sign is $+$, and $\alpha$ has a unique continuous real lift with $\alpha(0)=0$. Conversely each such $\alpha$ defines a family of isometries that commutes with $SO(4)$. It is continuous for $p\ne q$, and also at $p=q$, because $\alpha(\theta)\to0$ and $u'\to u$ uniformly.

For $p=1$, $q=\cos\theta+\sin\theta\,u$ and $v\in E$ we get $qv=\cos\theta\,v+\sin\theta\,u\times v$ and $vq=\cos\theta\,v-\sin\theta\,u\times v$, and $(1,u,v,u\times v)$ is positive. So $\alpha=\theta$ for $L$ and $\alpha=-\theta$ for $R$. A vector $v\in E$, constant in $\mathbb R^4$, is a parallel field along the great circle through $p,q$, and so is the unit velocity. So $\alpha=0$ for $P^0$.

*Part 2.* $\sigma$ carries $(p,q,u,E)$ to the corresponding data of $(\sigma p,\sigma q)$ and reverses the orientation of $E$. So reversal changes the sign of the angle. If $P$ equals its reversal, $2\alpha(\theta)\in2\pi\mathbb Z$ for all $\theta$. By continuity and $\alpha(0)=0$, $\alpha=0$. Together with $SO(4)$, being equal to its reversal means commuting with $O(4)$.

*Part 3.* The planes $E$ of $(p,q)$, $(q,r)$ and $(p,r)$ coincide with their orientations. So the condition is $\alpha(\theta_1)+\alpha(\theta_2)\equiv\alpha(\theta_1+\theta_2)$ modulo $2\pi$ for $\theta_1+\theta_2<\pi$. The difference is continuous and vanishes at 0, so equality holds in $\mathbb R$. A continuous additive function on $[0,\pi)$ is linear.

*Part 4.* $x_{\mathrm{free}}$ is at distance $\theta$ from $x_0$, $\Omega=\varphi n$ with $n\in E$, and $(x_0,\hat w,n,\nu)$ is positive orthonormal by the proof of Theorem 1. So $P\Omega=\varphi(\cos\alpha\,n+\sin\alpha\,\nu)$. For $L$ the formula is that of Theorem 1, because $\exp$ commutes with translations. Next, $n\perp x_0,w$ gives $n\perp x_-$, so $\exp_{x_-}(-\Omega)=\cos\varphi\,x_--\sin\varphi\,n$. The map $z\mapsto[x_0,z,x_0]=2\langle x_0,z\rangle x_0-z$ is linear and sends this to $\cos\varphi\,x_{\mathrm{free}}+\sin\varphi\,n$. ∎

*Theorem 5, Part 1.* This is the computation after (1).

*Part 2.* $\nabla^0$ is left-invariant by definition. It is right-invariant, because right translation by $g$ maps the left-invariant field of $X$ to that of $\operatorname{Ad}(g^{-1})X$ and the bracket is $\operatorname{Ad}$-invariant. The difference of two connections is a tensor field. Let $X^L,X^R$ be the left- and right-invariant fields with value $X$ at $1$. Then $\iota_\ast X^L=-X^R$. We claim $\nabla^0_{X^R}Y^R=-\frac12[X,Y]^R$. Both sides are right-invariant, so it suffices to check it at $1$. There $Y^R(g)=(\operatorname{Ad}(g^{-1})Y)^L(g)$ gives

$$
(\nabla^0_{X^R}Y^R)(1)=\frac d{dt}\Big\vert_0\operatorname{Ad}(e^{-tX})Y+\tfrac12[X,Y]=-\tfrac12[X,Y].
$$

Therefore $(\iota_\ast\nabla^0)_{X^R}Y^R=\iota_\ast(\nabla^0_{X^L}Y^L)=\frac12\iota_\ast[X,Y]^L=-\frac12[X,Y]^R=\nabla^0_{X^R}Y^R$, that is, $\iota_\ast\nabla^0=\nabla^0$. The tensor $\iota_\ast S$ is again bi-invariant, and at $1$, where $d\iota=-1$, it is $-S(-X,-Y)=-S(X,Y)$. So $\iota_\ast S=-S$. The connection with $S=-\frac12[\cdot,\cdot]$ makes left-invariant fields parallel, so its transport from $p$ to $q$ is $v\mapsto qp^{-1}v$. For $S=\frac12[\cdot,\cdot]$ right-invariant fields are parallel by the claim. $\nabla^0$ is torsion-free, since $\nabla^0_XY-\nabla^0_YX=[X,Y]$. For a bi-invariant metric, $\langle[X,Y],Z\rangle=-\langle Y,[X,Z]\rangle$ says that $\nabla^0$ is metric.

*Part 3.* $s(z)=[x_0,z,x_0]=x_0z^{-1}x_0$ is $\iota$ followed by translations, so it preserves $\nabla^0$. It fixes $x_0$ with $ds_{x_0}=-1$ and maps $\gamma(t)=\exp_{x_0}(tw)$ to $\gamma(-t)$. Let $V$ be the parallel field along $\gamma$ with $V(0)=\Omega$. Then $t\mapsto ds(V(-t))$ is parallel along $\gamma$ and equals $-\Omega$ at $0$, so $ds(V(-t))=-V(t)$. Hence $ds(-V(-1))=V(1)$, and $s$ intertwines the exponential maps. ∎

The same proof works in every symmetric space, with $s$ the geodesic symmetry at $x_0$. In (3) the transported vector is $\Omega$ itself, because $\Omega\perp w$.

## 7. Two lemmas on operators

**Lemma 10.** Let $T$ be a linear operator on a real or complex vector space $V$ of any dimension with $T^2v\in\operatorname{span}(v,Tv)$ for all $v$. Then $f(T)=0$ for a monic polynomial $f$ of degree 2 over the same field.

*Proof.* If every $v$ is an eigenvector, $T$ is a scalar $c$ and $f=x(x-c)$ works. Otherwise fix $v$ with $v,Tv$ independent, and let $f$ be the monic quadratic polynomial with $f(T)v=0$. It is the minimal polynomial of $v$. Let $u\in V$. The space $V'=\operatorname{span}(v,Tv,u,Tu)$ is $T$-invariant and finite-dimensional. So it contains a vector whose minimal polynomial is the minimal polynomial $m$ of $T\vert_{V'}$. Hence $\deg m\le2$. As $f$ divides $m$, $m=f$ and $f(T)u=0$. ∎

**Lemma 11.** Let $A,B,C$ be operators on a vector space $W$ over a field of characteristic $\ne3$ with $[A,B]=C$, $[B,C]=A$, $[C,A]=B$ and $A^2=-1$. Then $W=0$.

*Proof.* Put $C=AB-BA$ into $B=CA-AC$. This gives $B=2ABA-BA^2-A^2B=2ABA+2B$, so $2ABA=-B$. Multiplying by $A$ on the left gives $-2BA=-AB$, and on the right $-2AB=-BA$. So $AB=2BA=4AB$, $3AB=0$ and $AB=0$. Then $B=-A(AB)=0$, $C=0$ and $A=[B,C]=0$, so $-1=A^2=0$ on $W$. ∎

In characteristic 3 the lemma is false. The left multiplications by $-\mathbf i,-\mathbf j,-\mathbf k$ on the quaternions over $\mathbb F_3$ satisfy all assumptions, because $[-\mathbf i,-\mathbf j]=2\mathbf k=-\mathbf k$.

## 8. Proof of Theorem 6

In $\mathfrak{su}(2)\cong(\mathbb R^3,\times)$ the vector $X\times Y$ is nonzero and orthogonal to $X,Y$ for independent $X,Y$, so (C₃) holds. Now assume (C₃).

**Step 1.** *A three-dimensional $\mathfrak s$ with (C₃) is $\mathfrak{su}(2)$.* Let $X\ne0$, and let $T$ be the operator induced by $\operatorname{ad}_X$ on the plane $\mathfrak s/\mathbb RX$. It has no real eigenvector, since $[X,Y]\equiv cY$ modulo $X$ would make $X,Y,[X,Y]$ dependent. Let $\tau(X)=\operatorname{tr}\operatorname{ad}_X=\operatorname{tr}T$, a linear form that vanishes on $[\mathfrak s,\mathfrak s]$. If $\tau\ne0$, a basis $X,Y$ of the plane $\ker\tau$ has $[X,Y]\in\ker\tau=\operatorname{span}(X,Y)$, against (C₃). So $\tau=0$. The characteristic polynomial $x^2+\det T$ has no real root, so $T^2=-\omega^2$ with $\omega^2=\det T>0$.

Fix $X$ and scale it such that $\omega=1$. The characteristic polynomial of $\operatorname{ad}_X$ on $\mathfrak s$ is $x(x^2+1)$. So $\mathfrak s=\mathbb RX\oplus E$ with $E=\ker(\operatorname{ad}_X^2+1)$ of dimension 2, and $\ker\operatorname{ad}_X=\mathbb RX$. Take $0\ne u\in E$ and $v=[X,u]\in E$, so $[X,v]=-u$. As $T$ has no eigenvector, $u,v$ is a basis of $E$. From $[X,[u,v]]=[v,v]+[u,-u]=0$ we get $[u,v]=cX$, and $c\ne0$ by (C₃). Scaling $u$ and $v$ by $\lvert c\rvert^{-1/2}$ we get $c=\pm1$. If $c=-1$, then $[u,X+v]=-v-X$, so $u$ and $X+v$ are independent and their bracket is in their span, against (C₃). So $c=1$ and $[X,u]=v$, $[u,v]=X$, $[v,X]=u$, which is $\mathfrak{su}(2)$.

**Step 2.** Choose independent $X,Y\in\mathfrak g$. The subalgebra $\mathfrak s=\operatorname{span}(X,Y,[X,Y])$ has dimension 3 and inherits (C₃). So it has a basis $e_1,e_2,e_3$ with $[e_1,e_2]=e_3$, $[e_2,e_3]=e_1$, $[e_3,e_1]=e_2$. Let $T$ be induced by $\operatorname{ad}_{e_1}$ on $\mathfrak g/\mathbb Re_1$. By (C₃), $T^2\bar v\in\operatorname{span}(\bar v,T\bar v)$ for all $\bar v$. By Lemma 10, $T^2=pT+q$ with $p,q\in\mathbb R$. On $\mathfrak s/\mathbb Re_1$ we have $T^2=-1$, and $T$ is not a scalar there. So $p=0$ and $q=-1$. Hence $T^2=-1$ on $\mathfrak g/\mathbb Re_1$ and on its quotient $\mathfrak g/\mathfrak s$. This quotient is an $\mathfrak s$-module, and the actions $A,B,C$ of $e_1,e_2,e_3$ on it satisfy the assumptions of Lemma 11. So $\mathfrak g=\mathfrak s$.

The connected Lie groups with Lie algebra $\mathfrak{su}(2)$ are the quotients of $SU(2)$ by subgroups of its centre $\lbrace\pm1\rbrace$. ∎

## 9. Proof of Theorem 7

**(a) Reformulations.** Condition (C) means $[X,[X,Y]]\in\operatorname{span}(X,Y,[X,Y])$ for all $X,Y$. Exchange $X$ and $Y$ to get the same for $[Y,[X,Y]]$. If $X,Y$ generate a subalgebra $\mathfrak h$ of dimension at most 3, then $X,Y,[X,Y]$ are independent and span $\mathfrak h$, or $X,Y$ are dependent, or $[X,Y]\in\operatorname{span}(X,Y)$. In each case the span is a subalgebra. The converse is immediate.

If $U+[U,U]$ is always a subalgebra, take $U=\operatorname{span}(X,Y)$ to get (C). Conversely assume (C), and let $W=U+[U,U]$. For $X,Y,Z\in U$ we have $[X,[X,Y]]\in W$. Replacing $X$ by $X+Z$ gives $[X,[Z,Y]]+[Z,[X,Y]]\in W$. So $t(X,Y,Z)=[X,[Y,Z]]$ modulo $W$ is trilinear on $U$, antisymmetric in the last two arguments and antisymmetric in the first two. Cyclic permutations are even, so the Jacobi identity reads $3t=0$. Hence $[U,[U,U]]\subseteq W$ and $[U,W]\subseteq W$. As $\operatorname{ad}_{[u,u']}=[\operatorname{ad}_u,\operatorname{ad}_{u'}]$, also $[W,W]\subseteq W$. In particular, under (C) every finite subset of $\mathfrak g$ lies in a finite-dimensional subalgebra. Condition (C) passes to subalgebras and quotients. By Lemma 10 it implies

(Q) *for every $X$ the operator induced by $\operatorname{ad}_X$ on $\mathfrak g/\mathbb RX$ is annihilated by a monic real polynomial of degree 2.*

**(b) The four types satisfy (C).** Type 1: $[X,[X,Y]]=0$. Type 4 has dimension 3, and (C) holds in dimension at most 3 by (a). Type 2: for $X=at+u$ and $Y=bt+u'$ put $z=aY-bX=au'-bu\in V$. Then $[X,Y]=Dz$ and $[X,[X,Y]]=aD^2z=ap[X,Y]+aqz\in\operatorname{span}(X,Y,[X,Y])$. Type 3: if $X,Y\in V\oplus Z$, use type 1. Otherwise, replacing $X,Y$ by another basis of their span, we may assume $X=t+m$ and $Y=u$ with $m,u\in V\oplus Z$. Let $T=\operatorname{ad}_X$ on $V\oplus Z$. On $Z$ it is 2, and for $v\in V$, $(T-1)v=[m,v]\in Z$. So $(T-2)(T-1)=0$ and $[X,[X,Y]]=T^2u=3Tu-2u$. Writing $u=v+z$ we get $[Y,[X,Y]]=[u,v+[m,v]+2z]=[v,v]=0$.

**(c) Nilpotent and finite-dimensional.** Let $\mathfrak g$ be nilpotent with (C). By (Q) and nilpotency, $[X,[X,Y]]=rX$ with $r=r(X,Y)\in\mathbb R$. If $r\ne0$, then $Z=[X,Y]$ satisfies $\operatorname{ad}_ZX=-rX$, against the nilpotency of $\operatorname{ad}_Z$. So $[X,[X,Y]]=0$ for all $X,Y$. The argument of (a) with $W$ replaced by $0$ gives $[\mathfrak g,[\mathfrak g,\mathfrak g]]=0$. This is type 1.

**(d) Solvable, not nilpotent, finite-dimensional.** By Lie's theorem $\operatorname{ad}(\mathfrak g_{\mathbb C})$ is simultaneously triangular, with diagonal entries $\lambda_1,\dots,\lambda_k$ that are linear forms and vanish on $[\mathfrak g,\mathfrak g]$. Let $N=\lbrace X\in\mathfrak g:\lambda_i(X)=0\text{ for all }i\rbrace$. It is an ideal that contains $[\mathfrak g,\mathfrak g]$, and $N\ne\mathfrak g$ by Engel's theorem.

*$N$ has codimension 1.* Suppose $m=\dim\mathfrak g/N\ge2$. Since $\mathfrak g$ acts trivially on $\mathfrak g/N$, at least $m$ of the $\lambda_i$ are 0. Take $X\in\mathfrak g$ outside the finitely many proper real subspaces on which some $\lambda_i\ne0$ vanishes or some $\lambda_i\ne\lambda_j$ agree. The eigenvalues of $\operatorname{ad}_X$ on $(\mathfrak g/\mathbb RX)_{\mathbb C}$ are the $\lambda_i(X)$ with one 0 removed. So 0 still occurs. By (Q) there is at most one other value, a root of a real quadratic polynomial that also has the root 0. So it is real. Hence all nonzero $\lambda_i$ equal one form $\lambda$, and $\lambda(X)\in\mathbb R$ for all such $X$. These $X$ span $\mathfrak g$. So $\lambda$ is real on $\mathfrak g$, and $N=\ker\lambda$ has codimension 1, a contradiction.

Fix any $t\in\mathfrak g\setminus N$ and let $D=\operatorname{ad}_t\vert_N$. For $v\in N$ the map $N\to\mathfrak g/\mathbb R(t+v)$ is an isomorphism, and it turns the operator of (Q) for $X=t+v$ into $T_v=D+\operatorname{ad}_v\vert_N$. So each $T_v$ is annihilated by a monic real quadratic polynomial $f_v$. As $\lambda_i(t+v)=\lambda_i(t)$, all $T_v$ have the same eigenvalues with multiplicity as $D$. At most two are distinct, and not all are 0, because $t\notin N$. Let $N_\alpha\subseteq N_{\mathbb C}$ be the generalized eigenspaces of $D$. Since $D$ is a derivation, $[N_\alpha,N_\beta]\subseteq N_{\alpha+\beta}$.

*One eigenvalue $\alpha\ne0$.* Then $[N,N]\subseteq N_{2\alpha}=0$. So $N$ is abelian, and $f_0(D)=0$. This is type 2.

*Two eigenvalues $\alpha\ne\beta$.* Then $f_v=f=(x-\alpha)(x-\beta)$ for every $v\in N$. The identity $f(D+\operatorname{ad}_v)=0$ is polynomial in $v$, so it holds for $v\in N_{\mathbb C}$. In particular $D$ is diagonalizable.

- If one of them is 0, say $\alpha=0\ne\beta$, let $v\in N_0$. On $N_0$ we have $D=0$, $\operatorname{ad}_v$ is nilpotent and $\operatorname{ad}_v(\operatorname{ad}_v-\beta)=0$. The second factor is invertible, so $\operatorname{ad}_v=0$ on $N_0$. On $N_\beta$ we have $(\beta+\operatorname{ad}_v)\operatorname{ad}_v=0$ with $\beta+\operatorname{ad}_v$ invertible, so $\operatorname{ad}_v=0$ there too. And $[N_\beta,N_\beta]\subseteq N_{2\beta}=0$. So $N$ is abelian. This is type 2.
- If both are nonzero, then $\alpha+\beta\notin\lbrace\alpha,\beta\rbrace$, so $[N_\alpha,N_\beta]=0$. If $N$ is abelian, this is type 2. If not, one of $[N_\alpha,N_\alpha]\subseteq N_{2\alpha}$ and $[N_\beta,N_\beta]\subseteq N_{2\beta}$ is nonzero, say the first. Then $2\alpha=\beta$, and $2\beta=4\alpha\notin\lbrace\alpha,2\alpha\rbrace$ gives $[N_\beta,N_\beta]=0$. The number $3\alpha=\alpha+\beta$ is real because $f$ is real. So $\alpha$ is real, and the eigenspaces are defined over $\mathbb R$. Replace $t$ by $t/\alpha$. This is type 3.

**(e) Nonsolvable, finite-dimensional.** Condition (C) says that the polynomial map $X\wedge Y\wedge[X,Y]\wedge[X,[X,Y]]$ vanishes on $\mathfrak g\times\mathfrak g$. For if $X,Y,[X,Y]$ are dependent, their span is closed by (a). So it vanishes on $\mathfrak g_{\mathbb C}\times\mathfrak g_{\mathbb C}$, and (Q) holds over $\mathbb C$ by Lemma 10. Write $\mathfrak g_{\mathbb C}=\mathfrak l\ltimes\mathfrak r$ with $\mathfrak l\ne0$ semisimple and $\mathfrak r$ the radical. Suppose $\mathfrak l$ has rank at least 2, and take $h$ in a Cartan subalgebra of $\mathfrak l$ on which no root vanishes. Then $\operatorname{ad}_h$ on $\mathfrak l/\mathbb Ch$ has the three distinct eigenvalues $0$ and $\pm\rho(h)$ for a root $\rho$, against (Q). So $\mathfrak l=\mathfrak{sl}(2,\mathbb C)$. Let $h$ be its standard semisimple element. On $\mathfrak g_{\mathbb C}/\mathbb Ch$ the eigenvalues $2$ and $-2$ occur, so there are no others. The radical embeds in this quotient, so it has only the weights $\pm2$. But a nonzero finite-dimensional $\mathfrak{sl}(2)$-module with weight $2$ or $-2$ has the weight 0. So $\mathfrak r=0$, $\mathfrak g_{\mathbb C}=\mathfrak{sl}(2,\mathbb C)$, and $\mathfrak g$ is one of its two real forms. This is type 4.

**(f) Infinite dimension.** By (a) the finite-dimensional subalgebras form a directed family with union $\mathfrak g$, and each is of one of the four types.

- If one of them, $\mathfrak h$, is nonsolvable, every larger one is nonsolvable, hence of dimension 3 and equal to $\mathfrak h$. So $\mathfrak g=\mathfrak h$.
- If all are nilpotent, all satisfy the identity of type 1, and so does $\mathfrak g$.
- Otherwise all are solvable, and some $\mathfrak h_0$ is not nilpotent. Consider the finite-dimensional $\mathfrak h\supseteq\mathfrak h_0$ with the hyperplane $N(\mathfrak h)=\lbrace X\in\mathfrak h:\operatorname{ad}_X\vert_{\mathfrak h}\text{ nilpotent}\rbrace$ from (d). For $\mathfrak h\subseteq\mathfrak h'$ we have $N(\mathfrak h')\cap\mathfrak h\subseteq N(\mathfrak h)$. The left side is $\mathfrak h$ or a hyperplane of $\mathfrak h$. It is not $\mathfrak h$, since $\mathfrak h$ is not nilpotent. So $N(\mathfrak h')\cap\mathfrak h=N(\mathfrak h)$. Hence $N=\bigcup N(\mathfrak h)$ is an ideal of codimension 1 with $N\cap\mathfrak h=N(\mathfrak h)$. Fix $t\in\mathfrak h_0\setminus N$ and $D=\operatorname{ad}_t\vert_N$. By (d), $D^2u\in\operatorname{span}(u,Du)$ for each $u\in N$, so Lemma 10 gives a monic quadratic equation for $D$. If $N$ is abelian, this is type 2. If not, some $N(\mathfrak h_1)$ is not abelian. By (d) $D$ has on $N(\mathfrak h_1)$ exactly the eigenvalues $\alpha$ and $2\alpha$. Scale $t$ such that $\alpha=1$. For $\mathfrak h\supseteq\mathfrak h_1$, $D$ has on $N(\mathfrak h)$ exactly two eigenvalues $\alpha'$ and $2\alpha'$, and $1,2$ are among them. So $\alpha'=1$. Hence $N=V\oplus Z$ with the eigenspaces $V,Z$ for $1,2$, and the relations of type 3 hold because they hold in every $\mathfrak h$. ∎

## 10. Proofs of Theorems 8 and 9

*Theorem 8, Part 1.* Let $T=\operatorname{ad}_X$. It is skew, and $\langle TY,X\rangle=-\langle Y,[X,X]\rangle=0$, so $T$ maps $\mathfrak g$ into $X^\perp$. Let $Y\in X^\perp$ and $T^2Y=aY+bTY+cX$. All of $T^2Y,Y,TY$ are orthogonal to $X$, so $c=0$. Since $\langle TZ,Z\rangle=0$ for all $Z$, pairing with $TY$ gives $b\lvert TY\rvert^2=0$, that is, $bTY=0$. So every $Y\in X^\perp$ is an eigenvector of $T^2$, and $T^2$ is a scalar $-\mu$ on $X^\perp$. As $X$ is not central, there is $Y\in X^\perp$ with $TY\ne0$, and $-\mu\lvert Y\rvert^2=\langle T^2Y,Y\rangle=-\lvert TY\rvert^2$ gives $\mu>0$.

Let $e_1=X/\sqrt\mu$. Then $\operatorname{ad}_{e_1}^2=-1$ on $e_1^\perp$ and $\ker\operatorname{ad}_{e_1}=\mathbb Re_1$. Take $0\ne u\in e_1^\perp$ and $v=[e_1,u]\in e_1^\perp$, so $[e_1,v]=-u$. Then $[e_1,[u,v]]=[v,v]-[u,u]=0$ and $[u,v]=ce_1$, with $c\lvert e_1\rvert^2=\langle[u,v],e_1\rangle=-\langle v,[u,e_1]\rangle=\lvert v\rvert^2>0$. Scaling $u$, and with it $v$, by $c^{-1/2}$ gives $[u,v]=e_1$. So $\mathfrak s=\operatorname{span}(e_1,u,v)\cong\mathfrak{su}(2)$. It is finite-dimensional, so $\mathfrak g=\mathfrak s\oplus\mathfrak s^\perp$, and $\mathfrak s^\perp$ is an $\mathfrak s$-module by invariance. On $\mathfrak s^\perp\subseteq e_1^\perp$ we have $\operatorname{ad}_{e_1}^2=-1$, and Lemma 11 gives $\mathfrak s^\perp=0$.

An abelian algebra satisfies (C), and so does $\mathfrak{su}(2)$. If $\mathfrak g$ is not abelian and satisfies (C), any non-central $X$ satisfies the assumption.

*Part 2.* Invariance gives $[\mathfrak g,\mathfrak g]^\perp=\mathfrak z$, the centre. So $\dim\mathfrak z+\dim[\mathfrak g,\mathfrak g]=\dim\mathfrak g$. In type 2 with $D\ne0$, $\mathfrak z=\ker D$ and $[\mathfrak g,\mathfrak g]=\operatorname{im}D$, whose dimensions add up to $\dim\mathfrak g-1$. In type 3 with $V\oplus Z\ne0$, $\mathfrak z=0$ and $[\mathfrak g,\mathfrak g]=V\oplus Z\ne\mathfrak g$. Both are impossible, and Theorem 7 leaves types 1 and 4. ∎

*Theorem 9.* Let $G$ be the group $M$ with unit $o$ and $xy=[x,o,y]$. We have $\lvert\phi(x)\rvert^2=\kappa(x,x)=1$, and $d(x,y)=\lvert\phi(x)-\phi(y)\rvert=\sqrt{2-2\kappa(x,y)}$ is a metric that is invariant under left and right translations. It is complete by reading completeness. So $\phi(G)$ is a closed subset of the unit sphere of $\mathbb R^r$, and $G$ is compact. From $d(xy,x'y')\le d(x,x')+d(y,y')$ and $d(x^{-1},y^{-1})=d(y,x)$ it follows that $G$ is a topological group. If $G$ were the union of two disjoint nonempty closed sets, they would have positive distance, and no chain with small steps could pass between them. So $G$ is connected.

Let $E=\operatorname{span}\phi(G)$ and $\rho(g)\phi(x)=\phi(gx)$. This preserves all inner products of the spanning set $\phi(G)$, so it extends to an orthogonal map of $E$. The homomorphism $\rho:G\to O(E)$ is continuous, and injective because $\phi(g)=\phi(o)$ gives $\kappa(g,o)=1$. So $G$ is isomorphic to a compact subgroup of $O(E)$ and is a Lie group. Averaging gives an invariant inner product on its Lie algebra.

If the transfer is noncommutative, $G$ is connected and not abelian, so its Lie algebra is not abelian. Theorem 8 shows that (C) holds if and only if the algebra is $\mathfrak{su}(2)$. The groups are given by Theorem 6, which also covers (C₃).

*Occurrence.* For $SO(3)$ the features $(\frac12,\frac12x)\in\mathbb R\oplus\mathbb R^{3\times3}$ realize $\kappa(x,y)=\frac{1+\operatorname{tr}(xy^{-1})}4$ with $r=10$. The trace of a rotation by $\vartheta$ is $1+2\cos\vartheta\in[-1,3]$. So $\kappa\in[0,1]$, with $\kappa=1$ only for $x=y$ and $\kappa=0$ exactly for half turns.

*Unique partner.* Let $o'$ be the unique point with $\kappa(o,o')=0$. For $g\in G$, $\kappa(o,go'g^{-1})=\kappa(g^{-1}og,o')=\kappa(o,o')=0$, so $o'$ is central, and $o'\ne o$. The centre of $SO(3)$ is trivial. In $SU(2)$ with $\frac{1+\langle x,y\rangle}2$ the partner of $x$ is $-x$. ∎

## 11. Remarks and scope

**What this says about Section 39.5.** The statement that the law commutes with $SO(4)$ is correct. It does not extend to $O(4)$, although the reading does. The law contains a choice between left and right that the axioms of the structure do not make. If no such choice is wanted, formula (3) gives a law with the same continuation and the same kick, which stays in the great 2-sphere of its arguments. The statement $2+1=3$ is correct for $S^3$, and Theorem 6 is a converse: the property alone determines the Lie algebra.

**The two closures are different.** Condition (C) without the dimension is much weaker than (C₃). It holds for the Heisenberg algebra, for $\mathfrak{sl}(2,\mathbb R)$ and for the algebras of real and complex hyperbolic spaces (types 2 and 3). Together with an invariant form it becomes strong (Theorem 8).

**The closure selects the group and not the reading.** On $SU(2)$ the square of $\frac{1+\langle x,y\rangle}2$ satisfies all assumptions of Theorem 9, including unique partners. Its rank is $1+4+9=14$.

**Continuity in Theorem 4.** Without continuity, a family of isometries that commutes with $SO(4)$ and maps the geodesic direction to its continuation equals its reversal if and only if $\alpha(\theta)\in\lbrace0,\pi\rbrace$ modulo $2\pi$ for each $\theta>0$.

**Not covered.** Whether a law with or without a preferred hand is the better physical model, laws with more than one context point, Lie algebras over fields other than $\mathbb R$, and infinite-dimensional structures in Theorem 9.

## 12. Literature and what is new

**Transports and equivariance.**

- Theorem 2 is the invariant theory of $SO(d)$ for $d-1$ vectors. The polynomial version is the first fundamental theorem in H. Weyl, *The Classical Groups*, Princeton University Press, 1939.
- The connections with $S=0$ and $S=\mp\frac12[\cdot,\cdot]$ in Theorem 5 are due to É. Cartan and J. A. Schouten, *On the geometry of the group-manifold of simple and semi-simple groups*, Proc. Akad. Wet. Amsterdam 29 (1926), 803–815. That the canonical connection of a symmetric space is the only connection invariant under the geodesic symmetries is classical. See S. Kobayashi and K. Nomizu, *Foundations of Differential Geometry*, vol. II, Interscience 1969, Chapter XI. Theorem 5, Part 2 is the short version for groups with two-sided invariance.

**Closure.**

- For finite-dimensional algebras Theorem 6 follows from a known result. K. Bowman, D. A. Towers and V. R. Varea, *Two generator subalgebras of Lie algebras*, Linear Multilinear Algebra 55 (2007), 429–438, [doi:10.1080/03081080500472996](https://doi.org/10.1080/03081080500472996), [arXiv:0704.2723](https://arxiv.org/abs/0704.2723), quote as Theorem 0(2) from earlier work of Varea: if the characteristic is not 2 or 3 and every proper subalgebra generated by two elements is simple or one-dimensional, then every subalgebra of dimension greater than 1 is simple and the algebra is generated by two elements. Together with Step 1 of Section 8 this gives Theorem 6 in finite dimension. The proof above is short, self-contained and valid in infinite dimension.
- Over some fields of characteristic 3 the analogue of Theorem 6 is false. D. A. Towers, *On semi-modular subalgebras of Lie algebras over fields of arbitrary characteristic*, Asian-Eur. J. Math. 1 (2008), 283–294, [doi:10.1142/S1793557108000254](https://doi.org/10.1142/S1793557108000254), [arXiv:0804.1468](https://arxiv.org/abs/0804.1468), describes after his Proposition 2.2 a seven-dimensional algebra of A. G. Gein in which any two independent elements generate a three-dimensional simple algebra. Proposition 2.2 itself, which Towers attributes to A. A. Lashi, J. Algebra 99 (1986), 80–88, [doi:10.1016/0021-8693(86)90055-4](https://doi.org/10.1016/0021-8693%2886%2990055-4), treats algebras with this property over arbitrary fields.
- The nilpotent case (c) of Theorem 7 is Lemma 1 in G. Cairns, A. Hinić Galić and Y. Nikolayevsky, *Curvature properties of metric nilpotent Lie algebras which are independent of metric*, Ann. Global Anal. Geom. 51 (2017), 305–325, [doi:10.1007/s10455-016-9536-y](https://doi.org/10.1007/s10455-016-9536-y), [arXiv:1502.07419](https://arxiv.org/abs/1502.07419), who call it generally known.
- The algebras in which $[X,Y]$ always lies in the span of $X$ and $Y$ are the case $D=1$ or $D=0$ of type 2. They appear as a special example in J. Milnor, *Curvatures of left invariant metrics on Lie groups*, Adv. Math. 21 (1976), 293–329, [doi:10.1016/S0001-8708(76)80002-3](https://doi.org/10.1016/S0001-8708%2876%2980002-3).
- For special two-step nilpotent $V\oplus Z$, those of Heisenberg type, the algebras of type 3 belong to the harmonic spaces of E. Damek and F. Ricci, *A class of nonsymmetric harmonic Riemannian spaces*, Bull. Amer. Math. Soc. 27 (1992), 139–142, [doi:10.1090/S0273-0979-1992-00293-8](https://doi.org/10.1090/S0273-0979-1992-00293-8).
- For compact groups Theorem 8 says that rank one means $\mathfrak{su}(2)$, which is a textbook fact. A related dimension count is checked in Lean: [`finrank_eq_one_or_three`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/Algebra/RankOneInvariantMetric.lean#L444). It is not used here.

Weyl, Cartan–Schouten and Kobayashi–Nomizu are cited as standard sources. Gein and Lashi are cited as reported by Towers. The complete list in Theorem 7, the infinite-dimensional case of Theorem 6 and the results on the law of Section 39.5 were not found in the literature. The search was short, and no claim of priority is made. All theorems are written proofs. They are not machine-checked.

## 13. Finite checks

The program [handed-second-order-law-and-bracket-closure.py](handed-second-order-law-and-bracket-closure.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/handed-second-order-law-and-bracket-closure.py
```

It prints one line per check and ends with `70 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about three seconds of processor time.

Random samples come from a generator with a fixed seed. Everything is exact arithmetic with integers and fractions, except the rows marked "floating point", which use double precision and the tolerance $10^{-9}$.

| Statement | Range checked |
| --- | --- |
| Theorem 1, Parts 1 and 3; Theorem 4 for $L$, $R$, $P^0$ and formula (3) | 400 configurations in which $\cos$ and $\sin$ of $\theta$ and $\varphi$ are rational |
| Proposition 3(i) | 100 rational samples in $S^3$ |
| formulas (2) | 300 rational triples, both determinants |
| Theorem 1, Parts 2, 3 and 4, with logarithm and exponential | 500 random triples with $\lvert\eta\rvert\le1.5$, floating point |
| Theorem 1, Part 5 | one triple with $\varphi=\pi$ for $\eta=1$ and one for $\eta=1.01/\pi^2$, floating point |
| worked example of Section 39.5 | eight decimals of $x_{t+1}$ and the distance $41.0743^\circ$, floating point |
| Theorem 7, listed types | 15 algebras of dimension 3 to 8, each with 40 random pairs and 12 random subspaces of up to 4 generators |
| Theorem 7, algebras not in the list | 13 algebras, each with an exact pair that does not close |
| Theorem 7, extensions of $\mathbb R^3$ | all 19683 matrices $D$ with entries $-1,0,1$; (C) on 40 pairs holds exactly for the 741 matrices with a quadratic equation |
| Theorem 7, extensions of the Heisenberg algebra | 5625 derivations; (C) on 40 pairs holds exactly for the 45 that are scalar modulo the centre |
| Theorem 6, Step 1 | all 1335 Lie algebras of dimension 3 among 19683 bracket tables with entries $-1,0,1$; the criterion for (C₃) given below holds exactly for the 2 with negative definite Killing form |
| Lemma 11 | the identity for $[C,A]$ in the free algebra; the counterexample in characteristic 3 |
| Theorem 9 | ranks 5 and 10 of the two readings and 14 of the squared reading, on 18 rational points |

In dimension 3 a bracket is a table $N$ with $[e_i,e_j]=\sum_{k,l}\varepsilon_{ijk}N_{kl}e_l$, and $\det(X,Y,[X,Y])=\xi^TN\xi$ with $\xi=X\times Y$. So (C₃) means that the symmetric part of $N$ is definite, and this is the criterion used by the program.

A single pair that does not close proves that (C) fails. For the algebras in the list the samples only illustrate the proof in Section 9(b). The program does not test that the list in Theorem 7 is complete in other families or in infinite dimension. It does not test uniqueness in Theorem 4, nor Theorem 5 beyond $S^3$. These statements rest on the proofs above.
