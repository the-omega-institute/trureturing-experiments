# Rational clock rates in Schwarzschild–de Sitter space: the isotropic radius and an elliptic curve

A static observer at areal radius $r$ near a mass with Schwarzschild radius $r_s$, in a universe with cosmological constant $\Lambda$, has clock rate $N=\sqrt{f(r)}$ with $f(r)=1-r_s/r-\Lambda r^2/3$. For $\Lambda=0$ the isotropic radius removes the square root: the clock rate becomes the rational function $(1-\mu)/(1+\mu)$ of $\mu=r_s/4R$. This note explains why, and decides what happens when $\Lambda\ne0$.

The pairs $(r_s/r,\ (r_s/r)N)$ satisfying $N^2=f(r)$ form the cubic curve $Y^2=X^3+X^2-\lambda$ with $\lambda=\Lambda r_s^2/3$. Three facts follow.

- For $\Lambda=0$ the curve has a node. Its other points form the multiplicative group, and the isotropic radius is the group coordinate, after translation by the point that represents the horizon.
- For $r_s\Lambda\ne0$ and $9\Lambda r_s^2\ne4$ the curve is elliptic. Then $d\log R$ is twice the invariant differential of the curve, so on the static region with $\Lambda>0$ the logarithm of $R$ is twice the elliptic logarithm. Over every field of characteristic 0 no parameter $u$ makes both $r$ and $N$ rational functions of $u$. This covers every static region that contains a mass and has $\Lambda>0$.
- With rational $r_s>0$ and $\Lambda>0$ and a static region present, the radii with rational $r_s/r$ and rational clock rate form an empty, a finite or a dense set. Which case occurs depends on the group of rational points of the curve, and all three occur. In the finite case there are at most three such radii.

A last section adds electric charge. There, a repeated root of a quartic decides rationality over the complex and the real numbers, but not over $\mathbb Q$.

## 1. The question

[Section 38.16.2](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s16-constant-info-rate-observer-and-rational-cayley-gravity.md#sec-ch38-16-2) of *Geometric Intuition for Quantum Computing* starts from the clock rate $\sqrt{1-r_s/r}$ of a hovering observer in the Schwarzschild field. In the areal radius $r$ this is irrational for most rational $r_s/r$. The section then passes to the Weyl–Eddington isotropic radius $R$ with $\mu=r_s/4R$ and $r=R(1+\mu)^2$. There the clock rate is $(1-\mu)/(1+\mu)$, rational for every rational $\mu$. The section reads this as a radical-free form of gravitational time dilation. [Section 34.11.2](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch34-s23-cosmological-arrow-and-horizon-floor.md#sec-ch34-23-2) of the same book works in the static patch of de Sitter space, which has $\Lambda>0$.

This raises four questions, answered below.

1. Is there a structural reason why the isotropic radius removes the root (Theorems 1 to 3)?
2. If a mass and a cosmological constant are both present, does some other choice of radial coordinate remove it (Theorems 4 and 5)?
3. If no such coordinate exists, which static radii still have rational $r_s/r$ and a rational clock rate (Theorems 6 and 7, Proposition 8)?
4. What changes when the mass also carries electric charge (Theorem 9)?

## 2. Definitions

**Parameters.** $K$ is a field of characteristic 0, for instance $\mathbb Q$, $\mathbb R$ or $\mathbb C$, and $\overline K$ is an algebraic closure. Let $r_s,\Lambda\in K$. In physical statements they are real, and $r_s>0$ is the Schwarzschild radius. Put

$$
f(r)=1-\frac{r_s}r-\frac\Lambda3r^2,\qquad \lambda=\frac{\Lambda r_s^2}3 .
$$

**The two curves.** Put $x=1/r$, $\xi=r_s/r$, $X=-\xi$ and $Y=\xi N$. Let

$$
C:\ w^2=h_C(x)=x^2-r_sx^3-\frac\Lambda3,\qquad E_\lambda:\ Y^2=h(X)=X^3+X^2-\lambda .
$$

**Clock rate and static region.** For real parameters, the static region is the set of $r>0$ with $f(r)>0$. There the clock rate of a static observer is $N(r)=\sqrt{f(r)}>0$. The metric is $-fdt^2+f^{-1}dr^2+r^2d\Omega^2$, and $N=d\tau/dt$ for an observer at fixed $r$.

**Isotropic radius.** Let $I\subset(0,\infty)$ be an interval on which $f>0$. An isotropic radius on $I$ is a $C^1$ function $R\colon I\to(0,\infty)$ with

$$
\frac{dR}{R}=\frac{dr}{r\sqrt{f(r)}} .
$$

Then $f^{-1}dr^2+r^2d\Omega^2=(r/R)^2(dR^2+R^2d\Omega^2)$, so the spatial metric is conformally flat. $R$ is determined up to a constant factor. For $\Lambda=0$ and $I=(r_s,\infty)$ we fix the factor by $R/r\to1$ as $r\to\infty$.

**Weierstrass curves.** For $a_2,a_4,a_6\in K$, the curve $y^2=x^3+a_2x^2+a_4x+a_6$ consists of its affine solutions and one point $O$ at infinity. The point $O$ is the neutral element of the chord–tangent law: three points on a line, counted with multiplicity, add up to $O$, and $\ominus(x,y)=(x,-y)$. If the cubic on the right has distinct roots, the curve is an *elliptic curve*. If it has a double root, the curve has a node, and the law makes the set $E_{\rm ns}$ of nonsingular points a group. For an elliptic curve, $\omega=dx/(2y)$ is the *invariant differential*. It is regular and nowhere zero, and $\tau_Q^\ast\omega=\omega$ for every translation $\tau_Q(P)=P\oplus Q$ (J. H. Silverman, *The Arithmetic of Elliptic Curves*, 2nd ed., Proposition III.5.1).

**Real components.** Let $0<\lambda<4/27$ and let $e_3<e_2<e_1$ be the roots of $h$. Proposition 4.1 shows that they are real. Then $E_\lambda(\mathbb R)$ has two components:

- the identity component $E^0=\lbrace O\rbrace\cup\lbrace X\ge e_1\rbrace$;
- the oval $\mathcal O_1=\lbrace e_3\le X\le e_2\rbrace$.

The *static arc* is $\Gamma_+=\lbrace P\in\mathcal O_1:Y(P)>0\rbrace$. The 2-torsion points are $T_b=(e_3,0)$, $T_c=(e_2,0)$ and $T_1=(e_1,0)$. The first two represent the black-hole horizon $r_b=-r_s/e_3$ and the cosmological horizon $r_c=-r_s/e_2$. The *real period* is

$$
\Omega=\int_{e_1}^\infty\frac{dX}{\sqrt{h(X)}} .
$$

The *elliptic logarithm* is $\ell(Q)=\int_O^Q\omega\in\mathbb R/\Omega\mathbb Z$ for $Q\in E^0$, integrated along a path in $E^0$.

**Rational points.** For $K=\mathbb Q$ and $E_\lambda$ elliptic, the group $G=E_\lambda(\mathbb Q)$ is finitely generated (Mordell's theorem), so $G\cong\mathbb Z^\rho\oplus G_{\rm tors}$ with a finite group $G_{\rm tors}$. The number $\rho$ is the *rank*. A *rational horizon* is a horizon $r_b$ or $r_c$ that is a rational multiple of $r_s$. For rational $r_s>0$ and $\Lambda$, the set of *rational static radii* is

$$
S=\lbrace r\in(0,\infty): f(r)>0,\ r_s/r\in\mathbb Q,\ \sqrt{f(r)}\in\mathbb Q\rbrace .
$$

**Parametrisations.** A *$K$-parametrisation* is a pair $r(u),N(u)\in K(u)$ of rational functions with $r$ nonconstant and $N(u)^2=f(r(u))$.

## 3. Results

**Theorem 1 (the clock curve).** Let $r_s\ne0$. For $r\ne0$ and any $N$, $N^2=f(r)$ holds if and only if $(X,Y)=(-r_s/r,\ r_sN/r)$ lies on $E_\lambda$. The map $(x,w)\mapsto(-r_sx,\ r_sw)$ is an isomorphism from $C$ to $E_\lambda$, and $N=w/x=-Y/X$. Moreover

$$
\operatorname{disc}(h)=\lambda(4-27\lambda)=\frac\Lambda3\bigl(4-9\Lambda r_s^2\bigr)r_s^2 .
$$

So $E_\lambda$ is an elliptic curve unless $\lambda=0$ or $\lambda=4/27$. For $\lambda=0$ it is the nodal cubic $Y^2=X^2(X+1)$, and for $\lambda=4/27$ it is $Y^2=(X+\tfrac23)^2(X-\tfrac13)$, with a node at $(-\tfrac23,0)$.

**Theorem 2 (isotropic radius and invariant differential).** Let $r_s,\Lambda$ be real, let $I\subset(0,\infty)$ be an interval on which $f>0$, put $N=\sqrt f$ and $w=xN$, and let $R\colon I\to(0,\infty)$ be $C^1$. Then

$$
\frac{dR}R=\frac{dr}{r\sqrt f}\iff d\log R=-\frac{dx}w\iff d\log R=\frac{dX}Y,
$$

where the last form assumes $r_s\ne0$. If $\lambda\notin\lbrace0,4/27\rbrace$, then $dX/Y=2\omega$.

**Theorem 3 ($\Lambda=0$: the multiplicative group).** Let $E_0\colon Y^2=X^2(X+1)$, with node $(0,0)$.

- (a) The map $\psi(O)=1$, $\psi(X,Y)=\dfrac{Y-X}{Y+X}$ is a group isomorphism $E_{0,\rm ns}(K)\to K^\ast$, and $\psi^\ast(dz/z)=dX/Y$.
- (b) Let $r_s>0$, $r>r_s$, $N=\sqrt{1-r_s/r}$, $P=(-r_s/r,\ r_sN/r)$ and $T=(-1,0)$. The point $T$ is the horizon $r=r_s$ and has order 2. Let $R$ be the isotropic radius with $R/r\to1$. Then

$$
\frac{4R}{r_s}=-\psi(P)=\psi(P\oplus T),\qquad \mu:=\frac{r_s}{4R}=\psi(T\ominus P),
$$

$$
r=R(1+\mu)^2,\qquad N=\frac{1-\mu}{1+\mu},\qquad \mu(\ominus P)=\frac1{\mu(P)} .
$$

- (c) For rational $r_s>0$, a radius $r>r_s$ has rational $r_s/r$ and rational $N$ if and only if $\mu\in\mathbb Q$. So the rational static radii of the Schwarzschild field are exactly $r=r_s(1+\mu)^2/(4\mu)$ with $\mu\in\mathbb Q\cap(0,1)$.

The isotropic coordinate $4R/r_s$ is therefore the group coordinate of the point $P\oplus T$, not of $P$. The substitution $\mu\mapsto1/\mu$ is the group inversion $P\mapsto\ominus P$, which changes $N$ into $-N$ at the same $r$.

**Theorem 4 ($0<\lambda<4/27$: the elliptic logarithm).** Let $r_s>0$ and $0<\lambda<4/27$.

- (i) $\ell$ is an isomorphism of topological groups from $E^0$ to $\mathbb R/\Omega\mathbb Z$.
- (ii) $\displaystyle\int_{e_3}^{e_2}\frac{dX}{\sqrt{h(X)}}=\Omega$.
- (iii) For $s\in[0,\Omega/2]$ put $P_s=T_b\oplus\ell^{-1}(s)$. Then $s\mapsto P_s$ runs from $T_b$ along the static arc $\Gamma_+$ to $T_c$. Every isotropic radius on $(r_b,r_c)$ extends continuously to $[r_b,r_c]$. Writing $R(P)$ for its value at the radius $-r_s/X(P)$ of a point $P\in\Gamma_+\cup\lbrace T_b,T_c\rbrace$, it satisfies

$$
\log R(P_s)=\log R(r_b)+2s .
$$

In particular $R(r_c)/R(r_b)=e^{\Omega}$. If $P$ and $P'$ lie on $\Gamma_+$, then $\log R(P')-\log R(P)=2\tilde\ell(P'\ominus P)$, where $\tilde\ell$ is the representative of $\ell$ in $(-\Omega/2,\Omega/2]$.

Translation by a point $Q\in E^0$ thus multiplies $R$ by $e^{2\tilde\ell(Q)}$, as long as the point stays on the arc. In this sense the isotropic radius is the group parameter also for $\Lambda>0$. The curve is no longer rational, however, and $r$ is not a rational function of $R$: if it were, $N=(R/r)dr/dR$ would be one too, against Theorem 5.

**Theorem 5 (rational parametrisations).** Let $r_s,\Lambda\in K$. The following are equivalent.

1. A $K$-parametrisation exists.
2. A $\overline K$-parametrisation exists.
3. $r_s\Lambda(9\Lambda r_s^2-4)=0$.

In each case of (3) the following pairs are $K$-parametrisations:

| case | $r(u)$ | $N(u)$ |
| --- | --- | --- |
| $\Lambda=0$, $r_s\ne0$ | $\dfrac{r_s}{1-u^2}$ | $u$ |
| $\Lambda=r_s=0$ | $u$ | $1$ |
| $r_s=0\ne\Lambda$ (de Sitter) | $\dfrac{-2u}{u^2+\Lambda/3}$ | $\dfrac{\Lambda/3-u^2}{\Lambda/3+u^2}$ |
| $9\Lambda r_s^2=4$, $r_s\ne0$ (Nariai) | $\dfrac{-3r_s\Lambda}{\Lambda+3u^2}$ | $\bigl(r-\tfrac32r_s\bigr)u$ |

For real $r_s>0$ the static region is nonempty if and only if $\lambda<4/27$ (Section 4.4). So whenever a mass and a positive cosmological constant share a static region, there is no parametrisation, even over $\mathbb C$. The Nariai case has no static region at all.

**Theorem 6 (rational static radii).** Let $r_s,\Lambda\in\mathbb Q$, $r_s>0$, $0<\lambda<4/27$, $G=E_\lambda(\mathbb Q)$, and let $h_{\mathbb Q}\in\lbrace0,1,2\rbrace$ be the number of rational horizons.

- (a) The map $r\mapsto(-r_s/r,\ (r_s/r)\sqrt{f(r)})$ is a bijection from $S$ onto $G\cap\Gamma_+$. The other points of $G\cap\mathcal O_1$ are their negatives (same radius, clock rate $-N$) and the rational horizons $T_b,T_c$.
- (b) If $G\subset E^0$, then $S=\varnothing$.
- (c) If $G\not\subset E^0$ and $\rho=0$, then $S$ is finite, and

$$
\lvert S\rvert=\tfrac12\bigl(\lvert G\rvert/2-h_{\mathbb Q}\bigr)\le3 .
$$

  $S\ne\varnothing$ holds exactly when $G$ has a point of $\mathcal O_1$ of order at least 3. Every such point has even order, at least 4.
- (d) If $G\not\subset E^0$ and $\rho\ge1$, then $S$ is dense in $(r_b,r_c)$.

Hence $S$ is infinite $\iff$ $S$ is dense $\iff$ $\rho\ge1$ and $G\cap\mathcal O_1\ne\varnothing$. Moreover $S=\varnothing$ $\iff$ $G\cap\mathcal O_1$ consists of 2-torsion points.

**Theorem 7 (all three cases occur).** Throughout, $r_s>0$ is rational and $\Lambda=3\lambda/r_s^2$.

| $\lambda$ | $G=E_\lambda(\mathbb Q)$ | $S$ |
| --- | --- | --- |
| $6/125$ | rank 0, $G\cap\mathcal O_1=\varnothing$ | $\varnothing$ |
| $1/9$ | $\lbrace O\rbrace$ | $\varnothing$ |
| $26/15625$ | $\mathbb Z\times\mathbb Z/2$, contained in $E^0$ | $\varnothing$ |
| $2^{10}3^217/11^6=156672/1771561$ | $\mathbb Z/4$, generated by $(-\tfrac{72}{121},-\tfrac{312}{1331})$ | $\lbrace 121r_s/72\rbrace$, clock rate $13/33$ |
| $1/8$ | rank 1, torsion $\lbrace O,T_c\rbrace$ | dense in $((\sqrt5-1)r_s,2r_s)$ |

The row $26/15625$ shows that an infinite group of rational points can still give no rational static radius. For $\lambda=1/8$ the point $(-\tfrac34,\tfrac18)$ gives $r_s/r=3/4$ with clock rate $1/6$. Its triple gives $r_s/r=1763/3364$ with clock rate $14751/102254$. The cosmological horizon $r_c=2r_s$ is rational.

**Proposition 8 (points of order 4 in the static region).** Let $\lambda\in\mathbb Q\cap(0,4/27)$. Then $G$ has a point of order 4 on $\mathcal O_1$ if and only if

$$
\lambda=e^2(1+e),\qquad e=\frac2{t^2-3},
$$

for some $t\in\mathbb Q$ with $t>3$ and $(t-1)(t-3)(t^2-3)\in\mathbb Q^{\ast2}$. The curve $D\colon v^2=(t-1)(t-3)(t^2-3)$ is birational to $J\colon y^2=x^3-12x$ via $t=1+4/(x+2)$, $v=4y/(x+2)^2$. Since $(-2,4)\in J(\mathbb Q)$ has infinite order, infinitely many $\lambda$ arise this way. For each of them $S\ne\varnothing$. The value $t=13/4$ gives the fourth row of Theorem 7, and $t=123/25$ gives another.

**Theorem 9 (electric charge).** Let $r_s,q,\Lambda\in K$ ($q=Q^2$ for a charge $Q$), and put

$$
f=1-\frac{r_s}r+\frac q{r^2}-\frac\Lambda3r^2,\qquad F(X,Y)=X^2Y^2-r_sXY^3+qY^4-\tfrac\Lambda3X^4 .
$$

Then $F(r,1)=r^2f(r)$.

- (a) On every interval with $f>0$, $d\log R=-dx/w$ with $w^2=qx^4-r_sx^3+x^2-\Lambda/3$.
- (b) A $\overline K$-parametrisation exists if and only if $F$ has a repeated linear factor over $\overline K$. This happens exactly when $\Lambda=0$, or $r_s=q=0$, or $f$ has a double zero at some $r\ne0$ in $\overline K$.
- (c) Suppose $F$ has a repeated linear factor over $\overline K$. Then exactly one of the following holds:
  - ($\alpha$) $F=cS^2$ with $c\in K^\ast$ and $S\in K[X,Y]$;
  - ($\beta$) $F=L^2T$ with $L,T\in K[X,Y]$, $L$ linear and $T$ a quadratic form with distinct roots.

  A $K$-parametrisation exists if and only if $c\in K^{\ast2}$ in case ($\alpha$), and if and only if the smooth conic $Z^2=T(X,Y)$ has a $K$-point in case ($\beta$).
- (d) For $K=\mathbb R$, if $f(r_0)>0$ for some $r_0\ne0$, then a parametrisation exists if and only if $F$ has a repeated linear factor.
- (e) Over $\mathbb Q$ the criterion of (b) is not sufficient. For $r_s=14$, $q=10$, $\Lambda=-9$ one has $r^2f=(r-1)^2(3r^2+6r+10)$. The curve has genus 0, yet the only rational $r\ne0$ with rational $N$ is the extremal horizon $r=1$.

Theorem 9 contains Theorem 5 ($q=0$). With $q\Lambda\ne0$, every degenerate horizon gives genus 0 as well: the extremal Reissner–Nordström–(anti-)de Sitter, the charged Nariai and the ultracold cases. So the genus-0 members are not only Schwarzschild, Reissner–Nordström, de Sitter and Nariai.

**Remarks.**

- The hypothesis "distinct roots" in ($\beta$) cannot be dropped. For $r_s=0$, $\Lambda=3/2$, $q=-1/2$ one has $F=-\tfrac12(X-Y)^2(X+Y)^2$. This is case ($\alpha$) with $c=-1/2$, which is not a square in $\mathbb Q$ or in $\mathbb Q(i)$, so there is no parametrisation over these fields. Writing $F=L^2T$ with $T=-\tfrac12(X+Y)^2$ gives a degenerate conic with the rational point $(1:-1:0)$, which would wrongly suggest one.
- The condition $r>0$ in $S$ matters. For $\lambda=1/8$ and $r_s=1$, the radius $r=-16/17$ has $f=(95/68)^2$. Its point is $(17/16,-95/64)=2P$ on $E^0$, not on the oval.
- The cases $\lambda<0$ (anti-de Sitter, where $E_\lambda(\mathbb R)$ is connected) and $\lambda\ge4/27$ (no static region) are not treated in Theorem 6.

## 4. Proofs of Theorems 1 to 4

### 4.1 Theorem 1

$X^3+X^2-\lambda=-r_s^3x^3+r_s^2x^2-r_s^2\Lambda/3=r_s^2h_C(x)$ when $X=-r_sx$. So $Y^2-h(X)=r_s^2(w^2-h_C(x))$ when $Y=r_sw$, and for $r_s\ne0$ the affine map is an isomorphism from $C$ to $E_\lambda$. Since $x^2f(r)=h_C(x)$, $N^2=f(r)$ holds if and only if $w=xN$ satisfies $w^2=h_C(x)$. Then $N=w/x=Y/\xi=-Y/X$.

For a cubic $X^3+aX^2+bX+c$ the discriminant is $a^2b^2-4b^3-4a^3c-27c^2+18abc$. With $a=1$, $b=0$, $c=-\lambda$ this is $4\lambda-27\lambda^2$. Substituting $\lambda=\Lambda r_s^2/3$ gives the second form. Finally, $(X+\tfrac23)^2(X-\tfrac13)=X^3+X^2-\tfrac4{27}$. $\square$

### 4.2 Theorem 2

$dx/dr=-1/r^2$ and $w=N/r$, so $-(dx/dr)/w=1/(rN)$. Likewise $dX/dr=r_s/r^2$ and $Y=r_sN/r$, so $(dX/dr)/Y=1/(rN)$. Since $X=-r_sx$ and $Y=r_sw$, the forms $dX/Y$ and $-dx/w$ agree, and $dX/Y=2\cdot dX/(2Y)=2\omega$. $\square$

### 4.3 Theorem 3

*(a) Bijectivity.* A line through the node with slope $t=Y/X$ meets $E_0$ once more, at $(t^2-1,\ t(t^2-1))$. For $t=\pm1$ this is the node itself, and $t=\infty$ corresponds to $O$. So $t\mapsto(t^2-1,t(t^2-1))$, together with $\infty\mapsto O$, is a bijection from $\mathbb P^1(K)\setminus\lbrace\pm1\rbrace$ onto $E_{0,\rm ns}(K)$. In this coordinate $\psi=(t-1)/(t+1)$. The Möbius map $t\mapsto(t-1)/(t+1)$ sends $\mathbb P^1\setminus\lbrace\pm1\rbrace$ bijectively onto $\mathbb P^1\setminus\lbrace0,\infty\rbrace=K^\ast$, with $\infty\mapsto1$.

*(a) Homomorphism.* Let a line meet $E_{0,\rm ns}$ in $P_1,P_2,P_3$, counted with multiplicity. We show $\psi(P_1)\psi(P_2)\psi(P_3)=1$.

- If the line is the line at infinity, all three points are $O$.
- If the line is vertical, $X=$ const, it meets the curve in the points with slopes $t$ and $-t$ and in $O$. Then $\frac{t-1}{t+1}\cdot\frac{-t-1}{-t+1}=1$.
- Otherwise the line is $aX+bY+c=0$ with $b\ne0$. It avoids $O$. It also avoids the node: a line through the node meets the curve in at most one further point, or only in the node if its slope is $\pm1$. So $c\ne0$. Substituting the parametrisation gives $g(t)=bt^3+at^2-bt+(c-a)=b\prod(t-t_i)$. Since the parametrisation is an isomorphism onto $E_{0,\rm ns}\setminus\lbrace O\rbrace$, root multiplicities are intersection multiplicities. Now $g(1)=g(-1)=c$, so $b\prod(1-t_i)=-b\prod(1+t_i)$. This gives $\prod(t_i-1)=\prod(t_i+1)$, which is the claim.

The triples $(P,Q,\ominus(P\oplus Q))$ and $(R,\ominus R,O)$ are collinear. So $\psi(\ominus R)=\psi(R)^{-1}$ and $\psi(P\oplus Q)=\psi(P)\psi(Q)$. This is Proposition III.2.5 of Silverman's book.

*(a) Differential.* On the parametrisation, $d\log\frac{t-1}{t+1}=\frac{2dt}{t^2-1}$ and $\frac{dX}Y=\frac{2tdt}{t(t^2-1)}$.

*(b)* With $\xi=r_s/r$ we get $\psi(P)=\frac{\xi N+\xi}{\xi N-\xi}=\frac{N+1}{N-1}$, which is less than $-1$ for $0<N<1$. By Theorem 2 and (a), $d\log R=d\log\lvert\psi(P(r))\rvert$ on $(r_s,\infty)$. So $R=c\lvert\psi(P(r))\rvert$ for a constant $c>0$. As $r\to\infty$, $N=1-\frac{r_s}{2r}+O(r^{-2})$ and $\psi(P)=-\frac{4r}{r_s}(1+O(r^{-1}))$. The normalisation $R/r\to1$ forces $c=r_s/4$, so $4R/r_s=-\psi(P)$.

Since $\psi(T)=\frac{0+1}{0-1}=-1$, we have $-\psi(P)=\psi(P\oplus T)$. As $T=\ominus T$, $\mu=1/\psi(P\oplus T)=\psi(\ominus P\oplus T)=\psi(T\ominus P)$. Explicitly $\mu=-1/\psi(P)=\frac{1-N}{1+N}$, so $N=\frac{1-\mu}{1+\mu}$. Then $\frac{r_s}r=1-N^2=\frac{4\mu}{(1+\mu)^2}$, so $r=\frac{r_s}{4\mu}(1+\mu)^2=R(1+\mu)^2$. Finally $\psi(\ominus P)=\psi(P)^{-1}$ gives $\mu(\ominus P)=-\psi(P)=1/\mu(P)$.

*(c)* $\mu=(1-N)/(1+N)$ is rational if and only if $N$ is, and then $r_s/r=4\mu/(1+\mu)^2$ is rational. Conversely, if $r_s/r$ and $N$ are rational, so is $\mu$. $\square$

$E_{0,\rm ns}(\mathbb R)\cong\mathbb R^\ast$ has two components. The static exterior, $\psi<-1$, lies on the component $\psi<0$, which does not contain $O$. This is the degenerate form of the oval used below.

### 4.4 The real structure for $0<\lambda<4/27$

**Proposition 4.1 (static region and oval).** Let $r_s>0$ and $0<\lambda<4/27$, and put $\tilde h(\xi)=h(-\xi)=-\xi^3+\xi^2-\lambda$.

- $\tilde h$ has roots $\xi_1\in(-\tfrac13,0)$, $\xi_2\in(0,\tfrac23)$ and $\xi_3\in(\tfrac23,1)$, and $\tilde h>0$ exactly on $(-\infty,\xi_1)\cup(\xi_2,\xi_3)$.
- For $r>0$, $f(r)>0$ holds exactly on $(r_b,r_c)$ with $r_b=r_s/\xi_3$ and $r_c=r_s/\xi_2$.
- The roots of $h$ are $e_i=-\xi_i$. So $e_3\in(-1,-\tfrac23)$, $e_2\in(-\tfrac23,0)$ and $e_1\in(0,\tfrac13)$. An affine real point of $E_\lambda$ lies on $\mathcal O_1$ if and only if $X<0$.
- The map $r\mapsto P_r=(-r_s/r,\ (r_s/r)\sqrt{f(r)})$ is a homeomorphism from $(r_b,r_c)$ onto $\Gamma_+$, with inverse $P\mapsto-r_s/X(P)$.

For $r_s,\Lambda\in\mathbb Q$ it restricts to a bijection from $S$ onto $E_\lambda(\mathbb Q)\cap\Gamma_+$.

*Proof.* $\tilde h(0)=\tilde h(1)=-\lambda<0$, $\tilde h(\tfrac23)=\tilde h(-\tfrac13)=\tfrac4{27}-\lambda>0$, and $\tilde h\to+\infty$ as $\xi\to-\infty$. This places the three roots. The leading coefficient is negative, which gives the sign pattern. Since $\xi^2f=\tilde h(\xi)$, the static region follows.

$h\ge0$ exactly on $[e_3,e_2]\cup[e_1,\infty)$, so $E_\lambda(\mathbb R)$ is $\lbrace O\rbrace$ together with the points $(X,\pm\sqrt{h(X)})$ for $X$ in these intervals. As $e_2<0<e_1$, the sign of $X$ separates the oval from $E^0$.

$X=-r_s/r$ maps $(r_b,r_c)$ homeomorphically onto $(e_3,e_2)$, and $Y=\sqrt{h(X)}>0$ there. For rational $r_s$, $X$ is rational if and only if $r_s/r$ is. Then $Y=\xi N$ is rational if and only if $N$ is, and $Y^2=h(X)\iff N^2=f(r)$ by Theorem 1. $\square$

For real $r_s>0$ and $\lambda\ge4/27$, $\tilde h(\xi)\le\max_{\xi>0}(\xi^2-\xi^3)-\lambda=\tfrac4{27}-\lambda\le0$ for $\xi>0$, so the static region is empty. For $\lambda\le0$ it contains all small $\xi>0$, that is all large $r$ for $\lambda=0$, and all $r$ beyond the black-hole horizon for $\lambda<0$. This gives the statement after Theorem 5.

**Lemma 4.2 (real structure).** Let $0<\lambda<4/27$.

- (a) $E(\mathbb R)$ is a compact abelian real Lie group of dimension 1. It is the real locus of a smooth projective curve, and the group law is a morphism defined over $\mathbb R$ (Silverman, Theorem III.3.6).
- (b) $E^0$ is an open and closed subgroup of index 2, and $\mathcal O_1=P_0\oplus E^0$ for every $P_0\in\mathcal O_1$. The identity component of a topological group is a closed subgroup, and in a manifold the components are open, so the cosets of $E^0$ are exactly the two components. Consequently $2E(\mathbb R)\subset E^0$. Every point of odd order $n$ lies in $E^0$, because $P=2\cdot\tfrac{n+1}2P$.
- (c) Every infinite subgroup $H$ of $\mathbb R/\Omega\mathbb Z$ is dense. Its closure lifts to a closed subgroup of $\mathbb R$ that contains $\Omega\mathbb Z$. Such a subgroup is $(\Omega/n)\mathbb Z$ for some $n\ge1$ or all of $\mathbb R$, and the first is excluded because $H$ is infinite.

### 4.5 Theorem 4

$\omega$ is a nowhere-vanishing real-analytic 1-form on the compact 1-manifold $E(\mathbb R)$. It orients each component, and the integral of $\omega$ once around a component in this orientation is its *$\omega$-length*. Traverse $E^0$ from $O$ along the branch $Y<0$ down to $T_1$ and back along $Y>0$ to $O$. Along this path $\omega=dX/(2Y)$ is positive on both branches, so it is the positive orientation, and the $\omega$-length of $E^0$ is $2\int_{e_1}^\infty dX/(2\sqrt h)=\Omega$. The integral converges at the simple root and at infinity.

*(i)* Two paths in $E^0$ from $O$ to $Q$ differ by a multiple of the loop, so $\ell$ is well defined modulo $\Omega$. Let $Q_1,Q_2\in E^0$ and let $\gamma$ run from $O$ to $Q_2$ inside $E^0$. The translate $\tau_{Q_1}\gamma$ runs from $Q_1$ to $Q_1\oplus Q_2$ inside $E^0$, because $E^0$ is a subgroup. Since $\tau_{Q_1}^\ast\omega=\omega$,

$$
\ell(Q_1\oplus Q_2)=\ell(Q_1)+\int_{\tau_{Q_1}\gamma}\omega=\ell(Q_1)+\int_\gamma\tau_{Q_1}^\ast\omega=\ell(Q_1)+\ell(Q_2).
$$

$\ell$ is a local diffeomorphism, since $d\ell=\omega\ne0$. It is strictly monotone along the oriented circle $E^0$ and increases by exactly $\Omega$ once around, so it is a homeomorphism onto $\mathbb R/\Omega\mathbb Z$.

*(ii)* Substitute $X=e_3+(e_2-e_3)\sin^2\theta$ on $[e_3,e_2]$, with $\theta\in[0,\pi/2]$. Then $X-e_3=(e_2-e_3)\sin^2\theta$, $e_2-X=(e_2-e_3)\cos^2\theta$ and $e_1-X=(e_1-e_3)\cos^2\theta+(e_1-e_2)\sin^2\theta$, so

$$
\int_{e_3}^{e_2}\frac{dX}{\sqrt h}=\int_0^{\pi/2}\frac{2\,d\theta}{\sqrt{(e_1-e_3)\cos^2\theta+(e_1-e_2)\sin^2\theta}} .
$$

Substitute $X=e_1+(e_1-e_2)\cot^2\varphi$ on $[e_1,\infty)$, with $\varphi\in(0,\pi/2]$. Then $X-e_2=(e_1-e_2)/\sin^2\varphi$ and $(X-e_3)\sin^2\varphi=(e_1-e_3)\sin^2\varphi+(e_1-e_2)\cos^2\varphi$, so

$$
\Omega=\int_0^{\pi/2}\frac{2\,d\varphi}{\sqrt{(e_1-e_3)\sin^2\varphi+(e_1-e_2)\cos^2\varphi}} .
$$

The substitution $\theta=\pi/2-\varphi$ carries one integral into the other. Equivalently: $\tau_{T_b}$ maps $E^0$ onto $\mathcal O_1$ and preserves $\omega$, hence $\omega$-length, and the $\omega$-length of $\mathcal O_1$ is the left side of (ii). By Gauss's formula $\int_0^{\pi/2}d\theta/\sqrt{a^2\cos^2\theta+b^2\sin^2\theta}=\pi/(2\mathrm{AGM}(a,b))$, both integrals equal $\pi/\mathrm{AGM}(\sqrt{e_1-e_3},\sqrt{e_1-e_2})$, where AGM is the arithmetic–geometric mean.

*(iii)* Put $Q_s=\ell^{-1}(s)$, so that $\omega(\dot Q_s)=1$. Then $\omega(\dot P_s)=(\tau_{T_b}^\ast\omega)(\dot Q_s)=1$, so $P_s$ moves along $\mathcal O_1$ in the positive direction with unit $\omega$-speed. On $\Gamma_+$, $\omega=dX/(2Y)$ is positive in the direction of growing $X$. Since $X=e_3$ is the minimum of $X$ on the oval, the positive direction leaves $T_b$ into $\Gamma_+$. By (ii), $\Gamma_+$ has $\omega$-length $\Omega/2$. So $P_s\in\Gamma_+$ for $0<s<\Omega/2$, and $P_{\Omega/2}=T_c$.

By Theorem 2, $\frac d{ds}\log R(P_s)=2\omega(\dot P_s)=2$. The integral $\int dr/(r\sqrt f)$ converges at the simple zeros $r_b,r_c$ of $f$, so $R$ extends continuously to $[r_b,r_c]$. For the last statement, write $P=P_s$ and $P'=P_{s'}$. Then $P'\ominus P=\ell^{-1}(s'-s)$ with $s'-s\in(-\Omega/2,\Omega/2)$, since $s,s'\in(0,\Omega/2)$, and $\log R(P')-\log R(P)=2(s'-s)$. $\square$

## 5. Proof of Theorem 5

Let $k$ be algebraically closed of characteristic 0. For forms $A,B\in k[U,V]$ put $J(A,B)=A_UB_V-A_VB_U$. If $\deg A=\deg B=d$, then $J(A,B)$ is zero or a form of degree $2d-2$. $J$ is bilinear and alternating, and $J(H^2,B)=2HJ(H,B)$.

**Lemma 5.1.** If $A,B\in k[U,V]$ are coprime forms of degree $d\ge1$, then $J(A,B)\ne0$.

*Proof.* By Euler's identity $UA_U+VA_V=dA$, and likewise for $B$. Substituting $UA_U=dA-VA_V$ and $UB_U=dB-VB_V$ into $UJ$ gives $UJ=d(AB_V-A_VB)$. In the same way $VJ=d(A_UB-AB_U)$. If $J=0$, then $AB_V=A_VB$ and $A_UB=AB_U$. As $\gcd(A,B)=1$, $A$ divides $A_V$ and $A_U$. These have degree less than $d$ or vanish, so $A_U=A_V=0$. Then $dA=0$, a contradiction. $\square$

**Lemma 5.2.** Let $F\in k[X,Y]$ be a binary quartic form with four pairwise non-proportional linear factors, $F=c\prod_{i=1}^4(\beta_iX-\alpha_iY)$, and let $A,B$ be coprime forms of degree $d\ge1$. Then $F(A,B)$ is not a square in $k(U,V)$.

*Proof.* Put $L_i=\beta_iA-\alpha_iB$ and $\delta_{ij}=\alpha_j\beta_i-\alpha_i\beta_j\ne0$.

- Each $L_i$ is a nonzero form of degree $d$. If $L_i=0$, one of $A,B$ would divide the other, which is impossible for coprime forms of positive degree.
- The $L_i$ are pairwise coprime: $\beta_jL_i-\beta_iL_j=\delta_{ij}B$ and $\alpha_jL_i-\alpha_iL_j=\delta_{ij}A$, so a common factor of $L_i$ and $L_j$ would divide $A$ and $B$.
- $J(L_i,L_j)=-\delta_{ij}J(A,B)$, by bilinearity.

Suppose $F(A,B)=G^2$ with $G\in k(U,V)$. Then $G\in k[U,V]$, since a factorial ring is integrally closed. Unique factorisation and pairwise coprimality give $L_i=c_iH_i^2$ with $c_i\in k^\ast$. For $j\ne i$, $J(L_i,L_j)=2c_iH_iJ(H_i,L_j)$, so $H_i$ divides $J(A,B)$. The $H_i$ are pairwise coprime, so $H_1H_2H_3H_4$ divides $J(A,B)$. The product has degree $2d$. The right side is nonzero by Lemma 5.1 and has degree $2d-2$. Contradiction. $\square$

*Proof of Theorem 5.* (1)⇒(2) is trivial.

(2)⇒(3). Write $r=a/b$ with coprime $a,b\in\overline K[u]$ and $d=\max(\deg a,\deg b)\ge1$, and put $A=V^da(U/V)$ and $B=V^db(U/V)$. These are coprime forms of degree $d$: $V$ does not divide both, because $d$ is the larger degree, and any other common factor would give a common root of $a$ and $b$. With $\tilde N=N(U/V)$ we get $\tilde N^2=f(A/B)$, so $(\tilde NAB)^2=F(A,B)$ with

$$
F(X,Y)=X^2Y^2f(X/Y)=X^2Y^2-r_sXY^3-\tfrac\Lambda3X^4=X\,G_3,\qquad G_3=-\tfrac\Lambda3X^3+XY^2-r_sY^3 .
$$

By Lemma 5.2, $F$ has a repeated linear factor. Suppose $r_s\Lambda\ne0$. Then $[1:0]$ is not a root of $F$, since $G_3(1,0)=-\Lambda/3$. The root $[0:1]$ of $X$ is not a root of $G_3$, since $G_3(0,1)=-r_s$. The other roots are $[\rho:1]$ with $g(\rho)=-\frac\Lambda3\rho^3+\rho-r_s=0$, and $\operatorname{disc}(g)=\frac\Lambda3(4-9\Lambda r_s^2)$. So a repeated root forces $9\Lambda r_s^2=4$.

(3)⇒(1). The table gives parametrisations, verified by direct substitution. The de Sitter one consists of the lines through $(r,N)=(0,1)$ on the conic $N^2+\frac\Lambda3r^2=1$. In the Nariai case

$$
r-r_s-\tfrac\Lambda3r^3=-\tfrac\Lambda3\bigl(r-\tfrac32r_s\bigr)^2(r+3r_s),\qquad\text{so}\qquad f=-\tfrac\Lambda3\bigl(r-\tfrac32r_s\bigr)^2\Bigl(1+\frac{3r_s}r\Bigr).
$$

Take $N=(r-\frac32r_s)u$ with $u^2=-\frac\Lambda3(1+3r_s/r)$. This relation is linear in $1/r$ and gives the stated $r(u)$. $\square$

In the Nariai case the double root $r=\tfrac32r_s$ is the photon-sphere radius, and $f\le0$ for all $r>0$. Conceptually, (2)⇒(3) says that a curve of genus 1 is not the image of a rational curve (Lüroth's theorem with the Riemann–Hurwitz formula). Lemma 5.2 is an elementary form of this.

## 6. Proofs of Theorems 6 and 7 and Proposition 8

### 6.1 Theorem 6

Let $G^0=G\cap E^0$. It has index 1 or 2 in $G$. If the index is 2, then $G\cap\mathcal O_1=P_0\oplus G^0$ for any $P_0\in G\cap\mathcal O_1$ (Lemma 4.2(b)), so $\lvert G\cap\mathcal O_1\rvert=\lvert G^0\rvert$.

(a) is Proposition 4.1. The points of $\mathcal O_1$ with $Y=0$ are $T_b$ and $T_c$, and they are rational exactly when the corresponding horizon is.

(b) follows from (a), since $\Gamma_+\subset\mathcal O_1$ is disjoint from $E^0$.

(c) Now $G$ is finite and $\lvert G\cap\mathcal O_1\rvert=\lvert G\rvert/2$. The points with $Y\ne0$ come in pairs $\pm P$ with the same radius, and the remaining $h_{\mathbb Q}$ points are the rational horizons. This gives the formula. A point of $\mathcal O_1$ with $Y\ne0$ has order at least 3, and the order is even by Lemma 4.2(b).

For the bound we use Mazur's theorem (B. Mazur, *Publ. Math. IHÉS* 47 (1977)): $G$ is $\mathbb Z/n$ with $1\le n\le10$ or $n=12$, or $\mathbb Z/2\times\mathbb Z/2n$ with $1\le n\le4$. Since $G^0$ has index 2, $\lvert G\rvert$ is even.

- *$G=\mathbb Z/n$.* The only subgroup of index 2 is $2G$, so $G^0=2G$. The only element of order 2 is $\tfrac n2$, and it lies on $\mathcal O_1$ exactly when $\tfrac n2$ is odd. So $h_{\mathbb Q}=1$ for $n\equiv2\pmod4$ and $h_{\mathbb Q}=0$ otherwise. This gives $\lvert S\rvert=0,1,1,2,2,3$ for $n=2,4,6,8,10,12$.
- *$G=\mathbb Z/2\times\mathbb Z/2n$.* All three real 2-torsion points are rational, and two of them lie on $\mathcal O_1$. So $h_{\mathbb Q}=2$ and $\lvert S\rvert=n-1\le3$.

(d) $G\cong\mathbb Z^\rho\oplus G_{\rm tors}$ with $\rho\ge1$, so $G^0$ is infinite. By Theorem 4(i) and Lemma 4.2(c) it is dense in $E^0$, so $P_0\oplus G^0$ is dense in $\mathcal O_1$. For a nonempty open $W\subset(r_b,r_c)$, the image of $W$ in $\Gamma_+$ under the homeomorphism of Proposition 4.1 is a nonempty open subset of $\mathcal O_1$. It contains a point of $G$, and that point gives an element of $S\cap W$.

The final equivalences follow from (a) to (d). $\square$

Mazur's theorem is used only for the bound 3. Whether $\lvert S\rvert=2$ or $3$ occurs is not decided here.

### 6.2 Tools for the examples

**Lemma 6.1 (2-isogeny classes).** Let $E'\colon y^2=x(x^2+ax+b)$ with $a,b\in\mathbb Z$ and $b(a^2-4b)\ne0$. If $(x,y)\in E'(\mathbb Q)$ and $x\ne0$, then $x\in d\mathbb Q^{\ast2}$ for a squarefree $d$ dividing $b$, and

$$
N^2=dM^4+aM^2e^2+(b/d)e^4
$$

has an integer solution with $\gcd(M,e)=1$ and $Me\ne0$.

*Proof.* Write $x=m/e^2$ and $y=n/e^3$ in lowest terms, as for every rational point on an integral monic cubic. Then $n^2=m(m^2+ame^2+be^4)$. Let $g=\gcd(m,\ m^2+ame^2+be^4)$. It divides $be^4$ and $m$, and $\gcd(m,e)=1$, so $g\mid b$. Write $m=gm_1$ and $m^2+ame^2+be^4=gk_1$. Then $\gcd(m_1,k_1)=1$ and $m_1k_1$ is a square, so $m_1=\pm M_0^2$ and $x\in(\pm g)\mathbb Q^{\ast2}$. Write $\pm g=ds^2$ with $d$ squarefree; then $d\mid b$ and $x=du^2$ with $u=sM_0/e$. Write $u=M/e'$ in lowest terms. From $y^2=du^2(d^2u^4+adu^2+b)$ we get $(y/(du))^2=du^4+au^2+b/d$. Multiplying by $e'^4$ gives the equation with $N=e'^2y/(du)$. $N$ is rational and $N^2$ is an integer, so $N$ is an integer. $\square$

Conversely, such a solution gives the point $(dM^2/e^2,\ dMN/e^3)$. Let $\alpha\colon E'(\mathbb Q)\to\mathbb Q^\ast/\mathbb Q^{\ast2}$ be the homomorphism with $\alpha(O)=1$, $\alpha(0,0)=b$ and $\alpha(x,y)=x$ otherwise. Let $\bar\alpha$ be the same map for the isogenous curve $\bar E'\colon y^2=x(x^2-2ax+a^2-4b)$. Then the rank $\rho$ satisfies $2^\rho=\lvert\alpha(E'(\mathbb Q))\rvert\lvert\bar\alpha(\bar E'(\mathbb Q))\rvert/4$ (J. H. Silverman and J. Tate, *Rational Points on Elliptic Curves*, Chapter III). A class $d$ is excluded from the image when the equation of Lemma 6.1 has no real solution with $Me\ne0$, or no solution modulo some $p^k$ with $p\nmid\gcd(M,e)$. A class is included when a point realises it.

**Torsion.** For an integral model and an odd prime $p$ of good reduction, the $\ell$-part of $E(\mathbb Q)_{\rm tors}$ embeds in $\tilde E(\mathbb F_p)$ for every prime $\ell\ne p$ (Silverman, Proposition VII.3.1). The Nagell–Lutz theorem (Silverman–Tate, Chapter II) states that torsion points of an integral model $y^2=x^3+a_2x^2+a_4x+a_6$ have integer coordinates. So a point with a non-integral multiple has infinite order.

**Integral models.** $x=s^2X+c$, $y=s^3Y$ turns $E_\lambda$ into the integral models used below:

| $\lambda$ | $(s,c)$ | model |
| --- | --- | --- |
| $1/8$ | $(2,2)$ | $y^2=x(x^2-2x-4)$ |
| $1/8$ | $(2,0)$ | $y^2=x^3+4x^2-8$ |
| $156672/1771561$ | $(11,-32)$ | $y^2=x(x^2+217x+10816)$ |
| $6/125$ | $(5,-5)$ | $y^2=x(x^2+40x+325)$ |
| $1/9$ | $(3,3)$ | $y^2=x^3-27x-27$ |
| $26/15625$ | $(5,-1)$ | $y^2=x(x^2+28x+53)$ |

### 6.3 Theorem 7

**$\lambda=6/125$.** Here $\lambda=e_1^2(1+e_1)$ with $e_1=\frac15$, and the other roots of $h$ are $-(3\pm\sqrt3)/5$. On $E'\colon y^2=x(x^2+40x+325)$, with $x=25X-5$, the point $(0,0)$ is $T_1$, and the oval is $x\in[-20-5\sqrt3,-20+5\sqrt3]$, which lies in $x<0$. Let $P\in G\cap\mathcal O_1$. Then $x(P)<0$, so by Lemma 6.1 some $d\in\lbrace-1,-5,-13,-65\rbrace$ admits a primitive solution of $N^2=dM^4+40M^2e^2+(325/d)e^4$. For each of these $d$, both $d$ and $325/d$ are $\equiv3\pmod4$. So $N^2\equiv3(M^4+e^4)\pmod4$. With $M,e$ not both even, $M^4+e^4\equiv1$ or $2$, and $N^2\equiv3$ or $2\pmod4$, which is impossible. Hence $G\cap\mathcal O_1=\varnothing$ and $S=\varnothing$. The rank is 0, although this is not needed: $\alpha(G)=\lbrace1,13\rbrace$, since the negative classes are excluded by the argument above and the classes $5,65$ are insoluble modulo 3, and $\bar\alpha(\bar G)=\lbrace1,3\rbrace$ on $y^2=x(x^2-80x+300)$, since the negative classes are insoluble over $\mathbb R$, the classes $2,6,10,30$ modulo $2^4$, and $5,15$ modulo $5^2$.

**$\lambda=26/15625$.** Here $\lambda=e_1^2(1+e_1)$ with $e_1=\frac1{25}$. On $E'\colon y^2=x(x^2+28x+53)$, with $x=25X-1$, the point $(0,0)$ is $T_1$, and the oval is $x\in[-14-\sqrt{143},-14+\sqrt{143}]$, which lies in $x<0$. A rational point on the oval would give a primitive solution for $d\in\lbrace-1,-53\rbrace$. Both $d$ and $53/d$ are $\equiv3\pmod4$ and $28\equiv0\pmod4$, so the argument modulo 4 used for $\lambda=6/125$ excludes both. Hence $G\subset E^0$ and $S=\varnothing$. But $P=(\frac1{20},\frac{31}{1000})\in G$, which is $(\frac14,\frac{31}8)$ on $E'$. It is not integral, so it has infinite order by Nagell–Lutz. The descent gives $\alpha(G)=\lbrace1,53\rbrace$ (the classes $-1,-53$ are insoluble modulo 4) and $\bar\alpha(\bar G)=\lbrace1,11,13,143\rbrace$ on $y^2=x(x^2-56x+572)$ (the negative classes are insoluble over $\mathbb R$, and $2,22,26,286$ modulo $2^4$), so $\rho=1$. The counts $6,8,20$ at $p=3,7,17$ give $G_{\rm tors}=\lbrace O,T_1\rbrace$. So $G\cong\mathbb Z\times\mathbb Z/2$, and all of it lies in $E^0$.

**$\lambda=1/9$.** On $y^2=x^3-27x-27$, with $x=9X+3$ and $y=27Y$, the roots are $\theta=3t$ with $t^3=3t+1$. Let $L=\mathbb Q(t)$, the real cyclic cubic field $\mathbb Q(\zeta_9)^+$.

- *Ring of integers.* $\operatorname{disc}(t^3-3t-1)=81$. The element $t-1$ has minimal polynomial $s^3+3s^2-3$, which is Eisenstein at 3, and 3 is the only prime dividing the discriminant. So $\mathcal O_L=\mathbb Z[t]$. Moreover $(t-1)^3=-3t(t-2)$, and $t$ and $t-2$ have norm $1$ and $-1$, so $(3)=(t-1)^3$. Since $t^3+t+1$ has no root modulo 2, the prime 2 is inert.
- *Class group and units.* The Minkowski bound is $\frac{3!}{3^3}\sqrt{81}=2$, and there is no ideal of norm 2, so $h_L=1$. The real roots of $t^3-3t-1$ are $2\cos\frac\pi9>2\cos\frac{5\pi}9>2\cos\frac{7\pi}9$. At these places $-1$, $t$ and $t+1$ have the sign vectors $(---)$, $(+--)$ and $(++-)$. These span $\mathbb F_2^3$. Squares are totally positive, so the three units are independent in $\mathcal O_L^\ast/\mathcal O_L^{\ast2}\cong(\mathbb Z/2)^3$ and generate it.
- *Image of a rational point.* Let $P=(m/e^2,n/e^3)\in E(\mathbb Q)$ in lowest terms. A prime $\mathfrak q\nmid3$ of $\mathcal O_L$ divides at most one of the conjugates $m-\theta_ie^2$. Otherwise it would divide $(\theta_i-\theta_j)e^2$, and since $\prod_{i<j}(\theta_i-\theta_j)^2=3^{10}$ it would divide $e$ and then $m$. The product of the conjugates is $n^2$, so every $\mathfrak q\nmid3$ has even valuation in $m-\theta e^2$. With $h_L=1$ this gives $x-\theta\in\langle-1,t,t+1,t-1\rangle L^{\ast2}$. The norm of $x-\theta$ is $y^2$. The generators have norms $-1,1,-1,3$, so the class of $x-\theta$ lies in $\lbrace1,\ t,\ -(t+1),\ -t(t+1)\rbrace$.
- *Real places.* With $\theta_1>\theta_2>\theta_3$, a point of $E^0$ has $x-\theta_i$ of signs $(+++)$ and a point of the oval has $(--+)$. The four classes have signs $(+++)$, $(+--)$, $(--+)$ and $(-+-)$. So a point on the oval has class $-(t+1)$, and a point of $E^0$ has class $1$.
- *The place 2.* $L_2=L\otimes\mathbb Q_2$ is the unramified cubic extension of $\mathbb Q_2$. So the cubic has no root in $\mathbb Q_2$, $E(\mathbb Q_2)[2]=0$, and $\lvert E(\mathbb Q_2)/2E(\mathbb Q_2)\rvert=2\lvert E(\mathbb Q_2)[2]\rvert=2$. The local map $\delta_2(P)=x-\theta\in L_2^\ast/L_2^{\ast2}$ induces an injective homomorphism on $E(\mathbb Q_2)/2E(\mathbb Q_2)$, and the global map $P\mapsto x-\theta$ induces an injective homomorphism $E(\mathbb Q)/2E(\mathbb Q)\to L^\ast/L^{\ast2}$ (E. F. Schaefer and M. Stoll, *Trans. Amer. Math. Soc.* 356 (2004), Section 3, which also gives the formula for $\lvert E(\mathbb Q_2)/2E(\mathbb Q_2)\rvert$). So $\lvert\delta_2(E(\mathbb Q_2))\rvert=2$. The point with $x=4$ is 2-adic, since $h(4)=-71\equiv1\pmod8$, and $N(4-3t)=-71$ is odd. A unit of $L_2$ is a square if and only if it is a square modulo 8. A computation in $\mathbb Z[t]/8$ shows that $4-3t$ is not a square, so $\delta_2(E(\mathbb Q_2))=\lbrace1,[4-3t]\rbrace$. The same computation shows that $-(t+1)$ is neither a square nor $(4-3t)$ times a square.

So no rational point lies on the oval, and $S=\varnothing$. Every rational point has class 1, and the map $E(\mathbb Q)/2E(\mathbb Q)\to L^\ast/L^{\ast2}$ is injective. Hence $E(\mathbb Q)=2E(\mathbb Q)$, the rank is 0, and $\lvert E(\mathbb Q)\rvert$ is odd. The point counts $\lvert\tilde E(\mathbb F_p)\rvert=5,5,7,19$ at $p=5,7,11,13$ exclude every odd prime $\ell$: for $\ell\ne5$ use $p=5$, and for $\ell=5$ use $p=11$. Hence $E(\mathbb Q)=\lbrace O\rbrace$.

**$\lambda=2^{10}3^217/11^6$.** Let $e_1=32/121$, so $\lambda=e_1^2(1+e_1)\in(0,4/27)$ and $T_1=(e_1,0)$ is rational. Then $h'(e_1)=e_1(3e_1+2)=(104/121)^2$ and $1+3e_1-2\cdot\frac{104}{121}=(3/11)^2$. The point $P=(-\tfrac{72}{121},-\tfrac{312}{1331})$ lies on $E$, and its tangent passes through $T_1$. So $2P=T_1$ and $4P=O$. The number $72/121$ lies in the static range of $r_s/r$, and $f=1-\frac{72}{121}-\lambda\bigl(\frac{121}{72}\bigr)^2=\bigl(\frac{13}{33}\bigr)^2$. So $r=121r_s/72\in S$ with clock rate $13/33$.

For the rank, use $E'\colon y^2=x(x^2+217x+10816)$ and $\bar E'\colon y^2=x(x^2-434x+3825)$.

- $\alpha(G)=\lbrace1,-26\rbrace$, where $-26=\alpha(P)$. The classes $-13,-1,2,26$ are excluded modulo 3, and $-2,13$ modulo 5.
- $\bar\alpha(\bar G)=\lbrace1,17\rbrace$, where $17$ is the class of $(0,0)$. The negative classes are excluded over $\mathbb R$, the classes $3,15,51,255$ modulo $2^4$, and $5,85$ modulo 13.

So $\rho=0$. The counts $\lvert\tilde E(\mathbb F_p)\rvert=8,12,16,28,20$ at $p=7,11,19,23,29$ give $\lvert G_{\rm tors}\rvert\le4$. Hence $G=\lbrace O,P,T_1,\ominus P\rbrace\cong\mathbb Z/4$, $G\cap\mathcal O_1=\lbrace\pm P\rbrace$, and $S=\lbrace121r_s/72\rbrace$.

**$\lambda=1/8$.** $P=(-\frac34,\frac18)$ gives $r_s/r=3/4$ and clock rate $1/6$, and $3P$ gives $r_s/r=1763/3364$ and clock rate $14751/102254$. The static region is $r_s/r\in(\frac12,\frac{1+\sqrt5}4)$, so $r_c=2r_s$ is a rational horizon and $r_b=(\sqrt5-1)r_s$. On $y^2=x^3+4x^2-8$, with $x=4X$, the point $2P$ has $x=17/4$. By Nagell–Lutz $2P$ is not torsion, so $P$ has infinite order. $P$ lies on the oval, so $S$ is dense by Theorem 6(d). On $y^2=x(x^2-2x-4)$, with $x=4X+2$, the descent gives $\alpha(G)=\lbrace\pm1\rbrace$ (the classes $\pm2$ are excluded modulo 4) and $\bar\alpha(\bar G)=\lbrace1,2,5,10\rbrace$, so $\rho=1$. The counts $6,10,12,16$ at $p=3,7,11,13$ give $G_{\rm tors}=\lbrace O,T_c\rbrace$ with $T_c=(-\frac12,0)$. Whether $P$ generates $G$ modulo torsion is not decided here, and nothing depends on it. $\square$

### 6.4 Proposition 8

Let $P\in\mathcal O_1$ have order 4. Then $2P$ is a point of order 2 in $E^0$ (Lemma 4.2(b)), and the only one is $T_1$. So $e:=e_1\in\mathbb Q\cap(0,\tfrac13)$ and $\lambda=e^2(1+e)$. Write $h=(X-e)q(X)$ with $q(X)=X^2+(1+e)X+e(1+e)$. The tangent at $P$ passes through $\ominus2P=T_1$, so it is a line $Y=k(X-e)$ with $k\in\mathbb Q$, and $X(P)$ is a double root of $q(X)-k^2(X-e)$. Setting the discriminant to zero gives $k^4-2(1+3e)k^2+(1+e)(1-3e)=0$. So $k^2=1+3e\pm2m$ with $m^2=h'(e)=e(3e+2)$, and the double root is $X(P)=e\pm m$. Hence $m\in\mathbb Q$. Since $X(P)<e$, we have $X(P)=e-m$ with $m>0$, and $k^2=1+3e-2m$. With $t=m/e$, the relation $m^2=e(3e+2)$ becomes $e=2/(t^2-3)$, and $e<\frac13$ means $t>3$. Then

$$
k^2=1+3e-2m=\frac{(t-1)(t-3)}{t^2-3},
$$

which is a nonzero rational square exactly when $(t-1)(t-3)(t^2-3)\in\mathbb Q^{\ast2}$.

Conversely, let $t>3$ satisfy this condition, and define $e$, $m=te$, $k$ and $P=(e-m,-km)$. Then $\lambda=4(t^2-1)/(t^2-3)^3>0$ and

$$
4\lambda-27\lambda^2=\frac{16t^4(t^2-1)(t^2-9)}{(t^2-3)^6}>0,
$$

so $0<\lambda<4/27$. Moreover $e\in(0,\tfrac13)$, so $e=e_1$. The point $P$ lies on $E$, and $2Y^2=h'(X)(X-e)$ at $P$, so the tangent at $P$ passes through $T_1$ and $2P=T_1$. Both identities hold for general $t$ and are verified by the program. Finally $q(e)=h'(e)=m^2$ and $q(X)=(X-e_2)(X-e_3)$, so $m=\sqrt{(e-e_2)(e-e_3)}$ is the geometric mean of two distinct positive numbers. Hence $e-e_2<m<e-e_3$, that is $e_3<X(P)<e_2$, and $P$ lies on the oval.

The map $(x,y)\mapsto(t,v)=(1+4/(x+2),\ 4y/(x+2)^2)$ satisfies $v^2-(t-1)(t-3)(t^2-3)=16\bigl(y^2-x^3+12x\bigr)/(x+2)^4$, so it is a birational map from $J$ to $D$. On $J$ the point $Q_0=(-2,4)$ has $3Q_0=(-\tfrac29,\ast)$, which is not integral. So $Q_0$ has infinite order. The oval of $J$ is $x\in[-2\sqrt3,0]$, and $t>3$ corresponds to its open arc $-2<x<0$, which contains $3Q_0$. Theorem 4(i) and Lemma 4.2 hold, with the same proofs, for every real elliptic curve whose real locus has two components. Applied to $J$, they show that the infinite subgroup $J(\mathbb Q)\cap J^0$, which contains $2Q_0$, is dense in $J^0$. So $3Q_0\oplus(J(\mathbb Q)\cap J^0)$ is dense in the oval. This gives infinitely many rational $t>3$ on $D$. On $t>3$, $e$ decreases in $t$ and $e^2(1+e)$ increases in $e$, so $t\mapsto\lambda$ is injective. $t(3Q_0)=13/4$ gives $e=32/121$. For $t=123/25$, $(t-1)(t-3)(t^2-3)=2^63^27^247^2/5^8$. $\square$

Whether the finite case of Theorem 6 occurs for infinitely many $\lambda$ is open. It would follow if infinitely many members of this family had rank 0.

## 7. Proof of Theorem 9

(a) is the computation of Theorem 2 with $x^2f=qx^4-r_sx^3+x^2-\Lambda/3$.

(c) The Galois group of $\overline K/K$ permutes the roots of $F$ in $\mathbb P^1(\overline K)$ and preserves multiplicities. The form $F$ is nonzero, since its $X^2Y^2$ coefficient is 1, and has four roots counted with multiplicity. With a repeated root, the multiplicity pattern is $(2,1,1)$, $(3,1)$, $(2,2)$ or $(4)$.

- *$(2,1,1)$ or $(3,1)$.* The multiple root is unique, hence $K$-rational. This gives a linear $L\in K[X,Y]$ with $F=L^2T$ and $T\in K[X,Y]$. In the first pattern $T$ has the two simple roots, and in the second $T=c'LM$ with $M$ the simple factor. In both $T$ has distinct roots.
- *$(2,2)$ or $(4)$.* For $(2,2)$ the set of the two double roots is Galois-stable, so $S=\prod(X-\rho_iY)$ has coefficients in $K$, where a root at infinity contributes the factor $Y$. For $(4)$ the root is rational, and $S=L^2$. In both cases $c=F/S^2\in K^\ast$.

In ($\alpha$) every root has even multiplicity. In ($\beta$) with $T$ having distinct roots, some root has odd multiplicity. So exactly one case holds.

*Sufficiency.* In case ($\alpha$) with $c=\gamma^2$, take $r=u$ and $N=\gamma S(u,1)/u$. Then $N^2=F(u,1)/u^2=f(u)$. In case ($\beta$) the conic $Z^2=T(X,Y)$ is smooth because $T$ has distinct roots. Projection from a $K$-point gives a parametrisation $(X(u):Y(u):Z(u))$ over $K$. The point $(0:0:1)$ is not on the conic, so $(X:Y)$ is nonconstant. Put $r=X/Y$ and $N=L(r,1)Z/(Yr)$. Then $N^2=L(r,1)^2T(r,1)/r^2=f(r)$.

*Necessity.* $K$ is infinite. For all but finitely many $u\in K$, $r(u)$ and $N(u)$ are defined, $r(u)\ne0$ and $S(r(u),1)L(r(u),1)\ne0$. In case ($\alpha$) this gives $c=(Nr/S(r,1))^2\in K^{\ast2}$. In case ($\beta$) the number $z=Nr/L(r,1)\in K$ satisfies $z^2=T(r,1)$, so $(r:1:z)$ is a $K$-point of the conic.

(b) If $\Lambda=0$, then $Y^2$ divides $F$. If $r_s=q=0$, then $X^2$ divides $F$. A double zero $\rho\ne0$ of $f$ is a double zero of $r^2f$ and gives the factor $(X-\rho Y)^2$. Conversely, if $\Lambda\ne0$ then $[1:0]$ is not a root of $F$, and if $(r_s,q)\ne(0,0)$ then $[0:1]$ is at most a simple root, because the coefficients of $Y^4$ and $XY^3$ are $q$ and $-r_s$. So in the remaining case a repeated root is $[\rho:1]$ with $\rho\ne0$, a double zero of $r^2f$ and hence of $f$.

If $F$ has four distinct roots over $\overline K$, Lemma 5.2 applies as in the proof of Theorem 5, since $F(A,B)=(\tilde NAB)^2$. Otherwise (c) over $\overline K$ gives a parametrisation, because every element of $\overline K$ is a square and every conic has a point over an algebraically closed field.

(d) In case ($\alpha$), $cS(r_0,1)^2=r_0^2f(r_0)>0$, so $c>0$ is a real square. In case ($\beta$), $T(r_0,1)=r_0^2f(r_0)/L(r_0,1)^2>0$, which gives a real point of the conic.

(e) $r^2f=3r^4+r^2-14r+10=(r-1)^2(3r^2+6r+10)$, which is case ($\beta$) with $L=X-Y$ and $T=3X^2+6XY+10Y^2=3(X+Y)^2+7Y^2$. Since $3(r+1)^2+7>0$, $f>0$ for all $r\ne0,1$. A rational point of $Z^2=T$ would give a primitive integer solution of $Z^2=3U^2+7Y^2$ with $U=X+Y$. Since 3 is not a square modulo 7, this forces $7\mid U$ and $7\mid Z$, then $49\mid7Y^2$ and $7\mid Y$, a contradiction. A rational $r\ne0,1$ with rational $N$ would give the rational point $z=rN/(r-1)$, with $z^2=T(r,1)$. So the only one is $r=1$, where $N=0$. $\square$

Members with $q\Lambda\ne0$ and a degenerate horizon have a double root of $F$, so they have genus 0 over $\overline K$ by (b). The case $r_s=0$, $q=3/4$, $\Lambda=-1$ is a case-($\alpha$) example over $\mathbb Q$: $f=(r^2+\frac32)^2/(3r^2)$ and $c=1/3\notin\mathbb Q^{\ast2}$.

## 8. Literature and what is new

- The metric is due to F. Kottler, *Über die physikalischen Grundlagen der Einsteinschen Gravitationstheorie*, Annalen der Physik 361 (1918), 401–462, [doi:10.1002/andp.19183611402](https://doi.org/10.1002/andp.19183611402). The isotropic form of the Schwarzschild metric is classical, for example in A. S. Eddington, *The Mathematical Theory of Relativity*, Cambridge University Press, 1923.
- **The isotropic radius of the Kottler metric through elliptic functions is known.** E. G. Mychelkin and M. A. Makukov, *Coordinate effect: Vaidya solutions without integrating the field equations*, Gen. Relativ. Gravit. 52 (2020), 113, [doi:10.1007/s10714-020-02767-y](https://doi.org/10.1007/s10714-020-02767-y), Section 5, equations (40)–(45), attribute the transformation to T. S. Kozhanov and E. G. Mychelkin (1986). They write $r=-m/(2(\wp-1/12))$ with $\wp=\wp(\ln R/R_0;g_2,g_3)$, $g_2=1/12$ and $g_3=\Lambda m^2/12-1/216$, where $m=r_s/2$. In the notation here this is $X=4\wp-\frac13$, and $\ln R$ is the uniformising parameter of $E_\lambda$. That is the analytic content of Theorem 4. R. Solanki, *Kottler spacetime in isotropic static coordinates*, Class. Quantum Grav. 39 (2022), 015015, [doi:10.1088/1361-6382/ac3aa0](https://doi.org/10.1088/1361-6382/ac3aa0), gives the same map in Jacobi elliptic functions. His equation (5.14) gives the ratio of the isotropic horizon radii, which is $R_c/R_b=e^\Omega$. Z. Zeng and E. Kopteva, *Isotropic coordinates for generalized Schwarzschild-like solutions*, J. Math. Phys. 67 (2026), 062501, [doi:10.1063/5.0335825](https://doi.org/10.1063/5.0335825), derive it again in a general framework.
- P. T. Chruściel and D. Pollack, *Singular Yamabe metrics and initial data with exactly Kottler–Schwarzschild–de Sitter ends*, Ann. Henri Poincaré 9 (2008), 639–654, [doi:10.1007/s00023-008-0368-6](https://doi.org/10.1007/s00023-008-0368-6), Section 2, identify the time-symmetric slices with the periodic Delaunay (Fowler) metrics. The cylindrical coordinate $y$ of their equation (2.8), $rdy/dr=V^{-1/2}$, is $\log R$. By Theorem 4 it advances by $\Omega$ from one horizon to the other.
- Theorem 5 over $\mathbb C$ is a special case of the genus criterion for rationalising square roots: M. Besier and D. Festi, *Rationalizability of square roots*, J. Symbolic Comput. 106 (2021), 48–67, [doi:10.1016/j.jsc.2020.12.002](https://doi.org/10.1016/j.jsc.2020.12.002), Theorem 28, Corollary 30 and Remark 31: $\sqrt{p/q}$ is rationalisable over $\mathbb C$ exactly when $pq$ has at most two zeros of odd multiplicity. The Wronskian argument of Lemma 5.2 is the elementary form of this genus-1 obstruction. The passage from $\overline K$ to $K$ for curves of genus 0 (a conic or a square class) is standard.
- The arithmetic tools are standard: J. H. Silverman, *The Arithmetic of Elliptic Curves*, 2nd ed., Springer, 2009, [doi:10.1007/978-0-387-09494-6](https://doi.org/10.1007/978-0-387-09494-6), Propositions III.2.5, III.5.1, VII.3.1 and Theorem III.3.6; J. H. Silverman and J. Tate, *Rational Points on Elliptic Curves*, 2nd ed., Springer, 2015, [doi:10.1007/978-3-319-18588-0](https://doi.org/10.1007/978-3-319-18588-0), Chapter II (Nagell–Lutz) and Chapter III (descent by 2-isogeny); B. Mazur, *Modular curves and the Eisenstein ideal*, Publ. Math. IHÉS 47 (1977), 33–186, [doi:10.1007/BF02684339](https://doi.org/10.1007/BF02684339); E. F. Schaefer and M. Stoll, *How to do a $p$-descent on an elliptic curve*, Trans. Amer. Math. Soc. 356 (2004), 1209–1231, [doi:10.1090/S0002-9947-03-03366-X](https://doi.org/10.1090/S0002-9947-03-03366-X). The equality of the two real half-period integrals in Theorem 4(ii) is classical.

What is added here, as far as a limited search found:

- the group-theoretic form of the Schwarzschild case, with the exact shift by the horizon point and $\mu\mapsto1/\mu$ as inversion;
- the statement that $\log R$ is twice the elliptic logarithm, as a group statement on the static arc;
- Theorem 5 over every field of characteristic 0, with explicit parametrisations;
- the trichotomy for rational static radii with the bound $\lvert S\rvert\le3$, the five examples, and the family of Proposition 8;
- Theorem 9 over a general field, with its counterexample over $\mathbb Q$.

The search found no work on rational points of the Kottler clock curve, but it was limited, and no claim of priority is made. The theorems are written proofs and have not been checked by a proof assistant.

## 9. Finite checks

The program [schwarzschild-de-sitter-rational-clocks.py](schwarzschild-de-sitter-rational-clocks.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/schwarzschild-de-sitter-rational-clocks.py
```

It prints one line per check and ends with `89 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs less than a second of processor time. Identities between rational functions are checked exactly, with a small polynomial class over the rationals, and point computations use exact fractions. The numerical checks use double precision and Gauss–Legendre quadrature after the substitutions of Section 4.5.

| Statement | What the program checks |
| --- | --- |
| Theorem 1 | $Y^2-h(X)=r_s^2(w^2-h_C(x))$, $x^2f=h_C$, both discriminants |
| Theorem 2 | $(dX/dr)/Y=-(dx/dr)/w=1/(rN)$ as rational-function identities |
| Theorem 3 | the parametrisation of $E_0$ and $\psi^\ast(dz/z)=dX/Y$; $\psi(P\oplus Q)=\psi(P)\psi(Q)$ for 36 pairs of rational points; $\psi(\ominus P)=1/\psi(P)$; $\psi(T)=-1$; $r=R(1+\mu)^2$, $N=(1-\mu)/(1+\mu)$, $\psi(P)=-4R/r_s$, $\mu\mapsto1/\mu$; the normalised isotropic radius from the integral at $\mu=1/3,1/5,7/10$, to $10^{-12}$ |
| Theorem 4 | for six values of $\lambda$, including $10^{-4}$ and $4/27-10^{-6}$: $\int_{e_1}^\infty$, $\int_{e_3}^{e_2}$ and $\int_{r_b}^{r_c}dr/(r\sqrt f)$ agree with $\pi/\mathrm{AGM}(\sqrt{e_1-e_3},\sqrt{e_1-e_2})$ to relative $10^{-12}$; $\Omega(1/8)=3.2161552676$; at $\lambda=1/8$, $\log R(P')-\log R(P)=2\tilde\ell(P'\ominus P)$ for all 42 ordered pairs of seven rational points, six on the static arc and the horizon $T_c$, where the formula holds by continuity, to $10^{-11}$ |
| Theorem 5 | the four parametrisations; the Nariai factorisation; $\operatorname{disc}(g)$; the two Euler identities of Lemma 5.1 for generic cubic forms |
| Theorem 9 | the quartic $x^2f$; the Reissner–Nordström parametrisation; the factorisation $(r-1)^2(3r^2+6r+10)$; the obstruction modulo 7; the case-($\alpha$) example; the factorisation in the first remark of Section 3 |
| Theorem 6 | $\lvert S\rvert$ over Mazur's list of even-order groups |
| Theorem 7 | all point computations; the six integral models; the 2-isogeny descents with every excluded class and its reason; the torsion bounds from point counts; for $\lambda=6/125$ and $26/15625$ the congruences modulo 4 and the position of the oval; for $26/15625$ the point of infinite order, rank 1 and torsion of order 2; for $\lambda=1/9$ the norms, $(t-1)^3=-3t(t-2)$, the minimal polynomial of $t-1$, inertia of 2, the sign vectors, the 16 square classes modulo 8, the class of $4-3t$, and the exclusion of $-(t+1)$; the negative radius $r=-16/17$ |
| Proposition 8 | the family identities for general $t$; $4\lambda-27\lambda^2$; the birational map $J\to D$; $3Q_0$ and $t(3Q_0)=13/4$; the point $t=123/25$ |

The checks do not cover the following. The general statements of Theorems 5, 6 and 9 are proved for all parameters, and the program tests only identities and examples. The descents rest on the formula $2^\rho=\lvert\alpha\rvert\lvert\bar\alpha\rvert/4$, on Lemma 6.1 and on the cited local theory, which the program does not test. It only decides each class by a point or by a congruence. The bound $\lvert S\rvert\le3$ uses Mazur's theorem, which is cited, not computed. The real-analytic facts of Lemma 4.2 and Theorem 4 are proved, and the program illustrates them in floating point only. The rank of $J$ and the ranks for $t=123/25$ and for other members of the family of Proposition 8 are not computed. Whether $\lvert S\rvert=2$ or $3$ occurs, and whether the finite case occurs for infinitely many $\lambda$, is not decided.
