# The distance between two orthogonal circles and all planar loops after erased gates

This note supports the two paragraphs of [section 38.18.3](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md) of *Geometric Intuition for Quantum Computing* on a gyroscope with two directed axes, in particular the angular distance $0.0019708051334$ rad. The result is a written proof. The program `two-circles-and-planar-loops.py` checks the numbers in double precision.

## 0. The two kinds of route

All routes have the same length, start and end with the tangent $+j$, and use the Lorentz factor $\Gamma(u)=1+he^{-\lambda u}$ at the normalised arc length $u\in[0,1]$, with $h=1/100$. In the co-moving frame of section 38.18.1 a planar bend by $d\theta$ turns the gyroscope by $(\Gamma-1)\,d\theta$ about the normal of the plane, in the negative sense.

**Two circles.** The first circle turns about $k$ on $[0,\frac12]$, the second about $i$ on $[\frac12,1]$. Each has $d\theta=4\pi\,du$. The half angles of the transport are

$$
a=2\pi h\int_0^{1/2}e^{-\lambda u}du=\frac\pi{100}\cdot\frac{1-e^{-\lambda/2}}{\lambda/2},\qquad b=e^{-\lambda/2}a,
$$

and the attitude is

$$
q=(\cos b-i\sin b)(\cos a-k\sin a)=w-xi-yj-zk,\quad
(w,x,y,z)=(\cos b\cos a,\ \sin b\cos a,\ \sin b\sin a,\ \cos b\sin a).
$$

**Planar loops.** Let the plane contain $j$ and have the unit normal $N\perp j$. The attitude is $p=\cos\frac U2-N\sin\frac U2$ with $U=h\int_0^1e^{-\lambda u}d\theta$. Its $j$-component is $0$. Every unit quaternion with $j$-component $0$ occurs, if self-crossings are allowed and the total curvature is not bounded. To see this, let $B$ be the tent function on $[0,\frac12]$ with the value $0$ at the ends and $1$ in the middle, continued by $0$, and put $\theta_C(u)=2\pi u+C\,(B(u)+B(u-\frac12))$. Then $\theta_C(u+\frac12)=\theta_C(u)+\pi$, so the tangents of the two halves are opposite and the loop closes. The tangents at the ends are $+j$. Integration by parts shows that $U$ is an affine function of $C$ with the slope $h\lambda\int_0^1e^{-\lambda u}(B(u)+B(u-\frac12))du>0$. So $U$ takes every real value.

## 1. The distance

The observer reads both directed axes after $d\ge1$ random gates $q\mapsto u_aq\bar u_b$ whose labels are erased. So the reading is a rotation. The distance of two rotations is the smallest angle that turns one into the other, $D(q,p)=2\arccos|\langle q,p\rangle|$. For two distributions let $W_1$ be the smallest mean distance and $W_\infty$ the smallest essential maximum of the distance over all couplings.

**Proposition.** Let $0<\lambda\le1/784$. For every depth $d\ge1$ and over all planar loops, the smallest $W_1$ and the smallest $W_\infty$ between the output of the two circles and the output of a planar loop at the same depth are both equal to $2\arcsin y$, $y=\sin a\sin b$.

*Proof.* Let $2T$ be the group of the 24 Hurwitz units. All accumulated left and right factors lie in $2T$.

*Lower bound.* Take any output $lq\bar r$ of the two circles and any output $l'p\bar r'$ of a planar loop. Their distance is that of $q$ and $p'=\bar ll'p\bar r'r$. The quaternion $p$ is orthogonal to $j$, so $p'$ is orthogonal to $e=\bar ll'\,j\,\bar r'r$, which lies in $2T$. For a unit quaternion $p'\perp e$ we have $\langle q,p'\rangle^2\le1-\langle q,e\rangle^2$. So $D\ge2\arcsin|\langle q,e\rangle|$. For $e=\pm1,\pm i,\pm j,\pm k$ the absolute inner products are $w,x,y,z$. For the other 16 elements they are at least $\frac12(w-x-y-z)$. In the given range $h=\frac1{100}$ and $e^{-\lambda/2}>0.999$ give $0.0313<b<a<0.0315$. Hence $x,z>0.031$, $y<0.001$ and $\frac12(w-x-y-z)>0.46$. The minimum is $y$. Every pair of outputs has at least the distance $2\arcsin y$, so $W_\infty\ge W_1\ge2\arcsin y$.

*Upper bound.* Let $p=(w-xi-zk)/\sqrt{1-y^2}$. It is the attitude of a planar loop by section 0, and $\langle q,p\rangle=\sqrt{1-y^2}$. Use the same gate sequence for both routes. Each pair of outputs then has the distance $2\arcsin y$. $\square$

For the first ordinate $\gamma_1=14.134725141734693\ldots$ of the zeta zeros and $\lambda=1/(4\gamma_1^2)$, which is below $1/784$, the value is $2\arcsin y=0.0019708051334$ rad after rounding.

**Bounded errors.** Suppose each report may differ from the true rotation by at most $\epsilon$. If $\epsilon<\arcsin y$, no report is possible for both the two circles and a planar loop. If $\epsilon\ge\arcsin y$, pair the outputs of $q$ and the loop $p$ above and report the midpoint of the shortest rotation for each pair. The two report distributions are then equal.

## 2. When the two distributions are equal

By [Proposition 3 of the note on erased labels](erased-gate-labels.md) two inputs give the same output law at the same depth if and only if one is $\pm uq\bar v$ with $u,v\in\lbrace1,i,j,k\rbrace$ for the other $q$. The elements $\bar u\,j\,v$ are $\pm1,\pm i,\pm j,\pm k$. So some planar loop has the same law as the two circles if and only if $q$ has a zero component. This holds for arbitrary half angles $a,b$ of the two circles.

First posted as a discussion comment on the book repository.
