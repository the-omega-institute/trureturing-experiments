# One scalar reading behind the 64 gates: free, equal and slightly tilted axes

Section 38.18.4 reads a single number $m^{\mathsf T}R\,n$ behind a two-sided gate and asks how the least distance between candidate readings shrinks with the arc. This note proves the coefficients stated there: $0.503259076846\ldots\,\epsilon^2$ for two free axes, $\frac12\epsilon^2$ for the input axis $i$, $\frac{11+6\sqrt2}7\,\epsilon^4$ for one common axis, the two coefficients for an angle of the order $\epsilon^2$, and the tolerance for an unknown axis. The program `scalar-probe-axes.py` does the finite enumeration with exact integers and the numerical steps with interval arithmetic.

## 1. Routes, classes and readings

For $\epsilon>0$ route 0 is the waist route with two right-angle turns and the legs $(\epsilon,\beta,\epsilon)$, $\beta=2\arctan(k\tan\epsilon)$, $k=1+\sqrt2$. Route 1 has one right-angle turn and the same total length and speed. By [waist-route-timing.md](waist-route-timing.md) the end rotors are $q_r=\frac{1+\tau_ri}{\sqrt{1+\tau_r^2}}$ with
$$\tau_0=k\tan\epsilon\sin\epsilon,\qquad\tau_1=\tan^2\frac{\epsilon+\arctan(k\tan\epsilon)}2 .$$
They turn space about $i$ by $\theta_r=2\arctan\tau_r=h_r\epsilon^2+O(\epsilon^4)$ with $h_r=B+r$, $B=2+2\sqrt2$.

A sign word $(s,t)\in\{\pm1\}^3\times\{\pm1\}^3$ selects the gate $q\mapsto uq\bar v$ with $u=\frac{1+s\cdot(i,j,k)}2$, $v=\frac{1+t\cdot(i,j,k)}2$. The relative directions of the six clocks are known, so $(s,t)$ is known up to a common sign. This gives 32 classes. Each has four candidates: the route $r$ and the common sign. The reading is $m^{\mathsf T}R\,n$ with unit vectors $m$, $n$ and
$$R=R_uR_{\theta_r}R_v^{\mathsf T}=Z+\sin\theta_r\,D-(1-\cos\theta_r)\,T.$$
Here $Z=R_uR_v^{\mathsf T}$, $D=R_u[i]_\times R_v^{\mathsf T}$ and $T=R_u\operatorname{diag}(0,1,1)R_v^{\mathsf T}$ are integer matrices, because $R_u$ permutes the coordinates up to signs. The six pairs in each class give 192 pairs. For given axes let $G$ be the least difference over all 192 pairs. The same axes serve all classes. If each reading has an absolute error of less than $\frac G2$, the candidate is determined. At the error $\frac G2$ the two nearest candidates can both report their midpoint.

All expansions below are uniform in the unit vectors, because there are finitely many matrices.

## 2. Two free axes

**Theorem 1.** $\max_{m,n}G=C\epsilon^2+O(\epsilon^4)$ with $C=\frac1{\sqrt{F(\tau)}}=0.5032590768\ldots$, where
$$F(x)=(1+x^2)\bigl[(1+x)^2+1+(\sqrt2-x-x^2)^2\bigr]$$
and $\tau=0.1218121106\ldots$ is the only positive root of $F'$. One fixed pair of axes attains the coefficient. With the input axis $n=i$ the best coefficient is $\frac12$, attained by $m=\frac12(1,\sqrt2,1)$.

*Proof.* *The forms.* Number the coordinates $0,1,2$. If two candidates have different matrices $Z$, their readings differ by a fixed bilinear form up to $O(\epsilon^2)$. There are 19 such forms up to the sign. If the matrices $Z$ agree, the difference is $\epsilon^2m^{\mathsf T}(h_rD-h_{r'}D')n+O(\epsilon^4)$. The enumeration gives exactly 16 forms up to the sign:
$$m_0n_0\pm m_1n_2,\quad m_0n_0\pm m_2n_1,\quad m_0n_1\pm m_1n_0,\quad m_0n_2\pm m_2n_0,\quad(B+h)U\pm(B+l)V\ \ (h,l\in\{0,1\})$$
with $U=m_0n_1-m_1n_0$ and $V=m_0n_2-m_2n_0$.

*Upper bound.* Scale $m$ and $n$ so that all 16 forms are at least $1$ in absolute value, and let $P=\|m\|\|n\|$. The claim is $P^2\ge F(\tau)$. Since $F(\tau)=3.948\ldots<4$, let $P<2$.

If $a\ne c$ and $b\ne d$, then $|m_an_b|+|m_cn_d|\le P<2$ by the Cauchy–Schwarz inequality, so not both products are at least $1$ in absolute value. In each of the first four pairs of forms the two products differ by at least $1$ in absolute value, so the larger one is at least $1$. In the third and the fourth pair the larger ones cannot be $m_0n_1$ and $m_2n_0$, nor $m_1n_0$ and $m_0n_2$. The set of forms does not change when $m$ and $n$ are exchanged, so let the larger ones be $m_1n_0$ and $m_2n_0$. Then the larger one of the first pair is $m_0n_0$, because $m_1n_2$ and $m_2n_0$ cannot both be at least $1$. In the same way it is $m_0n_0$ in the second pair. Scale further to $|n|=(1,x,z)$ and $|m|=(X,Y,W)$ in absolute values. So
$$Y\ge1+xX,\qquad W\ge1+zX,\qquad X\ge1+\max(xW,zY).$$

Let $S\le S'$ be the numbers $|U|,|V|$ in order. Then $S\ge1$, because $|U|\ge|m_1n_0|-|m_0n_1|\ge1$ and $|V|\ge|m_2n_0|-|m_0n_2|\ge1$. The last eight forms give $\delta=B(S'-S)\ge1$ and $|\delta-S|\ge1$. If $\delta\ge S+1$, then $S'\ge1+\frac2B=\sqrt2$. If $S\ge\delta+1$, then $S'\ge2$. The coordinates $1$ and $2$ can be exchanged, so let $S'=|U|\le Y+xX$. Hence $Y\ge\sqrt2-xX$. Moreover $X\ge1+x$ and $W\ge1$.

If $x\ge\frac15$, then $P^2\ge\frac{26}{25}\bigl[(\frac65)^2+(\frac{31}{25})^2+1\bigr]>4$, a contradiction. If $x\le\frac15$, then $X^2+(\sqrt2-xX)^2$ increases for $X\ge1$, because its derivative is $2[(1+x^2)X-\sqrt2x]>0$, and $\sqrt2-xX>0$ at $X=1+x$. For larger $X$ with $\sqrt2-xX<0$ the term $X^2$ alone is larger. So $P^2\ge(1+x^2)\bigl[(1+x)^2+(\sqrt2-x-x^2)^2+1\bigr]=F(x)$.

The coefficients of $x^2,\dots,x^6$ in $F$ are $6-2\sqrt2,\ 4-2\sqrt2,\ 3-2\sqrt2,\ 2,\ 1$. They are positive, so $F$ is strictly convex for $x\ge0$. Since $F'(0)=2-2\sqrt2<0<F'(\frac15)$, the minimum is at $\tau$.

*Attainment.* Take $n\parallel(1,\tau,0)$ and $m\parallel(1+\tau,-\sqrt2+\tau+\tau^2,1)$. Before normalization $U=\sqrt2$ and $V=-1$. The last eight forms are at least $B(\sqrt2-1)-1=1$, because $B(\sqrt2-1)=2$. The first eight are $1+\tau$ twice, $1+\tau\pm\tau$, $\sqrt2$, $\sqrt2-2\tau(1+\tau)>1$ and $1$ twice. So the least one is $1$, and $\|m\|\|n\|=\sqrt{F(\tau)}$. The 19 forms of the order zero are at least $0.0096$ for the unit vectors. So for small $\epsilon$ the second order decides.

*Input axis $i$.* For $n=(1,0,0)$ the same argument holds with $x=z=0$ and gives $P^2\ge F(0)=4$. The axis $m=\frac12(1,\sqrt2,1)$ attains it, and it separates the pairs of the order zero. $\square$

## 3. One common axis

Let $m=n=(x,y,z)$. Put
$$a=\tfrac12h_1^2=\tfrac{17}2+6\sqrt2,\qquad b=\tfrac12h_0^2=6+4\sqrt2,\qquad d=a-b=\tfrac52+2\sqrt2 .$$

**Theorem 2.** $\lim_{\epsilon\to0}\max_n\frac{G}{\epsilon^4}=\frac{bd}{b+2d}=\frac{11+6\sqrt2}7=2.7836116248\ldots$ No fixed axis attains this limit. A fixed axis with $y=0$ or $z=0$ has $G=0$ for every $\epsilon$.

*Proof.* A rotation about the unit vector $e$ by $\alpha$ gives the reading
$$n^{\mathsf T}Rn=1-(1-\cos\alpha)\bigl(1-(n\cdot e)^2\bigr).$$
*Upper bound.* In a class with $s=t$ the gate turns the axis $i$ into $R_ui$. This is $\pm j$ or $\pm k$, and the opposite word gives the other one of $j,k$ up to the sign. So the four readings are $1$ minus
$$(1-y^2)(1-\cos\theta_r),\quad(1-z^2)(1-\cos\theta_r)\qquad(r=0,1).$$
Divided by $\epsilon^4$ these numbers tend to $a\sigma,a\sigma',b\sigma,b\sigma'$, where $\sigma\le\sigma'$ are $1-y^2$ and $1-z^2$ in order. Their least distance is at most $\min(p,q,|p-q|)$ with $p=d\sigma=a\sigma-b\sigma$ and $q=b(\sigma'-\sigma)$, because $b\sigma'-a\sigma=q-p$. It is proportional to $\sigma'\le1$. For $\sigma'=1$, $p$ increases and $q$ decreases in $\sigma$. For $q\ge2p$ the minimum is $p$, for $p\le q\le2p$ it is $q-p$, for $q\le p\le2q$ it is $p-q$, and for $p\ge2q$ it is $q$. So the largest values are at $q=2p$ with $p=\frac{bd}{b+2d}$ and at $p=2q$ with $q=\frac{bd}{d+2b}$. The first is larger, since $b>d$. It is attained only for $\sigma'=1$ and $\frac\sigma{\sigma'}=\frac b{b+2d}$.

*Lower bound.* The enumeration splits the 192 pairs. For 96 pairs the quadratic form of $Z-Z'$ is not zero. For 64 others the quadratic form of $h_rD-h_{r'}D'$ is not zero. For the last 32 pairs $Z=Z'$ and the sine terms cancel exactly, and the coefficient of $\epsilon^4$ is a difference of two of the numbers $a\sigma,a\sigma',b\sigma,b\sigma'$, up to the sign. The axes on which none of the first 160 forms vanishes are dense. For such a fixed axis $G/\epsilon^4$ tends to the least distance of the four numbers. Let these axes approach the optimal ratio.

*Fixed axes.* $\sigma'=1$ means $y=0$ or $z=0$. For the words $(+,-,-\mid+,+,-)$ and $(+,-,-\mid+,-,+)$ the symmetric parts of $Z-Z'$, $D-D'$ and $T-T'$ for the two orientations of one route contain only products with the factor $y$, respectively $z$. So the two readings agree for every $\epsilon$. $\square$

## 4. Two axes at an angle of the order $\epsilon^2$

Now let $m$ and $n$ have the angle $\rho\epsilon^2$, and let $G$ be maximal over all such pairs of axes.

**Theorem 3.** For the angle exactly $\epsilon^2$, $\max G/\epsilon^4$ tends to a limit in $(2.647088344082,2.647088344083)$. If all angles in $[0,\epsilon^2]$ are allowed, the limit is in $(2.783611624891,2.783611624892)$.

*Proof.* Write $m=n\cos(\rho\epsilon^2)+q\sin(\rho\epsilon^2)$ with a unit vector $q\perp n$, and put $W=\rho\,n\times q$. So $W\perp n$ and $\|W\|=\rho$. Take one of the last 32 pairs of section 3. Its second order matrix $h_rD-h_{r'}D'$ is antisymmetric. If it is $[w]_\times$, then $q^{\mathsf T}[w]_\times n=w\cdot(n\times q)$. So the difference of the readings is $\epsilon^4$ times the form of section 3 plus $w\cdot W$, up to $O(\epsilon^6)$. Put $\nu_1=n_1^2$, $\nu_2=n_2^2$, $P=|W_1|$ and $Q=|W_2|$. The enumeration gives the absolute values of the 20 numbers
$$d(1-\nu_1)\pm P,\quad d(1-\nu_2)\pm Q,\quad a_r(1-\nu_1)-a_{r'}(1-\nu_2)\pm h_rP\pm h_{r'}Q\qquad(r,r'\in\{0,1\})$$
with $a_1=a$ and $a_0=b$. The signs of $W_1$ and $W_2$ only permute them. Let $\Phi$ be the least of the 20 absolute values.

*The limit is $\max\Phi$* over all $(n,W)$ with $W\perp n$ and $\|W\|=1$, respectively $\|W\|\le1$. The upper bound is uniform. For the lower bound choose $(n,q)$ such that the other 160 pairs differ in a lower order. The first 96 have a constant term that is a non-zero polynomial in $n$. The next 64 have the second order term $n^{\mathsf T}(h_rD-h_{r'}D')n+\rho q^{\mathsf T}(Z-Z')n$. Its mean over $q$ and $-q$ is a non-zero polynomial, so it is not identically zero. The orthonormal pairs $(n,q)$ form a connected real analytic manifold, so the pairs on which all these functions are different from zero are dense. $\Phi$ is continuous.

*The admissible values.* $W\perp n$ means $n_0W_0=-(n_1W_1+n_2W_2)$. With $\|W\|=1$ this gives, for suitable signs, $\Lambda_1^2=\Lambda_2$ with
$$\Lambda_1=(1-\nu_1-\nu_2)(1-P^2-Q^2)-\nu_1P^2-\nu_2Q^2,\qquad \Lambda_2=4\nu_1\nu_2P^2Q^2 .$$
With $\|W\|\le1$ it gives $\Lambda_1\ge-\sqrt{\Lambda_2}$. Conversely such numbers come from suitable vectors. Also $\nu_1+\nu_2\le1$ and $P^2+Q^2\le1$, and by the symmetry of the coordinates $\nu_1\ge\nu_2$.

*Upper bounds.* The program bisects the cube $[0,1]^4$ and removes a box if it contains no admissible point or if one of the 20 numbers stays below the target in absolute value. It uses only integers, with $\sqrt2$ replaced by a multiple of $2^{-64}$ and an allowance for the error. $21741$ and $3201$ boxes suffice for the two targets.

*Lower bounds.* For the exact angle take $n=(x,\sqrt{1-x^2},0)$ and $W=(-\sqrt{1-x^2},x,0)$ with $x=\frac{1+\sqrt{1+8b(a+b)}}{2(a+b)}$. The value of $\Phi$ is $2.6470883440828\ldots$ In the other case take $W=0$ and the limit axis of Theorem 2, with $\Phi=\frac{11+6\sqrt2}7=2.7836116248912\ldots$ $\square$

## 5. An unknown common axis near a nominal one

Let the common axis be unknown in the spherical cap of radius $\eta<\frac\pi2$ around a nominal axis $n=(x,y,z)$. Each candidate can be explained with any axis of the cap, so its readings fill an interval. Let $g_\eta$ be the least distance of the intervals of two candidates of one class, and $0$ if two intervals meet. An additional error of each reading is tolerable if it is less than $\frac{g_\eta}2$. Put
$$\kappa=\frac{\cos\frac{\theta_0}2-\cos\frac{\theta_1}2}{\cos\frac{\theta_0}2+\cos\frac{\theta_1}2}=\frac{\frac52+2\sqrt2}8\epsilon^4+O(\epsilon^6),\qquad h=\max(|y|,|z|).$$

**Lemma 1.** If $0<h<1$ and $\tan\eta\ge\kappa\frac{\sqrt{1-h^2}}h$, or if $\sin\eta\ge h$, then $g_\eta=0$.

*Proof.* Among the 32 pairs of the order $\epsilon^4$ there are eight that belong to rotations about $e=j$ or $e=k$ by $\pi\pm\theta_r$ (four for each axis, with equal orientation and different routes). Their readings are $1-2\cos^2\frac{\theta_r}2\sin^2\phi$, where $\phi$ is the angle between the actual axis and the line of $e$. Let $e$ be the axis with $|n\cdot e|=h=\cos\phi_0$. In the cap $\phi$ runs over $[\phi_0-\eta,\phi_0+\eta]$ as long as this is inside $[0,\frac\pi2]$. The intervals of the two routes meet if and only if
$$\cos\tfrac{\theta_1}2\,\sin(\phi_0+\eta)\ge\cos\tfrac{\theta_0}2\,\sin(\phi_0-\eta),$$
that is $\tan\eta\ge\kappa\tan\phi_0$. If $\phi_0-\eta<0$, both contain the reading $1$. If $\phi_0+\eta\ge\frac\pi2$, that is $\sin\eta\ge h$, the cap meets a coordinate plane $y=0$ or $z=0$, and there two candidates agree by Theorem 2. $\square$

**Proposition 1.** For every fixed axis with $0<h<1$ the cap radius at which the first two candidates meet is $O(\epsilon^4)$. For a dense set of fixed axes it equals $\arctan\bigl(\kappa\frac{\sqrt{1-h^2}}h\bigr)$ for all small $\epsilon$, so the order is exactly $\epsilon^4$.

*Proof.* The first part is Lemma 1. Take an axis on which all non-zero forms of section 3 are different from zero. For $\eta=O(\epsilon^4)$ the distances of the orders $1$ and $\epsilon^2$ change only by $O(\eta)$. In the 24 pairs with $s=t$ all readings are $1-O(\epsilon^4)$, and their change is $O(\eta\epsilon^4)$, so distances of the order $\epsilon^4$ remain. Only the eight pairs of Lemma 1 are left. $\square$

**Theorem 4.** Let $\eta_*(\epsilon)$ be the supremum over all nominal axes of the radii $\eta$ with $g_\eta>0$. Then $\eta_*(\epsilon)$ is of the exact order $\epsilon^2$. With $w=\tan^2\epsilon$ the nominal axis along $(1,w,2w)$ and the radius $\eta=\frac w{128}$ satisfy $g_\eta>33w^4$ for all sufficiently small $\epsilon>0$. So an additional error of $16w^4$ is tolerable.

*Proof.* *Upper bound.* By Lemma 1, $g_\eta>0$ needs $\sin\eta<h$ and $\tan\eta<\kappa\frac{\sqrt{1-h^2}}h<\kappa\cot\eta$. So $\tan^2\eta<\kappa$. For $h=0$ and $h=1$ the axis lies in a coordinate plane.

*Lower bound.* The quotients $\frac yx$ and $\frac zx$ have gradients of length $1$ at $(1,0,0)$, and of length less than $2$ nearby. So for small $w$ every axis of the cap is along $(1,wY,wZ)$ with $|Y-1|\le\frac1{64}$ and $|Z-2|\le\frac1{64}$. Write $\tau_r=wH_r$. Then $H_0\to1+\sqrt2$ and $H_1\to\frac32+\sqrt2$. For two candidates with independent axes $(Y,Z)$ and $(Y',Z')$ the difference of the readings is a quotient. The denominator is $1+O(w)$, and the numerator is a polynomial in $w$ with coefficients in $\mathbb Z[H_0,H_1,Y,Z,Y',Z']$. The program computes the lowest power of $w$ with a non-zero coefficient for each of the 192 pairs. The powers $0,1,2,4$ occur $32,96,56,8$ times. On the whole box and for the limits of $H_r$ the lowest coefficients are at least $2,\ 0.9,\ 1.1$ and $33.8$ in absolute value. By continuity the same holds up to small changes for small $w$. $\square$

**Theorem 5.** For all nominal axes and $0\le\eta<\frac\pi2$,
$$g_\eta\tan^2\eta\le(1-\cos\theta_0)\,\kappa^2=O(\epsilon^{12}).$$
The axes and radii of Theorem 4 attain this order.

*Proof.* Let $g_\eta>0$. By Lemma 1, $h\tan\eta\le\kappa$. In a class with $s=t$ the two orientations of route $0$ have the readings $1-(1-y^2)(1-\cos\theta_0)$ and $1-(1-z^2)(1-\cos\theta_0)$ at the nominal axis, so $g_\eta\le(1-\cos\theta_0)|y^2-z^2|\le(1-\cos\theta_0)h^2$. Multiply. In Theorem 4 the product is more than $33w^4\cdot\frac{w^2}{2^{14}}$. $\square$

First posted as discussion comments on the book repository.
