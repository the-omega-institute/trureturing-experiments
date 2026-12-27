# Clocks, rulers and gyroscopes on the S arc and the outer semicircle

This note supports the paragraphs of [section 38.18.2](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md) of *Geometric Intuition for Quantum Computing* that compare two plane paths of equal length: the sharp bound for a tilted ruler, the lag readings, the gyroscope angles, the speed-limited and acceleration-limited travel times, and the calibration by a zeta-zero height. All results are written proofs. The program `equal-length-taiji-paths.py` checks the numbers.

## 0. The two paths

Let $D>0$ and $\rho=D/2$. The *outer path* is the upper semicircle of radius $\rho$ from $(0,0)$ to $(D,0)$. The *S path* has the same endpoints and consists of an upper semicircle of radius $\rho/2$ followed by a lower one of radius $\rho/2$. Both have length $L=\pi\rho=\pi D/2$. The curvature is $1/\rho$ on the outer path and $2/\rho$ on the S path. At the join $J=(D/2,0)$ of the S path the unit tangent is $(0,-1)$ from both sides, the curvature changes sign, and the half turn about $J$ maps the path to itself. Along the outer path and the first half of the S path the direction of motion turns clockwise. On the second half of the S path it turns counterclockwise.

## 1. A tilted ruler at the join

Take $D=1$, so the arms of the S path have radius $1/4$ and length $\pi/4$. Let $s\in[-\pi/4,\pi/4]$ be arclength measured from $J$, let $T(s)$ be the unit tangent and $v_\theta=(\cos\theta,-\sin\theta)$. The readings are $T(s)/4$ and $p_\theta(s)=v_\theta\cdot(\gamma(s)-J)$. The distance between the readings of $(s,\theta)$ and $(s',\theta')$ is $\max\lbrace|T(s)-T(s')|/4,|p_\theta(s)-p_{\theta'}(s')|\rbrace$. Put $c=2/\pi$.

**Proposition 1.** Let $[\theta_-,\theta_+]\subset[0,\pi/2]$. For all $\theta,\theta'\in[\theta_-,\theta_+]$ and $s,s'$ the distance is at least $\mu|s-s'|$ with $\mu=\min\lbrace\sin\theta_-,c\cos\theta_+\rbrace$, and no larger constant works.

*Proof.* If $s,s'$ lie on one arm, the tangents differ by the angle $4|s-s'|\le\pi$. Hence $|T(s)-T(s')|/4=\tfrac12\sin(2|s-s'|)\ge c|s-s'|$ by concavity of the sine on $[0,\pi/2]$, and $c\ge\mu$. For $s>0$ put $u=2s\in(0,\pi/2]$. The chord from $J$ to $\gamma(s)$ has length $\tfrac12\sin u$ and is turned by the angle $u$ against the tangent $(0,-1)$, towards positive horizontal coordinates. So

$$
p_\theta(s)=\tfrac12\sin u\,\sin(u+\theta)=s\,f_\theta(u),\qquad f_\theta(u)=\frac{\sin u}{u}\sin(u+\theta).
$$

For $0<u<\pi/2$ we have $(\log f_\theta)''=u^{-2}-\csc^2u-\csc^2(u+\theta)<0$, since $\sin u<u$. A log-concave function on an interval has its infimum at an end, and the end values are $f_\theta(0^+)=\sin\theta$ and $f_\theta(\pi/2)=c\cos\theta$. Therefore $f_\theta\ge\mu$ for every allowed $\theta$. By the half turn, $p_\theta(-s)=-p_\theta(s)$. For $s\ge0\ge s'$ the two readings have opposite signs, and $|p_\theta(s)-p_{\theta'}(s')|\ge\mu(|s|+|s'|)=\mu|s-s'|$. For sharpness take $s'=-s$ and $\theta'=\theta$. Then $T(s)=T(s')$, and the ratio is exactly $f_\theta(2s)$. It tends to $\sin\theta_-$ for $\theta=\theta_-$, $s\to0$, and equals $c\cos\theta_+$ for $\theta=\theta_+$, $s=\pi/4$. $\square$

**Best nominal angle.** Let the realised angle differ from $\theta_0$ by at most $\eta<\pi/4$. The first term of $\mu$ increases with $\theta_0$ and the second decreases, so the best $\theta_0$ satisfies $\sin(\theta_0-\eta)=c\cos(\theta_0+\eta)$. Expanding gives $\tan\theta_0=(c\cos\eta+\sin\eta)/(\cos\eta+c\sin\eta)$, and

$$
\mu_\eta=\sin(\theta_0-\eta)=\frac{c\cos2\eta}{\sqrt{1+c^2+2c\sin2\eta}} .
$$

If $\eta\ge\pi/4$, the interval of angles contains a multiple of $\pi/2$, where one of the two end values is $0$. If the sign of the ruler may be reversed independently, $v_\theta$ at $s$ and $-v_\theta$ at $-s$ give equal readings. If the coordinates of the ruler have the same strict sign, that is $-\pi/2<\theta<0$ up to reversal, then $f_\theta(0^+)<0<f_\theta(\pi/2)$, so $p_\theta(s)=0=p_\theta(-s)$ for some interior $s$.

## 2. Squared displacement at a fixed lag

Take $D=1$ and constant speed, with total time $\mathcal T$. Let $0<h<\mathcal T$ and $x=\pi h/\mathcal T\in(0,\pi)$. For a window $[t,t+h]\subset[0,\mathcal T]$ let $Q_O$ and $Q_S$ be the squared displacements on the outer path and on the S path.

**Proposition 2.** $Q_O=\sin^2(x/2)$ for every window. If the window lies in one half, $Q_O-Q_S=\sin^4(x/2)$. If it contains the join, let $y=2\pi(t-(\mathcal T-h)/2)/\mathcal T$. Then $|y|\le\min(x,\pi-x)$ and

$$
4(Q_O-Q_S)=(1-\cos y)(1+\cos y-2\cos x)\ge0,
$$

with equality only for $y=0$.

*Proof.* The outer path covers the angle $x$ on a circle of radius $1/2$. A window in one half covers the angle $2x$ on a circle of radius $1/4$, so $Q_S=\tfrac14\sin^2x=\sin^2(x/2)\cos^2(x/2)$. For a window across the join write the positions as $(1-\cos2\pi\sigma,\sin2\pi\sigma)/4$ for $\sigma=t/\mathcal T\le\tfrac12$ and $(3+\cos2\pi\sigma,\sin2\pi\sigma)/4$ after it. Its ends have the angles $2\pi\sigma=\pi+y\mp x$, so the displacement is $\tfrac12(1-\cos x\cos y,-\sin x\cos y)$. Hence $4Q_S=1-2\cos x\cos y+\cos^2y$, and $4Q_O=2-2\cos x$ gives the formula. The condition that the window lies in $[0,\mathcal T]$ and contains the join reads $|y|\le\min(x,\pi-x)$. So $\cos y\ge\cos x$, the second factor is at least $1-\cos x>0$, and the first vanishes only at $y=0$. $\square$

So for a uniformly random window the means satisfy $\mathbb E Q_S<\mathbb EQ_O$ at every lag. For $h=\mathcal T/2$ every window contains the join, $y$ is uniform on $[-\pi/2,\pi/2]$ and $4(Q_O-Q_S)=\sin^2y$. The means are $1/2$ and $1/2-1/8=3/8$, and an error below $1/16$ in the mean is harmless. In general, with $b=\min(x,\pi-x)$ and $r_+=\max(r,0)$,

$$
\mathbb E Q_S=\frac{(\pi-2x)_+\sin^2x+\tfrac32b-2\cos x\sin b+\tfrac14\sin2b}{4(\pi-x)} .
$$

**Reports with bounded error.** Let $h=\mathcal T/2$ and let each report deviate by at most $\eta$ from the true value. Suppose the test must accept the outer path for all its possible reports. It then accepts every report in $[Q_O-\eta,Q_O+\eta]$. The S path can produce such a report exactly when $Q_O-Q_S\le2\eta$, that is $\sin^2y\le8\eta$. This has probability $p_\eta=\tfrac2\pi\arcsin\min(1,\sqrt{8\eta})$. For $N$ independent windows with separate reports the accepted set contains the product of the $N$ intervals, so the smallest worst-case probability of missing the S path is $p_\eta^N$. Accepting only that product attains it.

## 3. Gyroscopes

Work in flat space-time with the speed of light equal to $1$. Both travellers use the same speed $w(\ell)$ at the same arclength $\ell$, with $\Gamma=(1-w^2)^{-1/2}$. Then $d\ell/w$ and $\sqrt{1-w^2}\,d\ell/w$ agree on the two paths, so laboratory time and proper time agree point by point. Equal waiting times change nothing.

**Proposition 3.** A gyroscope is carried without torque (Fermi–Walker transport) along a planar path with direction angle $\phi$. Removing the instantaneous velocity by the rotation-free boost to the laboratory frame, its frame turns by $-\int(\Gamma-1)\,d\phi$.

*Proof.* Work in the $2+1$ dimensional Lorentz group with rotation generator $\mathsf J$ and boost generators $\mathsf K_1,\mathsf K_2$. Put $R(\phi)=e^{\phi\mathsf J}$. The rotation-free boost with rapidity $\zeta$ in direction $\phi$ is $B=R(\phi)e^{\zeta\mathsf K_1}R(-\phi)$. Since $e^{-\zeta\mathsf K_1}\mathsf Je^{\zeta\mathsf K_1}=\cosh\zeta\,\mathsf J+(\text{boost})$, the rotational part of $B^{-1}\dot B$ is $(\cosh\zeta-1)\dot\phi\,\mathsf J=(\Gamma-1)\dot\phi\,\mathsf J$. Write the gyroscope frame as $BR(\alpha)$. Fermi–Walker transport means that $(BR(\alpha))^{-1}\frac{d}{dt}(BR(\alpha))$ is a pure boost. Conjugation by $R(\alpha)$ maps boosts to boosts and fixes $\mathsf J$. So $\dot\alpha+(\Gamma-1)\dot\phi=0$. $\square$

Let $I_1,I_2$ be the integrals of $\Gamma-1$ over the arclength of the first and second half. By section 0 the gyroscope turns by $(I_1+I_2)/\rho$ on the outer path and by $2(I_1-I_2)/\rho$ on the S path. At constant speed the second angle is $0$ and the first is $\pi(\Gamma-1)$.

**Equal final angles.** The difference of the two angles is $(3I_2-I_1)/\rho$. If $w\le3/5$, then $\Gamma-1\le1/4$ and $0\le I_1,I_2\le L/8=\pi\rho/8$, so the difference is less than $2\pi$ in absolute value. The final rotations agree if and only if $I_1=3I_2$. At equal final velocity, in particular at rest, the full frames then agree.

**Proposition 4.** With $w\le3/5$ and $I_1=3I_2$, the travel time in the laboratory is at least $32L/15$. Speed $3/5$ on the first half and $5/13$ on the second attains it, with proper time $28L/15$, final gyroscope angle $\pi/6$ on both paths, and angles $\pi/8$ and $\pi/4$ at half way. If the travellers must start and end at rest, $32L/15$ is the infimum.

*Proof.* With $a=\Gamma-1$, the time per unit length is $1/w=f(a)=(1+a)/\sqrt{a(a+2)}$, and $f'(a)=-(a(a+2))^{-3/2}$ is negative and increasing. So $f$ is strictly decreasing and strictly convex. The mean of $a$ is at most $1/4$ on the first half and, since $I_2=I_1/3$, at most $1/12$ on the second. Jensen's inequality on each half gives $\tfrac L2(f(\tfrac14)+f(\tfrac1{12}))=\tfrac L2(\tfrac53+\tfrac{13}5)=\tfrac{32}{15}L$. For the two speeds $\Gamma=5/4$ and $\Gamma=13/12$, which gives equality, the proper time $\tfrac L2(\tfrac43+\tfrac{12}5)$, and $I_1=L/8$, $I_2=L/24$. Starting and stopping on short segments, with $w$ comparable to the square root of the distance from the stop, costs arbitrarily little time. A small change of the second cruising speed restores $I_1=3I_2$. $\square$

## 4. Shortest time under an acceleration limit

Now the laboratory speed is at most $V>0$. The velocity is absolutely continuous in laboratory time, the Euclidean acceleration is at most $A>0$ almost everywhere, and the traveller starts and ends at rest. Let $k$ be the constant absolute curvature, $k=2/D$ on the outer path and $k=4/D$ on the S path. Put $m=\min(V^2,A/k)$ and $\theta=\arcsin(km/A)$.

**Proposition 5.** The shortest time is attained and equals

$$
T_k=\frac1{\sqrt{Ak}}\int_0^\theta\frac{du}{\sqrt{\sin u}}+\frac{L-\theta/k}{\sqrt m},
$$

and it is strictly longer on the S path for all $A,V,D$.

*Proof.* Let $v$ be the speed. The acceleration has tangential part $\dot v$ and normal part $kv^2$, so $\dot v^2+k^2v^4\le A^2$. In particular $v^2\le m$. Take $A'>A$ and $z=\arcsin(kv^2/A')$, which is absolutely continuous because $kv^2/A'$ stays below $A/A'<1$. Then $|\dot z|=2kv|\dot v|/\sqrt{A'^2-k^2v^4}\le2kv$. Integrating from the start gives $z\le2ks$, where $s$ is the distance travelled. Pauses do not matter. Letting $A'\to A$ we get $v^2\le(A/k)\sin(2ks)$ for $2ks\le\pi/2$, and the mirror bound holds at the end. So $v^2\le E(s)$, where $E$ equals $(A/k)\sin(2ks)$ for $s\le d=\theta/(2k)$, equals $m$ in the middle, and is the mirror image at the end. The middle has positive length, since $2d\le\pi/(2k)\le\pi D/4<L$. The choice $v^2=E$ is allowed: while accelerating, the tangential and normal parts are $A\cos(2ks)$ and $A\sin(2ks)$, and while cruising $km\le A$. At the join of the S path the velocity is continuous and the normal acceleration jumps between bounded values. Since $E\sim2As$ near the start, $T=\int ds/\sqrt E$ is finite. It is the minimum, because the time spent at positive speed is $\int ds/v$. The substitution $u=2ks$ gives the formula.

The bound $E$ for $k=4/D$ is at most that for $k=2/D$. Near the start their quotient is $\tfrac12\sin(8s/D)/\sin(4s/D)=\cos(4s/D)<1$. So the integral of $1/\sqrt E$ is strictly larger on the S path. $\square$

**Large $A$.** Let $A>4V^2/D$. Then $m=V^2$ on both paths. With speed as the variable, accelerating takes $\int_0^V dv/\sqrt{A^2-k^2v^4}$. Comparing with the time needed for the same distance at speed $V$,

$$
T_k=\frac LV+\frac2A\int_0^V\frac{1-v/V}{\sqrt{1-(kv^2/A)^2}}\,dv .
$$

Expanding the root, the terms $L/V$ and $V/A$ do not depend on $k$, the next term is $k^2V^5/(30A^3)$, and the remainder is $O(A^{-5})$ for fixed $D,V$. Hence

$$
T_S-T_O=\frac{2V^5}{5D^2A^3}+O(A^{-5}).
$$

If only the shortest time is reported with an absolute error $\eta$, the two paths can be told apart exactly when $\eta<(T_S-T_O)/2$.

## 5. Continuous acceleration and a scale from a zeta zero

Let $x\in[0,1]$ be the normalised arclength inside each half and $g(x)=[4x(1-x)]^{3/2}$. Use $\Gamma-1=3hg$ on the first half and $\Gamma-1=hg$ on the second, with $0<h\le1/12$. Then $\Gamma-1\le1/4$, so $w\le3/5$, and $I_1=3I_2$. The final angles agree. Near each stop $w$ is comparable to $x^{3/4}$. So the times are finite, and the tangential acceleration $w\,dw/ds$ and the normal one tend to $0$. The velocity and the acceleration are continuous, also at the join, where the traveller is at rest.

Multiply $\Gamma-1$ by $e^{-\lambda\ell/L}$ with $\lambda>0$. The second half is the first one shifted by $L/2$ and divided by $3$, so $3I_2=e^{-\lambda/2}I_1$. The outer angle minus the S angle is

$$
\frac{3I_2-I_1}\rho=-(1-e^{-\lambda/2})\frac{I_1}\rho .
$$

Since $0<I_1<L/8=\pi\rho/8$, it lies strictly between $-\pi/8$ and $0$. This holds for every $\lambda>0$, in particular for $\lambda=1/(4\gamma^2)$ with $\gamma$ the height of a zero of the zeta function. The scale $\gamma$ is an input. Nothing in this section depends on where the zeros lie.

First posted as discussion comments on the book repository.
