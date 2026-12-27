# Reading two routes through 64 gates each while the axis moves

Section 38.18.2 lets the measured axis itself move and asks how fast equal readings separate, which angles of a small circle confuse two pairs of gates, and how few exposures are enough when the starting angle is unknown. This note gives the definitions and the proofs. Two programs do the finite part: `moving-axis-route-readings.py` for sections 1 to 4 and `two-clock-exposures.py` for section 5. Both use exact integers and interval arithmetic.

## 1. The 168 forms

The two routes are fixed by the unit quaternions $q_1=(745+144i)/\sqrt{575761}$ and $q_2=(756+65i)/\sqrt{575761}$. Each route passes independently through one of the 64 gates $q\mapsto Lq\bar R$ with $L,R\in\{(1\pm i\pm j\pm k)/2\}$. For a unit vector $n$ the reading is the inner product of $Q_1n\bar Q_1$ and $Q_2n\bar Q_2$. If $M_1,M_2$ are the rotation matrices, this is $f_S(n)=n^{\mathsf T}Sn$ with $S$ the symmetric part of $M_1^{\mathsf T}M_2$. The $64^2$ pairs give exactly 168 different matrices $S$. All entries are rational with the denominator $(16\cdot575761)^2$, up to the factor 2 off the diagonal.

## 2. Leaving a pole along a curve

Let $n(s)$ be a $C^2$ curve of unit speed on the sphere with $n(0)=i$, and let $g(s)$ be the least distance of two of the 168 readings at $n(s)$.

**Proposition 1.** $\lim_{s\downarrow0}g(s)/s^2\le\frac{722}{32761}$ for every such curve. For the initial direction $j$ and constant geodesic curvature $\kappa\ge0$ the smallest $\kappa$ with equality is $\kappa_*=\frac{3652872721}{906516000}$.

*Proof.* Write $n'(0)=(0,y,z)$ and $n''(0)=-i+t$ with $t\perp i$. For a difference $d$ of two forms with $d(i)=0$, let $l_y,l_z$ be its first derivatives at $i$ along $j,k$. Then $d(n(s))=(l_yy+l_zz)s+O(s^2)$. If both $l_y$ and $l_z$ vanish, $t$ has no influence, and the quadratic coefficient is $d(0,y,z)$. This happens for exactly four pairs. Their coefficients are $c(y^2-z^2)$ with
$$c=\tfrac{1510322}{10118761},\quad\tfrac{18727200}{10118761},\quad\tfrac{64800}{32761},\quad\tfrac{722}{32761}$$
up to sign. The last one gives the bound.

Now let $n'(0)=j$ and $n''(0)=-i+\kappa k$. There are 96 pairs with $d(i)=0$ and $l_y=0$. The coefficient of $s^2$ is $d(j)+\frac12\kappa l_z$ for each of them. All other pairs separate faster. The coefficient is smaller than $\frac{722}{32761}$ in absolute value for $\kappa$ in an open interval with rational ends. The union of these intervals contains $[0,\kappa_*)$, and at $\kappa_*$ no coefficient is smaller than the bound. The circle $a\cdot n=\kappa_*$ with $a=(\kappa_*,0,1)$, traversed with the angular velocity $\|a\|$ about $a$, has these initial data and constant speed 1. $\square$

For $\kappa=0$ the curve is a great circle. Along it the 168 forms give only 92 different readings, so some coefficients are 0.

## 3. The circle of curvature 5

Let $\theta=\sqrt{26}\,s$ be the turning angle on the circle with $\kappa=5$ and $u=\tan(\theta/2)/\sqrt{26}$. Then $n=(1+24u^2,\,2u,\,10u^2)/(1+26u^2)$, and every reading is an integer polynomial of degree at most 4 in $u$ over $(1+26u^2)^2$ and the common denominator.

**One reading.** Suppose every reading has an error of at most $\eta$. A pair of forms is ambiguous at $\theta$ if the readings differ by at most $2\eta$. For each of the 14028 pairs the boundary points are real roots of two integer polynomials of degree 4. The program isolates them, rounds the ends of all intervals inwards and outwards to multiples of $2^{-112}$ turns and forms both unions. For $\eta=10^{-12}$ the ambiguous share of the circle is $0.0000155118059086609$ up to $10^{-19}$.

At $\theta=0$ exactly 96 pairs agree to first order. The slowest of them is unique and separates like $a\theta^2$ with $a=\frac{722}{26\cdot32761}$. It is ambiguous for $|\theta|\le\sqrt{2\eta/a}\,(1+o(1))$. All other coincidences on the circle are simple roots of the difference polynomials, so each contributes $O(\eta)$. Hence the ambiguous share is $\sqrt{2\eta/a}/\pi+O(\eta)$. At $\eta=10^{-12}$ this first term is within one third of a percent of the share.

**Two readings.** The same pair of gates is read at $\theta$ and at $\theta+\delta$, and $\theta$ is known. With $\tau=\tan(\delta/2)/\sqrt{26}$ the shift is $u\mapsto(u+\tau)/(1-26\tau u)$. For $\tau=\frac1{10}$ the least value over all $\theta$ and all pairs of $\max\{|f-f'|(\theta),|f-f'|(\theta+\delta)\}$ is
$$4.260709053591626\cdot10^{-5}.$$
For one pair the minimum is attained where the two differences have equal absolute value, or at a stationary point of one of them, or at $u=\infty$. All of these points are roots of integer polynomials. So an error of less than half this value in each reading leaves no ambiguity. For half a turn, $u\mapsto-1/(26u)$, exactly 76 pairs have a common zero of both differences, each at two starting angles.

## 4. Three exposures with unknown start

Now $\theta$ is unknown and may differ between the candidates. Let $a$ be the unit axis of the circle.

**Proposition 2.** For three exposures at $\theta,\theta+\frac{2\pi}3,\theta+\frac{4\pi}3$ the mean reading is $(\operatorname{tr}S+49\,a^{\mathsf T}Sa)/52$. For $a=(5,0,1)/\sqrt{26}$ the means take 92 values. They separate exactly the 92 classes of forms whose curves differ by a shift of $\theta$. For $a=(5,\frac5{13},\frac{12}{13})/\sqrt{26}$ all 168 means are different.

*Proof.* On the circle $n=\frac5{\sqrt{26}}a+\frac1{\sqrt{26}}e$ with a unit vector $e\perp a$ that turns with $\theta$. The three positions of $e$ have the sum 0 and the second moment $\frac12(1-aa^{\mathsf T})$. So the mean of $n^{\mathsf T}Sn$ is $\frac{25}{26}a^{\mathsf T}Sa+\frac1{52}(\operatorname{tr}S-a^{\mathsf T}Sa)$.

A reading is a trigonometric polynomial $h+\operatorname{Re}(z_1e^{i\theta}+z_2e^{2i\theta})$. The numbers $h$, $|z_1|^2$, $|z_2|^2$ and $z_1^2\bar z_2$ do not change under a shift of $\theta$. Conversely they determine the curve up to a shift: for $z_1\ne0$ shift until $z_1>0$, then $z_2$ is known, and for $z_1=0$ shift until $z_2\ge0$. The program computes them exactly for all 168 forms. There are 16 classes with one form and 76 with two, and different classes have different means $h$. The last statement is a finite comparison of rational numbers. $\square$

**Proposition 3.** Among all circles of curvature 5 through $i$, the largest value of the least distance of two means is $0.00016411631539567981\ldots$ Hence three readings with errors below $0.0000820581576978\ldots$ determine the form by their mean.

*Proof.* The axis is $(5,y,z)/\sqrt{26}$ with $y^2+z^2=1$. The set of forms is invariant under $y\to-y$, $z\to-z$ and $y\leftrightarrow z$, so one may take $(y,z)=(2t,1-t^2)/(1+t^2)$ with $0\le t\le\sqrt2-1<\frac5{12}$. The means are polynomials of degree 4 in $t$ over $(1+t^2)^2$. On an interval, the pair that is closest at the midpoint bounds the least distance from above. Bisection with these exact bounds leaves one interval. There the two decisive distances are strictly increasing and strictly decreasing. They are equal at one point, the root $t=0.25202117566738\ldots$ of
$$1425776099253t^4+1692749975209t^3+688657686267t^2+1778712244031t-524860682422,$$
and all other neighbouring distances are at least as large there. $\square$

## 5. One set of exposures for two prime clocks

The clocks of $p=2,3$ have the angular rates $\omega_p=8\log p$, and their starting angles are unknown and independent. Let $\nu$ be a probability measure with bounded support on the height axis and $H(\lambda)=\int e^{i\lambda h}d\nu(h)$. The mean of every reading over $\nu$ equals its circle mean for all starting angles if $H$ vanishes at $\omega_2,2\omega_2,\omega_3,2\omega_3$. This is also necessary, because first and second harmonics occur. If both clocks may have small constant relative rate errors, the terms of first order vanish if and only if also $H'=0$ at these four points.

**Theorem.** The shortest support interval for the first condition has the length $1.17380971245013916\ldots$, and for both conditions $2.34407825557933886\ldots$ In both cases the measure is unique up to translation, with 5 and 9 points.

*Proof.* Measure lengths in $x=\omega_2h$ and put $r=\log3/\log2$. The conditions do not change under translation. Move the centre of the support interval to 0. Averaging $\nu$ with its reflection keeps the interval and the conditions. For symmetric measures the first condition is $\int\cos(kx)\,d\nu=0$ for $k\in\{1,2,r,2r\}$, and the second adds $\int x\sin(kx)\,d\nu=0$.

*Existence.* A Krawczyk test proves that there are points $0,\pm a_1,\pm a_2$, respectively $0,\pm b_1,\dots,\pm b_4$, with positive masses for which all these integrals vanish.

*Optimality.* Let $g$ be the combination of the moment functions with $g(0)=0$ and $g=g'=0$ at all these points except the last one. As its integral over the constructed measure is 0, it also vanishes at the last point $c$. Interval arithmetic shows $g''>0$ near $0$ and near the inner points, $g>0$ between them, and $g'<0$ near $c$, after a choice of the sign. So $g\ge0$ on $[-c,c]$ with zeros only at the constructed points. For any admissible measure on a subinterval of $[-c,c]$ the integral of $g$ vanishes, so it lives on these points.

*First case.* If the last points are not used, the support is in $[-a_1,a_1]$ with $a_1<2\pi/3$. Let $X=\cos x$. Then $E X=0$, $EX^2=\frac12$ and $X\ge\cos a_1>-\frac12$, so $0\le E[(X-\cos a_1)(1-X)]=-\frac12-\cos a_1<0$, a contradiction. The masses of the three layers follow from the integrals of $1,\cos x,\cos2x$, and the integrals of $\sin x,\sin2x$ force equal masses at $\pm a_j$.

*Second case.* The integrals of $1$ and $\cos(kx)$ form a regular $5\times5$ system for the masses of the layers. Its solution is the constructed one, which has positive mass at $\pm b_4$. So no shorter interval is possible. The integrals of $x\cos(kx)$ form a regular $4\times4$ system for the differences of the masses at $\pm b_j$, which therefore vanish. $\square$

The times are $0$, $\pm0.26298221580$, $\pm0.58690485623$ with the masses $0.21948217$, $0.25140689$, $0.13885203$ in the first case.

First posted as discussion comments on the book repository.
