# Fitting the clock of the outer semicircle to the S arc

Section 38.18.2 compares the position records of the S arc and of the semicircle of equal length, when the clock of the semicircle may be refitted and only two position channels are read. This note proves the constants stated there: the limit $1/32$, the thresholds for rational mountings, the three synchronous readings behind the 64 gates, and the first change of the optimal error when the clock gets some freedom. The proofs are written proofs. The program `s-arc-clock-fitting.py` checks the finite steps and compares the constants with numerical values.

## 1. Setting

The diameter has length 1 and is the $x$ axis. For $0\le t\le1$ let
$$O(t)=\tfrac12(1-\cos\pi t,\ \sin\pi t),\qquad S(t)=\bigl(\tfrac12\sin^2\pi t,\ \tfrac14\sin2\pi t\bigr)\ (t\le\tfrac12),\qquad S(t)=(1,0)-S(1-t)\ (t\ge\tfrac12).$$
Both paths have constant speed $\pi/2$. Two orthonormal position channels in $\mathbb R^3$ record both paths. The clock of the outer path is an absolutely continuous $v$ with $v(0)=0$, $v(1)=1$ and $1/K\le v'\le K$ almost everywhere. $D_K$ is the infimum over mountings and clocks of $\sup_t\|P(S(t)-O(v(t)))\|$, where $P$ is the projection to the plane of the two channels. Write $m=1/K$.

The detector plane and the plane of the drawing share a line. Projecting to that line cannot increase the error, and the plane spanned by the line and the normal of the drawing has exactly this scalar error. So only directions $e_a=(\cos a,-\sin a)$ with $|a|\le\pi/2$ have to be considered (a line may be reversed). With $c=\cos a$ the readings are
$$o(t)=e_a\cdot O(t)=\tfrac12\bigl(c-\cos(\pi t-a)\bigr),\qquad s(t)=e_a\cdot S(t)=\tfrac14\bigl(c-\cos(2\pi t-a)\bigr)\ (t\le\tfrac12),\qquad s(t)=c-s(1-t)\ (t\ge\tfrac12).$$

## 2. Lower bound

**Proposition 1.** For every clock, $\sup_t|s-o\circ v|\ge(1-\cos a)/4$. If $a/m\to b$ along a sequence $K\to\infty$ and the errors are $O(m^2)$, then $\liminf K^2\sup_t|s-o\circ v|\ge F(b)$ with
$$F(b)=\tfrac18\max\{b^2,\ (1-b)_+^2\}.$$

*Proof.* Let $a\ge0$. The minimum of $o$ is $-(1-c)/2$, at $\pi t=a$. The minimum of $s$ is $-(1-c)/4$: on the first half this is the minimum of the formula, on the second half $s\ge c-\max_{t\le1/2}s=c/2\ge0$. As $v$ takes all values in $[0,1]$, the first claim follows. If $a<0$, the maximum of $o$ is $(1+c)/2$ and that of $s$ is $\max\{c,(1+c)/4\}$. The difference is at least $(1-c)/4$ because $c\ge0$.

For the second claim the first one gives the bound $b^2/8$, since $(1-\cos a)/4=a^2/8+O(a^4)$. Let $b<1$ and $h_1=(m-a)/(2\pi)>0$, $I=[\frac12-h_1,\frac12+h_1]$. For $t=\frac12+h$ one has $s'(t)=\frac\pi2\sin(2\pi|h|+a)$. On $I$ the reading $s$ is $c/2+O(m^2)$, so $o(v(t))=\frac12+O(m)$ there. This happens only for $v(t)=\frac12+O(m)$, where $o'=\frac\pi2+O(m^2)$. Since $v$ increases on $I$ by at least $2mh_1$, the difference $s-o\circ v$ changes over $I$ by at most
$$\tfrac\pi2\bigl(2\pi h_1^2+2ah_1\bigr)-\tfrac\pi2\cdot2mh_1+O(m^4)=-\tfrac14(m-a)^2+O(m^4).$$
At one end of $I$ its absolute value is therefore at least $\frac18(m-a)^2+O(m^4)$. $\square$

## 3. Clocks that attain the bound

**Theorem 1.** Let $\alpha\ge0$ be fixed. For $a=\alpha m$ there are admissible clocks with $K^2\sup_t|s-o\circ v|\to F(\alpha)$. Hence $\lim_{K\to\infty}K^2D_K=\min F=F(\frac12)=\frac1{32}$, and the diameter ($a=0$) has the limit $\frac18$.

*Proof.* Put $t_0=a/\pi$. For $t_0\le t\le1-t_0$ the value $s(t)$ lies in $[0,c]$, and $g(t)=\bigl(a+\arccos(c-2s(t))\bigr)/\pi$ satisfies $o(g(t))=s(t)$, $g(t_0)=2t_0$, $g(1-t_0)=1$. Define
$$b(t)=2t\ (t\le t_0),\qquad b(t)=\min\{g(t),1-m(1-t)\}\ (t_0\le t\le1-t_0),\qquad b(t)=1-m(1-t)\ (t\ge1-t_0).$$

*Slope of $g$.* On the first half let $y=s(t)$, on the second half $y=c-s(t)$. Then $0\le y\le c/2$ and
$$g'(t)^2=\frac{1-(c-4y)^2}{1-(c-2y)^2}.$$
This is at most 2, because $2-2(c-2y)^2-1+(c-4y)^2=1-c^2+8y^2\ge0$, and at least 1 for $y\le c/3$. On $c/3\le y\le c/2-\eta$ it is bounded below by a positive constant. Near $t=\frac12$ one has $g'=2\pi|t-\frac12|+a+O((|t-\frac12|+a)^3)$.

*Error of $b$.* On $[0,t_0]$ we have $o(2t)=2s(t)$, so the error is $|s(t)|\le(1-c)/4=\alpha^2m^2/8+O(m^4)$. On $[1-t_0,1]$ the reading $s$ lies between $c$ and $c+(1-c)/4$, and with $u=1-t$ we have $o(1-mu)=\frac12(c+\cos(a+\pi mu))=c+O(m^3)$. In the middle $b\ne g$ only if $1-g(t)<mu$. Close to the end $g'\ge1$ gives $1-g(t)\ge u-t_0$, so this requires $u\le t_0/(1-m)=O(m)$, and then $0\le s-o(b)\le c-o(1-mu)=O(m^3)$.

*Lower speed.* Let $f(t)=b(t)-mt$. It is continuous with $f(0)=0$, $f(1)=1-m$, and $f'\le2-m$. By the slope formula it decreases only for $2\pi|t-\frac12|+a<m(1+o(1))$. The total decrease is $\Delta=(m-a)_+^2/(2\pi)+o(m^2)$. Let $v(t)=mt+\frac12\bigl(\max_{[0,t]}f+\min_{[t,1]}f\bigr)$. For small $m$ the extreme values of $f$ are $f(0)$ and $f(1)$, so $v(0)=0$ and $v(1)=1$. Running extrema are monotone and have slope at most $\max(f',0)$, therefore $m\le v'\le2$. Finally $|v-b|\le\Delta/2$, and $v=b$ outside a neighbourhood of $\frac12$ of width $O(m)$, because the slope of $f$ grows linearly there and recovers the loss $\Delta=O(m^2)$ within $O(m)$. In this neighbourhood $o(b)=s$, so the error is at most $\frac\pi2\cdot\frac\Delta2=\frac18(m-a)_+^2+o(m^2)$.

Together with Proposition 1 this proves the first statement. Proposition 1 also shows that mountings with error $O(m^2)$ have $a=O(m)$, and that negative $a$ cost at least $\frac18$ in the limit. The minimum of $F$ on $\mathbb R$ is $\frac1{32}$, at $b=\frac12$. $\square$

For the diameter an unrestricted clock matches exactly: $g(t)=\frac2\pi\arcsin(\sin(\pi t)/\sqrt2)$ for $t\le\frac12$ and $g(1-t)=1-g(t)$. Its speed decreases from $\sqrt2$ at the start to $0$ at the join.

## 4. Rational mountings

The direction is $-a$ with $\tan(a/2)=p/q$ in lowest terms, $q>0$, $|p|\le q\le H$. Let $D_{K,H}$ be the optimal error with this restriction.

**Proposition 2.** If $K\to\infty$ and $H/K\to r$, then $K^2D_{K,H}\to\frac18$ for $0\le r\le2$, $\to\frac1{2r^2}$ for $2<r<4$, and $\to\frac1{32}$ for $4\le r\le\infty$.

*Proof.* The diameter gives $\frac18$, and negative $a$ give at least $\frac18$ by Proposition 1. The smallest positive $a$ is $2\arctan(1/\lfloor H\rfloor)$, so every limit of $a/m$ for positive $a$ is at least $2/r$. For $r\le2$ this is at least 1 and $F\ge\frac18$. For $2<r<4$ it exceeds $\frac12$, where $F(b)=b^2/8$ increases, and $p=1$, $q=\lfloor H\rfloor$ attains $F(2/r)=1/(2r^2)$ by Theorem 1. For $r\ge4$ take $p=1$ and $q\le H$ with $q/K\to4$. If $a/m$ is unbounded, the first bound of Proposition 1 makes $K^2$ times the error unbounded. Passing to subsequences covers all cases. $\square$

If only the denominator is bounded, $q=1$, $p=-N$ gives $a=-2\arctan N=-\pi+2\arctan(1/N)$. The reversed line is the line with $a=2\arctan(1/N)$, so $N\sim4K$ also reaches $\frac1{32}$.

## 5. Mountings chosen by the 64 gates

For $u_\sigma=(1+\sigma_1i+\sigma_2j+\sigma_3k)/2$ and $q=u_\sigma\bar u_\tau$ the vector $qi\bar q$ is one of $\pm i,\pm j,\pm k$. A direct count over the 64 pairs gives $\pm i$ for 32 pairs, $\pm j$ for 16 and $\pm k$ for 16. The detector plane is orthogonal to $qi\bar q$, so it keeps the height only, the diameter only, or the whole drawing.

For synchronous clocks ($K=1$) let $x=\pi t$ on the first half and $x=\pi(1-t)$ on the second half, $0\le x\le\frac\pi2$, $z=\cos x$.

- The height differences are $\frac12\sin x(1-z)\le\frac12$ and $\frac12\sin x(1+z)$. The second has its maximum at $x=\pi/3$, which is $3\sqrt3/8$.
- The difference along the diameter is $\frac12z(1-z)$ in absolute value, with maximum $\frac18$.
- The squared distance is $\frac14(1-z)^2\le\frac14$ on the first half and $\frac14(1+2z+z^2-4z^3)$ on the second. The derivative $2+2z-12z^2$ vanishes at $z=\frac12$, which gives $\frac7{16}$ and the distance $\sqrt7/4$.

## 6. The first change of the optimal error

**Theorem 2.** $D_{1+\varepsilon}=\frac18-\frac{\pi\sqrt3}{16}\varepsilon+o(\varepsilon)$ as $\varepsilon\downarrow0$.

*Lower bound.* Use only $t_1=\frac13$, $t_2=\frac23$ and write $v(t_i)=t_i+d_i$, $p_i=S(t_i)-O(t_i+d_i)$. For $d=0$ these are $u=(1,-\sqrt3)/8$ and $v_0=(-1,-3\sqrt3)/8$. The minimum of $\max_i|e\cdot p_i|$ over unit vectors $e$ in the plane is $W=|p_1\times p_2|/\max(\|p_1+p_2\|,\|p_1-p_2\|)$. (This is the two-vector case of the frozen declaration `D5/S3/Geometry/ProjectionRange/TwoVectorWidth.two_vector_width`.) At $d=0$ the sum is the longer diagonal, $|u\times v_0|=\frac{\sqrt3}{16}$ and $\|u+v_0\|=\frac{\sqrt3}2$, so $W=\frac18$. With $O'(t)=\frac\pi2(\sin\pi t,\cos\pi t)$ one finds
$$\delta|p_1\times p_2|=\tfrac\pi4d_1-\tfrac\pi{16}d_2,\qquad\delta\|p_1+p_2\|=\tfrac\pi4(d_1-d_2),\qquad\delta W=\tfrac{\pi\sqrt3}{16}(-3d_1+d_2).$$
The speed bounds give $d_1\le\varepsilon/3$ and $d_2-d_1\ge-\frac{\varepsilon}{3(1+\varepsilon)}$, hence $3d_1-d_2=2d_1-(d_2-d_1)\le\varepsilon$. All admissible clocks have $|d_i|\le\varepsilon$, so the quadratic remainder of $W$ is uniform and $D_{1+\varepsilon}\ge\frac18-\frac{\pi\sqrt3}{16}\varepsilon-O(\varepsilon^2)$.

*Upper bound.* Let $\eta=1-1/K=\varepsilon/(1+\varepsilon)$ and $v(t)=t+\eta h(t)$ with $h(t)=t$ on $[0,\frac13]$, $h(t)=\frac23-t$ on $[\frac13,\frac23]$ and $h=0$ afterwards. The speeds are $1+\eta,1-\eta,1$. Keep the direction $(\cos\beta,\sin\beta)$ with $\beta=-\pi\eta/6$. For $\eta=0$ the reading is the difference along the diameter, $\frac12z(1-z)$ in absolute value with $z=|\cos\pi t|$, and it is maximal exactly at $t_1$ and $t_2$. The signed reading is differentiable in $\eta$ uniformly in $t$. At $t_1$ its derivative is $-\frac{\pi\sqrt3}{12}+\frac{\pi\sqrt3}{48}=-\frac{\pi\sqrt3}{16}$ with value $+\frac18$, at $t_2$ it is $+\frac{\pi\sqrt3}{16}$ with value $-\frac18$. By compactness maximising times converge to $\{t_1,t_2\}$, so the supremum of the absolute value is $\frac18-\frac{\pi\sqrt3}{16}\eta+o(\eta)$. $\square$

First posted as discussion comments on the book repository.
