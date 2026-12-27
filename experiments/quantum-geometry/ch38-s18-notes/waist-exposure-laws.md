# Exposures without a time stamp on two routes with the same end

Section 38.18.4 compares two routes with the same end rotor. Each is exposed at a fraction of its own duration, and the time is erased. This note proves the statements about these exposure laws: the total variation $\frac34-\frac1{2+\sqrt2}$ and the event that attains it, the best prime clock with a common origin, with two origins, with a finite tolerance between the origins and with a folded shutter, the jump at the tolerance zero, and the limit $\frac18$ for all zeros up to a growing height. The program `waist-exposure-laws.py` certifies the numbers with interval arithmetic.

## 1. The two exposure laws

Let $k=1+\sqrt2$ and $0<e\le\frac18$. Route 2 has the legs $(e,b,e)$ with $b=2\arctan(k\tan e)$ and the half length $P_2=e+\frac b2$. Route 1 has the legs $(P_1,P_1)$. All turns are right angles in the same sense, and both routes run on the unit sphere at the same constant speed. For a prefix closed by the shortest arc let $T$ be the tangent of half its area. By section 1 of [waist-route-timing.md](waist-route-timing.md) the complete routes have $T=\tan^2\frac{P_1}2$ and $T=t:=k\tan e\sin e$. Choose
$$P_1=2\arctan\sqrt t.$$
Then both end rotors are equal. Write $Z=T/t$ and let $Z_r(u)$ be the value for route $r$ after the fraction $u$ of its own length.

Put $A=\tan\frac e2$, $m=\frac1{1+\cos e}$ and $M=mt$. The formulas of that section give
$$Z_1(u)=\frac{\tan\bigl(P_1(u-\frac12)\bigr)}{\sqrt t}\quad(u\ge\tfrac12),\qquad Z_2(u)=\frac At\tan\Bigl(P_2u-\frac e2\Bigr)\quad\Bigl(\frac e{2P_2}\le u\le1-\frac e{2P_2}\Bigr),$$
and both vanish for smaller $u$. At the second corner $Z_2=m$. On the last leg let $s'$ be the length since the corner, $y=\tan\frac{s'}2$, $C=\cos e\sin b$, $D=1+\cos e\cos b$, $J=\sin e$. Then
$$T=\frac{M(D+yJ)+yC}{D+yJ-MyC},\qquad y=\frac{D(T-M)}{C+JM+(CM-J)T}.$$
Both $Z_r$ are non-decreasing and end at $1$. If $u$ is uniform on $[0,1]$, then $Z_1$ has an atom of mass $\frac12$ at $0$, $Z_2$ has an atom of mass $\frac e{2P_2}<\frac12$ at $0$, and the densities elsewhere are the derivatives of the inverse functions:
$$f_1(z)=\frac{\sqrt t}{P_1(1+tz^2)}\ \ (0<z<1),\qquad f_2(z)=\frac t{AP_2(1+(tz/A)^2)}\ \ (0<z<m),$$
$$f_3(z)=\frac{tDC(1+M^2)}{P_2\bigl([C+JM+(CM-J)tz]^2+D^2(tz-M)^2\bigr)}\ \ (m<z<1).$$

**Lemma 1.** For $0<e\le\frac18$ and all $0\le z\le1$: $0.279<f_3<0.312<0.480<f_1<0.509<1.026<f_2$.

The program proves this on a cover of $[0,\frac18]\times[0,1]$ by $128$ cells. The powers of $e$ are cancelled first, with $1-\frac{x^2}6\le\frac{\sin x}x\le1$ and $1-\frac{x^2}3\le\frac{\arctan x}x\le1$.

**Theorem 1.** The total variation between the two laws of $Z$ equals the difference of the probabilities of the event $0<Z<\frac1{1+\cos e}$. It is
$$\frac b{2P_2}-\frac{\arctan(m\sqrt t)}{P_1}\ \longrightarrow\ \frac34-\frac1{2+\sqrt2}=0.4571067811\ldots\qquad(e\to0).$$

*Proof.* The law of $Z_2$ exceeds the law of $Z_1$ exactly on $(0,m)$: the atom at $0$ is smaller, $f_2>f_1$ there, and $f_3<f_1$ on $(m,1)$. So this event attains the total variation. Route 2 is in it during the middle leg. Route 1 is in it for the length $2\arctan(m\sqrt t)$ out of $2P_1$. For $e\to0$, $t\sim ke^2$, $m\to\frac12$, $P_1\sim2\sqrt ke$, $b\sim2ke$ and $P_2\sim(1+k)e$, so the two probabilities tend to $1-\frac1{1+k}$ and $\frac14$. $\square$

For $e=\frac18$ the value is $0.448741747\ldots$ The angle of the prefix itself is at most $2\arctan t$, of the order $e^2$.

## 2. The error radius of two sampled laws

**Lemma 2.** Let $x_1\le\dots\le x_n$ and $y_1\le\dots\le y_n$ be the readings of two samples with equal weights. If each reading may be moved by at most $\eta$ on the real line, the two empirical laws can become equal if and only if $\eta\ge\frac12\max_l|x_l-y_l|$.

*Proof.* Moving each value by at most $\eta$ moves each order statistic by at most $\eta$. This gives the lower bound. Moving $x_l$ and $y_l$ to their midpoint attains it. $\square$

In the same way the radius of two laws on the line is half of the largest difference of their quantile functions.

**Lemma 3.** Put $g=Z_2-Z_1$ as a function of $u$. It is $0$ on $[0,\frac e{2P_2}]$, increases on $[\frac e{2P_2},\frac12]$, decreases on $[\frac12,1-\frac e{2P_2}]$, and increases on the rest to $g(1)=0$. The Lipschitz constants of $Z_1$ and $Z_2$ are less than $2.1$ and $3.6$.

*Proof.* The slope of $Z_r$ is the reciprocal of the density. By Lemma 1 the slope of $g$ is $\frac1{f_2}>0$, $\frac1{f_2}-\frac1{f_1}<0$ and $\frac1{f_3}-\frac1{f_1}>0$ on the three parts. $\square$

From here to section 6, $\gamma_{270},\dots,\gamma_{649}$ are the imaginary parts of the zeros with these numbers, $n=380$, and
$$e=\arctan\frac{\log2}{\gamma_{649}}.$$
Clock $p$ exposes route $r$ at $u=\{\phi_r+\theta_j\}$ with $\theta_j=\frac{\gamma_j\log p}{2\pi}$, and the zero is uniform among the $380$. The numbers are different modulo $1$. The minimum of $g$ is $-0.20710\ldots$, so the negative part of $\frac g2$ is at least $-0.1037$.

## 3. A common origin

Let $\phi_1=\phi_2=\phi$, and let $R_p(0)$ be the smallest radius over all $\phi$. The two sorted lists are the values of $Z_1$ and $Z_2$ at the same sorted fractions, so the radius for $\phi$ is $\frac12\max|g(u)|$ over the exposed fractions $u$. For $r>0.1037$ the set $\{\frac g2>r\}$ is an interval $(l_r,h_r)$ around $\frac12$ by Lemma 3. Some $\phi$ has a radius of at most $r$ if and only if this open interval fits into a gap of the phases. So $R_p(0)$ is the solution of
$$h_r-l_r=\text{largest cyclic gap of }\{\theta_j\},$$
and the clock with the smallest largest gap is the best one. The results are

| Clock | 2 | 3 | 5 | 7 | 11 | 13 |
|---|---:|---:|---:|---:|---:|---:|
| $R_p(0)$ | 0.12068426 | 0.11847164 | **0.12177208** | 0.12159582 | 0.12001846 | 0.12028188 |

## 4. Two independent origins

Now $\phi_1$ and $\phi_2$ are free. Each stays the same for all $380$ exposures. Suppose that zero $i$ is exposed first on route 1, at the fraction $a$, and zero $j$ first on route 2, at the fraction $b$. The other fractions follow in the cyclic order of the phases. There are $380^2$ such cells, and in each cell $a$ and $b$ run over intervals.

The program rounds all phases down to multiples of $2^{-30}$ and tabulates lower and upper bounds of $10^9Z_r$ at the multiples of $2^{-17}$. For a rectangle of pairs $(a,b)$ the monotonicity of $Z_r$ gives, for every rank, intervals that contain both readings. If the intervals of one rank are at least $2\cdot0.0883540675$ apart, the rectangle is excluded. Otherwise it is halved. All rectangles of clock 2 are excluded in this way. A direct evaluation at one pair of origins for each clock gives the upper bounds

| Clock | 2 | 3 | 5 | 7 | 11 | 13 |
|---|---:|---:|---:|---:|---:|---:|
| Radius at one pair | 0.0883935137 | 0.0788949865 | 0.0756806470 | 0.0692908155 | 0.0731615018 | 0.0718484712 |

So the smallest radius of clock 2 lies in $[0.0883540675,0.0883965675]$, the other clocks have at most $0.0789026935$, and clock 2 is the only best one.

## 5. The jump at zero tolerance

Let $R_p(\delta)$ be the smallest radius over all origins with a circular distance of at most $\delta$ turns, and $R_p(0+)=\lim_{\delta\downarrow0}R_p(\delta)$.

**Proposition 1.** For each zero $j$ let $q_1<\dots<q_{379}$ be the other phases, counted from $\theta_j$. Then $R_p(0+)$ is the minimum of $R_p(0)$ and of the radii of the lists $Z_a(q_1),\dots,Z_a(q_{379}),1$ and $0,Z_b(q_1),\dots,Z_b(q_{379})$ over all $j$ and both assignments $\{a,b\}=\{1,2\}$.

*Proof.* Take pairs of origins with distance to zero whose radii tend to $R_p(0+)$. By compactness both converge to one $\phi$. If no $\phi+\theta_j$ is an integer, all fractions converge to common limits, and the limit is the radius for the common origin $\phi$. Otherwise exactly one zero $j$ is at the cut. Its fractions on each route converge to $0$ or to $1$. Equal limits are also limits of common origins, so the limit is at least $R_p(0)$. Different limits give the lists above. Conversely, origins just before and just after the cut, at any small distance, come arbitrarily near to these lists. $\square$

| Clock | 2 | 3 | 5 | 7 | 11 | 13 |
|---|---:|---:|---:|---:|---:|---:|
| $R_p(0+)$ | 0.11859667 | 0.11623213 | 0.11967573 | 0.11904871 | 0.11918577 | 0.11898766 |
| Zero at the cut | 507 | 348 | 622 | 503 | 482 | 537 |

In all six cases $R_p(0+)<R_p(0)$, and the minimum is reached with route 1 near its end and route 2 near its start.

## 6. Finite tolerances

With the notation of section 4 the difference of the origins is $\theta_j-\theta_i+a-b$ modulo $1$. The program keeps only the rectangles in which this number can be within $\delta$ of an integer, and excludes them as before. The upper bounds are again evaluated at one pair of origins with a distance below $\delta$.

| $\delta$ | Best clock | Interval for its radius | Upper bound for the other five clocks |
|---:|---:|---:|---:|
| $1/1024$ | 13 | [0.1181841045, 0.1182266045] | 0.1170027600 |
| $1/256$ | 7 | [0.1155974550, 0.1156399550] | 0.1155045170 |
| $1/16$ | 13 | [0.1017247340, 0.1017672340] | 0.1013626265 |
| $1/4$ | 2 | [0.0906108210, 0.0906533210] | 0.0883970585 |

## 7. The folded shutter

Replace the fraction $\{x\}$ by $\tau(x)=2\operatorname{dist}(x,\mathbb Z)$. It is continuous on the circle, and a uniform phase still gives a uniform fraction. For a common origin and $r>0.1037$ the radius exceeds $r$ if and only if some $\phi+\theta_j$ lies in $\pm(\frac{l_r}2,\frac{h_r}2)$ modulo $1$. So the smallest radius exceeds $r$ if and only if the $760$ open arcs $\pm(\frac{l_r}2,\frac{h_r}2)-\theta_j$ cover the circle. All have the length $w=\frac{h_r-l_r}2$, so this holds if and only if all cyclic gaps between their starting points are smaller than $w$. Bisection gives

| Clock | 2 | 3 | 5 | 7 | 11 | 13 |
|---|---:|---:|---:|---:|---:|---:|
| Radius | 0.120082156 | **0.121436086** | 0.120941133 | 0.121043629 | 0.121199861 | 0.120791443 |

If the two origins differ by at most $\delta$, move the first one to the second. The fractions of route 1 change by at most $2\delta$, its readings by at most $4.2\delta$, and the radius by at most $2.1\delta$. So there is no jump at zero, and clock 3 stays the best one at least for $\delta\le0.000112$.

## 8. All zeros up to a growing height

**Theorem 2.** Fix a prime $p$. Expose at all zeros with $0<\gamma\le T$, counted with multiplicity and with equal weights, and take $e_T=\arctan\frac{\log2}T$. For both shutters and all pairs of origins the radius tends to $\frac18$ as $T\to\infty$, uniformly in the origins.

*Proof.* Let $D$ be the largest difference between the share of the phases in an arc and the length of the arc, over all arcs of the circle. For every origin the phases with $\{x\}\le v$ form an arc of the length $v$, and so do the phases with $2\operatorname{dist}(x,\mathbb Z)\le v$. So the distribution function of the exposed fractions differs from $v$ by at most $D$, and its quantile function differs from the identity by at most $D$. By Lemma 3 the quantile functions of the readings differ by at most $2.1D$ and $3.6D$ from $Z_1$ and $Z_2$. So the radius differs by at most $2.85D$ from the radius for uniform $u$, which is $\frac12\max|g|$.

The value $g(\frac12)=\frac At\tan\frac{P_2-e}2$ tends to $\frac{\frac12\cdot\frac k2}k=\frac14$ as $e\to0$. The minimum $m-Z_1(1-\frac e{2P_2})$ tends to $\frac12-\frac k{1+k}=\frac{1-\sqrt2}2$, which is smaller in absolute value. So the radius for uniform $u$ tends to $\frac18$.

It remains to show $D\to0$. By Weyl's criterion it is enough that $\frac1{N(T)}\sum_{0<\gamma\le T}p^{ih\gamma}\to0$ for every integer $h\ge1$; negative $h$ follow by conjugation, and pointwise convergence of the distribution functions on the circle to the uniform one is uniform over arcs. All zeros $\rho$ have the real part $\frac12$ (theorem `riemannHypothesis` in the module `D5/S3/Zeros/GRH` of trureturing). So $p^{ih\gamma}=p^{-h/2}p^{h\rho}$. Landau's formula for the fixed number $x=p^h>1$ gives $\sum_{0<\gamma\le T}x^\rho=-\frac T{2\pi}\Lambda(x)+O_x(\log T)$, while $N(T)\sim\frac T{2\pi}\log T$. $\square$

Landau's formula: E. Landau, Über die Nullstellen der Zetafunktion, *Mathematische Annalen* 71 (1912), 548–564, https://doi.org/10.1007/BF01456808. A form with explicit dependence on $x$ is in S. M. Gonek, An explicit formula of Landau and its applications to the theory of the zeta-function, *Contemporary Mathematics* 143 (1993), 395–413.

First posted as discussion comments on the book repository.
