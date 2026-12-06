# Information rates of carried clocks at fixed distortion

Let $g_0,g_1$ be distinct positive qubit clock forms with common determinant $\delta$ and common trace $T$. In the supplied marked frame, encode them as the side states $\sigma_s=g_s/T$. Write $q=\operatorname{Tr}(g_0^{-1}g_1)-2$ for their relative return parameter. This parameter fixes the exact one-copy feasibility threshold, but the rates with repeated side registers depend on the common trace as well. At any fixed $q>0$, the largest directed relative entropy occurs when the two normalized clocks have scalar midpoint. There are pairs at that same $q$ for which both relative entropy and its variance approach zero. [Research issue #1131](https://github.com/the-omega-institute/trureturing-experiments/issues/1131) · [One-copy feasibility](../walsh-carried-clock/README.md)

## Entropy and variance

Use $\sigma_s=(I+r\,\boldsymbol n_s\cdot\boldsymbol{\sigma})/2$ with common Bloch radius $r=\sqrt{1-4\delta/T^2}\in(0,1)$, unit Bloch directions $\boldsymbol n_s$, and Pauli matrices $\boldsymbol{\sigma}$. Equal trace and determinant give a shared spectrum. Conversely, with the determinant fixed, equal spectra of the normalized states imply equal trace of the forms. The directions are exchanged by a half turn about their bisector, or by a half turn about any perpendicular axis if they are opposite. Its Pauli matrix along that axis is a unitary involution. Thus these states obey the symmetry assumed by the repeated-register results.

For $u=\boldsymbol n_0\cdot\boldsymbol n_1$, inversion of $\sigma_0$ and the Pauli trace identity give
$$
q=\frac{2r^2(1-u)}{1-r^2}.
$$
Writing $H=\log\sigma_0-\log\sigma_1$, the spectral decomposition gives $H=\operatorname{atanh}(r)(\boldsymbol n_0-\boldsymbol n_1)\cdot\boldsymbol{\sigma}$. Hence $\operatorname{Tr}(\sigma_0H)=r\operatorname{atanh}(r)(1-u)$ and $H^2=2(1-u)\operatorname{atanh}^2(r)I$. In terms of the return parameter this is
$$
D=q(1-r^2)\frac{\operatorname{atanh}r}{2r},\qquad
V=q(1-r^2)\left(\frac{\operatorname{atanh}r}{r}\right)^2-D^2 .
$$
The entropy formula specializes the standard Bloch-sphere expression. Logs are natural. [Rau, Appendix D](https://arxiv.org/abs/1008.3643)

## Sharp entropy maximum and zero infima

At fixed $q>0$, the bound $1-u\leq2$ gives $r\geq r_*=\sqrt{q/(q+4)}$. Equality holds exactly when the Bloch directions are opposite, or equivalently when the normalized midpoint $(\sigma_0+\sigma_1)/2$ is $I/2$. This is attainable at every $q>0$ by the two diagonal states of radius $r_*$ whose eigenvalues appear in opposite order. Scaling both by the same positive factor allows any specified common determinant. The same maximum can be realized by two same-line shears. Use the base $\operatorname{diag}(1,1-r_*^2)$ and shear parameters $\pm r_*$. Their carried forms have trace two and opposite Bloch vectors.

The function multiplying $q/2$ in $D$ has the integral representation
$$
(1-r^2)\frac{\operatorname{atanh}r}{r}
=\int_0^1 \frac{1-r^2}{1-r^2 v^2}\,dv.
$$
For every $0\le v<1$ the integrand is strictly decreasing in $r$. Thus $D$ is maximized precisely at the scalar midpoint, with $D_{\max}=2r_*\operatorname{atanh}r_*$. To approach the other endpoint, take any $r\in[r_*,1)$ and choose the angle by $u=1-q(1-r^2)/(2r^2)$, which stays in $[-1,1)$. As $r\to1$, both $D$ and $V$ tend to zero because $(1-r^2)\operatorname{atanh}^2r\to0$. Both quantities are positive for each distinct full-rank pair. In particular, zero variance would make $H$ scalar by full rank, which would give equal trace-one states.

## A fixed-distortion shear family

Fix the base form $\operatorname{diag}(1,3/4)$ and use same-line shears $z_0=-1/2+ix$, $z_1=1/2+ix$ in one marked frame. In the carried forms $(N(z_s)^{-1})^\dagger gN(z_s)^{-1}$, the common determinant is $3/4$ and the trace is $2+x^2$. The relative displacement $z_1-z_0=1$ gives $q=4/3$ for every real $x$. Thus $r^2=1-3/(2+x^2)^2$. At $x=0$ the midpoint is scalar, so $D=(\log 3)/2$ and $V=3(\log 3)^2/4$. As $|x|\to\infty$, the common radius tends to one and both information quantities tend to zero. [Return parameter for same-line shears](../null-holonomy-clock/README.md)

At $\eta=1/2$, the exact one-copy threshold is $q\geq4/3$, so every pair in this family sits at the threshold. For each fixed pair, the optimal exact success with repeated side copies approaches $\eta$ with deficit exponent $D$. In the critical approximation regime $-\log\epsilon_n=nD+\sqrt n\,\xi+o(\sqrt n)$, its limiting success is $\min(1,\eta+(2-\eta)[1-\Phi(\xi/\sqrt V)])$ for either joint or fixed-first access. These rates use the conditional IID preparation of the trace-normalized side states. The geometry fixes the carried forms, while the assumed preparation supplies their copies. If a shared fluctuation mixes different side states across all trials, the joint state can be a mixture of tensor powers instead. A measurement whose outcome probability varies with the fluctuation then produces positive covariance between different copies, so the IID rate formulas require separate justification. [Repeated exact success](../walsh-repeated-side-clock/README.md) · [Joint critical limit](../walsh-critical-side-clock/README.md) · [Fixed-first critical limit](../walsh-critical-fixed-first/README.md)

## Reproduction

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-fixed-clock-distortion/walsh_fixed_clock_distortion.py
~~~

For $x=0,1,2$ the replay checks the carried forms, their generalized eigenvalues, and the Bloch identities using Gaussian rational arithmetic. It encloses the information quantities by summing the series for $\operatorname{atanh}(r)/r$ in the rational variable $r^2$ and bounding the remaining positive tail by a geometric series. The printed intervals round outward.
