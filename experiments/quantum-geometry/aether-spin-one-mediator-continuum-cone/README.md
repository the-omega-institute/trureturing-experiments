# The causal cone criterion for a continuum of transverse mediators

For a finite family of curl-coupled vectors, the weighted sum of coupling squares gives the exact characteristic bound. Here the mediator masses can be unbounded and the speeds can accumulate at the metric speed. We prove the same condition using the retarded response of a local curl. [Finite family](https://github.com/the-omega-institute/trureturing-experiments/pull/1666) · [Research issue #1669](https://github.com/the-omega-institute/trureturing-experiments/issues/1669)

Let \(a=c_A^2\in(0,1]\) be the squared bare wave speed. A finite positive measure \(\mu(dm^2,dc^2)\) on \(m^2>0,\ 0<c^2<1\) replaces the discrete squared couplings \(\kappa_j^2\). Use canonical wave and mediator energies and the same curl-time derivative coupling. The bare wave inverse has only its original \(\omega^2\) and \(K^2\) terms. Set
\[
B=\int\frac{d\mu}{1-c^2},
\]
allowing \(B=+\infty\) at finite \(\mu\)-mass. The retarded kernel from a curl source to the local curl of the wave is supported in the unit future metric cone exactly when \(B\le1-a\).

## The continuum retarded kernel

For fixed real spatial momentum of magnitude \(K\), the longitudinal wave decouples. On one transverse helicity let \(A_\mu(t,K)\) be the coefficient for a unit wave impulse. For a finite \(\mu\)-sum, solve each mediator equation with zero initial data and differentiate its retarded solution. The wave then obeys
\[
\ddot A_\mu+aK^2 A_\mu+
K^2\int_0^t C_\mu(t-r,K)\dot A_\mu(r,K)\,dr=0,\quad
C_\mu(t,K)=\int\cos\bigl(t\sqrt{m^2+c^2K^2}\bigr)\,d\mu
\]
for \(t>0\), with \(A_\mu(0,K)=0\), \(\dot A_\mu(0,K)=1\). The two helicities give the same scalar equation. For real \(\mathbf k\), the full curl response multiplier is
\[
\bigl(K^2 I-\mathbf k\mathbf k^{\mathsf T}\bigr)A_\mu(t,K)
\]
for \(t\ge0\), extended by zero for \(t<0\). The transverse projector combines with the two curls to give the displayed local polynomial.

For general finite \(\mu\), choose positive atomic approximations with bounded total mass that converge weakly and are tight in the open parameter domain. At fixed \(K\) the kernels \(C_{\mu_n}\) converge uniformly on compact time intervals. Indeed the uniform error away from a compact parameter set is bounded by the small measure of that complement, and on the compact set the cosine integrands are uniformly continuous for bounded time. Integrating the Volterra equation and applying Grönwall's inequality to \((A_{\mu_n},\dot A_{\mu_n})\) gives uniform convergence on each compact time interval to the unique solution with \(C_\mu\). The scalar memory kernel is continuous and bounded by \(\mu\) of the full parameter domain, so the integrated linear Volterra equation is well posed on each such interval.

The finite-field conserved energy after the impulse is \(1/2\). It therefore gives \(c_A K|A_{\mu_n}|\le1\) and \(|\dot A_{\mu_n}|\le1\) for all \(t\ge0,\ K>0\), without a cone condition. The curl response multipliers are bounded in norm by \(K/c_A\). They converge for each real momentum to the continuum multiplier, and the same bound gives convergence as tempered distributions by dominated integration against Schwartz tests in time and spatial Fourier variables. At \(K=0\) the curl multiplier is zero. This defines the continuum response even when the weighted budget diverges.

When \(B\le1-a\), approximate the finite positive measure \(d\lambda=d\mu/(1-c^2)\) by tight positive atomic measures of total mass at most \(B\), and take \(d\mu_n=(1-c^2)d\lambda_n\). These measures have the stated convergence and every atomic approximant has exactly the finite-family energy bound for propagation in the unit cone. The distributional limit inherits this support. The construction also covers equality in the bound.

## A zero in the forward tube

Suppose the continuum curl kernel has metric-cone support. Its Fourier–Laplace transform is analytic in the forward tube \(\operatorname{Im}z>|\operatorname{Im}\mathbf k|\). This is the necessary support-to-analyticity direction for tempered distributions. Fix \(z=i\tau\) with \(\tau>0\) and take \(\mathbf k=k\hat e_3\). For real \(k\), the first transverse component \(G\) of the curl response has
\[
D(i\tau,k)G(i\tau,k)=k^2,\qquad
D(i\tau,k)=\tau^2+ak^2+\tau^2k^2
  \int\frac{d\mu}{m^2+c^2k^2+\tau^2}.
\]
This follows from the time Laplace transform of the Volterra equation. The integral is analytic in the strip \(|\operatorname{Im}k|<\tau\). On compact subsets, its denominators have real part bounded below by a positive constant since \(c^2<1\). Finite raw \(\mu\)-mass gives the required local domination. The identity theorem extends the product relation to the strip. [Forward-tube analyticity for causal tempered distributions](https://arxiv.org/html/2512.10843v2#A3)

For \(k=i\eta\) and \(\tau=v\eta\), with \(\eta>0\) and \(v>1\), the inverse is
\[
\eta^{-2}D(iv\eta,i\eta)
=v^2-a-v^2\int\frac{d\mu}{v^2-c^2+m^2/\eta^2}.
\]
At fixed \(v>1\), the right side converges as \(\eta\to\infty\) by domination by a constant times the finite raw measure. The limit tends to \(1-a-B\) as \(v\downarrow1\) by monotone convergence for the integral with the factor \(v^2\). If \(B>1-a\), choose first \(v>1\) with negative limiting value and then finite \(\eta\) with a negative value. For this \(\eta\) the expression tends to \(+\infty\) as \(v\to\infty\), since the integral with the factor \(v^2\) is bounded by \(v^2\mu_{\rm tot}/(v^2-1)\). It is continuous for \(v>1\), so at some \(v_*>1\) the inverse vanishes inside the strip at \(\tau=v_*\eta,\ k=i\eta\). The analytic product relation then has a zero left side and nonzero right side \(-\eta^2\). This contradiction proves necessity, including finite raw measure with infinite weighted budget. The proof applies to the local curl itself, since its two-point numerator has no zero at this complex momentum.

The theorem constrains this positive linear curl-derivative class. The full matter continuum and interacting gravitational model require additional dynamics.

## Replay

The rational fixtures check a continuum of atoms with a finite saturated budget, and an unbounded-mass family with finite raw coupling mass but infinite weighted budget. For the second family finite partial information gives a negative tube inverse at one point and a uniform positive bracket at a higher imaginary frequency.

```text
python3 ch39-aether-spin-one-mediator-continuum-cone.py
```
