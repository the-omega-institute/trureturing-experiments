# A uniform constant-lapse obstruction at positive mass

On periodic staggered grids of fixed spacing and positive mass at strict CFL, sufficiently small joint critical points have zero scalar for the action class below. The vacuum radius is uniform over periods when two Taylor bounds are uniform. The proof estimates the free scalar residual directly. A separate finite-box consequence identifies the critical scalar of the exact Ward normal form. [Research issue #1473](https://github.com/the-omega-institute/trureturing-experiments/issues/1473) · [Massless lapse calculation](../strict-lapse-obstruction/README.md)

## Mean improved energy and free residual

Use the counting-average inner product on the vertex grid. Let \(a_0=\tau>0\), \(a_j>0\), \(c_j=(\tau/a_j)^2\), \(M=(\tau m/2)^2>0\), and \(Y=M+\sum_j c_j<1\). Write
\[
 H=-\Delta_0+\sum_j\Delta_j-m^2
\]
for the massive scalar Hessian, where \(\Delta_\mu\) is the step-one second difference divided by \(a_\mu^2\). The point-split stress uses the same stencil as in the massless case. In its Ward divergence the mass terms cancel between the two opposite bilocal slots, so the Euler improvement is \(T'_{\mu\nu}=T_{\mu\nu}+\eta_{\mu\nu}\phi H\phi/2\). In particular
\[
 T'_{00}(n,\mathbf z)=
 \frac{\phi(n,\mathbf z)^2-\phi(n+1,\mathbf z)\phi(n-1,\mathbf z)}{2\tau^2}
 +\frac14\sum_j\Delta_j(\phi^2)(n,\mathbf z)
 -\frac12\phi(n,\mathbf z)(H\phi)(n,\mathbf z).
\]
Periodic summation removes the spatial second differences. For the forward time shift \(U\), the mean improved energy is
\[
 Q'[\phi]=\frac{\|(U^2-I)\phi\|_2^2}{4\tau^2}
          -\frac12\langle\phi,H\phi\rangle .
\]
[Point-split stress](../staggered-point-split-source/README.md) · [Off-shell Ward improvement](../offshell-staggered-ward/README.md)

At Fourier angles \(\theta_\mu\), set \(x=\sin^2(\theta_0/2)\) and \(y=M+\sum_j c_j\sin^2(\theta_j/2)\). The symbols of \(H\) and \(Q'\) satisfy
\[
 h(\theta)=\frac4{\tau^2}(x-y),\qquad
 q'(\theta)=\frac4{\tau^2}x(1-x)-\frac{h(\theta)}2
           =\frac4{\tau^2}y(1-y)+\left(\frac12-x-y\right)h(\theta).
\]
The concavity of \(y(1-y)\) on \([M,Y]\) gives the lower bound
\[
 \gamma=\frac4{\tau^2}\min\{M(1-M),Y(1-Y)\}>0.
\]
The multiplier \(\tfrac12-x-y\) has absolute value at most \(\tfrac12+Y\), since \(0\le x\le1\). Parseval and Cauchy–Schwarz therefore give, for every real scalar,
\[
 Q'[\phi]\ \ge\ \gamma\|\phi\|_2^2
            -\left(\tfrac12+Y\right)\|H\phi\|_2\|\phi\|_2 .
\]
The estimate includes the spatially and temporally constant component. On an even time period, the spatially constant temporal Nyquist mode \((-1)^n\) has \(Q'/\|\phi\|_2^2=-2(1-M)/\tau^2<0\).

## Critical points with an independent homogeneous lapse

Let \(z=(\lambda,z_\perp)\) be the metric or coframe coordinates near the vacuum. Varying \(\lambda\) changes the homogeneous \(h_{00}\) by unit amplitude. Its periodic linear displacement variation has zero mean, so this lapse is an independent direction. At fixed \(\kappa\ne0\), let \(S\) be a real \(C^4\) action even in \(\phi\), set \(F=\partial_\lambda S\), and require
\[
 D_\phi^2 S(0,0)=H,\qquad
 \tfrac12D_\phi^2 F(0,0)[\phi,\phi]=\tfrac{\kappa}{2}Q'[\phi],
 \qquad F(z,0)=0
\]
for nearby \(z\) in the last equality. Raising both \(00\) indices leaves \(T'_{00}\) unchanged, giving the indicated sign for the cubic \(\kappa\langle h,T'[\phi]\rangle/2\). The coefficients are imposed at fixed coupling. The condition \(F(z,0)=0\) gives the vanishing pure-metric contribution to this equation.

Write \(\rho=\|z\|_\infty+\|\phi\|_\infty\). For uniformity over periods, assume constants \(C_\phi,C_\lambda\) and a common radius in which
\[
 \|\nabla_\phi S-H\phi\|_2\le C_\phi\rho\|\phi\|_2,\qquad
 |F-\kappa Q'[\phi]/2|\le C_\lambda\rho\|\phi\|_2^2 .
\]
The scalar gradient uses the counting-average inner product. On each fixed grid these bounds follow by integrating the scalar Hessians along \(t\phi\), using evenness and \(F(z,0)=0\). A sufficient uniform setting is a counting-average action made from fixed finite-range local densities with derivatives through order four bounded on a common amplitude neighborhood. The coefficients of the scalar Hessians then have uniformly bounded row and column sums and are Lipschitz in the amplitude norm. The same estimate for \(D_\phi^2 F\) uses that the unit-amplitude lapse varies a bounded number of inputs per local density. The assertion about uniform periods keeps the spacings, \(m\), and \(\kappa\) fixed.

At a scalar critical point, the first remainder bound gives \(\|H\phi\|_2\le C_\phi\rho\|\phi\|_2\). Choose the radius so that
\[
 \left(\tfrac12+Y\right) C_\phi\rho\le\gamma/2,\qquad
 C_\lambda\rho\le|\kappa|\gamma/8 .
\]
Then \(Q'[\phi]\ge(\gamma/2)\|\phi\|_2^2\) and
\[
 \operatorname{sgn}(\kappa)F(z,\phi)
 \ \ge\ \frac{|\kappa|\gamma}{8}\|\phi\|_2^2 .
\]
Joint criticality imposes \(F=0\) and hence \(\phi=0\). The two Taylor bounds and \(\gamma\) determine the radius independently of the smallest nonzero eigenvalue of \(H\).

## Exact Ward normal form on a fixed box

Replace the massless scalar Hessian by \(H\) in the finite-period Ward construction. Use \(\mathscr H\) for the joint reduced free Hessian, \(P\) for its kernel projection, and \(Q=I-P\). On the joint free shell the improvement vanishes and the scalar stress is conserved. Nonnull free metric modes are pure gauges and have zero pairing with conserved stress. The strict-CFL equal-mass cubic exclusion makes the stress at every nonzero null output vanish. At zero output the input momenta pair as \(p,-p\). A constant-label scalar rotation multiplies these two Fourier coefficients by inverse phases, so \(I(u)=S_1(Pu)\) is invariant under that rotation. [Exact Ward construction](../strict-exact-action/README.md) · [Equal-mass cubic exclusion #1469](https://github.com/the-omega-institute/trureturing-experiments/issues/1469)

On this fixed box the construction uses the chart
\[
 u\longmapsto u+\kappa\mathscr H^+
             \int_0^1\nabla S_1(Pu+tQu)\,dt .
\]
The correction is quadratic. Its free-action derivative is \(S_1(u)-I(u)\) by self-adjointness, and the chart is locally invertible. Applying the same coframe gauge dressing gives the exact action \(S_0+\kappa I\) in the normal coordinates, with the additive gauge action of the finite-period construction. The chart uses an inverse of the joint Hessian on its complement. The uniform lapse estimate above applies directly to actions with the stated uniform remainders.

At nonzero coupling its critical normal coordinates satisfy \(Qu=0\) and \(dI(u)=0\), since \(\nabla I\) lies in \(\ker\mathscr H\). The independent constant \(h_{00}\) is a reduced free direction. Its equation requires \(Q'[\phi]=0\) on \(H\phi=0\), which forces \(\phi=0\) by the lower bound. Conversely at \(\phi=0\) the cubic and its first derivatives vanish. The critical set in the chart consists of zero scalar, arbitrary reduced free coframe in the chart, and arbitrary gauge coordinates there. The nonlinear Einstein matter coupling remains open.

## Replay

Use \(\tau=1\), \((a_1,a_2,a_3)=(2,4,4)\), and \(m=1\), giving \(M=1/4\), \(Y=5/8\), and \(\gamma=3/4\). The replay checks the vertex stress and its average on periods \((12,2,1,1)\). The constant-spatial scalar \(\cos(\pi n/3)\) and the scalar \(\cos(\pi n/2)(-1)^{z_1}\) are on shell, with mean improved energies \(3/8\) and \(1/2\). The temporal Nyquist mode has mean improved energy \(-3/2\).

For spatial zero, take temporal period \(6j\pm1\) and mode number \(j\) for each integer \(j\ge1\). Both sequences have rational phases \(\theta_0/(2\pi)=j/(6j\pm1)\), on opposite sides of \(1/6\). Here
\[
 h=1-2\cos\theta_0,\qquad q'=\frac34-\frac{h^2}{4},\qquad
 0<|h|\le\frac{2\pi}{3(6j\pm1)} .
\]
The residuals approach zero while the energy multiplier approaches \(3/4\). The replay bounds the nonzero residuals and checks the coercive estimate on sample periods using rational alternating-series enclosures for \(\pi\) and cosine.

~~~sh
python3 experiments/quantum-geometry/massive-lapse/ch39-massive-lapse.py
~~~
