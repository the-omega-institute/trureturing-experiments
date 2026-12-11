# Equal asymptotic total energy after finite pulses on exact radiation

Use spatially flat radiation \(g_0=(At)^2(-dt^2+dx^2)\) in three spatial dimensions, with conformal time \(t>0\), and the real massless minimally coupled scalar. Use the mixed Gaussian state that supports this exact semiclassical background for \(t\ge\eta_0>0\). It adds a centered smooth Gaussian velocity covariance to the incoming conformal vacuum, with radial spectrum \(f(q)\,dq\), \(f\ge0\), bounded near zero and with every nonnegative moment finite. Its conformal Wick departure at coincidence is \(J(t)=Dt-\gamma/t^2\) for \(t\ge\eta_0\), with \(\gamma=\hbar/(1440\pi^2)>0\) and \(D\ge0\). Fix any open pulse cylinder \((a,b)\times U\) with \(\eta_0<a<b\) and \(U\subset\mathbb R^3\) nonempty. Use the same incoming state and stress prescription under smooth compact changes \(g=\mathcal A(t,x)^2(-dt^2+dx^2)\), \(\mathcal A=At(1+u)\), supported in this cylinder. There exist arbitrarily small nonzero such \(u\) for which
\[
 \lim_{t\to\infty}\int_{\mathbb R^3}(At)^4\Delta\rho(t,x)\,dx=0 ,
\]
where \(\Delta\rho\) is the difference from the unperturbed state's comoving energy density. Along any two independent smooth compact directions, one of which is nonzero and nonnegative, the zero set is locally a smooth curve. [Exact Gaussian radiation background](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## Work on the Gaussian velocity field

Define \(Q=(\partial_t^2-\Delta)\mathcal A/\mathcal A\) and \(\chi=\mathcal A\phi\), so \((\partial_t^2-\Delta-Q)\chi=0\). In complex velocity modes the smooth state covariance has incoming solutions \(\psi_k^0(t,x)=\sin(qt)e^{ik\cdot x}/q\), where \(q=|k|\) and the angular average of \(k/q\) is uniform. After the pulse, let \(\psi_k\) be the propagated mode and \(J_Q(t,x)=\int|\psi_k(t,x)|^2\,d\nu(k)\), with \(d\nu=f(q)\,dq\,d\Omega/(4\pi)\). Since the potential is real and the measure is radial, this also gives the real Gaussian covariance at coincidence. The difference between the free flat energy density of \(\psi_k\) and that of \(\psi_k^0\) is compactly supported on each finite-time slice. Its time derivative, after integration over space, is \(\int Q\operatorname{Re}(\overline{\psi_k}\partial_t\psi_k)\,dx\) by the wave equation and the vanishing boundary flux of the difference. The integrated Gaussian free energy difference for \(t>b\) is therefore the finite work
\[
 W(Q)=\frac12\int_{\mathbb R\times\mathbb R^3}Q(t,x)\partial_t J_Q(t,x)\,dt\,dx .
\]
The free reference mode has uniformly bounded low-frequency data on the compact interaction time band. At high frequencies its time-space derivatives grow at most polynomially in \(q\). Applying finite-time inhomogeneous wave estimates to \(\psi_k-\psi_k^0\) gives the same polynomial bounds in each fixed derivative norm. The moments of \(f\) justify the mode integration and the time derivative.

For \(t>b\), write \(Z(t)=\int(J_Q(t,x)-J(t))\,dx\), with each \(J\) on the same late slice. The difference of physical energies after the common scale factor is removed is \(W(Q)-Z'(t)/(2t)+Z(t)/(2t^2)\). To control the last two terms, let \(d_{1,k},d_{2,k}\) be the free Cauchy data of \(\psi_k-\psi_k^0\) at \(b\). They are smooth with common bounded spatial support, and their Fourier transforms at \(p\) obey \(C_N(1+q)^{M_N}(1+|p|)^{-N}\) for each \(N\). The free propagator multiplies the position and velocity data by \(\cos(|p|(t-b))\) and \(\sin(|p|(t-b))/|p|\), respectively. The latter multiplier is bounded by \(1/|p|\) and \(\int_{|p|\le1}|p|^{-2}dp<\infty\). Thus the disturbance and its time derivative have uniform \(L^2\) bounds polynomial in \(q\). Their pure quadratic contributions to \(Z,Z'\) are uniformly bounded after integration against \(f\).

The cross term with \(\psi_k^0\) reads the spatial transform of the disturbance at \(p=k\). This follows by direct integration since the disturbance has compact spatial support on each fixed slice. The free position wave and the disturbance's Fourier position value there each cost at most a polynomial in \(q\) times \(1+\min(t,q^{-1})\). Time derivatives each cost at most a polynomial in \(q\), uniformly in late \(t\). The cross contributions after division by \(t^2\) and \(t\) therefore tend to zero by dominated convergence and the moment bounds. The measure \(d\nu\) has no atom at \(q=0\). It follows that the integrated Gaussian comoving energy tends to \(W(Q)\). All local geometric terms common to the two late metrics cancel.

The transported vacuum part independently tends to its outgoing free particle energy \(H_{\mathrm{out}}(Q)=\hbar\int |p|\,|\beta_Q(p,k)|^2\,dp\,dk\). Thus the full difference has limit
\[
 \mathcal E(u)=H_{\mathrm{out}}(Q)+W(Q).
\]
The Gaussian work here can balance the positive vacuum contribution. [Outgoing vacuum energy and mode estimates](https://github.com/the-omega-institute/trureturing-experiments/blob/8e1b0a8f42f1ef0945b8626c28ceb7b36f7b6f3a/experiments/quantum-geometry/radiation-vacuum-nonlinear-return/README.md)

## The level set through the unperturbed geometry

Restrict to any finite-dimensional smooth parameter family of pulses with fixed compact support and sufficiently small amplitude. The compact time energy estimates remain uniform for all parameters in a small closed neighborhood. Each parameter derivative of a propagated mode solves an inhomogeneous equation with sources made from derivatives of \(Q\) times lower parameter derivatives of the mode. The same fixed finite-time estimates give polynomial bounds in \(q\) for each fixed parameter order and hence smoothness of \(W\). For \(\beta_Q\), differentiate the finite-order transport expansion in the vacuum mode estimate. Derivatives of the remainder solve the same wave equation with compact residual and sums of derivatives of \(Q\) times lower parameter derivatives of that remainder. Taking the transport expansion to an arbitrarily high order at each fixed parameter order gives the same rapid outgoing plus incoming frequency decay, uniformly for the differentiated kernel. Near zero the unnormalized modes and their parameter derivatives are bounded by the finite-time estimates. Thus the low-frequency bound remains \(C(|p||k|)^{-1/2}\), which is compatible with the weight \(|p|\) and three-dimensional radial volume. Dominated convergence in \(L^2(|p|\,dp\,dk)\) proves smooth dependence there, so \(H_{\mathrm{out}}\) is smooth and has zero derivative at the unperturbed metric, where \(\beta_0=0\).

The linearization of \(Q\) at \(u=0\) in direction \(v\) is
\[
 V=\partial_t^2v+\frac{2}{t}\partial_t v-\Delta v .
\]
Since \(Q=0\) at the background and \(J'(t)=D+2\gamma/t^3\), the derivative of the limit is
\[
 D\mathcal E(0)[v]=\tfrac12\int VJ'\,dt\,dx
    =\int v(t,x)\left(\frac D{t^2}+\frac{20\gamma}{t^5}\right)\,dt\,dx .
\]
The last equality uses two time integrations by parts, one for \(v_{tt}\) twice and one for \(2v_t/t\) once, and the spatial integral of the Laplacian vanishes. The weight is strictly positive on \((a,b)\).

Choose \(v_1,v_2\) smooth and compact in the given cylinder, linearly independent, and \(v_1\) nonnegative and nonzero. For \(u=\lambda v_1+\mu v_2\), the derivative \(\partial_\lambda\mathcal E(0,0)\) is strictly positive. The implicit function theorem gives a smooth graph \(\lambda=\ell(\mu)\), \(\ell(0)=0\), on which this asymptotic total energy difference is exactly zero. For small nonzero \(\mu\) the pulse is nonzero by linear independence and the metric is positive by uniform smallness. For example, the second direction may be formed from the difference of two disjoint nonnegative pulses rescaled to the same weighted integral. Then \(\ell'(0)=0\), and the compensating first-direction coefficient is \(O(\mu^2)\). The result concerns a late energy limit. Sampled stress functions at finite times and the full semiclassical equations impose additional conditions. [Injectivity of the linearized all-space stress at infinitely many distinct slices](https://github.com/the-omega-institute/trureturing-experiments/blob/4c55d9a99e41f02c3e9bd20725accf7288b2793b/experiments/quantum-geometry/radiation-exact-spatial-energy/README.md)

## Replay

The companion checks the weighted time integration by parts on rational compact polynomial fixtures. It uses two time-separated fixtures to exhibit a positive transverse derivative and an independent first-order tangent direction with zero weighted integral. The written argument uses smooth compact bumps with the same signs and supports. Exact zeros of the nonlinear energy limit follow from the implicit function theorem.

Supply the pinned exact background and vacuum-return READMEs in that order.

```sh
python3 ch39-radiation-exact-asymptotic-energy-kernel.py background.md vacuum-return.md
```
