# Spatial trace-return obstruction on exact semiclassical radiation

Use the flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\), \(A>0\), with the massless minimally coupled scalar. Use the exact late semiclassical radiation state obtained by adding a centered Gaussian velocity field to the conformal vacuum. Its conformal Wick-square departure from the vacuum is
\[
 J(t)=\int_0^\infty f(k)\frac{\sin^2(kt)}{k^2}\,dk
     =Dt-\frac{\gamma}{t^2}\quad (t\ge\eta_0),\qquad
 \gamma=\frac{\mathfrak h}{360},\quad
 \mathfrak h=\frac{\hbar}{4\pi^2}>0 .
\]
The original state and the conserved classical radiation normalization solve the semiclassical equations on this half-line with the specified renormalization and zero cosmological constant. Fix \(\eta_0<a<b\). Perturb the metric by \(a_\lambda=At(1+\lambda u)\) with real \(u\in C_c^\infty((a,b)\times\mathbb R^3)\), and transport the same incoming state. If its first-order stress trace vanishes over all space at infinitely many distinct times \(T\ge b+\eta_0\), then \(u=0\). The result includes any nonempty open late time interval. Every finite set of such slices has an infinite-dimensional kernel, even if a fixed number of time derivatives of the trace is recorded at each slice. [Exact mixed Gaussian radiation solution](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## The exact delayed kernel

Write \(P=\partial_t^2-\Delta\), \(V=t^{-1}P(tu)\), and \(F\) for the first variation of the normalized Wick square \(a_\lambda^2\langle\phi^2\rangle_{\rm ren}\). The conformal state covariance difference from the vacuum has time-factor expectation \(\sin(kt)\sin(ks) f(k)/k^2\), integrated with the spherical plane-wave average \(\sin(kr)/(kr)\), where \(r=|x-y|\). The trigonometric identity for the two sines writes its stationary profile as \(-J\) and pairing profile as \(J\). Indeed \(\sin(kt)\sin(ks)=\sin^2(k(t+s)/2)-\sin^2(k(t-s)/2)\). The spatial factor averages each profile over its centered interval of length \(r\). At null-related points \(t=s+r\) the intervals become \([0,r]\) and \([s,t]\). The given smoothness and moment conditions justify interchanging these finite averages with the radial integral, since \(\sin^2(kq)=O(k^2)\) near zero at fixed times.

Define \(L=\int_0^\infty(Dq-J(q))\,dq\), which converges by the exact late tail. If \(s\ge a\) and \(r=t-s\ge\eta_0\), the null covariance is
\[
 \begin{aligned}
 C(t,x;s,y)
 &=\frac{1}{r}\left[-\int_0^r J(q)\,dq+\int_s^t J(q)\,dq\right]\\
 &=Ds+\frac{L-\gamma/s+\gamma/t}{r}-\frac{\gamma}{r^2}.
 \end{aligned}
\]
In particular the stationary integral \(\int_0^r(Dq-J(q))\,dq\) equals \(L-\gamma/r\).

The contribution to \(F\) from the smooth covariance is \(2\int G_0(X,Y)V(Y)C(X,Y)\,dY\), where \(G_0(t,x;s,y)=\delta(t-s-r)/(4\pi r)\). The \(Ds\) term gives \(2D G_0*(tV)=2Dtu\), hence zero at all late observations. The remaining spherical average has multiplier \(\operatorname{sinc}(\kappa r)=\sin(\kappa r)/(\kappa r)\) at \(\kappa=|k|\). Adding the vacuum response gives, at \(t>b+\eta_0\),
\[
 \widehat F(t,k)=\int_a^b
   \left[
     \frac{\tfrac{\mathfrak h}{2}\cos(\kappa(t-s))
                 -2\gamma\operatorname{sinc}(\kappa(t-s))}{t-s}
     +2\big(L-\gamma/s+\gamma/t\big)\operatorname{sinc}(\kappa(t-s))
   \right]\widehat V(s,k)\,ds .
 \tag{1}
\]
All contact terms vanish there. The fixed coefficient of the Cauchy kernel \(1/(t-s)\) is
\[
 c_*=\frac{\mathfrak h}{2}-2\gamma=\frac{89\mathfrak h}{180}>0 .
\]
The remaining terms extend holomorphically across the entire source time interval, because \(\cos z-1\) and \(\operatorname{sinc}z-1\) vanish at zero and the pole \(t=0\) is outside \([a,b]\). Equation (1) gives \(\widehat F(t,k)=O(1)\) for every real \(k\) as \(t\to\infty\), including \(k=0\). [Vacuum kernel and analytic jump](https://github.com/the-omega-institute/trureturing-experiments/blob/af357c7056087a3f74aa5fb062b4603c4fdb3b46/experiments/quantum-geometry/radiation-spatial-trace-return/README.md)

## Identifiability at infinitely many late times

The trace variation off the pulse is \(-\Box_{g_0}(F/(At)^2)/2\). For the vacuum term this is the off-pulse trace identity. For the state departure it follows by applying the classical minimal trace to the smooth bisolution difference on the same metric. The renormalized local geometry is constant in the amplitude at every late point. Setting \(B(t,k)=\widehat F(t,k)/t\), the assumed trace observations give
\[
  (\partial_t^2+|k|^2)B(T,k)=0
\]
at every observed \(T\), over all real \(k\). The response has compact spatial support on every finite late strip by the source and the spherical propagation law, so these identities can be differentiated in \(k\).

Induct on the order of the spatial multi-index \(\alpha\). If all lower spatial Fourier derivatives of \(\widehat V(s,k)\) at zero vanish for all \(s\), they also vanish for \(B(t,k)\) by (1). The power series in \(|k|^2\) for the trigonometric factors leaves
\[
 B_\alpha(t)=\partial_k^\alpha B(t,0)
   =\frac{c_*}{t}\int_a^b \frac{w_\alpha(s)}{t-s}\,ds
     +\frac{2}{t}\int_a^b(L-\gamma/s+\gamma/t)w_\alpha(s)\,ds,\qquad
 w_\alpha(s)=\partial_k^\alpha\widehat V(s,0).
 \tag{2}
\]
At order zero the lower-order hypothesis is vacuous. The trace condition gives \(B_\alpha''(T)=0\) on the observation set. Equation (2) is analytic near every finite accumulation point of that set. It is also analytic in \(z=1/t\) at \(z=0\), where it is \(O(z)\). Thus \(B_\alpha''\) has the same analytic extension in reciprocal time, since the time derivative is \(-z^2\partial_z\). If the observation times are unbounded their reciprocals accumulate at zero. The identity theorem in either case gives \(B_\alpha''=0\) throughout the late interval. The decay \(B_\alpha=O(t^{-1})\) then gives \(B_\alpha=0\).

Continue (2) to \(\mathbb C\setminus([a,b]\cup\{0\})\). The second integral has zero jump across the source interval. The first has upper-minus-lower jump \(-2\pi i c_* w_\alpha(q)/q\) for \(q\in(a,b)\), by the Cauchy kernel against a smooth compact density. Hence \(w_\alpha=0\), completing the induction. Spatial compact support makes \(\widehat V(s,\cdot)\) entire, and its full Taylor series at zero vanishes. Thus \(V=0\), and \(tu=0\) by free Cauchy uniqueness from zero incoming data. [Reciprocal-time reconstruction from vacuum stress snapshots](https://github.com/the-omega-institute/trureturing-experiments/blob/daec6a1ca35dbf50120d623ab9f2d68031ceaf6d/experiments/quantum-geometry/radiation-snapshot-kernel/README.md)

## Finite sets of late trace slices

For any finite set of distinct times \(T_i\ge b+\eta_0\) and any nonnegative integer \(m\), set \(M=m+2\). It suffices to kill the time derivatives of \(F\) through order \(M\) at each \(T_i\). Use the ordinary polynomial
\[
 p(s)=s\prod_i(T_i-s)^{M+2}
\]
and take \(V=pP^Nh\) for a compact smooth \(h\) in any fixed open source cylinder \((a,b)\times U\) and an integer \(N>\deg(sp)\). For fixed \(\kappa>0\), the kernels in (1) are sums of \(\cos(\kappa(t-s))/(t-s)\), \(\sin(\kappa(t-s))/[\kappa(t-s)^2]\), and \(\sin(\kappa(t-s))/[\kappa(t-s)]\) times coefficients involving at most \(s^{-1}\) and \(t^{-1}\). Through order \(M\) at \(T_i\), their denominators in \(s\) have only the factors \(s\) and \((T_i-s)^j\) with \(j\le M+2\). Therefore multiplication by \(p\) gives sines and cosines times polynomials of degree at most \(\deg p\). At \(\kappa=0\) the sinc is identically one and the same cancellation gives polynomials.

Integration by parts sends \((\partial_s^2+\kappa^2)^N\) onto these test factors. For a polynomial times \(e^{\pm i\kappa s}\), each application lowers its degree by at least one, so the tests vanish after \(N\) applications. As in the vacuum snapshot proof, the multiplier \(sp\) has vanishing iterated commutators with \(P\) above its degree. The resulting finite commutator sum produces a compact \(su\) with \(P(su)=spP^Nh\) supported in \(\operatorname{supp}h\). Division by \(s\) gives a compact metric pulse. The map from \(h\) to \(u\) is injective by free Cauchy uniqueness on compact spacetime data and positivity of \(p\) on \((a,b)\). Since \(t\) is bounded away from zero and the source is compact, the resulting finite metric \(At(1+\lambda u)\) is positive for small \(\lambda\) and returns to the background outside the source. These pulses have zero linearized trace jets through order \(m\) at the selected slices. [Compact metric commutator and source localization](https://github.com/the-omega-institute/trureturing-experiments/blob/daec6a1ca35dbf50120d623ab9f2d68031ceaf6d/experiments/quantum-geometry/radiation-snapshot-kernel/README.md)

## Consequence for compact semiclassical returns

Suppose a smooth one-parameter family of conformal metrics equals \(g_0\) before \(a\) and after \(b\), with its first nonzero coefficient at a finite Taylor order \(m\ge1\) equal to a smooth metric direction compact in \((a,b)\times\mathbb R^3\). Transport the common incoming scalar state and keep the local gravitational and renormalization constants fixed. If the semiclassical equations hold through infinitely many all-space slices after \(b+\eta_0\), with classical traceless matter there and any compensating prescribed source supported before \(b\), their trace equation at order \(m\) has zero geometric variation at those slices. The classical trace contributes zero. Every lower metric coefficient vanishes, so the quantum trace at order \(m\) is the first variation in this compact direction. The result above forces that coefficient to vanish, contradicting its definition. This rules out such a perturbative compact return. It leaves families flat in the perturbation parameter and general nonconformal solutions outside the argument.

## Replay

The standard-library companion checks the stationary and pairing primitives, the Cauchy residue, the reciprocal-time powers, and the degree bound for the finite-slice denominator cancellation. Supply the pinned exact background, vacuum response and snapshot READMEs in that order if the neighboring versions have changed.

`python3 ch39-radiation-exact-spatial-return.py background.md vacuum.md snapshots.md`
