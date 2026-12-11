# Instability of late vacuum stress reconstruction

Consider the spatially flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\), \(A>0\), and the incoming conformal vacuum of the minimally coupled massless scalar. Let \(u\) be a real smooth compact metric direction in \((a,b)\times\mathbb R^3\), where \(0<a<b\), with perturbed factor \(a_\lambda=At(1+\lambda u)\). The first variations of the vacuum stress trace \(\delta\mathcal T\) and comoving energy density \(\delta\rho\) each determine \(u\) from any open late time interval over all space. [Late trace and energy injectivity](https://github.com/the-omega-institute/trureturing-experiments/blob/af357c7056087a3f74aa5fb062b4603c4fdb3b46/experiments/quantum-geometry/radiation-spatial-trace-return/README.md)

Fix a positive observation gap \(\delta\). For each pair of nonnegative integers \(m,K\), consider the complete observations of both variations on the half-line strip \(\Omega_\delta=[b+\delta,\infty)\times\mathbb R^3\). The measurements may use all derivatives through order \(m\) in the uniform norm and in the spacetime \(L^2\) norm. They may also use their spatial \(L^2\) norms uniformly in the observation time. The inverse has no local Hölder estimate for the source in \(L^2\), even on an arbitrarily small fixed \(C^K\) or \(H^K\) source ball with support in a fixed compact subset of the pulse region. The same obstruction holds for recovery in the uniform norm. This is a property of the first-variation map.

## Uniform spherical mean bounds after the pulse

Let \(M_r\) be the normalized average of spatial translates over the sphere of radius \(r\). Write \(F\) for the first variation of the normalized Wick square. At \(t\ge b+\delta\),
\[
 F(t)=\frac{\mathfrak h}{2}\int_a^b B_{t-s}V(s)\,ds,\qquad
 B_r=\frac{M_r}{r}+\partial_r M_r,\qquad
 V=u_{ss}+2s^{-1}u_s-\Delta u .
 \tag{1}
\]
The factor is \(\mathfrak h=\hbar/(4\pi^2)\). This uses the spatial spherical mean formula with \(V=s^{-1}(\partial_s^2-\Delta)(su)\). The local contact terms vanish on the late strip. [Off-pulse spherical mean formula](https://github.com/the-omega-institute/trureturing-experiments/blob/e652d76e7ae783eb45db4a7e7ca7ca4c3b5db351/experiments/quantum-geometry/radiation-spatial-conformal-wick/README.md)

For \(r\ge\delta\), every \(r\) derivative of \(B_r\) is uniformly bounded as an operator from a sufficiently high \(C^j_x\) to any prescribed lower \(C^k_x\). The corresponding \(H^j_x\) to \(H^k_x\) bounds also hold. In fact
\[
 \partial_r^j M_r f(x)=\frac{1}{4\pi}
    \int_{S^2}(\omega\cdot\nabla)^j f(x+r\omega)\,d\omega .
\]
Translations are isometries in both norms. Apply the product rule to the factor \(r^{-1}\), whose derivatives are bounded for \(r\ge\delta\). These bounds are independent of \(t\), including arbitrarily late observation times.

Apply integration by parts in source time to the first two terms in \(V\), and commute the spatial Laplacian with \(B_r\). This rewrites (1) as
\[
 F(t)=\frac{\mathfrak h}{2}\int_a^b \mathcal K(t,s)u(s)\,ds,\qquad
 \mathcal K(t,s)=\partial_s^2 B_{t-s}
                 -2\partial_s(s^{-1}B_{t-s})-B_{t-s}\Delta.
 \tag{2}
\]
Both endpoint terms vanish for compact sources. All fixed numbers of \(t\) and \(s\) derivatives of \(\mathcal K\) obey the same spatial operator bounds because \(s\ge a>0\). Spatial derivatives commute through (2).

Choose a fixed nonzero real \(\psi\in C_c^\infty((a,b)\times\mathbb R^3)\) with the prescribed support and set \(u_n=\varepsilon n^{-K}\psi(s,x)\cos(ns)\), \(n\) a positive integer. Here \(\varepsilon>0\) is fixed and may be chosen small for any prescribed source ball. Product bounds put the directions into both \(C^K\) and \(H^K\) balls uniformly. Repeated integration by parts in \(s\) against \(e^{ins}\) in (2) gives, for every \(m,N\),
\[
 \sup_{t\ge b+\delta}\sum_{j=0}^{m}
 \bigl(\|\partial_t^j F_n(t)\|_{C_x^{m-j}}+
       \|\partial_t^j F_n(t)\|_{H_x^{m-j}}\bigr)
 \ \le C_{m,N}\varepsilon n^{-K-N}.
 \tag{3}
\]
In the estimate, each time derivative acts on the kernel and each source-time derivative distributes among the kernel and the fixed envelope. There is no loss from growing spatial support because each spatial translate has the same \(L^2\) bound.

## Stress jets and the failure of Hölder recovery

The off-pulse trace and energy expressions reduce to
\[
 \delta\mathcal T=\frac{F_{tt}-2t^{-1}F_t+2t^{-2}F-\Delta F}{2A^4t^4},
 \qquad
 \delta\rho=-\frac{3t^{-1}F_t-3t^{-2}F-\Delta F}{6A^4t^4}.
\]
These follow by substituting the physical Wick variation \(F/(At)^2\) into the late stress formulas. The background and its local renormalization terms are common after the pulse. Every fixed number of observation derivatives is controlled by (3). The coefficients in these expressions and their time derivatives are uniformly bounded by \(C t^{-4}\) on the late strip. Since \(t^{-4}\) is square integrable there, the spacetime \(H^m\) norm of the pair has the same rate as its \(C^m\) and uniform-in-time spatial \(L^2\) norms. [Off-pulse trace and energy](https://github.com/the-omega-institute/trureturing-experiments/blob/4d84d8b5de4e728574f04f97b228f5ef14745f0b/experiments/quantum-geometry/radiation-off-pulse-stress/README.md)

The source satisfies \(\|u_n\|_{L^2}=(\varepsilon n^{-K}/\sqrt{2})(\|\psi\|_{L^2}+o(1))\), by the vanishing of the Fourier transform of the smooth compact time envelope of \(\|\psi(s,\cdot)\|_{L^2_x}^2\) at frequency \(2n\). A small interval on which \(\psi\) at some fixed spatial point is bounded away from zero contains a phase maximum of \(|\cos(ns)|\) for all sufficiently large \(n\). Thus the uniform norm also has a lower bound by a positive multiple of \(\varepsilon n^{-K}\). Any fixed positive Hölder exponent \(\alpha\) for reconstruction would compare this lower bound to a multiple of \((\varepsilon n^{-K-N})^\alpha\). Choose \(N\) so \(\alpha(K+N)>K\) to get a contradiction. This applies when the two stress channels and all the specified norms are combined into a single observation. For a local statement, \(\varepsilon\) can be arbitrarily small. Taking one further power of \(n^{-1}\) gives sequences converging to zero even in the a priori \(C^K\) or \(H^K\) topology.

## Numerical replay

Run `python3 -B ch39-radiation-late-inverse-instability.py`. The fixture uses a flat-ended time bump on \([1,2]\) with temporal oscillation, and a spatial factor equal to \((1-r^2/16)^4\) on a neighborhood of the sampled spherical radii. Extend the factor by a smooth radial cutoff outside that neighborhood. At the detector \(t=3,x=0\), those radii are in \([1,2]\). The replay independently evaluates both stress expressions by direct source derivatives and by moving those derivatives to the kernel, and compares two quadrature resolutions. It displays the temporal \(L^2\) norm and nonzero late components at 2, 4, 8 and 16 cycles. The continuum norm estimates follow from (2) and (3).
