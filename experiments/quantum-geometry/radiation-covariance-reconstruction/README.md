# Finite-horizon reconstruction of an incoming radiation covariance

Take the exact spatially flat semiclassical radiation background \(a_0(\eta)=A\eta\) on \(\eta\ge\eta_0>0\), with a massless minimally coupled scalar. Use the same renormalization, gravitational couplings, classical radiation normalization and incoming metric data for two homogeneous isotropic centered Gaussian states. Both states realize the exact background. Use the radial covariance densities \((A_k,B_k,U_k)\) for the conformal field and its conformal velocity divided by \(k\), with vacuum diagonal \(A_0(k)=\mathfrak h k\). Impose the positivity and moment conditions in the pairing experiment. In particular \(A_k-A_0(k)\) and \(E(k)=k^2[A_k+B_k-2A_0(k)]\) are absolutely integrable with all nonnegative moments. Assume in addition that the corresponding Wick profile \(J\) is common on the late half-line. The equality of the incoming conformal energy also follows from the same exact background, since the radiation normalization is fixed. With common \(J,J'\), the difference of the incoming energy is \(\frac12\int\Delta E\). [Covariance conventions and first variation](https://github.com/the-omega-institute/trureturing-experiments/blob/f262ed87710b8f796a46996393eb93f362d2640a/experiments/quantum-geometry/radiation-pairing-sector-observability/README.md) · [Exact background](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

Fix \(\eta_0<i<s_*<T\), with incoming slice \(i\), earliest allowed source onset \(s_*\) and observation deadline \(T\). Sources are arbitrary signed smooth prescribed conformal energy increments vanishing up to \(s_*\), compactly supported in conformal time. The pressure is fixed by homogeneous conservation. Observe the retarded conformal metric history with common incoming data and source \(\lambda S\), for sufficiently small \(|\lambda|\) on this fixed interval. The causal implicit-function proof applies to both states. The vacuum singular term and common linear background terms have the same construction. The smooth Gaussian state integrals satisfy the same differentiability estimates, since low-frequency factors in the velocity and cross terms are bounded by the finite lag, and the ultraviolet moments control differentiation. The derivative is invertible by the same finite-interval weighted estimate with the state's energy density in the ordinary Volterra kernel. [Nonlinear constraint and causal uniqueness](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md) · [Linear constraint and source convention](https://github.com/the-omega-institute/trureturing-experiments/blob/68cc6682a36d19ec61d467cbeffccf4e5d171720/experiments/quantum-geometry/radiation-exact-background-growth/README.md)

## Two profiles sampled on different intervals

Let \(G(q)=\Delta J(q)\) denote the difference of the free conformal Wick profiles for all real time arguments \(q\). Here free means evolution of the two covariances by the conformal plane waves, including negative arguments as a transform parameter. Write \(L_k=\Delta(A_k+B_k)\) and
\[
 \Delta I_E(\ell)=\int_0^\infty \Delta E(k)\left[\frac{\ell}{2k^2}-\frac{\sin(2k\ell)}{4k^3}\right]dk,\qquad
 F(q)=\tfrac12\int_0^\infty L_k[\cos(2kq)-1]dk=-\Delta I_E'(q).
\]
Then \(G(q)=\int_0^\infty[\Delta A_k\cos(2kq)+\Delta U_k\sin(2kq)]dk-F(q)\), and \(G(q)=0\) for \(q\ge\eta_0\). Both profiles are smooth. Here and below the difference is the second state minus the first. At zero \(k\Delta U_k\) is integrable by Cauchy–Schwarz in the weights \(A_k,k^2 B_k\). At high momentum the covariance inequality gives \(|U_k|\le (E/k^2)/2+\sqrt{A_0 E}/k\) state by state, which gives the moment bounds needed there.

For any common trial potential \(Q=a''/a\) vanishing up to \(s_*\), write \(\mu_t\) for the causal measure that propagates both incident modes. It gives \(u_Q(k,t)=\int\cos(kr)d\mu_t(r)\) and \(ky_Q(k,t)=\int\sin(kr)d\mu_t(r)\), with support in \([2s_*-t,t]\). On the shared metric the exact conformal Wick difference is
\[
 \Delta J_Q(t)=\iint\left[F\left(\frac{r-r'}2\right)+G\left(\frac{r+r'}2\right)\right]d\mu_t(r)d\mu_t(r'). \tag{1}
\]
Indeed the term \(\Delta A_k(u_Q^2-k^2y_Q^2)\) gives the sum cosine, and symmetrizing \(2k\Delta U_k u_Qy_Q\) gives the sum sine. The remaining \(L_kk^2y_Q^2\) gives \(L_k[\cos k(r-r')-\cos k(r+r')]/2\). For splitting it into its two integrals, subtract one from each cosine first. Each subtracted term is bounded by a constant times \(|\Delta E(k)|\) on the fixed support at low momentum. The cross term is bounded by a constant times \(k|\Delta U_k|\). These bounds and the ultraviolet moments justify Fubini against the product signed measure. [Causal propagation measure](https://github.com/the-omega-institute/trureturing-experiments/blob/5fc33357be8af1b7f645ff49c296f53aa5ba5f51/experiments/quantum-geometry/radiation-nonlinear-observation-delay/README.md)

## Finite-time equivalence and its readout

The following conditions are equivalent:

1. For every signed probe \(S\), the nearby nonlinear metric histories agree through \(T\) for sufficiently small \(\lambda\).
2. For every such probe, the first and second source-amplitude derivatives of the metric histories agree through \(T\).
3. \(\Delta I_E=0\) on \([0,T-s_*]\), and \(G=0\) on \([2s_*-T,T]\).

For the necessity of the first window, suppose the linear responses agree. Given a smooth test potential \(V\) compactly supported in \((s_*,T)\), apply the first state's linear integrated operator \(\mathcal K_{T_{\rm sub}}+c+\mathcal B_E\) to \(V\). Here the subtraction length in \(\mathcal K_{T_{\rm sub}}\) can be fixed independently of the observation deadline. The required probe \(S\) is the derivative of \(\mathfrak h/(4\eta)\) times that output. The finite part has a smooth result on smooth functions extended by zero, and the forward operator is causal. Compute past \(T\) on a slightly larger finite interval, then multiply the resulting \(S\) by a smooth cutoff equal to one through \(T\). The first state has potential variation \(V\) by uniqueness. The difference of linearized Wick squares on this common variation is \(-2\int_{s_*}^t\Delta I_E(t-s)V(s)ds\). All other state-dependent terms in the integrated energy at first order use only the common free \(J,J'\). The coefficient of this Wick difference on the integrated matter side is \(-\mathcal H_0(t)/2\), where \(\mathcal H_0=a_0'/a_0>0\). The common linear potential thus forces the convolution to vanish. For any \(0<\ell<T-s_*\), evaluate at \(t=s_*+\ell\) and take smooth unit-mass probes \(V\) concentrating at \(s_*\) from above. Continuity gives \(\Delta I_E(\ell)=0\), including the endpoints by continuity. The same calculation shows how to read the convolution from the linear difference using the second state's known linear operator when comparing two candidate states.

This first window makes the even \(F\) zero at every half-difference argument sampled by (1) through \(T\). For the sum kernel, \(\mu_t=\delta_t+\lambda\nu_t[V]+O(\lambda^2)\) in total variation. The first-order density on \((2s_*-t,t)\) is
\[
 h_t(r)=\tfrac12\int_{s_*}^{(r+t)/2} V(s)ds.
\]
It follows by varying the sine propagator once, so the source time must satisfy \(s\le(r+t)/2\). All terms in (1) pairing \(\delta_t\) with a measure at time \(t\) evaluate \(G\) at arguments at least \(s_*\) and vanish. Along the same trial potential the order-\(\lambda^2\) Wick difference is therefore
\[
 B_G(h_t)=\iint G\left(\frac{r+r'}2\right)h_t(r)h_t(r')\,dr\,dr'. \tag{2}
\]
Every \(h\in C_c^\infty((2s_*-T,T))\) occurs as \(h_T\) by setting \(V(s)=4h'(2s-T)\) on \((s_*,T)\) and using the previous forward construction. The allowed probes can start later than \(s_*\). If exact onset is imposed, add to \(V\) a smooth flat function with support starting at \(s_*\) and send its amplitude to zero. The forward source has the same onset by causality and uniqueness, and the quadratic readout is continuous in the added amplitude.

Use the integrated residual in physical units, with geometry minus \(\kappa\) times matter. Its common linear operator applied to the second-minus-first difference of the \(\lambda^2\) metric potential coefficients is \(-\kappa\mathcal H_0 B_G/2\) when \(G\) is second-minus-first. This follows by subtracting the two equations with the same first-order potential. On a common trial metric the integrated Wick term is \(-\mathcal H J/2\) plus two history integrals, each containing a factor of \(Q\). The Wick difference starts at order two, so those history differences start at order three. A second variation of the metric determines that of \(Q\) from the known background and common first variation. Thus agreement at second order forces (2) to be zero for every reachable \(h\). Choose nonnegative unit-mass \(h\) concentrated around any \(q\in(2s_*-T,T)\). The limit in (2) is \(G(q)\). Continuity fills in its endpoints. This comparison uses exact response histories and a known reference operator.

Conversely, if both windows vanish, both summands of (1) vanish along either retarded metric through \(T\). The Wick trace difference on that metric is zero and the two states have equal incoming energy. Homogeneous conservation then forces their full stress difference to vanish. The same metric satisfies both nonlinear equations and local causal uniqueness identifies their histories. This also shows that the two source-amplitude derivatives suffice for the stated equality of the full nearby histories. [Integrated Wick energy and conservation](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md)

## Injectivity over all finite horizons and absence of a uniform deadline

For all finite horizons the lag window determines \(\Delta E\), since
\[
 \Delta I_E'''(\ell)=2\int_0^\infty\Delta E(k)\cos(2k\ell)dk.
\]
The cosine transform is injective on the stated integrable densities. Once \(\Delta E=0\), the sum windows cover the real line. The even part of \(G\) is the cosine transform of \(\Delta A_k\), and the derivative of the odd part is the cosine transform of \(2k\Delta U_k\). Both densities in those transforms are integrable. This identifies \(A_k,U_k\) almost everywhere, and \(E\) fixes \(B_k\).

There is no fixed finite deadline for the full class even at fixed energy spectrum. For any \(T\) choose a nonzero real compact Gevrey order-two \(G\) with zero integral in an interval strictly below \(\min(0,2s_*-T)\), using two bumps with equal integrals of opposite sign. Set
\[
 a_G(k)=\frac{2}{\pi}\int_{\mathbb R}G(q)\cos(2kq)dq,\qquad
 u_G(k)=\frac{2}{\pi}\int_{\mathbb R}G(q)\sin(2kq)dq.
\]
Fourier inversion gives the desired sum profile. Near zero \(a_G=O(k^2)\) and \(u_G=O(k)\). At infinity both decay at least as \(e^{-c\sqrt{k}}\). Start from the exact velocity background with \(d_k=f(k)/k^2\), \(f(0)>0\), and the positive slower-decaying envelope used in the infrared construction. Change its covariance to \((A_0+\varepsilon a_G,A_0+d_k-\varepsilon a_G,\varepsilon u_G)\). The low-frequency orders and high-frequency envelope allow one fixed nonzero \(\varepsilon\) to enforce \(|\varepsilon a_G|\le\min(A_0,d_k)/2\) and \((\varepsilon u_G)^2\le A_0d_k/8\) for all \(k>0\). The determinant exceeds its vacuum value by at least \(A_0d_k/8\). The energy spectrum is unchanged, the change from the original Hadamard state is smooth and the late Wick profile is unchanged. Both windows vanish through the selected deadline. A sufficiently later quadratic probe detects the nonzero \(G\). If the energy and cross covariances are known equal, \(G\) is even and the uniform deadline improves to \(2s_*\). An earlier uniform deadline fails by placing a zero-integral positive-time bump pair between zero and \(\min(\eta_0,2s_*-T)\), with even reflection. [Infrared positivity envelope](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## Replay

~~~sh
python3 -B ch39-radiation-covariance-reconstruction.py
~~~

The replay checks the grouped mode identity, the probe density inverse, its quadratic localization and a delayed profile inside and outside the accessible sum window. A Gaussian derivative tests the transform normalization and representative positive matrices. The compact Gevrey construction above supplies the exact long-delay state. Supply the pinned pairing, infrared, nonlinear, linear and mode-support README paths in this order if the neighboring files differ from those revisions.
