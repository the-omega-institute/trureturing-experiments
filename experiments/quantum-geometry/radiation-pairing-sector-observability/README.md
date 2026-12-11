# Pairing covariances with identical linear radiation responses

Use the spatially flat continuum and the exact late radiation background \(a=A\eta\), with a massless minimally coupled scalar and fixed local stress renormalization. Restrict attention to homogeneous isotropic centered Gaussian states. Write \(\mathfrak h=\hbar/(4\pi^2)\), \(A_0(k)=\mathfrak h k\), and let \(A_k,B_k,U_k\) be the radial variances and real symmetric cross covariance of the conformal field and its conformal velocity divided by \(k\), specified at conformal time zero. The conformal mode equation on the radiation background is the flat wave equation. Assume \(A_k,B_k>0\), \(A_kB_k-U_k^2\ge A_0(k)^2\), with regularity giving a smooth difference from the vacuum. For the integrals below it suffices to assume \(A_k-A_0(k)\) and the energy spectrum \(E(k)=k^2[A_k+B_k-2A_0(k)]\) are absolutely integrable with every nonnegative moment. Then \(E(k)\ge0\), the excitation energy is \(\tfrac12\int E\), and \(kU_k\) is locally integrable at zero by \(|U_k|\le\sqrt{A_kB_k}\). At large \(k\), all moments of \(|U_k|\) are also finite by the covariance inequality and the assumed moments of the energy spectrum. These hypotheses allow the infrared variance of the velocity divided by \(k\) to be nonintegrable.

## The linear constraint uses the energy spectrum

Let \(J(t)\) be the vacuum-subtracted conformal Wick square of the incoming covariance evolved on the background, and write \(I_J(t)=\int_0^t J\). Also put
\[
 I_E(l)=\int_0^\infty E(k)\left[\frac{l}{2k^2}-\frac{\sin(2kl)}{4k^3}\right]dk .
\]
At zero the bracket has a finite limit \(l^3/3\). Thus the same positive function of lag as in the velocity-spectrum calculation is obtained with \(E\) as its density.

For a varied conformal potential \(V=\delta(a''/a)\), the first variation of the smooth state contribution to the Wick square is
\[
 \delta J(t)=2\int_i^t V(s)\,[I_J(t)-I_J(s)-I_E(t-s)]\,ds .
 \tag{1}
\]
To verify it, let \(L_k=A_k+B_k-2A_0\) and \(M_k=A_k-B_k\). The vacuum-subtracted two-time covariance is
\[
 \tfrac12L_k\cos(k(t-s))+\tfrac12M_k\cos(k(t+s))+U_k\sin(k(t+s)).
\]
Multiplying by the retarded propagator \(\sin(k(t-s))/k\) gives the sum
\[
 \frac{L_k}{4k}\sin(2k(t-s))+
 \frac{M_k}{4k}[\sin(2kt)-\sin(2ks)]+
 \frac{U_k}{2k}[\cos(2ks)-\cos(2kt)] .
\]
This is precisely the difference of the three primitives in (1) at each \(k\). The Duhamel derivative of the covariance includes two equal terms. The low-frequency terms are integrated only after this combination, using the finite conformal covariance integrals. The linearized Wick energy then follows by varying the same integrated energy formula as for the velocity state.

If \(J(t)=Dt-\gamma/t^2\) on \(t\ge\eta_0\), with \(\gamma=\mathfrak h/360\), the integrated causal equation therefore depends on the full energy spectrum through \(I_E\) in place of the velocity primitive. The other terms in the calculation depend only on the background profile and the fixed common couplings. Hence two such states with equal \(J\) on the late half-line and equal \(E(k)\) give identical linear responses for every common smooth source with incoming data from this half-line. [Integrated retarded constraint for the velocity state](https://github.com/the-omega-institute/trureturing-experiments/blob/68cc6682a36d19ec61d467cbeffccf4e5d171720/experiments/quantum-geometry/radiation-exact-background-growth/README.md)

## A change of pairing with fixed energy

Choose the positive velocity spectrum \(f\) of the exact radiation construction with a lower envelope \(f_0\ge c e^{-C k^{1/4}}\) at large \(k\), and \(f\ge f_0>0\). The original covariance is \((A_0,A_0+d_k,0)\), where \(d_k=f(k)/k^2\). Choose a nonzero real even Gevrey order-two function \(G\), supported in \([-b,b]\) for \(0<b<\eta_0\) and vanishing near zero, with integral zero. Define \(g(k)=(4/\pi)\int_0^\infty G(t)\cos(2kt)\,dt\), so \(G(t)=\int_0^\infty g(k)\cos(2kt)\,dk\). The integral constraint gives \(g(k)=O(k^2)\) at zero. Its Gevrey decay controls the ratio to the lower envelope at infinity. For all sufficiently small real \(\varepsilon\), \(|e_k|\le\min(A_0,d_k)/2\), where \(e_k=\varepsilon g(k)\). Change the covariance to \((A_0+e_k,A_0+d_k-e_k,0)\). Both entries are positive and their product exceeds \(A_0^2\) by \(A_0 d_k+e_k d_k-e_k^2\ge A_0 d_k/4\). This is an admissible covariance and its smooth difference from the original state preserves the Hadamard singularity. The energy spectrum stays equal to \(f\), and the unperturbed Wick-square difference is \(\varepsilon G(t)\). Therefore the late exact state equations and all linear retarded responses agree. [Positive infrared envelope and exact background](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## A delayed distinction in the nonlinear equation

Let \(s_*\ge\eta_0\) be the actual onset of a common external source. For any shared metric history with \(Q=a''/a=0\) up to \(s_*\), the two incident solutions \(u_Q,y_Q\) with unperturbed forms \(\cos(kt)\), \(\sin(kt)/k\) are propagated by the same signed measure \(\mu_t\):
\[
 u_Q(k,t)=\int\cos(kr)\,d\mu_t(r),\qquad
 y_Q(k,t)=\int\frac{\sin(kr)}k\,d\mu_t(r),\qquad
 \operatorname{supp}\mu_t\subset[2s_*-t,t].
\]
Indeed the even convolution kernel of each Dyson step multiplies both transforms by the same sine propagator. The propagated Wick-square difference for the pairing change is
\[
 \varepsilon\int_0^\infty g(k)[u_Q(k,t)^2-k^2 y_Q(k,t)^2]\,dk
   =\varepsilon\iint G((r+r')/2)\,d\mu_t(r)d\mu_t(r') .
 \tag{2}
\]
The two cosines minus the two sines retain the sum of the arguments. Since \(G\) vanishes for positive times above \(b\), (2) is zero through \(t=2s_*-b\). The state difference then contributes zero stress there by the trace identity and conservation with the common incoming energy. The nearby nonlinear metric histories for the same sufficiently small smooth source coincide there by uniqueness. [Mode support for a common metric](https://github.com/the-omega-institute/trureturing-experiments/blob/9e79234309bc0d03347f0015fbf11fbcf33a8173/experiments/quantum-geometry/radiation-nonlinear-observation-delay/README.md) · [Nonlinear finite-interval solution](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md)

The delay is attained for suitable \(G\). Take \(G\) positive immediately below its right endpoint \(b\), and a negative bump strictly earlier to make its integral zero, with even reflection at negative times. Take a nonzero smooth nonpositive source after a sufficiently late starting time. Its common linear response \(V\) is positive at every time after \(s_*\). For any fixed \(t\) just above \(2s_*-b\), within the positive part of \(G\) as reached by \(2s_*-t\), all accessible averages of the measure have \(G\ge0\). The unperturbed measure is \(\delta_t\), and its pairing with any measure in this support interval has average at least \(s_*>b\), so all such cross terms in (2) vanish. Along either small-amplitude metric family, \(Q_\lambda/\lambda\to V\) in the uniform norm. The total variation series gives \((\mu_t-\delta_t)/\lambda\to\mu_t^{(1)}[V]\). Its density at \(r\in(2s_*-t,t)\) is \(\tfrac12\int_{s_*}^{(t+r)/2}V(s)\,ds>0\). Thus the order-\(\lambda^2\) coefficient in (2) is strictly positive for \(\varepsilon>0\). If the two full metric histories agreed through this fixed \(t\), the common field equations would force the trace difference to vanish there. The homogeneous wave equation for the difference of physical Wick squares, with zero incoming data, would make (2) zero throughout this history. This contradicts its positive quadratic coefficient for sufficiently small nonzero \(\lambda\). The distinction is in the history observed by the fixed time. All first derivatives of the metric with respect to the source amplitude agree.

## Replay

The replay checks the primitive decomposition, the covariance positivity margin and the first two orders in the signed-measure formula. Its finite calculations complement the causal and regularity arguments in the proof. If the neighboring experiment files have changed, pass the four pinned README files linked above as positional arguments in this order: linear response, infrared construction, observation delay, nonlinear constraint.

~~~sh
python3 -B ch39-radiation-pairing-sector-observability.py
~~~
