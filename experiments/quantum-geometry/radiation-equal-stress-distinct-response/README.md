# Identical late radiation stress with different retarded responses

Use the spatially flat continuum model \(a_0(\eta)=A\eta\) with vanishing renormalized cosmological constant, conserved classical radiation and a massless minimally coupled scalar. Fix the point-splitting and curvature couplings. Use the conformal vacuum plus a classical Gaussian velocity covariance with radial spectrum \(f(k)\,dk\). From the exact radiation construction, choose the multiplier of the positive envelope \(f_0\) large enough that \(f\ge f_0>0\). The envelope has a lower bound \(c\exp(-C k^{1/4})\) at large \(k\). Let \(\mathfrak h=\hbar/(4\pi^2)\), \(\gamma=\mathfrak h/360\). For \(\eta\ge\eta_0>0\), the conformal Wick square of the added covariance is \(J[f](\eta)=D\eta-\gamma/\eta^2\), and its conformal wave energy is \(\tfrac12\int f\). The scale normalization and the conserved classical radiation constant are fixed by the energy equation. [Exact infrared radiation state](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## Spectra with the same late Wick square and local moments

Take a nonnegative nonzero real Gevrey order-two function \(H\) supported in \((a,b)\subset(0,\eta_0)\). Extend it oddly to the real line and put \(G=H'\) for this extension. The function \(G\) is even, vanishes near zero and has compact support with \(\int_0^\infty G=0\). Define the real signed perturbation by the same cosine inversion as in the infrared construction,
\[
 g(k)=\frac2\pi\int_0^\infty G''(s)\cos(2ks)\,ds,\qquad k\ge0.
\]
It has a smooth even extension and decays as \(O(e^{-c'\sqrt{k}})\), by integration by parts with Gevrey derivative bounds. The bound on \(f_0\) and positivity on compact intervals then give \(\sup_{k\ge0}|g(k)|/f_0(k)<\infty\). Thus \(f_\lambda=f+\lambda g\) stays positive for all sufficiently small real \(\lambda\). The moments remain finite, and both covariances define quasifree Hadamard states.

Indeed \(J[g]''=G''\) by cosine inversion. Since \(J[g](0)=J[g]'(0)=G(0)=G'(0)=0\), one has \(J[g]=G\) on the positive line. Differentiating the cosine transform gives, for every integer \(m\ge0\),
\[
 2(-1)^m4^m\int_0^\infty k^{2m}g(k)\,dk=G^{(2m+2)}(0)=0 .
\]
In particular the change of the conformal wave energy is zero. The value \(g(0)\) vanishes by integration of \(G''\), so the two spectra have the same value at zero. The stress difference is fixed by the vanishing change of wave energy and the Wick-square variation \(G=0\) on \(\eta\ge\eta_0\). Thus the geometry, stress tensor, conserved radiation constant and all even radial moments agree. The spectra differ since the inverse transform gives the nonzero function \(G\).

## Exact difference of the causal kernels

Start at \(\eta_i\ge\eta_0\), keep each state's own incoming covariance fixed as its perturbed metric evolves, and impose zero incoming metric variation. The integrated retarded constraint for \(V=u''+2u'/\eta\) has the form
\[
 (\mathcal K_T+c+\mathcal B_\lambda)V=R_S,\qquad
 R_S(\eta)=\frac{4\eta}{\mathfrak h}\int_{\eta_i}^\eta S(s)\,ds ,
\]
where \(u=\delta a/a_0\), \(\mathcal K_T\) is the vacuum finite part, \(c\) is its local coefficient and \(S\) is the prescribed conformal-energy variation. The spectrum enters the ordinary Volterra kernel through \(-4I_f(\eta-s)/\mathfrak h\), where \(I_f(t)=\int_0^t J[f](x)\,dx\), and through a universal geometric term fixed by \(\gamma\). Hence
\[
 \mathcal B_\lambda-\mathcal B_0=-\frac{4\lambda}{\mathfrak h}\,(H*\cdot).
 \tag{1}
\]
The positive-time kernel on the right is supported in \((a,b)\). Every derivative of the kernel difference at the diagonal vanishes. Equality of the late stress and of every even spectral moment is therefore compatible with a nonzero causal response difference. [Integrated energy kernel on the exact background](https://github.com/the-omega-institute/trureturing-experiments/blob/c89032848851efab7fe7944eef9e239d5623f699/experiments/quantum-geometry/radiation-exact-background-growth/README.md)

Choose \(\eta_i\) sufficiently large that the ordinary kernels for both states are nonnegative, using the explicit sufficient condition in the exact-background growth calculation and a common upper bound for \(\|f_\lambda\|_\infty\). Take a nonzero compact smooth source \(S\le0\) after \(\eta_i\), and fix a positive sufficiently small \(\lambda\). Let \(V_0,V_\lambda\) be the corresponding causal solutions. With \(J_T\) the positive causal inverse of \(-\mathcal K_T\), their difference \(W=V_0-V_\lambda\) satisfies
\[
 W=J_T*\left[(c+\mathcal B_0)W+\frac{4\lambda}{\mathfrak h}H*V_\lambda\right].
\]
The subtraction length \(T\) may be taken sufficiently large so that \(c\ge0\) for both. The positive Neumann series on each finite interval gives \(W\ge0\). Put \(s_*=\inf\operatorname{supp}S\) and \(a_*=\inf\operatorname{supp}(H|_{(0,\infty)})\). The integrated source has strictly negative values at every time after \(s_*\), so \(V_\lambda>0\) there by the positive inverse. The convolution \(H*V_\lambda\) vanishes through \(s_*+a_*\) and is strictly positive at every later time. Thus \(W\) has the same exact onset.

The difference is of the same sharp growing order as the original solution. For a lower bound choose a nonzero nonnegative compact smooth function \(F\) dominated by \((4\lambda/\mathfrak h)(H*V_\lambda)\), supported after \(V_\lambda\) makes this forcing positive. The causal response to \(F\) in the positive inverse equation is bounded by \(W\). For that response the same exponential barriers apply. In the signed finite-part equation its forcing is \(-F\le0\). The upper comparison has a strictly negative operator value at sufficiently late times, and the lower comparison has a strictly positive one, exactly as for the original negative conformal-energy source. The compact forcing vanishes beyond its support, so the first-contact proof applies with these signs. Thus \(W\) has a positive lower bound of order \(\eta^{1/2}e^{k_*\eta^2/2}\), where \(k_*\) is the common growth root. Since \(W\le V_0\), it has a matching upper bound. The relative metric responses differ by order \(\eta^{-3/2}e^{k_*\eta^2/2}\) after applying the positive integral solving \((\eta^2 u')'=\eta^2V\).

## Replay

The companion recovers a compact lag profile from an independently integrated velocity spectrum, checks the tested moment identities and compares two positive causal equations whose kernels differ in a prescribed lag interval. The analytic argument supplies all even moment equalities and controls the exact radiation operator.

~~~sh
python3 -B ch39-radiation-equal-stress-distinct-response.py
~~~
