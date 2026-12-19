# The first quantum correction to a compactly forced radiation tensor mode

Take flat FLRW with classical perfect radiation, zero cosmological constant, and one massless conformal scalar in the fixed incoming conformal vacuum. Follow the expanding low-curvature branch where the net local \(\Box R\) trace-anomaly coefficient is zero. Introduce a dimensionless loop-counting parameter \(\epsilon\) in front of the quantum stress and its local finite counterterms. Hold the classical radiation density normalization fixed. At \(\epsilon=0\) the scale factor with the asymptotic conformal-time origin is \(a_0(t)=At\), \(A>0\). Consider the formal first-order correction \(h_1\) in the formal expansion \(h=h_0+\epsilon h_1+\cdots\), with zero retarded data on a shared positive conformal-time interval before the force. [Corrected radiation branch](https://github.com/the-omega-institute/trureturing-experiments/blob/67b742017742393aace6a7346c0afe0bcc6469d3/experiments/quantum-geometry/anomaly-radiation-tt-return/README.md) · [Parker and Simon on first-order semiclassical reduction](https://arxiv.org/abs/gr-qc/9211002)

Choose any nonzero smooth real TT \(h_0(t,x)\) supported in a fixed \([a,b]\times \overline B_R\), \(0<a<b\). Use a fixed external mixed TT stress
\[
\Pi_{\rm ext}(t,x)=\frac{(\partial_t^2+2t^{-1}\partial_t-\Delta)h_0(t,x)}
 {16\pi G_{\mathrm N}a_0(t)^2}.
\]
It gives \(h_0\) as the zero-data classical solution by wave uniqueness. The external source satisfies linear conservation by its spatial transversality, trace and zero time components. The perfect radiation has zero mixed tensor anisotropic stress. The normalization is \(g_{ij}=a^2(\delta_{ij}+h_{ij})\), with \(h''+2(a'/a)h'-\Delta h=16\pi G_{\mathrm N}a^2\Pi\) for the mixed anisotropic stress.

Write \(k=|q|\) in unitary spatial Fourier variables and \(W=\partial_t^2-\Delta\). Let \(m\) be the exact null-frequency vanishing order of \(h_0\) on the two sheets \(\omega=\pm k\), as measured by the time Fourier transform with phase \(e^{-i\omega u}\). Define \(p=m+3\), \(b_0=1/(1920\pi^2)\) and
\[
 M_\pm(q)=i^{m+2}\partial_\omega^{m+2}\widehat{W^2h_0}(\pm k,q),
 \qquad C=\frac{32\pi G_{\mathrm N}b_0}{A^2}.
\]
The compact-history stress calculation gives \(G(t,q)=t^{-p}(e^{ikt}M_+(q)+e^{-ikt}M_-(q))/2+O(t^{-p-1})\) with every polynomial spatial-frequency weight. The error bound here is pointwise with a rapidly decreasing frequency envelope. By compact wave division \(h_0=W^m f\) on the same cylinder, so \(M_\pm(q)=O(k^{m+2})\) near \(k=0\). [Compact-history stress and wave division](https://github.com/the-omega-institute/trureturing-experiments/blob/cf60affd619e4aee3dc2e179611fe3be0d62c84b/experiments/quantum-geometry/conformal-tt-null-tail/README.md) · [Conformal vacuum tensor kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/f8fef75397ba33fb835fd3751269e18b04ca9aad/experiments/quantum-geometry/conformal-vacuum-tt-return/README.md)

## The first-order field after forcing

At first order in \(\epsilon\), vary the Einstein and exterior source equations about \(a_0\), and evaluate the one-loop response itself on \((a_0,h_0)\). Every first-order term due to the change of the background in the classical equation multiplies a derivative of \(h_0\) or the external stress. These terms and the local curvature response vanish for \(t>b\). Only the delayed stress \(2b_0 a_0^{-4}G(t,q)\) remains. Thus the spatial Fourier transform of \(v_1=t h_1\) has
\[
(v_1)_x''+k^2(v_1)_x=F(t,q),\qquad F(t,q)=C\,t^{-1}G(t,q),\qquad t>b.
\]
The first-order metric is defined by solving the classical second-order equation with all its first-order sources and the zero retarded data. On every finite band of positive time these sources are smooth with rapidly decreasing spatial Fourier transforms. For the retarded logarithmic term this follows by pairing its causal finite part at \(s=0\) against the smooth compact input, with temporal derivatives falling on the input. The logarithmic multiplier, the local subtraction, and smooth time-dependent coefficients preserve rapid decrease in \(q\) on each finite time band.

There is a unique free wave \(v_{\mathrm{sc}}\) with \(v_1-v_{\mathrm{sc}}\to0\) in spatial \(L^2\) among free waves with \(L^2_q\) coefficients on the two sheets. Its coefficients follow by propagating the data from any \(t_0>b\) and extending the upper integration limit in that retarded Duhamel term to infinity. This is well defined in \(L^2_q\) since \(1/k\) times each compact-source envelope belongs to \(L^2_q\) near zero in three dimensions. The correction that remains is
\[
(v_1-v_{\mathrm{sc}})_x(t,q)=\int_t^\infty\frac{\sin(k(s-t))}{k}F(s,q)\,ds.
\]
Independence of \(t_0\) follows by the retarded equation. Uniqueness follows by evaluating the late squared norm of a free wave by radial Riemann–Lebesgue, which yields the sum of the squared norms of its two coefficients.

## Sharp tail after subtracting the free wave

In the sine product, the resonant integrals have \(\int_t^\infty s^{-p-1}\,ds=t^{-p}/p\). The nonresonant integrals have an extra factor of \(e^{\pm2iks}\). One integration by parts bounds their absolute values by \(t^{-p-1}/k\). Dividing by the Green kernel's \(k\) leaves \(M_\pm/k^2\in L^2_q\) by compact wave division. The remaining forcing error is bounded by a rapidly decreasing envelope times \(t^{-p-2}\), and the same absolute convolution uses only one \(1/k\). Consequently
\[
 \left(h_1-\frac{v_{\mathrm{sc}}}{t}\right)_x(t,q)
 =\frac{C\,t^{-p-1}}{4ikp}
     \big(-e^{ikt}M_+(q)+e^{-ikt}M_-(q)\big)+O_{L^2}(t^{-p-2}).
\]
This estimate is for the continuum spatial field and includes arbitrarily small nonzero \(k\). In particular
\[
\lim_{t\to\infty}t^{m+4}\left\|h_1-\frac{v_{\mathrm{sc}}}{t}\right\|_2
 =\frac{|C|}{4(m+3)}
       \left(\sum_\pm\|M_\pm/k\|_2^2\right)^{1/2}>0.
\]
The interference integral tends to zero by the same \(L^1\) radial Riemann–Lebesgue argument as for the stress. The derivative can be taken directly under the convergent tail integral. The time derivative of \((v_1-v_{\mathrm{sc}})_x\) is \(-\int_t^\infty \cos(k(s-t))F(s,q)\,ds\), since the boundary sine vanishes. The result is
\[
 \partial_t\left(h_1-\frac{v_{\mathrm{sc}}}{t}\right)_x
 =-\frac{C\,t^{-p-1}}{4p}
     \big(e^{ikt}M_+(q)+e^{-ikt}M_-(q)\big)+O_{L^2}(t^{-p-2}).
\]
This argument gives a first-order forced metric tail with the same null-vanishing hierarchy as the prescribed-history stress. The finite-\(\epsilon\) retarded evolution, its stability and its asymptotic dependence on \(\epsilon\) remain open on this radiation branch.

## Replay

Run the following from this directory.

    python3 ch39-radiation-first-order-scattering.py

The script evaluates the advanced oscillator tail for the leading source with two independent phase profiles. It uses the Laplace transforms of the advanced sine and cosine kernels directly and independently compares the two resonant signs, the leading coefficient and the remainder power, for \(m=0,1,2,3\).
