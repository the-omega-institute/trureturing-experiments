# Causal inverse and localized sources for a frozen radiation scalar symbol

The homogeneous radiation calculation gives the proper-time limiting denominator \(D(p)=p^2\operatorname{Log}(p/\mu)-C\), with \(C,\mu>0\). Consider its Lorentz-invariant frozen scalar extension, obtained by putting \(z=p^2+|\mathbf k|^2\) in
\[
 H(z)=\left[\frac z2\operatorname{Log}(z/\mu^2)-C\right]^{-1}.
\]
Here \(p\) is the Laplace variable, \(\mathbf k\in\mathbb R^3\) is spatial momentum, and the logarithm has its negative-real cut. For \(\mathbf k=0\) and \(\operatorname{Re}p>0\) this is \(1/D(p)\). The experiment concerns this specified translation-invariant scalar multiplier. The full expanding, spatially inhomogeneous Einstein–semiclassical equations require a separate analysis. [Homogeneous frozen symbol and its derivation](https://github.com/the-omega-institute/trureturing-experiments/blob/856ecb890b88af461ce5e5f093369d31f7371c59/experiments/quantum-geometry/radiation-retarded-symbol/README.md) · [Flat-space semiclassical dispersion relations](https://arxiv.org/abs/gr-qc/0209075)

## Spectral representation and causal support

Let \(m>0\) denote the positive root of \(D\), and let \(a=2/[1+\log(m^2/\mu^2)]>0\). The only pole of \(H\) in its cut plane is a simple pole at \(z=m^2\). For \(z=re^{i\theta}\) with \(0<\theta<\pi\), vanishing imaginary part of \(z\operatorname{Log}(z/\mu^2)\) would require \(\log(r/\mu^2)=-\theta\cot\theta\). The real part would then be \(-r\theta/\sin\theta<0\), which cannot give \(2C\). Conjugation gives the lower half-plane and monotonicity above \(\mu^2\) gives the positive root.

On the upper bank \(z=-s+i0\), the denominator of \(H\) is \(-C-(s/2)\log(s/\mu^2)-i\pi s/2\). Therefore the imaginary part of \(H\) on this bank is \(+\pi\sigma(s)\), with
\[
 \sigma(s)=
 \frac{s/2}{[C+(s/2)\log(s/\mu^2)]^2+(\pi s/2)^2}.
\]
Cauchy's formula on a contour around the cut and the simple pole gives
\[
 H(z)=\frac{a}{z-m^2}-\int_0^\infty\frac{\sigma(s)}{z+s}\,ds . \tag{1}
\]
The outer contour vanishes using \(H(z)=O((|z|\log|z|)^{-1})\), uniformly off the cut at large radius. The small circle vanishes because \(H\) has a finite limit at zero. The density is \(O(s)\) at zero and \(O(1/[s\log^2 s])\) at infinity, so both \(\int\sigma(s)\,ds\) and \(\int\sigma(s)s^{-1/2}\,ds\) are finite. The minus sign in (1) follows from the upper bank sign. Taking \(z\to+\infty\) after multiplying by \(z\) gives \(\int\sigma(s)\,ds=a\).

For \(s\ge0\), let \(K_s\) be the retarded fundamental solution of \(\partial_t^2-\Delta+s\), normalized by zero value and identity initial velocity for each spatial mode. Let \(K_{-m^2}\) denote its negative squared-mass counterpart. Then the retarded inverse is
\[
 {\cal R}=aK_{-m^2}-\int_0^\infty \sigma(s)K_s\,ds . \tag{2}
\]
Every kernel in (2) is supported in \(t\ge|x|\) by the Klein–Gordon domain of dependence. The integral is a distribution on compact time intervals since the stable multiplier obeys \(|\sin(t\sqrt{|\mathbf k|^2+s})/\sqrt{|\mathbf k|^2+s}|\le t\) for \(t\ge0\) and \(\sigma\in L^1\). Thus the support bound holds for the signed integral as well. For \(\operatorname{Re}p>m\), Laplace transforming each stable and negative squared-mass mode gives (1) with \(z=p^2+|\mathbf k|^2\). Exponential control by \(e^{mt}\) up to polynomial factors justifies the transform and gives the retarded inverse in this growth class. [Domain of dependence for normally hyperbolic equations](https://arxiv.org/pdf/0806.1036#page=91)

## Which compact spacetime sources stay bounded

For \(f\in C_c^\infty(\mathbb R^{1+3})\), put \(W={\cal R}*f\) and \(u=K_{-m^2}*f\), with zero response before the source. The stable term in (2) is bounded uniformly in time in \(L^2_x\) by
\[
 \left(\int_0^\infty \sigma(s)s^{-1/2}\,ds\right)
 \int_{\mathbb R}\|f(t,\cdot)\|_{L^2_x}\,dt ,
\]
using the spatial multiplier bound \(s^{-1/2}\). It is also bounded uniformly in \((t,x)\) by replacing the last integral with a fixed Fourier normalization times \(\int\|\widehat f(t,\cdot)\|_{L^1_{\mathbf k}}dt\).

For \(|\mathbf k|<m\), let \(\lambda(\mathbf k)=\sqrt{m^2-|\mathbf k|^2}\). After the source's final time, the Fourier transform of \(u\) has a growing term whose coefficient with respect to \(e^{\lambda t}\) is
\[
 A(\mathbf k)=\frac1{2\lambda(\mathbf k)}
    \int_{\mathbb R}e^{-\lambda(\mathbf k)\tau}\widehat f(\tau,\mathbf k)\,d\tau .
\]
This comes from the retarded mode \(\sinh(\lambda t)/\lambda\). For \(|\mathbf k|>m\) it is the ordinary oscillatory mode, and at equality the impulse is \(t\). If \(W\) is uniformly bounded in \(L^2_x\), then \(A\) vanishes throughout the open ball \(|\mathbf k|<m\). A nonzero value would give a sub-ball on which \(|A|\) and \(\lambda\) are bounded away from zero and the decaying coefficient is bounded, contradicting the uniform norm bound by Plancherel. The same conclusion holds if \(W\) is bounded uniformly in \((t,x)\). In that case, a smooth compactly supported Fourier test within the sub-ball, with its phase chosen using \(\overline{A}\), gives a growing pairing against a fixed Schwartz function of \(x\). The decay term tends to zero and the continuum term is bounded, which contradicts the uniform pointwise bound.

Compact support of the source strengthens cancellation of these growing coefficients to exact vanishing of the negative squared-mass response after the source. Take \(t_1\) strictly after its final time. By finite propagation the Cauchy data \(u(t_1,\cdot),\partial_tu(t_1,\cdot)\) are smooth and spatially compact. Their Fourier transforms \(P,Q\) extend to entire functions on \(\mathbb C^3\) by compact support. If \(A\) vanishes, then
\[
 Q(\mathbf k)=-\sqrt{m^2-|\mathbf k|^2}\,P(\mathbf k)
 \qquad (|\mathbf k|<m).
\]
Fix real \(k_2,k_3\) with \(k_2^2+k_3^2<m^2\), and treat \(k_1=\zeta\) as complex. Squaring gives an entire identity
\[
 Q(\zeta,k_2,k_3)^2=(m^2-k_2^2-k_3^2-\zeta^2)P(\zeta,k_2,k_3)^2
\]
by the identity theorem on the open real interval in this line. The quadratic factor has a simple zero at \(\zeta=\sqrt{m^2-k_2^2-k_3^2}\). If \(P\) were a nonzero entire function on this line, the right side would have a zero of odd order, whereas the left side is a square. Thus both are identically zero on each such line. This gives vanishing on a real open slab. Entire continuation in the transverse variables gives \(P=Q=0\) everywhere on the real momentum space. Uniqueness of the spatial Fourier transform and homogeneous wave evolution then give \(u=0\) after the final source time.

Conversely, for any \(v\in C_c^\infty(\mathbb R^{1+3})\), the source \(f=(\partial_t^2-\Delta-m^2)v\) has retarded negative squared-mass component \(u=v\). The rest of \(W\) satisfies the bounds above. If \(A=0\), the just-proved vanishing of \(u\) after the source, vanishing before the source and causal support imply \(u\in C_c^\infty\), so \(f\) has this form. Consequently each of the two uniform boundedness conditions on \(W\) is equivalent to the vanishing of the weighted moments on the open momentum ball, and to
\[
 f\in(\partial_t^2-\Delta-m^2)C_c^\infty(\mathbb R^{1+3}).
\]
The homogeneous condition alone tests only the momentum \(\mathbf k=0\). For an example it misses, take \(f(t,x)=b(t)\partial_{x_1}h(x)\) with nonzero nonnegative compact smooth \(b,h\). The zero-momentum moment vanishes, but continuity of \(\widehat h\) and \(\widehat h(0)>0\) give a nonzero coefficient at arbitrarily small nonzero \(k_1\). The result identifies the sources compatible with bounded retarded response in this frozen model independently of a stability prescription for the expanding model.

## Replay

Run `python3 -B ch39-radiation-frozen-spacetime-response.py`. The companion checks the cut sign and pole residue, compares the signed resolvent to its spectral integral at real and complex arguments, and tests compatible and incompatible compact-source moments on explicit Fourier modes. Set the optional argument to the pinned homogeneous symbol README if the neighboring file has changed.
