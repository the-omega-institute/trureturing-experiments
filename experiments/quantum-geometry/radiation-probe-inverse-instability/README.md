# Instability of the single-probe radiation covariance inverse

Use the exact continuum radiation background, fixed incoming data and finite interval of the single-probe reconstruction. Let the reference Gaussian be the positive velocity state. Its covariance has entries \(A_0(k)=\mathfrak h k\), \(A_0(k)+d_k\), and zero cross entry, where \(d_k=f(k)/k^2\), \(f(0)>0\), and \(f(k)\ge c\exp(-Ck^{1/4})\) for large \(k\). The comparison states will keep the energy density at every momentum and the entire late Wick profile. Write \(s_*\) for the exact onset and \(T\) for the deadline. Assume \(T>2s_*-\eta_0\), so the pairing window contains a nonempty open interval before \(\eta_0\). [Positive covariance envelope](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md) · [Single-probe reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/6e8fe506eaa3c74315938ffbc9af4f6bb93fd4d8/experiments/quantum-geometry/radiation-single-probe-reconstruction/README.md)

For the fixed source specified below, no local Hölder estimate with a positive exponent bounds the uniform pairing-profile error by the \(C^m\) error of both amplitude derivative histories, for any fixed nonnegative integer \(m\). The obstruction takes place arbitrarily near the reference state in all fixed polynomial spectral moment norms. The source is fixed throughout the construction.

## Positive oscillatory covariances

Choose a real nonzero compact Gevrey-order-two bump \(\chi\) supported in \((2s_*-T,\eta_0)\). For positive integers \(N\), set
\[
 G_N(q)=\frac{1}{N}\frac{d}{dq}[\chi(q)\sin(Nq)],\qquad
 \varepsilon_N=\varepsilon_0 e^{-L N^{1/4}} .
\]
The integral of \(G_N\) is zero. The \(G_N\) are uniformly bounded and \(\|G_N\|_\infty\) has a positive lower bound for large \(N\), since an interval where \(|\chi|\) is bounded below eventually contains a zero of \(\sin(Nq)\). Define the inverse radial coefficients \(a_N,u_N\) from \(G_N\) as in the finite-horizon reconstruction. With \(\widehat\chi(\xi)=\int e^{-i\xi q}\chi(q)dq\), the exact transform is
\[
 \widehat G_N(\xi)=\frac{\xi}{2N}[\widehat\chi(\xi-N)-\widehat\chi(\xi+N)] .
\]
The two radial coefficients are \(2/\pi\) times the real and negative imaginary parts at \(\xi=2k\). At zero the zero mean and bounded support give \(|a_N(k)|\le Ck^2\) and \(|u_N(k)|\le Ck\) uniformly for \(k\le1\). For \(k\ge1\) their sum in absolute value is bounded by
\[
 C\frac{k}{N}\left(e^{-c\sqrt{|2k-N|}}+e^{-c\sqrt{2k+N}}\right).
\]
In fact the Gevrey estimates \(\|\chi^{(j)}\|_{L^1}\le C R^j(j!)^2\), followed by integration by parts with \(j\) proportional to \(\sqrt{|\xi|}\), give the stated decay.

The comparison covariance has entries
\[
 (A_0+\varepsilon_N a_N,\quad A_0+d_k-\varepsilon_N a_N,\quad \varepsilon_N u_N).
\]
For \(k\ge1\) both radii \(\min(A_0,d_k)/2\) and \(\sqrt{A_0d_k/8}\) are bounded below by \(c_1 k^{-2}e^{-C_1k^{1/4}}\). For either sideband put \(z=|2k\pm N|\). Then \(k\le(N+z)/2\) and \(k^{1/4}\le2^{-1/4}(N^{1/4}+z^{1/4})\). The second term in this exponent and the polynomial factors are bounded against \(e^{-c\sqrt z}\). Thus the ratio of the unscaled coefficients to either radius is at most \(C_2(1+N)^2e^{C_3N^{1/4}}\). At low frequency the displayed uniform bounds and \(f(0)>0\) give uniform ratios. Choose \(L>C_3\) and then a common small \(\varepsilon_0>0\). The determinant exceeds its vacuum value by at least \(A_0d_k/8\) at every momentum. The fixed energy spectrum, compact support of the Wick difference \(\varepsilon_N G_N\), and smoothness of the added covariances give exact common late background and Hadamard regularity. After shifting each sideband, every fixed moment \(\int k^j\varepsilon_N(|a_N|+|u_N|)dk\) is bounded by \(C_j\varepsilon_N(1+N)^j\). The differences therefore tend to zero in each fixed moment norm.

## The derivative histories suppress the oscillations

Prescribe a compact Gevrey-order-two first potential \(V\) with exact onset \(s_*\), by applying the forward common linear integrated equation and cutting off the resulting smooth source after \(T\). Its onset is preserved by causality and the forward equation. Put \(P(v)=\int_0^v V(s_*+y)dy\) for \(v\ge0\), and extend by zero. Flatness at onset ensures Gevrey regularity across zero. Multiply by a compact Gevrey cutoff equal to one on the sampled interval \([0,T-s_*]\), and let \(K\) be the convolution of this compact function with itself. Then \(K\) is compact Gevrey-order-two and agrees with \(P*P\) on the sampled interval.

The first amplitude derivatives coincide exactly. The order-\(\lambda^2\) Wick difference in the source equation is
\[
 B_N(t)=\varepsilon_N\int G_N(q)K(t-2s_*+q)dq.
\]
For each fixed \(m\) and \(0\le j\le m\), integrate once by parts to obtain
\[
 \partial_t^j B_N(t)=-\frac{\varepsilon_N}{N}\int \chi(q)K^{(j+1)}(t-2s_*+q)\sin(Nq)dq .
\]
The products have uniform Gevrey-order-two bounds in \(q\) on the observed interval. Repeating integration by parts with order proportional to \(\sqrt N\) gives \(\|B_N\|_{C^m}\le C_m\varepsilon_N e^{-c_m\sqrt N}\), for \(c_m>0\).

The common linearized integrated operator gives the second potential coefficient difference from \(-\kappa\mathcal H_0B_N/2\) in physical units. Its finite-interval inverse is bounded on incoming-flat \(C^m\) data. To see this, divide by the common nonzero finite-part coefficient and use the causal integrable inverse of the logarithmic finite part. In the norm weighted by \(e^{-p(t-i)}\), that convolution has norm bounded by \((\gamma_{\rm E}+\log(T_{\rm sub}p))^{-1}\), also after commuting the \(m\) derivatives with the incoming zero extension. The ordinary Volterra operator is an integral in lag with weight \(e^{-p\ell}\). Differentiation at fixed lag gives bounded smooth kernel derivatives and no upper-boundary terms, because the incoming jets vanish. Its weighted norm is \(O_m(p^{-1})\); the local smooth multiplier has weighted norm bounded independently of \(p\). Thus the remaining operator is a contraction for sufficiently large \(p\) chosen once for each \(m\). On the fixed interval the weighted and unweighted norms are equivalent. The relation \(a''=Qa\) then gives the same upper bound for the second metric derivative difference in \(C^m\). [Finite-interval causal inversion](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md)

For any exponent \(\alpha>0\), the ratio of \(\|\varepsilon_NG_N\|_\infty\) to the \(\alpha\)-power of the data upper bound diverges, since \(\sqrt N\) grows faster than \(N^{1/4}\). This proves the claim for the chosen exact-onset probe. For every fixed smooth exact-onset probe the same construction already excludes local Lipschitz stability. In that case the compact kernel is smooth, and any fixed number of integrations by parts gives an arbitrarily high inverse power of \(N\); the common factor \(\varepsilon_N\) cancels from the Lipschitz ratio. These statements concern the exact amplitude derivatives through the fixed deadline.

## Replay

~~~sh
python3 -B ch39-radiation-probe-inverse-instability.py
~~~

The replay checks the transform of a modulated derivative, the positivity margins for representative shifted spectra and the separation of noise and profile scales. The proof provides the uniform estimates. Supply the pinned single-probe, covariance and causal-constraint README paths in that order if the neighboring files differ from those revisions.
