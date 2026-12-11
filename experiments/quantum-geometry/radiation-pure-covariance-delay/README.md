# Finite-horizon invisibility of pure radiation covariances

Use the exact late radiation model with a minimally coupled massless scalar on the spatially flat continuum. For any \(\eta_0<i<s_*<T<2s_*+\eta_0\), there exist two distinct centered homogeneous isotropic pure Hadamard Gaussian states. They realize the same exact radiation background for \(t\ge\eta_0\), with common classical radiation normalization and equal radial energy spectra. The finite-horizon neighboring metric histories and local Weyl restrictions agree through \(T\) under the hypotheses of the covariance reconstruction. The construction places the differing cross covariance on a shifted conformal slice. [Pure unrotated construction](https://github.com/the-omega-institute/trureturing-experiments/blob/4524362b2971de8ba6f0ac5e77aae3be58abdd20/experiments/quantum-geometry/radiation-pure-infrared-anomaly/README.md) · [Covariance reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md)

## A shifted pure pair with the same energy spectrum

Choose \(M\) with \(\max(0,T-2s_*)<M<\eta_0\). Set \(\tau=t+M\), where the auxiliary free conformal evolution uses the slice \(\tau=0\) for its Cauchy covariance. Put \(L=\eta_0+M\) and choose \(2M<L'<L\). As in the unrotated construction, for a velocity-difference numerator \(f\) write
\[
 J[f](\tau)=\int_0^\infty f(k)\frac{\sin^2(k\tau)}{k^2}dk .
\]
We need a positive envelope \(f_0\) satisfying \(J[f_0](\tau)=D_0\tau-B_0\) for \(\tau\ge L\), with \(B_0/D_0>M\). To obtain one, take \(f_h(k)=|\widehat\psi(2k)|^2\), where \(\widehat\psi(\xi)=\int e^{-i\xi x}\psi(x)dx\) and \(\psi\) is the sum of two equal-mass, smooth nonnegative narrow bumps near the ends of an interval of length \(L'\). Its cosine transform is supported in \([-L',L']\) by autocorrelation. The positive-frequency sine-square integral and the corresponding constant term give
\[
 D_h=\tfrac\pi2\left(\int\psi\right)^2,\qquad
 B_h=\tfrac\pi2\iint |x-y|\psi(x)\psi(y)dxdy .
\]
Indeed \(\int_0^\infty[1-\cos(2kr)]dk/k^2=\pi|r|\). The ratio \(B_h/D_h\) therefore tends to \(L'/2\) as the bumps narrow towards opposite ends, so it is strictly greater than \(M\) for sufficiently narrow bumps. Add a small fixed multiple of the strictly positive slow envelope from the original infrared construction, with cosine support contained in \((-L,L)\). Linearity of \(B_0,D_0\) preserves the strict inequality. The total envelope has all positive moments and satisfies \(f_0(k)\ge c e^{-Ck^{1/4}}\) for large \(k\). Also \(J[k^2 f_0](\tau)=S_0=\frac12\int f_0>0\) on the same half-line.

Choose an even Gevrey-order-two function \(H\), zero near zero, that equals \(-\gamma/(\tau-M)^2\) for positive \(\tau\ge L\), with the corresponding even reflection on the negative tail. Its cosine correction \(f_H=(2/\pi)\int_0^\infty H''(\tau)\cos(2k\tau)d\tau\) obeys \(J[f_H]=H\) by Fourier inversion with zero initial value and slope. The correction is \(O(k^2)\) at zero, since \(\int H''=0\) and the second absolute moment of \(H''\) is finite. At infinity it is bounded by \(C e^{-c\sqrt k}\) using the Gevrey estimates on derivatives of \(H''\). Fix \(\lambda>0\) sufficiently large that \(f_\mu=\lambda f_0+f_H+\mu k^2f_0>0\) for all \(k\ge0\) and \(\mu\ge0\). [Positive envelope and cosine correction](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

Take a real nonzero odd compact Gevrey-order-two \(g\) supported in \((-b,b)\), where \(0<b<2s_*-T+M\) and \(b<L\). Use its inverse sine coefficient \(z(k)=(2/\pi)\int_{\mathbb R}g(v)\sin(2kv)dv\), so \(g(\tau)=\int_0^\infty z(k)\sin(2k\tau)dk\). It is \(O(k)\) at zero and rapidly decreasing at infinity. With \(d=f_\mu/k^2\) and \(A_0=\mathfrak h k\), put
\[
 S_{\mu,\varepsilon}=\sqrt{A_0^2+d^2/4+\varepsilon^2z^2},\qquad
 (A_\pm,B_\pm,U_\pm)=(S_{\mu,\varepsilon}-d/2,\ S_{\mu,\varepsilon}+d/2,\ \pm\varepsilon z).
\]
The entries are positive on the diagonal and \(A_\pm B_\pm-U_\pm^2=A_0^2\). They give the same radial energy \(k^2(2S_{\mu,\varepsilon}-2A_0)\). The common Wick term is \(I_\varepsilon(\mu)+J[f_\mu](\tau)\), where \(I_\varepsilon(\mu)=\int(S_{\mu,\varepsilon}-d/2-A_0)dk\), and the state-dependent sign adds \(\pm\varepsilon g(\tau)\). For \(t\ge\eta_0\) the common term becomes
\[
 \lambda D_0t-\gamma/t^2 + \lambda(D_0M-B_0)+\mu S_0+I_\varepsilon(\mu).
\]
The last three terms vanish at some \(\mu\ge0\) for any fixed sufficiently small nonzero \(\varepsilon\). At \(\mu=0\), \(I_0(0)\le0\), and \(0\le I_\varepsilon(\mu)-I_0(\mu)\le|\varepsilon|\|z\|_1\) uniformly in \(\mu\), by the square-root inequality. Thus the sum starts strictly negative. It is continuous and tends to positive infinity since \(I_0(\mu)=o(\mu)\) by the unrotated construction's dominated convergence estimate. Differentiation in \(\mu\) gives the positive slope \(\int d f_0/(4S_{\mu,\varepsilon})\). The common conformal quantum energy is finite. Choosing a single metric normalization and a nonnegative classical radiation density as in the unrotated construction makes both states realize the exact field equations. Flat conformal evolution preserves their energy spectrum and shifts their free Wick difference to \(2\varepsilon g(t+M)\), supported strictly below \(2s_*-T\). This proves equality of both observed windows and all corresponding finite metric histories. The two states differ because \(g\ne0\).

## Purity, regularity and a fixed reference bound

On the shifted slice write \(a_k=A/(4\pi k^2)\), \(b_k=B/(4\pi)\), \(u_k=U/(4\pi k)\) for the three-dimensional spectral weights. Put \(c_{\rm vac}=(a_k b_k-u_k^2)^{1/2}\), the positive vacuum constant. The triangular one-particle map on real compact Cauchy tests is
\[
 (q,p)\longmapsto v\widehat q+(u_k/v+iw)\widehat p,
 \qquad v=\sqrt{a_k},\quad w=c_{\rm vac}/v.
\]
Its real covariance and imaginary form are the required ones. Since \(z=O(k)\), \(f_\mu(0)>0\), and \(A=(A_0^2+\varepsilon^2z^2)/(S+d/2)\), we have \(v\asymp k\) and \(|u_k/v|+w=O(k^{-1})\) at the origin. These weights are locally square integrable in three momentum dimensions and polynomially bounded at infinity. A vector real-orthogonal to the range splits into its fixed and anti-fixed parts under Fourier conjugate reflection. Varying \(q\) forces the fixed part to vanish by positivity of \(v\) and Fourier uniqueness for the weighted distribution. With it gone, varying \(p\) then forces the anti-fixed part to vanish by positivity of \(w\). The real range is dense, giving an irreducible Fock representation and purity as in the real diagonal case. All covariances relative to the vacuum have the same smooth spacetime propagation estimates as there. The cross term uses \(z=O(k)\) at the origin and all ultraviolet moments. Flat-wave evolution is a symplectic automorphism on compact Cauchy data by finite propagation, so the change of reference slice preserves purity and the smooth two-point difference.

For the particular unrotated pure reference of the earlier construction, observation through \(T=2s_*\) already suffices against any equal-energy competitor in the reconstruction class. At fixed energy the trace \(A+B\) is fixed at each momentum. Positivity and \(AB-U^2\ge A_0^2\) imply \(A\) is at least the smaller root of \(A(A+B-A)=A_0^2\), which the reference attains. The observation window then contains zero and implies \(\int(A-A_{\rm ref})dk=G(0)=0\). The nonnegative integrand vanishes almost everywhere. The trace then fixes \(B\), and the determinant bound forces \(U=0\). This threshold is sharp among all equal-energy competitors. For any \(T<2s_*\), choose \(0<b<\min(\eta_0,2s_*-T)\) and a nonzero real nonnegative compact Gevrey-order-two \(\psi\) supported in an interval of length less than \(b\). Then \(e(k)=\epsilon|\widehat\psi(2k)|^2\) is nonnegative and its cosine transform is supported in \((-b,b)\). A sufficiently small \(\epsilon>0\) gives \(e(k)\le d_{\rm ref}(k)/2\) for all \(k>0\): the autocorrelation spectrum is bounded at zero and its Gevrey decay at infinity is faster than the positive reference envelope divided by \(k^2\). In the reference construction the tuning parameter is strictly positive, so its numerator satisfies \(f_{\rm ref}\ge\mu k^2 f_0\) with the strictly positive slow envelope \(f_0\). This supplies the required lower bound for the same reference at every positive momentum. Change the two variances by \(+e\) and \(-e\), with zero cross covariance. Their product increases by \(e(d_{\rm ref}-e)\), so this gives an admissible Gaussian competitor with the same energy spectrum and smooth Hadamard difference. Its free Wick difference is the cosine transform of \(e\), which vanishes throughout the measured and exact late windows. The competitor is distinct and mixed, since its determinant strictly exceeds the vacuum value where \(e>0\). Thus the threshold against all equal-energy competitors is exactly \(2s_*\). Arbitrary pure pairs at deadlines \(T\ge2s_*+\eta_0\) remain open.

## Replay

~~~sh
python3 -B ch39-radiation-pure-covariance-delay.py
~~~

The replay checks the two-bump displacement ratio, the pure covariance factor, the fixed-trace minimum, the mixed competitor and the shifted observation window. Supply the pinned pure, covariance reconstruction and infrared README paths in that order if the neighboring files differ from those revisions.
