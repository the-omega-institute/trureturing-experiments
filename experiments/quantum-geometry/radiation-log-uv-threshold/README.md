# The logarithmic ultraviolet threshold for exact radiation states

Fix \(\eta_0>0\) in the spatially flat continuum radiation model with \(a(t)=At\), a massless minimally coupled scalar and the fixed stress prescription of the infrared construction. Use the radial covariance densities \(A_k,B_k,U_k\) of the conformal field and its velocity divided by \(k\), with \(A_0(k)=\mathfrak h k\) and \(\mathfrak h=\hbar/(4\pi^2)\). Write \(E(k)=k^2(A_k+B_k-2A_0(k))\) and put \(\Phi_p(k)=k/\log^p(e+k)\). Suppose that for some \(c>0\) the three densities \(A_k-A_0(k),E(k),kU_k\) are in \(L^1(e^{c\Phi_p(k)}\,dk)\). Exact late radiation in this class is impossible for \(p\le1\). One exact late radiation solution with a pure homogeneous isotropic Hadamard state and suitable constants satisfies the moment condition for every \(p>1\) and every \(c>0\). The constructive direction uses \(U_k=0\) and a continuous infrared spectrum without a zero-mode atom. [Mixed infrared construction](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md) · [Pure infrared construction](https://github.com/the-omega-institute/trureturing-experiments/blob/4524362b2971de8ba6f0ac5e77aae3be58abdd20/experiments/quantum-geometry/radiation-pure-infrared-anomaly/README.md)

## The obstruction for \(p\le1\)

In conformal units the vacuum-subtracted Wick profile is
\[
J(t)=\int_0^\infty\left[(A_k-A_0(k))\cos(2kt)
+\frac{E(k)}{2k^2}(1-\cos(2kt))+U_k\sin(2kt)\right]\,dk.
\]
At low frequency the subtracted cosine and the sine are bounded by constants times \(k^2\) and \(k\) on compact time intervals. The same bounds, or the explicit extra powers of \(k\) from differentiation, justify taking two derivatives. Write \(P=J''\). It is the Fourier transform, in the inverse-transform convention \(e^{it\xi}\), of a full-line \(L^1\) density built from
\[
[2E(k)-4k^2(A_k-A_0(k))]\cos(2kt)-4k^2U_k\sin(2kt).
\]
That density still has a weighted \(L^1\) moment of the stated type with a smaller coefficient \(c\), since finite powers of \(k\) can be absorbed into the weight and \(\xi=2k\). In particular \(P\) is bounded and continuous on \(\mathbb R\). Trace cancellation requires \(J(t)=C t^2+Dt-\gamma/t^2\) on the late half-line, with \(\gamma=\mathfrak h/360>0\). The Fourier density is integrable, so the Riemann–Lebesgue lemma gives \(P(t)\to0\) and forces \(C=0\).

For \(p\le0\) the hypothesis implies the one for \(p=1\), so take \(0<p\le1\). The function
\[
g(t)=\frac{t^4P(t)+6\gamma}{(1+t^2)^3}
\]
is continuous, integrable and zero on \(t>\eta_0\), while \(g(0)=6\gamma\). The Fourier transforms of \(\alpha(t)=t^4/(1+t^2)^3\) and \(b(t)=(1+t^2)^{-3}\) are bounded by a constant times \(e^{-|\xi|/2}\) in the convention \(\widehat u(\xi)=\int e^{-it\xi}u(t)\,dt\). Indeed the integrals can be shifted by \(-i\operatorname{sgn}(\xi)/2\) and the rational factors are uniformly integrable in that strip. If \(d\) is the full-line density for \(P(t)=\int e^{it\xi}d(\xi)\,d\xi\), then Fubini gives \(\widehat g=\widehat\alpha*d+6\gamma\widehat b\). The part of the convolution with \(|\eta|\ge|\xi|/2\) is bounded by \(C e^{-c\Phi_p(|\xi|)/2}\) because \(\Phi_p\) is increasing and \(\Phi_p(r/2)\ge\Phi_p(r)/2\). The remainder is bounded by \(C e^{-|\xi|/4}\). Thus \(|\widehat g(\xi)|\le C' e^{-c'\Phi_p(|\xi|)}\) for some \(c'>0\).

Apply the open-set form of Ingham's theorem in dimension one. Its decreasing profile is \(\theta(r)=c'/\log^p(e+r)\), and \(\int_1^\infty\theta(r)\,dr/r=\infty\). The \(2\pi\) in that theorem's Fourier convention changes the decay constant only. It forces \(g=0\) almost everywhere, contrary to continuity and \(g(0)=6\gamma\). [Ingham's original Fourier theorem](https://doi.org/10.1112/jlms/s1-9.1.29) · [Bhowmik, Ray and Sen, Theorem 2.2(a)](https://arxiv.org/pdf/1605.09616#page=5)

## Compact densities with slightly faster decay

Fix \(1<q<p\). Given an arbitrarily small radius, take \(a_j=a/[j\log^q(e+j)]\) for \(j\ge1\) with \(a>0\) so small that the sum of the \(a_j\) is within that radius. Let \(\psi\) be the law of the sum of independent uniforms on \([-a_j,a_j]\). Their sum converges absolutely and gives an even probability measure of that support. Its Fourier transform is \(\prod_{j\ge1}\operatorname{sinc}(a_j\xi)\), where \(\operatorname{sinc}(x)=\sin(x)/x\) with continuous value at zero. For \(r=|\xi|\) large, take \(N=\lfloor c_0 r/\log^q(e+r)\rfloor\), with \(0<c_0\le\min(1,a/2)\). For each \(j\le N\), \(a_jr\ge2\). The first \(N\) factors have modulus at most \(1/2\) and the others at most one. This bounds the product by \(C e^{-c_1\Phi_q(r)}\). Fourier inversion with all polynomial moments of the transform shows that \(\psi\) has a nonnegative even \(C_c^\infty\) density. We use the same symbol for this density.

The decay gives derivative bounds of the form \(C R^n n!\log^{qn}(e+n)\) for \(\psi\). Here is a direct estimate for the powers of frequency. To bound \(r^n e^{-c_1\Phi_q(r)/2}\), for large \(n\) split at \(r=n^2\). Below the split, \(\log(e+r)\le2\log(e+n)\), and maximizing \(r^n e^{-\lambda r}\) with \(\lambda=c_1/[2^{q+1}\log^q(e+n)]\) gives the desired bound using \((n/e)^n\le n!\). Above the split, \(n\log r\le c_1\Phi_q(r)/2\) for large \(n\). Indeed \(r/[\log r\,\log^q(e+r)]\) eventually increases and its value at \(n^2\) divided by \(n\) tends to infinity. The remaining half of the exponential is integrable and the finitely many small \(n\) can be absorbed in the constants.

Integrating a suitably translated and dilated copy of \(\psi\) gives a transition from zero to one entirely within \((\eta_0/2,\eta_0)\). Reflect it to an even cutoff \(\chi\) which is zero near zero and one for \(|t|\ge\eta_0\). Set \(F(t)=-\gamma\chi(t)/t^2\), extended by zero near zero. On the compact transition region the bounds above and Leibniz's rule give
\[
 \|(F'')^{(n)}\|_1\le C R_1^n n!\log^{qn}(e+n).
\]
To see the bound on products there, use \(\binom{n}{j}j!(n-j)!=n!\), and bound the logarithmic factors by \(\log^{qn}(e+n)\). The two extra derivatives can be absorbed into \(C R_1^n\). The exterior tails satisfy the same estimates by explicit integration of the derivatives of \(t^{-4}\). Consequently
\[
 f_F(k)=\frac{\widehat{F''}(2k)}{\pi}
\]
satisfies \(|f_F(k)|\le C'e^{-c_2\Phi_q(k)}\). In fact, integration by parts \(n\) times and \(n!\le n^n\) bound the transform by \(C[R_1 n\log^q(e+n)/(2k)]^n\). Taking \(n=\lfloor c_3 k/\log^q(e+k)\rfloor\) with \(c_3\) small makes the bracket at most \(1/2\) for large \(k\). The function \(f_F\) is real, even, and \(C^2\), since \(F''\) and \(t^2F''\) are integrable. Also \(f_F(0)=0\) since \(\int F''=0\). If
\[
 {\cal J}[f](t)=\int_0^\infty f(k)\frac{\sin^2(kt)}{k^2}\,dk,
\]
then \({\cal J}[f_F]=F\) by Fourier inversion of the second derivatives and their common zero initial values for the function and its first derivative.

## A positive spectral envelope and the pure state

Fix \(a_*>0\) and set \(w_j=\exp[-a_*\Phi_p(|j|)]\) for \(j\in\mathbb Z\). The continuous real function \(L(t)=\sum_j w_j e^{ijt}\) is positive near zero since \(L(0)>0\). Choose a second density \(\psi\) of the type above so narrowly supported in \([-s,s]\) that \(L>0\) on \([-2s,2s]\), \(s<\eta_0\), and \(s<1\). Define
\[
 f_0(k)=\sum_{j\in\mathbb Z}w_j\,|\widehat\psi(k-j)|^2 .
\]
The nearest integer gives a strictly positive lower bound \(f_0(k)\ge C_1e^{-C_2\Phi_p(|k|)}\) for large \(|k|\), using \(\Re\widehat\psi(v)\ge\cos(s)>0\) for \(|v|\le1\) and \(\Phi_p(|k|+1)\le 2\Phi_p(|k|)\) for \(|k|\ge1\). The same nearest-integer argument gives positivity for all \(k\). For an upper bound, split at \(|j|=|k|/2\). On the large-\(|j|\) part use the eventual monotonicity of \(\Phi_p\), \(\Phi_p(|k|/2)\ge\Phi_p(|k|)/2\), and the uniform bound on \(\sum_j e^{-2c_1\Phi_q(|k-j|)}\) from summability and periodicity. On the other part use the summability of \(w_j\) and \(|k-j|\ge |k|/2\). Since \(q<p\), this gives \(f_0(k)\le C_4 e^{-c_4\Phi_p(|k|)}\) with \(c_4>0\). The function \(f_0\) is smooth and even, since \(\widehat\psi\) and each of its derivatives are bounded and \(\sum_j w_j<\infty\).

The inverse transform of \(f_0\) is \(H(t)=(\psi*\psi(-\,\cdot\,))(t)L(t)\), with the Fourier convention used above. It is supported in \([-2s,2s]\), is nonnegative, and is positive near zero. Hence \(f_0(0)-f_0(k)=\int H(t)[1-\cos(kt)]\,dt>0\) for \(k\ne0\). The support implies \({\cal J}[f_0]''(t)=0\) and \(\int_0^\infty f_0(k)\cos(2kt)\,dk=0\) for \(t\ge\eta_0\). Splitting off the constant spectrum near zero gives
\[
 {\cal J}[f_0](t)=D_0 t-B_0,\qquad
 {\cal J}[k^2 f_0](t)=S_0,\qquad
 D_0=\frac{\pi f_0(0)}2,\quad
 B_0=\frac12\int_0^\infty\frac{f_0(0)-f_0(k)}{k^2}\,dk>0,\quad
 S_0=\frac12\int_0^\infty f_0(k)\,dk>0 .
\]
These are the sine-square integral and the Riemann–Lebesgue limit in the earlier normalization. The positivity of \(H\) fixes the sign of the intercept even though \(f_0\) now uses frequency translates.

Since \(\Phi_q(k)/\Phi_p(k)\to\infty\), the ratio \(|f_F|/f_0\) is bounded. Choose \(\lambda>0\) so that \(\lambda f_0+f_F\ge f_0\), and put \(f_\mu=\lambda f_0+f_F+\mu k^2 f_0\) for \(\mu\ge0\). Each \(f_\mu\) is positive, even and \(C^2\), with \(f_\mu(0)=\lambda f_0(0)>0\). Each has a finite weighted \(L^1\) moment with a smaller positive coefficient in the \(p\)-weight, since \(k^2\) and any fixed polynomial power can be absorbed by lowering that coefficient.

Use the pure covariance of the pinned construction. For \(d_\mu=f_\mu/k^2\), take
\[
 A_k=\sqrt{A_0(k)^2+d_\mu^2/4}-d_\mu/2,\qquad
 B_k=A_k+d_\mu,\qquad U_k=0.
\]
The entries are positive for \(k>0\), and \(A_kB_k=A_0(k)^2\). The conformal Wick profile equals \(I_\mu+{\cal J}[f_\mu]\) where \(I_\mu=\int (A_k-A_0(k))\,dk<0\). The pointwise bound \(0\le A_0-A_k\le\min(A_0,d_\mu/2)\) shows that the intercept is continuous in \(\mu\), and \(I_\mu/\mu\to0\) as \(\mu\to\infty\) by dominated convergence. In this last limit use \(A_0\) on \(k\le1\) and \((\lambda f_0+f_F)/(2k^2)+f_0/2\) on \(k\ge1\), for \(\mu\ge1\). At \(\mu=\lambda B_0/S_0\) the late intercept \(\mu S_0-\lambda B_0+I_\mu\) is negative. At large \(\mu\) it is positive. A root \(\mu_*\) therefore gives \(J(t)=\lambda D_0t-\gamma/t^2\) exactly for \(t\ge\eta_0\).

For this state the three stated radial densities have the required weight. The bound on \(A_0-A_k\) gives weighted integrability of the position departure. Also \(0\le E(k)=k^2[\sqrt{4A_0(k)^2+d_{\mu_*}^2}-2A_0(k)]\le f_{\mu_*}(k)\), and \(kU_k=0\). These estimates and \(0\le B_k-A_0(k)\le d_{\mu_*}\) with the velocity factor \(k^2\) give all radial momentum moments of the conformal Cauchy covariance departures. Compact time propagation uses the regular factor \(\sin(kt)/k\) on the velocity data, so the spacetime covariance departure is smooth. The same one-particle purity proof as in the pinned construction applies since \(A_k\asymp k^4\) and \(B_k\asymp k^{-2}\) at zero. The associated weights in three-dimensional Lebesgue momentum measure are locally square integrable, positive away from zero and bounded by polynomial powers at infinity. The real range of compact Cauchy tests is dense by Fourier uniqueness, and the vacuum commutator normalization follows from \(A_kB_k=A_0(k)^2\).

The state has conserved conformal excitation energy \({\cal E}=\tfrac12\int E(k)\,dk\). The geometric term \(\mathfrak h/(240t^4)\) in the reference conformal energy cancels \(-J'(t)/(2t)+J(t)/(2t^2)=-3\gamma/(2t^4)\). The remaining reference radiation constant uses the pinned convention, and \(A\) and the nonnegative classical radiation constant can be chosen to solve the Friedmann equation. The resulting trace and energy solve the unforced semiclassical equations on the exact late half-line. [Stress and Friedmann normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md) · [Pure radial normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/4524362b2971de8ba6f0ac5e77aae3be58abdd20/experiments/quantum-geometry/radiation-pure-infrared-anomaly/README.md)

## A single state for all the admissible weights

The construction also works with the slower denominators
\[
 L_\sigma(r)=\log(e+r)[\log\log(e^e+r)]^\sigma,\qquad
 \Psi_\sigma(r)=r/L_\sigma(r).
\]
Use \(\Psi_\nu\) for the compact density and signed correction and \(\Psi_\sigma\) for the spectral envelope, with \(1<\nu<\sigma\). The new uniform radii \(a_j=a/[jL_\nu(j)]\) are summable by the integral test. Taking \(N=\lfloor c_0r/L_\nu(r)\rfloor\) again makes \(a_jr\ge2\) for \(j\le N\), since \(L_\nu\) is increasing. In the derivative estimate, \(L_\nu(n^2)\le C_\nu L_\nu(n)\) and \(r/[\log(r)L_\nu(r)]\) eventually increases. The same split at \(n^2\) therefore gives \(C R^n n!L_\nu(n)^n\). Leibniz's rule preserves this bound on the transition interval. Optimization with \(n=\lfloor c_3r/L_\nu(r)\rfloor\) gives the signed correction bound \(C e^{-c_2\Psi_\nu(k)}\).

For the lattice weights take \(w_j=\exp[-a_*\Psi_\sigma(|j|)]\). The functions \(\Psi_\sigma,\Psi_\nu\) eventually increase, \(\Psi_\sigma(r/2)\ge\Psi_\sigma(r)/2\), and \(\Psi_\nu/\Psi_\sigma\to\infty\). These are the comparisons used in the spectral-envelope estimates. The same narrow support condition on the autocorrelation gives strict positivity of \(B_0\), and the same tuning fixes the late intercept. The resulting numerator \(f_*(k)=\lambda f_0(k)+f_F(k)+\mu_*k^2 f_0(k)\) satisfies the pointwise bound \(|f_*(k)|\le C e^{-b\Psi_\sigma(k)}\) for some \(b>0\). Here \(k^2\) is absorbed by decreasing the exponential coefficient. The three covariance densities have finite \(L^1(e^{b'\Psi_\sigma(k)}\,dk)\) moments for \(0<b'<b\). For every \(p>1\), \(\Phi_p(k)/\Psi_\sigma(k)\to0\), so this one state satisfies all the asserted moments.

## Replay

From this directory run `python3 -B ch39-radiation-log-uv-threshold.py`. The optional arguments are the pinned mixed and pure README paths, in that order. The replay checks the rational cutoff, the finite uniform-convolution bound, lattice-envelope estimates and exact covariance and stress factors. The infinite-tail and uniqueness assertions use the written proof above.
