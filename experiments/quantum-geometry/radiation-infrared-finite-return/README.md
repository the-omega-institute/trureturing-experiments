# Finite-pulse return obstruction for the infrared radiation solution

Let the positive scale factor \(a_*(\eta)\) equal \(A\eta\) outside a compact interval in \((\eta_0,\infty)\), and propagate the same incoming state as in the exact mixed Gaussian infrared radiation solution. Keep the stress renormalization fixed. After the pulse the metric and its local curvature terms agree with the exact solution. Changing the conserved classical radiation normalization leaves its trace zero. We show that requiring the total outgoing trace to vanish on a future half-line forces \(a_*(\eta)=A\eta\). [Infrared radiation solution](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md) · [Vacuum scattering and trace](https://github.com/the-omega-institute/trureturing-experiments/blob/2bb94baf20eaada6910290eee620568961dcf267/experiments/quantum-geometry/radiation-conformal-pulse-memory/README.md)

## Transfer of the two incoming solutions

Put \(Q=a_*''/a_*\). The rescaled field satisfies \(y''+k^2 y=Qy\), with a smooth compact real potential. Take the incoming solutions \(\cos(k\eta)\), \(\sin(k\eta)/k\). In the same free basis after the pulse, the outgoing coefficient columns are \((X,Z)\) and \((B,C)\), respectively. They are real on the real axis and even entire functions of \(k\) of finite exponential type with polynomial growth on the real axis. This follows from the finite-interval Volterra equation with kernel \(\sin(k(\eta-s))/k\) and the free inverse basis matrix at the endpoint, whose determinant is one. The Wronskian gives \(XC-BZ=1\). Since \(a_*/A\) itself is the solution with incoming zero-frequency behavior \(\eta\) and returns to \(\eta\) on the right, \(B(0)=0\), \(C(0)=1\) and \(X(0)=1\).

Write \(\Delta J\) for the change of the conformal Wick square from the exact unpulsed solution. If \(Z(0)\ne0\), the vacuum contribution is \(\mathfrak h Z(0)^2\log\eta/2+O(1)\), where \(\mathfrak h=\hbar/(4\pi^2)\). This is the low-frequency \(\sin^2(k\eta)/k\) term of the outgoing vacuum integral. The classical Gaussian contribution stays bounded. In its squared velocity propagator, \(B=O(k^2)\) and \(C-1=O(k^2)\) make
\[
 f(k)\left([B\cos(k\eta)+C\sin(k\eta)/k]^2-\sin^2(k\eta)/k^2\right)
\]
integrable with an \(\eta\)-independent majorant. At high \(k\), propagation in the normalized free basis \((\cos(k\eta),\sin(k\eta))\) is uniformly bounded and \(f\) decreases faster than any power. The same outgoing metric gives the trace difference \((\Delta J''-2\Delta J'/\eta+2\Delta J/\eta^2)/(2A^4\eta^4)\). If this were zero throughout a future half-line, \(\Delta J\) would be a linear combination of \(\eta,\eta^2\) there. The logarithmic asymptotic excludes this.

## The zero-frequency resonant case

Suppose \(Z(0)=0\). Define the entire functions
\[
 p(k)=X(k)-iZ(k)/k,\qquad q(k)=kB(k)-iC(k).
\]
For real \(k\), the two real normalized outgoing fields are \(\operatorname{Re}(p e^{ik\eta})\) and \(\operatorname{Re}(q e^{ik\eta})\). The vacuum covariance adds the squares of these fields with radial factor \(\mathfrak h k\). The added velocity covariance uses only the second field, with factor \(f/k^2\). Thus the oscillatory part of \(\Delta J\) is
\[
 \operatorname{Re}\int_0^\infty e^{2ik\eta}
 \left[\frac{\mathfrak h k}{2}(p^2+q^2)
                      +\frac{f(k)}{2k^2}(q^2+1)\right]dk .
 \tag{1}
\]
The remaining constant is finite. For the \(f\) part the constant is the integral of \(f(|q|^2-1)/(2k^2)\), bounded at zero. For the vacuum it is the integral of the radial occupation after scattering, bounded at zero by resonance and rapidly decreasing at infinity. The oscillatory integral (1) is absolutely convergent in its combined form. At zero \(q^2+1=O(k^2)\), and at infinity the vacuum oscillatory amplitude is rapidly decreasing by smooth compact-potential scattering.

The spectrum constructed for the exact solution has the decomposition
\[
 f(k)=-8\gamma |k|^3+f_{\mathrm e}(k),\qquad
 \gamma=\mathfrak h/360,
 \tag{2}
\]
where \(f_{\mathrm e}\) is even and is the Fourier transform of a compactly supported distribution, using \(\widehat g(\xi)=\langle g(t),e^{-i\xi t}\rangle\). To verify (2), the positive envelope and its \(k^2\) multiple have compact inverse transforms by construction. The cutoff \(F\) used for the signed correction equals \(-\gamma/\eta^2\) outside a compact interval. The distribution \(F+\gamma\,\operatorname{Pf}(\eta^{-2})\) therefore has compact support. The transform of the finite part is \(-\pi|\xi|\), obtained by differentiating the principal value of \(1/\eta\). The correction is \(f_F(k)=\widehat{F''}(2k)/\pi\), with the factor \(2\) in the argument giving the coefficient \(-8\gamma\). [Fourier support of distributions of exponential type](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5966-11511_2006_Article_BF02391861.pdf)

The factor \(q^2+1\) vanishes to second order at zero. Consequently \(f_{\mathrm e}(q^2+1)/k^2\) is an entire function of exponential type with a polynomial real-axis bound. Its inverse transform is compactly supported. It satisfies the conjugate reflection condition on the real line, so its term in (1) vanishes at all sufficiently large \(\eta\). The other oscillatory term is proportional to the inverse transform of \(|k|P(k)\) evaluated at \(2\eta\), where
\[
 P(k)=\mathfrak h p(k)^2+(\mathfrak h-8\gamma)q(k)^2-8\gamma .
 \tag{3}
\]
The conjugate reflection of \(P\) follows from \(p(-k)=\overline{p(k)}\), \(q(-k)=-\overline{q(k)}\) for real \(k\). Its inverse transform \(D\) is a real compactly supported distribution. Thus outside a compact interval the term from \(|k|P\) is a fixed nonzero multiple of
\[
 \left\langle D(s),\, (2\eta-s)^{-2}\right\rangle .
 \tag{4}
\]
This follows by convolving \(D\) with the inverse transform of \(|k|\), which equals \(-1/(\pi t^2)\) off zero in the stated transform convention. Both frequency terms can first be read as tempered distributions. Their sum agrees with the absolutely convergent integral (1).

The outgoing Wick difference is bounded, so zero trace throughout a future half-line forces \(\Delta J=0\) there. The expression (4) tends to zero, so the constant part must vanish. For \(2\eta\) larger than the support radius, expand \((2\eta-s)^{-2}=\sum_{j\ge0}(j+1)s^j/(2\eta)^{j+2}\). The expansion and every fixed number of its \(s\)-derivatives converge uniformly on the support. Thus the vanishing of (4) gives \(\langle D,s^j\rangle=0\) for every \(j\). These are the Taylor coefficients of the entire function \(P\) at zero, up to nonzero factors. Hence \(P=0\). The same argument applies if the trace vanishes on any open interval beyond the compact inverse-transform supports, since (4) is analytic there.

## A transfer preserving two quadratic forms must be trivial

For real \(k>0\) put
\[
 M=\begin{pmatrix}X& kB\\ Z/k&C\end{pmatrix},
 \qquad H=\operatorname{diag}(\mathfrak h,\mathfrak h-8\gamma).
\]
Both entries of \(H\) are strictly positive. From (3), \(P=0\) says the off-diagonal entry of \(MHM^{\mathsf T}\) is zero and its two diagonal entries differ by \(8\gamma\). The determinant is \(\det H\), and the diagonal entries are positive. These conditions uniquely give \(MHM^{\mathsf T}=H\). A real two-dimensional matrix preserving \(H\) with determinant one therefore satisfies
\[
 X=C,\qquad Z/k=-(1-8\gamma/\mathfrak h)kB .
\]
For the ordinary incoming plane wave \(e^{ik\eta}\), the outgoing coefficients in \(e^{ik\eta}\) and \(e^{-ik\eta}\) are
\[
 \alpha=\tfrac12[X+C+i(kB-Z/k)],\qquad
 \beta=\tfrac12[X-C+i(kB+Z/k)].
\]
The reflected coefficient \(\beta\) decays faster than any inverse power at large real \(k\) for a smooth compact potential. Thus \(kB+Z/k\) is rapidly decreasing, and \(8\gamma/\mathfrak h\ne0\) makes both off-diagonal terms of \(M\) rapidly decreasing. Also \(X,C\to1\) by the finite-interval Volterra bound in the normalized basis. The determinant then makes \(X-1,C-1\) rapidly decreasing. In particular \(\alpha-1\) decreases faster than every inverse power.

For completeness, the first two nonzero integrated coefficients of \(\alpha\) can be obtained on the compact transfer interval. Set \(z=2ik\) and use the approximate incoming wave
\[
 e^{ik\eta}\exp\left(\int_{-\infty}^{\eta}
          [Q/z-Q'/z^2+(Q''-Q^2)/z^3]\,ds\right).
\]
Its logarithmic derivative correction \(r\) satisfies \(r'+zr+r^2=Q+O(k^{-3})\) uniformly on the interval. The wave equals \(e^{ik\eta}\) before the pulse. Duhamel with the same finite-interval sine kernel bounds the error of the wave by \(O(k^{-4})\) and of its derivative by \(O(k^{-3})\). Indeed the approximate wave is bounded there, the kernel contributes \(O(k^{-1})\) for the value, and its time derivative contributes \(O(1)\). This also proves the leading \(\alpha\to1\) assertion. The derivatives of \(Q\) integrate to zero, so
\[
 \alpha=\exp\left(\frac{\int Q}{2ik}
                   -\frac{\int Q^2}{(2ik)^3}\right)+O(k^{-4}).
\]
The rapid decay used for \(\beta\) follows from this same construction to arbitrary order, solving the Riccati equation successively for smooth compact coefficients. Now \(\alpha-1\) rapidly decreasing first gives \(\int Q=0\), then \(\int Q^2=0\). Thus \(Q=0\), and its zero-frequency scale-factor solution with the prescribed incoming data is \(a_*=A\eta\) everywhere. The obstruction uses the actual mixed incoming state and the fixed local renormalization on the outgoing geometry.

## Replay

The replay verifies the trace algebra in the resonant branch, checks the compact moment argument on a finite distribution, and compares exact finite-interval transfer with the high-frequency formula. The continuum proof handles both zero-frequency regimes and the full scattering potential.

~~~sh
python3 -B ch39-radiation-infrared-finite-return.py
~~~
