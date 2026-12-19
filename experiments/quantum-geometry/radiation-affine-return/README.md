# Rigidity of outgoing affine radiation after an infrared pulse

Take the flat continuum with an incoming radiation scale factor \(a=A\eta\), and carry the same incoming massless minimally coupled scalar state through a smooth homogeneous change of the metric. The state is the mixed infrared Hadamard state consisting of the conformal vacuum and a positive radial Gaussian velocity spectrum \(f(k)\). Suppose \(a\) is positive and the conformal potential \(Q=a''/a\) has compact support after the onset of exact incoming radiation. Allow an arbitrary outgoing affine scale factor \(a=A_+(\eta+d)\) with \(A_+>0\). The local stress prescription has zero renormalized cosmological constant and fixed curvature couplings. If the outgoing trace equation with conserved classical radiation holds throughout a future half-line, then \(Q=0\), \(d=0\) and \(A_+=A\). [Exact infrared radiation state](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md) · [Scattering with a fixed outgoing affine factor](https://github.com/the-omega-institute/trureturing-experiments/blob/c373b2b264aa2f699f2aff9b5a758722c06bb2e3/experiments/quantum-geometry/radiation-infrared-finite-return/README.md)

## Nonzero outgoing zero-frequency slope

In the free basis \((\cos(k\eta),\sin(k\eta)/k)\), the real transfer of the two incident modes has columns \((X,Z)\) and \((B,C)\). The entries are even entire functions of \(k\), have finite exponential type and polynomial bounds on the real axis, and satisfy \(XC-BZ=1\). This follows from the finite-interval sine propagator and its derivative. At zero frequency the incoming velocity mode is \(\eta\). Its exact continuation is \(a/A\), so
\[
 B(0)=A_+d/A,\qquad C(0)=A_+/A .
\]
In the common free coordinates, multiplying the outgoing renormalized Wick square by \(a^2\) leaves the flat conformal vacuum subtraction. In particular the geometric finite contribution from equal-time point splitting is proportional to \(Q=0\) there. The outgoing trace equation consequently forces the conformal Wick square to have the form
\[
 J_{\rm out}(\eta)=L_2(\eta+d)^2+L_1(\eta+d)-\frac{\gamma}{(\eta+d)^2},
 \qquad \gamma=\mathfrak h/360,\quad\mathfrak h=\hbar/(4\pi^2).
 \tag{1}
\]
The anomaly coefficient is independent of \(A_+\) after multiplying the trace equation by the corresponding power of the scale factor.

If \(Z(0)\ne0\), the vacuum part of \(J_{\rm out}\) has \(\mathfrak h Z(0)^2\log\eta/2+O(1)\) from the infrared sine square. The added velocity part differs from \(C(0)^2 J_f(\eta)\) by a uniformly bounded term, where \(J_f=D\eta-\gamma/\eta^2\) at late times is the unscattered Wick square. The square of the outgoing velocity mode gives a bounded cosine term, a sine square with coefficient \((C^2-C(0)^2)f/k^2\) bounded at zero, and the cross term \(fBC\sin(2k\eta)/k\). For the last term, cut off at low frequency, subtract the coefficient \(f(0)B(0)C(0)\), and use the uniform bound on \(\int_0^1\sin(2k\eta)\,dk/k\). The remainder is absolutely integrable. The large-momentum terms are uniformly integrable by rapid decay of \(f\) and the finite-interval scattering estimates. The resulting linear term plus a nonzero logarithm is incompatible with (1).

## The translated tail fixes the affine origin

Suppose \(Z(0)=0\) and set \(p=X-iZ/k\), \(q=kB-iC\). The oscillatory coefficients in the outgoing Wick square, after the vacuum subtraction, are
\[
 \frac{\mathfrak h k}{2}(p^2+q^2)+\frac{f(k)}{2k^2}q^2
 \quad (k>0),
\]
in the convention \(\operatorname{Re}\int_0^\infty e^{2ik\eta}(\cdots)\,dk\). Read the expression after three \(\eta\)-derivatives. At a low-frequency cutoff, the constant part differentiates to zero and the remaining integrand is multiplied by \((2ik)^3\). This removes the apparent \(k^{-2}\) singularity, so the low-frequency cutoff can be removed inside the differentiated integral. The untreated outgoing square is smooth, and the low-frequency cutoff errors and their first three \(\eta\)-derivatives tend to zero on compact time intervals using the bounded free mode propagators. In particular no choice of a distributional counterterm at \(k=0\) enters the differentiated result.

Use \(f=-8\gamma|k|^3+f_{\mathrm e}\), where \(f_{\mathrm e}\) is the transform of a compactly supported real even distribution. The term with \(f_{\mathrm e}\), multiplied by \((2ik)^3q^2/k^2\), is entire of finite exponential type with polynomial real-axis growth. It therefore contributes a compactly supported time distribution and vanishes for sufficiently late \(\eta\). The target tail in (1) has the same third derivative off its singular point as the translate of \(-\gamma\operatorname{Pf}(\eta^{-2})\). Its positive-half-line oscillatory coefficient before differentiation is \(4\gamma k e^{2ikd}\). Indeed the inverse Fourier kernel of \(|k|\) is \(-1/(\pi x^2)\) off zero, and the exponent \(e^{2ik\eta}\) evaluates that kernel at \(2\eta\).

Subtracting the differentiated target leaves the real inverse transform of a nonzero constant multiple of \((ik)^3|k|P(k)\), where
\[
 P(k)=\mathfrak h p(k)^2+(\mathfrak h-8\gamma)q(k)^2-8\gamma e^{2ikd}.
\]
This entire \(P\) has conjugate reflection on the real axis, so its inverse transform is a real compactly supported distribution. Outside that support the differentiated kernel is a nonzero multiple of the pairing of this distribution with \((2\eta-s)^{-5}\). Its convergent expansion in inverse powers of \(2\eta\) has a nonzero coefficient multiplying each compact distribution moment. Vanishing on a future half-line forces every moment to vanish, and hence \(P=0\) by Taylor expansion at zero.

At large positive real \(k\), the normalized transfer in the basis \((\cos(k\eta),\sin(k\eta))\) tends to the identity. Thus \(p\to1\), \(q\to-i\), so \(P=0\) requires \(e^{2ikd}\to1\). This forces \(d=0\). The zero-phase identity for \(P\) is now the fixed-affine rigidity equation. It forces the normalized transfer to preserve the unequal positive quadratic weights \(\mathfrak h,\mathfrak h-8\gamma\). As in the pinned argument, the rapid decay of the ordinary reflected amplitude forces the off-diagonal entries to decrease faster than every inverse power. The transmission phase gives first \(\int Q=0\) and then \(\int Q^2=0\). Therefore \(Q=0\). The unique continuation of the incoming affine factor gives \(A_+=A\). The trace obstruction already allows arbitrary normalization of the outgoing classical radiation, whose trace is zero.

## Replay

The companion checks the differentiated translated-tail normalization and the inverse-power expansion on compact distributions. It also checks the low-frequency cross bound and the absence of a high-frequency limit for a nonzero time-origin shift. The full continuum statement uses compact-potential scattering.

~~~sh
python3 -B ch39-radiation-affine-return.py
~~~
