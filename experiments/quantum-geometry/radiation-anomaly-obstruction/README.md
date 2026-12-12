# The conformal anomaly survives massive state tuning on radiation

Prescribe \(a=A\eta\) with \(A>0\), \(\eta>0\) and spatial \(\mathbb R^3\), and use signature \((-+++)\). Consider a finite signed list of real free scalar fields. At every fixed mass \(m_i>0\) and curvature coupling \(\xi_i\), use a homogeneous isotropic quasifree state with Schwartz occupation and coherence functions of the comoving momentum relative to the exact radiation out modes. Give the massive fields the physical-mass fourth-order adiabatic normalization. All massless fields are conformal in the conformal vacuum. Let \(c_0\) be the sum of their signed weights.

Assume the classical source is ideal radiation and the metric equation uses the Einstein and cosmological terms and the standard four-dimensional bulk curvature-squared terms. Fix the total cosmological constant to zero. If \(c_0\ne0\), no such state sources the exact radiation metric on any full late-time interval. This includes states for which every massive number coefficient through order \(a^{-7}\) cancels. The conclusion uses the time-averaged trace equation. The conformal anomaly supplies a nonzero term at order \(a^{-8}\) that the allowed massive contributions cannot cancel.

## Massive number terms

For one species, let \(v\) be the unit-Wronskian out mode of \(v''+\omega^2 v=0\), \(\omega^2=k^2+(ma)^2\), with prime denoting a conformal-time derivative. Let \(n(k)\) be the occupation and \(z(k)\) the coefficient multiplying the square of \(v\) in the difference from the out two-point function. The latter difference has number part \(2n\) times the out quadratic expression and coherence part \(2\operatorname{Re}(z\cdot)\) its complex polarization. Use \(d^3k/(2\pi)^3\). For the list write
\[
 M_{2j,i}=\int_{\mathbb R^3}|k|^{2j}n_i(k)\frac{d^3k}{(2\pi)^3}.
\]

The pointwise energy of the number part is \(\hbar a^{-4}n S_\rho\), with \(F=|v|^2\), \(\mathcal H=a'/a\) and \(S_\rho=|v'|^2+\omega^2F+(6\xi-1)(\mathcal H F'-\mathcal H^2F)\). Set \(\zeta=(\eta\omega)^{-1}\) and \(r=(ma/\omega)^2\). The uniform fourth-order comparison for the exact out mode gives
\[
 S_\rho=\omega+\omega\zeta^2\left[\frac{r^2}{8}-\frac{(6\xi-1)(1+r)}2\right]
                  +O(\omega\zeta^4).
\]
In the trial mode put \(F=1/(2W)\), \(F'=-W'/(2W^2)\) and \(|v'|^2=W/2+W'^2/(8W^3)\). The order-two contribution from \(W+\omega^2/W\) cancels, and the remaining terms use \(\eta\omega'/\omega=r\). In the displayed order-two correction, replacing \(r\) by one and \(\omega\) in \(\omega\zeta^2=1/(\eta^2\omega)\) by \(ma\) incurs an integrated \(O(a^{-9})\) error, because \(1-r\le k^2/(m^2a^2)\) and the moments are finite. The Taylor expansion of \(\sqrt{1+x}\) through order two has a remainder bounded by a constant times \(x^3\) for all \(x\ge0\), so this also controls the expansion of the leading \(\omega\) term after integration.

Thus the signed number energy is \(d_3 a^{-3}+d_5 a^{-5}+d_7 a^{-7}+O(a^{-9})\), where
\[
\begin{split}
 d_3 &= \hbar\sum_i c_i m_iM_{0,i},\\
 d_5 &= \hbar\sum_i c_i\frac{M_{2,i}}{2m_i},\\
 d_7 &= \hbar\sum_i c_i\left[-\frac{M_{4,i}}{8m_i^3}
        +\left(\frac98-6\xi_i\right)\frac{A^2M_{0,i}}{m_i}\right].
\end{split}
\]
The corresponding number pressure has an expansion through order \(a^{-7}\) with the same possible powers. Indeed its exact proper-pressure factor is a linear combination of \(|v'|^2\), \(\omega^2F\), \(k^2F\), \(\mathcal H F'\) and \(\mathcal H^2F\), using the field equation for \(F''\). Its order-zero and order-two terms have an expansion in \(k^2/(ma)^2\) with polynomially weighted remainders, and the order-four tail is \(O(a^{-9})\) under the moments. Each number contribution is conserved separately, since it is a sum of exact mode stress tensors with time-independent weights. Integrating the conservation law over \([\eta,2\eta]\) identifies its pressure coefficients with \(0,\frac23d_5,\frac43d_7\). This uses no derivative of a remainder. The massive out-vacuum baseline is \(O(a^{-12})\). [Uniform out-vacuum bound](https://github.com/the-omega-institute/trureturing-experiments/blob/e430de11b935ecfcb2f3059b103c880608d6b5ca/experiments/quantum-geometry/radiation-out-vacuum/README.md) [Adiabatic stress on radiation, Eq. (26)](https://arxiv.org/pdf/1104.5562#page=10)

## The smooth time average

At scale \(T\) test the trace with \(\int_1^2\chi(y)(-\rho+3P)(Ty)\,dy\), where \(\chi\) is fixed, nonnegative, smooth and compactly supported in \((1,2)\), with positive integral. Retain the fourth-order WKB frequency \(W=\omega(1+\zeta^2Q_2(r)+\zeta^4Q_4(r))\). Its relative residual is \(O(\zeta^6)\), and the future Volterra equation gives errors \(O(\omega^{-1/2}\zeta^5)\) and \(O(\omega^{1/2}\zeta^5)\) for the exact mode and its first derivative compared to the trial. This follows by integrating \(\sigma^{-6}\omega(\sigma)^{-5}\) from \(\eta\) to infinity. An overall phase depending on \(k\) can be absorbed in the coherence function for this estimate. Both stress factors are quadratic in the first jets. With the Schwartz weights the \(O(a^{-4}\omega\zeta^5)\) error integrates to \(O(T^{-13})\) on the window.

In the trial coherence term the phase has derivative \(-2TW(Ty,k)\) in \(y\). Its reciprocal and its first three \(y\)-derivatives are \(O(T^{-2})\) uniformly in \(k\). Indeed \(W\gtrsim\omega\gtrsim T\) there, and \(\partial_y^jW=O(W)\) for \(0\le j\le 3\), from the radiation scaling and the polynomial expressions for \(Q_2,Q_4\). Trial amplitudes after multiplication by \(\chi\), including their first three \(y\)-derivatives, are \(O(T^{-3}(1+|k|))\). Three integrations by parts in \(y\), with compact support removing the boundary terms, give \(O(T^{-9})\) after momentum integration. This is a weak bound on the coherence. Its pointwise pressure can have larger oscillations.

## Anomaly coefficient and exact-radiation obstruction

The trace of the ideal classical radiation and of the Einstein term vanishes on this metric. The \(R^2\) and Weyl-square variations vanish since the scalar curvature and Weyl tensor vanish, and the four-dimensional Euler density has zero bulk metric variation. The same argument applies to the equivalent Ricci and Riemann squared basis. The massless conformal scalar trace on radiation is \(\hbar H^4/(240\pi^2)\), where \(H=A/a^2\). Any homogeneous radiation term from conservation has zero trace. [Conformal trace anomaly, Eqs. (2.9)–(2.11)](https://arxiv.org/pdf/0907.0823#page=12)

For \(I_j=\int_1^2\chi(y)y^{-j}\,dy>0\), the tested right side of the trace equation has expansion
\[
 -d_3 I_3(AT)^{-3}+d_5 I_5(AT)^{-5}+3d_7 I_7(AT)^{-7}
  +\frac{c_0\hbar A^4}{240\pi^2}I_8(AT)^{-8}+O(T^{-9}).
\]
If this trace vanished for all sufficiently large \(T\), successive multiplication by \(T^3,T^5,T^7,T^8\) and taking limits would force \(d_3=d_5=d_7=c_0=0\). No assumption of sign for the massive weights or spectra is needed. The argument concerns exact radiation with the specified sources and class of states.

## Replay

Run from this directory.

    python3 ch39-radiation-anomaly-obstruction.py

The replay takes a nonzero test population at each of the massive thresholds of the signed list \(m_i^2=0,1,2\), \(c_i=1,-2,1\). Choose \(\xi_i=3/16\) for the massive fields and occupations \(n_i(k)=t_i f(k/m_i)\), with \(t_1=1,t_2=1/2\), for a common nonnegative radial Schwartz function \(f\). Both populations can be taken as mixed quasifree states with zero coherence. Then \(M_{2j,i}=t_i m_i^{2j+3}N_{2j}\), with \(N_{2j}\) the moments of \(f\). All three number coefficients vanish exactly, while \(c_0=1\) and the anomaly coefficient remains positive.
