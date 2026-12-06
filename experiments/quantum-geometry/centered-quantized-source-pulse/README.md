# Pulse schedules for infrared coherence on the centered lattice

For two pinned scalar source alternatives with different parity charges, the coherence exponent of a long stretched pulse has a logarithmic coefficient determined by the squared jumps of its schedule. A midpoint sign reversal triples the coefficient of a square pulse with the same peak contrast. A continuous triangular pulse instead has a strictly positive limiting visibility, which can be computed exactly. [Research issue #1371](https://github.com/the-omega-institute/trureturing-experiments/issues/1371) · [Static sources and vacuum evolution](../centered-quantized-source/README.md)

## A given source history

Use the eight parity tori, \(\alpha=(2a)^{-2}\), \(\lambda=4\alpha\sum_i\sin^2(k_i/2)\) and \(\omega_c=c\sqrt\lambda\). Let the difference between the two source histories be \(y(t/T)\,\Delta f\) during \(0\le t\le T\), where \(\Delta f\) is real and spatially compactly supported. The fixed real schedule \(y\) is piecewise \(C^2\), with finitely many intervals and bounded one-sided derivatives. For the comparison of schedules take peak \(\sup|y|=1\). A common additive source history does not affect the overlap magnitude because it cancels in the displacement difference. When \(\Delta f\) is the difference of two positive equal-total sources, all the schedules here can be realized with nonnegative, equal-total densities, by using their average as the common history.

Write \(F_y(u)=iu\int_0^1 y(s)e^{ius}\,ds\), and let \(\widetilde y\) be the zero extension of \(y\). Integration by parts gives \(F_y(u)=-\int e^{ius}d\widetilde y(s)\). The oscillator displacement difference at the end of the pulse has norm equal to the norm of the static relative displacement times this factor mode by mode. More precisely, solving the forced oscillator gives the displacement amplitude \(iT e^{-i\omega_c T}v_{\Delta f}\int_0^1 y(s)e^{i\omega_c Ts}\,ds\), where \(v_{\Delta f}=\sqrt{gc/2}\lambda^{-1/4}\widehat{\Delta f}\). Starting in the common vacuum, the visibility is therefore
\[
 -\log V_T=\frac{g}{4c}\sum_\sigma\int_{\mathbb T^3}
       \lambda^{-3/2}|\widehat{\Delta f}_\sigma|^2
       |F_y(cT\sqrt{\lambda})|^2\,\frac{dk}{(2\pi)^3}.
\]
The finite-time amplitude is square integrable even for unequal parity charges because \(F_y(u)=O(u)\) at zero. The response uses an exactly solvable linearly driven Hamiltonian. [Related bosonic dephasing filters](https://doi.org/10.1103/PhysRevA.81.062321)

## Jumps determine the logarithm

Let \(d_j\) be the jump at \(s_j\), including the endpoints of the zero extension. Integration by parts on the smooth parts of the derivative gives
\[
 F_y(u)=-\sum_j d_j e^{ius_j}+O(|u|^{-1})\quad (|u|\to\infty).
\]
Put \(A=g\alpha^{-3/2}\sum_\sigma(\Delta Q_\sigma)^2/(4\pi^2)\), where \(\Delta Q_\sigma=\widehat{\Delta f}_\sigma(0)\). Near \(k=0\), change to \(q_i=2\sin(k_i/2)\). The frequency is exactly \(c\sqrt{\alpha}|q|\). The charge term of the angular integral in the visibility yields
\[
 \frac{A}{2c}\int_0^{r_0}|F_y(cT\sqrt\alpha r)|^2\,\frac{dr}{r}
\]
for a fixed small \(r_0>0\). The remaining spectral weight is integrable, since replacing the source transforms and the Jacobian by their values at zero leaves an extra factor \(O(r)\). The filter is bounded, so this remainder and the part away from zero are \(O(c^{-1})\) uniformly in \(T\). After rescaling the charge integral to \(u\), the diagonal terms of the jump polynomial contribute \(\sum_j d_j^2\log(cT)\). Each cross term has \(\int_1^R e^{iu(s_j-s_l)}\,du/u=O(1)\) for distinct jumps, by integration by parts. The filter remainder contributes a bounded integral as well. Thus for \(cT\ge2\),
\[
 -\log V_T=\frac{A}{2c}\left(\sum_j d_j^2\right)\log(cT)+O(c^{-1}).
\]
The square schedule has jumps \(1,-1\). The schedule \(y=1\) in the first half and \(y=-1\) in the second has jumps \(1,-2,1\), so its logarithmic coefficient is three times as large. This compares fixed schedule shapes stretched over the whole duration.

If the parity charges match, the full displacement weight is integrable. The same jump polynomial and the Riemann–Lebesgue lemma after changing to the frequency show that the exponent tends to \(\|\beta_{\Delta f}\|_2^2\sum_j d_j^2/2\). In particular a continuous matched-charge schedule has visibility tending to one.

## A continuous pulse

If the zero extension has no jumps, \(F_y=O(u^{-1})\) at high frequencies. The integrable spectral remainders above now tend to zero by dominated convergence. The large-\(T\) charge term converges to
\[
 -\log V_\infty=\frac{A}{2c}\int_0^\infty |F_y(u)|^2\,\frac{du}{u}.
\]
The triangular pulse is \(y=2s\) in the first half and \(y=2(1-s)\) in the second. Its filter satisfies \(|F_y(u)|^2=64\sin^4(u/4)/u^2\). To compute the integral, put \(x=u/4\). The integral is \(4\int_0^\infty \sin^4x\,dx/x^3\). Two integrations by parts reduce the latter integral to \(\int_0^\infty(\cos(2x)-\cos(4x))\,dx/x\). Exponential regularization gives \(\frac12\log[(\varepsilon^2+16)/(\varepsilon^2+4)]\), whose limit is \(\log2\). The boundary terms vanish because \(\sin^4x=O(x^4)\) at zero and is bounded at infinity. The triangular pulse therefore has
\[
 V_\infty=\exp(-2A\log2/c)>0 .
\]
This is a long-duration calculation for a fixed continuous schedule shape. The supplied branch histories and scalar field define the response. Source control with dynamical matter and relativistic tensor modes remain open.

## Reproducible replay

The replay computes the two jump coefficients exactly. It then integrates the radial filter weight at increasing cutoffs, checks the predicted logarithmic increments for the square and echo schedules, and checks convergence to \(4\log2\) for the triangle.

~~~sh
python3 experiments/quantum-geometry/centered-quantized-source-pulse/ch39-centered-quantized-source-pulse.py
~~~
