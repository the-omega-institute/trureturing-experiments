# Finite-band survival amplitudes and the two-hold Markov error

This experiment extends the [finite radiation dilation](finite-radiation-dilation.md) and [sharp finite return](sharp-finite-return.md) results to an independent constraint on the one-excitation Hamiltonian. Those results constrain finite record dimension. Here the calibrated spectral bandwidth constrains the attainable survival amplitude even as the number of record states increases. The calculations apply to scalar prepared eigenmodes of the [collective retarded exchange model](collective-graviton-exchange.md).

## Exact two-hold minimax error

Let \(H\) be a finite-dimensional Hermitian Hamiltonian in angular-frequency units relative to a calibrated mode phase. Let \(\psi\) be a normalized initial excitation. The spectral theorem gives its survival amplitude as
\[
F(t)=\langle\psi,e^{-iHt}\psi\rangle
=\sum_j w_j e^{-i\delta_j t},\qquad
w_j\ge0,\quad \sum_jw_j=1.
\]
Assume \(|\delta_j|\le B\) on the support of this state, with \(B>0\). Compare this closed dynamics to the phase-corrected Markov amplitude \(M(t)=e^{-at}\), \(a>0\), at two holds \(t=\tau/2,\tau\). Define
\[
b=B\tau\in(0,\pi),\quad
D=1-\cos b,\quad d=1-\cos(b/2),\quad
c=\frac dD=\frac1{4\cos^2(b/4)},\quad
S=1-e^{-a\tau},\quad R=1-e^{-a\tau/2}.
\]
The minimum over all finite spectra with these constraints is exactly
\[
\boxed{
\min_F\max\{|F(\tau/2)-M(\tau/2)|,\ |F(\tau)-M(\tau)|\}
=\max\left\{\frac{R-cS}{1+c},\ S-D,\ R-d\right\}.
}
\]

For every spectral phase \(x=\delta_j\tau\), \(|x|\le b\). The trigonometric identity
\[
1-\cos x=4\cos^2(x/4)(1-\cos(x/2))
\]
and monotonicity of \(\cos^2(x/4)\) with \(|x|\) on this interval yield \(1-\cos(x/2)\le c(1-\cos x)\). Nonnegative spectral weights give the real-part losses
\[
L=1-\operatorname{Re}F(\tau),\quad
l=1-\operatorname{Re}F(\tau/2),\qquad
0\le L\le D,\quad 0\le l\le d,\quad l\le cL .
\]
If the two complex errors are bounded by \(E\), then \(R-E\le l\le cL\le c(S+E)\). The two individual loss caps yield \(E\ge S-D\) and \(E\ge R-d\). Consequently every spectrum satisfies the displayed lower bound.

To attain it, take the symmetric spectrum \((-B,0,B)\) with weights \((p/2,1-p,p/2)\), where \(p=\min\{1,(S+R)/(D+d)\}\). Its losses are \(pD,pd\), and its imaginary part vanishes at every time. Since \(R/S=1/(1+e^{-a\tau/2})>1/2>c\), the following two cases exhaust the minimization.

- If \(S+R\le D+d\), then \(p=(S+R)/(D+d)\). The deviations \(pD-S\) and \(R-pd\) equal the positive number \(E_0=(R-cS)/(1+c)\). Thus the maximum error equals \(E_0\), and the two cap bounds are necessarily at most \(E_0\).
- If \(S+R>D+d\), then \(p=1\). The strict ratio \(R/S>c=d/D\) implies \(R>d\). Also \(R-d>D-S\). The maximum error is therefore \(\max\{S-D,R-d\}\), which meets both cap bounds and, by the universal lower bound, is at least \(E_0\).

An excitation Hamiltonian diagonal on these three spectral slots and a prepared state with components \((\sqrt{p/2},\sqrt{1-p},\sqrt{p/2})\) realize the extremum. A separate stable vacuum may be included for phase readout. A common laboratory carrier can be added to the excitation energies before changing to the rotating frame.

## Small-rate limit and the optimal half-time holds

Set \(\alpha=a/B\). At a fixed \(0<b<\pi\) the interior mixture applies as \(\alpha\to0\), and
\[
E_*(\alpha,b)=\alpha C(b)+O(\alpha^2),\qquad
C(b)=\frac{b\cos(b/2)}{3+2\cos(b/2)}.
\]
This follows by expanding \(R=\alpha b/2+O(\alpha^2)\) and \(S=\alpha b+O(\alpha^2)\). The remainder in \(E_0\) is uniform for \(0<b<\pi\). Furthermore \(S\le\alpha b\), \(D\ge 2b^2/\pi^2\), \(R\le\alpha b/2\) and \(d\ge b^2/(2\pi^2)\). Thus the positive parts of the two cap bounds are uniformly \(O(\alpha^2)\), by maximizing their bounding concave quadratic polynomials. This makes optimization of the leading coefficient valid over the full phase interval.

Write \(v=b/2\). The interior maximum solves
\[
\cos v(3+2\cos v)=3v\sin v .
\]
The left side decreases from \(5\) to \(0\) on \(0<v<\pi/2\), and the right side increases from \(0\) to \(3\pi/2\). The unique solution yields
\[
b_*=1.924531031151\ldots,\qquad
C(b_*)=0.265531280845\ldots .
\]
Among hold pairs with the half-time ratio, the leading optimal holds are \(\tau/2=b_*/(2B)\) and \(\tau=b_*/B\).

## Uniform finite-horizon approximation

Without a bound on the number of available record states, let \(\mathcal E_T(B,a)\) be the infimum over the same class of finite spectra of \(\sup_{0\le t\le T}|F(t)-e^{-at}|\). For any \(T\ge b_*/B\), the two-hold result gives \(\mathcal E_T(B,a)\ge E_*(\alpha,b_*)\).

For an upper bound, use the normalized Cauchy density \(a/[\pi(a^2+\delta^2)]\), whose Fourier transform equals \(e^{-a|t|}\). Its probability outside \([-B,B]\) is \(q=2\arctan(a/B)/\pi\). Replace that mass by a single atom at zero. For every real time, this replacement causes at most \(2q\) error because \(|1-e^{-i\delta t}|\le2\). Next divide the retained interval into \(N\) equal bins of width \(h=2B/N\), assigning each midpoint the exact Cauchy mass of its bin. The integrand changes by at most \(t h/2\) from each frequency to its midpoint. The finite spectrum therefore satisfies the uniform bound
\[
\sup_{0\le t\le T}|F(t)-e^{-at}|
\le\frac4\pi\arctan(a/B)+\frac{BT}{N}.
\]
Its \(N+1\) weights are nonnegative and sum to one. For fixed \(a,T>0\) and sufficiently large \(B\), the infimum is consequently \(\Theta(a/B)\). For example, choosing \(N\ge BT/\alpha\) makes the quadrature error at most \(\alpha\). This construction allows the number of spectral slots to grow with bandwidth and horizon. The two-hold result also holds for any prescribed record dimension, with exact attainment when three excitation slots are available.

## Radiation-mode application and phase readout

In the three-emitter reflection-symmetric common-carrier Markov model, the excitation amplitude evolves under \(-i\Gamma_0 H-\Gamma_0 G/2\), where \(\Gamma_0\) is the single-emitter population linewidth and \(H,G\) are dimensionless exchange and damping matrices. For a unit right eigenvector of \(H-iG/2\) with eigenvalue \(\lambda\), its projected survival amplitude is \(e^{-i\Gamma_0\lambda t}\). Removing the real frequency shift \(\Gamma_0\operatorname{Re}\lambda\) leaves \(e^{-at}\), with \(a=\Gamma_0 g/2\) and \(g=-2\operatorname{Im}\lambda=\langle G\rangle\). The survival probability is \(e^{-2at}\). In the laboratory one must include the carrier in the phase reference.

For \(y=\omega D_{\mathrm{spacing}}/c_{\mathrm{light}}\) small, the odd mode has \(g_o=(22/21)y^2+O(y^4)\). At the calibrated even-mode frequency tuning, the dark eigenmode has \(g_d=(20/1323)y^4+O(y^6)\). Substituting the rates into the optimum two-hold bound gives, at fixed \(\Gamma_0/B\),
\[
E_{*,o}\sim C(b_*)\frac{\Gamma_0}{B}\frac{11}{21}y^2,\qquad
E_{*,d}\sim C(b_*)\frac{\Gamma_0}{B}\frac{10}{1323}y^4 .
\]
These are conditional lower bounds for a finite-band model reproducing the respective Markov survival amplitude after phase correction. The calibrated detuning support \(B\) must be measured or bounded independently. For example, near-field exchange splittings in this model grow as \(\Gamma_0 y^{-5}\), so a model whose bandwidth tracks those splittings can change the displayed spacing exponents. A physical small-spacing family must keep the exchange splittings and tuning shifts small relative to the carrier, for example by imposing \(\Gamma_0/\omega=o(y^5)\), as explained in the [physical scope of the exchange model](collective-graviton-exchange.md#numerical-replay-and-model-range).

One readout protocol prepares a coherent equal superposition of the vacuum and the chosen excitation. The vacuum evolves with known phase and remains orthogonal to the excitation space. At every hold, use two separately prepared ensembles to measure the coherence between the vacuum and the original excitation, one ensemble for each phase quadrature. With the vacuum and carrier phases removed, the expectation values of \(X=|0\rangle\langle\psi|+|\psi\rangle\langle0|\) and \(Y=-i|0\rangle\langle\psi|+i|\psi\rangle\langle0|\) yield the real and imaginary parts of \(F(t)\), respectively. This protocol assumes access to these coherence observables and reproducible initial preparation. The unmeasured excitation and record components are orthogonal to the original excitation. Repeat at both holds to estimate the complex discrepancy. A survival probability measurement alone loses the phase information.

To apply the bound to an actual dissipative radiation system, both holds must lie in an independently validated regime of the common-carrier Markov approximation. For example, if the reservoir memory or the preparation transient lasts through \(b_*/(2B)\), the exponential approximation itself may be inaccurate there. If the Markov amplitude has a known error tolerance \(\epsilon_M\) at each hold, the triangle inequality transfers the finite-spectrum lower bound to a discrepancy of at least \(E_*-\epsilon_M\) from the calibrated reference amplitude. Short-time quadratic behavior and long-time deviations of quantum survival amplitudes from exponential decay are established phenomena. See [Nakazato, Namiki and Pascazio, Temporal behavior of quantum mechanical systems](https://doi.org/10.1142/S0217979296000118) and [Ramírez Jiménez and Kelkar, Formal aspects of quantum decay](https://doi.org/10.1103/PhysRevA.104.022214).

## Replay

Run **`python3 ch39-survival-bandwidth.py`** from this directory. The program checks 36 two-hold extremizers covering both branches, 4,320 seeded arbitrary finite spectra, and the small-rate optimal coefficient and grid maxima. It constructs four finite Cauchy quadratures over one amplitude lifetime and compares 101 sample times against the uniform analytic upper bound. Four spacings use the existing high-precision graviton overlap calculation to obtain the odd and tuned dark rates. The numerical checks support the derivations, and the uniform horizon bound follows from the analytic discretization estimate.
