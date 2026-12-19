# Uniform late stress sampling at resonant radiation frequencies

In the radiation model with \(g_0=(At)^2(-dt^2+dx^2)\), fix an incoming conformal vacuum or the Gaussian velocity state supporting the exact semiclassical radiation solution. Consider real conformal pulse directions \(u\) smooth and compact in time inside \((a,b)\), and take either the all-space linearized trace or the comoving energy. Use the fixed observation times \(T_n=T_0+n\tau\), \(n=0,1,\ldots\), \(\tau>0\), with \(T_0>b\) for the vacuum and \(T_0\ge b+\eta_0\), \(\eta_0<a\), for the exact state.

These samples determine the time profile at every spatial frequency, including the frequencies with \(\kappa\tau\in\pi\mathbb Z\) for \(\kappa=|k|\). In particular the result holds for a single plane wave, a radial pulse supported on a single spatial Fourier sphere, or a pulse whose spatial Fourier transform has a smooth time density with respect to a common compactly supported Fourier measure. A single-sphere pulse can have infinitely many zero readings at times selected for that pulse. Uniform late sampling excludes this phenomenon for either stress component individually. [Reciprocal-time amplitudes and the single-sphere example](https://github.com/the-omega-institute/trureturing-experiments/blob/1c18ee144833b6ffbfd38484a0797874c6cec0d2/experiments/quantum-geometry/radiation-finite-energy-snapshot/README.md)

## From time samples to a Cauchy kernel

Let \(w(s)=s^{-1}(\partial_s^2+\kappa^2)(s\widehat u(s,k))\) at the chosen mode, or the corresponding density of \(V=s^{-1}(\partial_s^2-\Delta)(su)\) relative to the Fourier measure. Take \(w\in C_c^\infty((a,b))\), allowing complex values. For \(\kappa=0\), the kernel is analytic in reciprocal time at zero. Infinite grid zeros give an identically zero late function, and the trace and energy jump equations give \(w=0\). For \(\kappa>0\), write the reading as \(e^{i\kappa t}A(1/t)+e^{-i\kappa t}B(1/t)\). If the amplitudes are nonzero and the grid values are zero, the two amplitudes have the same vanishing order at \(1/t=0\) and the phase \(e^{2i\kappa T_n}\) converges. With \(e^{2i\kappa\tau}\ne1\) the consecutive phase difference has fixed nonzero modulus. Thus both amplitudes vanish identically, and the original Cauchy jump gives \(w=0\).

Consider \(\kappa\tau=\ell\pi\) with positive integer \(\ell\). For every \(s\), on the grid both oscillatory factors \(\cos(\kappa(T_n-s))\) and \(\sin(\kappa(T_n-s))\) are \((-1)^{\ell n}\) times their values at \(T_0-s\). First take all time derivatives that occur in the stress formula. Then replace the trigonometric factors in the resulting kernel by \(c(s)=\cos(\kappa(T_0-s))\) and \(d(s)=\sin(\kappa(T_0-s))\). This replaces only the oscillatory time dependence. The factors of \(t\), \(s\), and \(r=t-s\) outside the trigonometric terms keep their original values. The new kernel integral coincides with the physical response times \((-1)^{\ell n}\) on the grid. Its rational coefficients have a convergent expansion in \(1/t\) at zero, uniformly on the compact source support. The grid zeros and the identity theorem imply that the new integral vanishes on \(\mathbb C\setminus([a,b]\cup\{0\})\).

## Highest poles and uniqueness through a zero coefficient

The trace readout is normalized to \((\partial_t^2+\kappa^2)(\widehat F/t)\), where \(\widehat F\) is the conformally normalized Wick response. The energy readout is \(a_0^4\delta\rho\). Let \(\mathfrak h=\hbar/(4\pi^2)>0\) and let \(\gamma=\mathfrak h/360>0\) for the exact state. In the analytically continued rational kernel after phase substitution, the highest pole at \(r=t-s=0\) is as follows. Each coefficient is given before substituting \(t=s\) in the jump.

| State and observable | Pole order | Coefficient |
| --- | ---: | --- |
| Vacuum trace | 3 | \(\mathfrak h c(s)/t\) |
| Vacuum energy | 2 | \(\mathfrak h c(s)/(4t)\) |
| Exact-state trace | 4 | \(-12\gamma d(s)/(\kappa t)\) |
| Exact-state energy | 4 | \(\gamma s d(s)/(\kappa t)\) |

The vacuum trace term comes from the two derivatives of \(r^{-1}\) in \((\mathfrak h/2)\cos(\kappa r)/(tr)\). Its vacuum energy counterpart comes from the single derivative of \(r^{-1}\) in the Wick contribution to energy. In the exact state the highest Wick pole before substitution into the trace is \(-2\gamma\sin(\kappa r)/(\kappa r^2)\). Two derivatives of \(r^{-2}\) give the stated fourth-order pole. In the exact energy the two factors are \(M'=\cos(\kappa r)/r-\sin(\kappa r)/(\kappa r^2)\) and \(sC/t-J(s)\) with \(C\) contributing \(-\gamma/r^2\). Their product gives the fourth-order pole. The other energy term has only the factor \(M=\sin(\kappa r)/(\kappa r)\) times terms with at most a second-order pole. [Vacuum stress formulas](https://github.com/the-omega-institute/trureturing-experiments/blob/af357c7056087a3f74aa5fb062b4603c4fdb3b46/experiments/quantum-geometry/radiation-spatial-trace-return/README.md) · [Exact-state Wick response](https://github.com/the-omega-institute/trureturing-experiments/blob/4d91467efe6d4688bd782aace1e0a4f703bd8cbf/experiments/quantum-geometry/radiation-exact-spatial-return/README.md) · [Exact-state energy formula](https://github.com/the-omega-institute/trureturing-experiments/blob/df0752e3e7bc30b9a03ebecd9e9d01ccc7b3fd6a/experiments/quantum-geometry/radiation-exact-spatial-energy/README.md)

For a term \(\int c_j(t,s)w(s)/(t-s)^j\,ds\) with the displayed smooth source coefficients and analytic \(t\)-dependence, the upper-minus-lower jump across \(t=x\) is
\[
 \frac{-2\pi i(-1)^{j-1}}{(j-1)!}
 \left.\partial_s^{j-1}\big[c_j(x,s)w(s)\big]\right|_{s=x}.
\]
This follows by differentiating the Poisson boundary difference in \(s\), with \(t=x\) held fixed after taking the boundary limit. Multiplication by the analytic \(t\) coefficients commutes with that boundary limit. Thus a zero continued integral gives a homogeneous ordinary differential equation of order one less than the highest pole. The highest coefficient is a nonzero constant multiple of that in the table evaluated at \(t=s\). Its zeros in \([a,b]\) are finite and simple, and all lower coefficients are smooth and bounded near those zeros.

Compact support gives zero data on an initial subinterval. Ordinary ODE uniqueness propagates them up to the first zero \(s_0\) of the highest coefficient. To cross it, write \(Y=(w,\ldots,w^{(m-1)})\) for an equation of order \(m\). The divided equation gives \(\|Y'(s)\|\le C\|Y(s)\|/(s-s_0)\) on a sufficiently short interval to the right, since the highest coefficient vanishes simply. Integration from \(s_0+\varepsilon\) to a fixed \(s>s_0\) bounds \(\|Y(s)\|\) by \(\|Y(s_0+\varepsilon)\|((s-s_0)/\varepsilon)^C\). The source is smooth and vanishes to the left, so all its initial derivatives at \(s_0\) vanish. Taylor's estimate makes the right-hand side tend to zero by using an order larger than \(C\). This crosses each remaining coefficient zero and proves \(w=0\). A zero \(V\) then gives zero pulse by free incoming Cauchy uniqueness.

## Spatial Fourier measures

A sufficient measure class is \(\widehat u(s,dk)=v(s,k)\,\mu(dk)\) with \(\mu\) a positive finite Borel measure on a compact frequency set. Require time support in a common compact subinterval of \((a,b)\), pointwise smooth time profiles \(v(\cdot,k)\) for \(\mu\)-almost every \(k\), and time derivatives through order two dominated uniformly in time by a \(\mu\)-integrable function of \(k\). The stress kernels remain bounded on the compact frequency set for each fixed late observation. Integrating their product with \(w(s,k)\) produces a finite measure absolutely continuous with respect to \(\mu\) on each slice. A zero spatial distribution gives zero density almost everywhere on that slice. Taking the intersection over the countable grid, the mode argument applies simultaneously to almost every frequency relative to \(\mu\). This includes point masses and the spherical surface measure, and the conclusion does not require a density relative to Lebesgue measure.

## Replay

The companion uses exact rational arithmetic to recover the leading pole coefficients from the unfactored stress kernels after phase substitution. It also uses a resonant time grid on a pure spatial mode and checks the signed kernel against an independent fixed-phase evaluation. The field constants in the replay form a fixture for the algebra. The written argument gives uniqueness for the stated physical backgrounds.

Supply the pinned preceding replay script from the same commit as the reciprocal-time amplitudes article, alongside the three inputs required by that script.

```sh
python3 ch39-radiation-uniform-stress-sampling.py ch39-radiation-finite-energy-snapshot.py trace.md energy.md vacuum.md
```
