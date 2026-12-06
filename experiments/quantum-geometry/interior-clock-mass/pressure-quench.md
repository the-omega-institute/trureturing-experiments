# Radial squeezing after a pressure-balanced clock preparation

A stationary shell can have zero net radial force in both internal states and different radial restoring forces. Preparing the clock suddenly in a superposition then leaves both radial means at the same radius while their widths evolve differently. A branch-resolved radius measurement and a Ramsey fringe give two tests of this effective model. [Static pressure cancellation](three-shell-visibility.md)

## Junction mechanics in exterior time

At equilibrium radius $R_*=10$, fix the interior geometrized mass $m=1.3875$. Choose the shell's proper masses $\mu_0=0.5,\mu_1=0.7$ in the same length unit. Use $G=c=1$, proper radial speed $u=dR/d\tau$, $f=\sqrt{1-2m/R}$ and the ordinary untrapped junction
$$
M=m+\mu(R)\sqrt{f^2+u^2}-\frac{\mu(R)^2}{2R}.
$$
At rest the exterior lapse is $z=f-\mu/R$. With exterior Schwarzschild time $t$, $dR/dt=u(1-2M/R)/\sqrt{1-2M/R+u^2}$. Expanding the mass in $dR/dt$ about rest gives kinetic energy $I(dR/dt)^2/2$ with $I=\mu/(fz^2)$. The replay also recovers this coefficient by evaluating the finite-speed junction. [Moving spherical shell equations](https://arxiv.org/pdf/gr-qc/0507063#page=9)

Let $\sigma=\mu/(4\pi R^2)$ and $w=p/\sigma=[1/(fz)-1]/4$ at equilibrium. Prescribe the local pressure slope $h=dp/d\sigma$ in each internal state. For zero surface energy flux, conservation gives $\mu'=-2\mu w/R$ and $\mu''=2\mu[2h(1+w)-w]/R^2$. Thus the total derivative of the mass at rest vanishes in each branch. The restoring coefficient is $K=d^2M(R,0)/dR^2$, including those derivatives of $\mu$. For an independent check, integrate the local affine pressure law from $R_*$,
$$
\mu(R_*x)=\mu_*x^2[(h-w)+(1+w)x^{-2(1+h)}]/(1+h).
$$
Directly differencing the resulting exterior masses recovers both curvatures. Each state has its own local material law. General relativity fixes the pressure required at equilibrium, while a material measurement supplies its slope.

| Branch | $h$ | $I$ | $K$ | $\omega=\sqrt{K/I}$ |
|---|---:|---:|---:|---:|
| 0 | 1/3 | 0.919117647 | 0.00246494420 | 0.051786671 |
| 1 | 1/3 | 1.353598639 | 0.00296120418 | 0.046772353 |
| 1, matched control | 0.281029954507… | 1.353598639 | 0.00167374113 | 0.035164074 |

## Two measurements and a control

Quantize the small displacement $q=R-R_*$ and a common canonical momentum $p_R$ with branch Hamiltonians $p_R^2/(2I_i)+K_iq^2/2$ plus constant energies. Start in branch 0's radial ground state. A sudden coherent internal pulse preserves that same radial wavefunction in both branches. During the hold an exterior time reference defines $\theta=\omega_1 t$ and $Z_i=\sqrt{I_iK_i}$. Linear phase-space propagation gives
$$
\frac{\operatorname{Var}_1 q(t)}{\operatorname{Var}_0 q}
=\cos^2\theta+(Z_0/Z_1)^2\sin^2\theta,\qquad
V(t)=\left[1+\tfrac14(Z_1/Z_0-Z_0/Z_1)^2\sin^2\theta\right]^{-1/4}.
$$
Here $V$ is the modulus of the normalized clock coherence obtained after tracing out the radius. The independent recomputation expands the initial vacuum into even number states of branch 1 and sums their complex hold amplitudes. Branch 0 keeps its initial variance. At one eighth of branch 1's period the branch-1 variance ratio is **0.7826115703** and $V=0.9898136619$. One quarter period gives **0.5652231405** and the minimum **0.9801258676**. Half a period restores both values to one. The clock phase also contains constant branch energy and oscillator phases. [Sudden oscillator frequency changes](https://doi.org/10.1103/PhysRevA.46.6091)

For a material control, keep $\mu_i$ and the equilibrium pressures fixed and tune $h_1$ until $I_1K_1=I_0K_0$. The table gives the root of this equation. Both Hamiltonians then share their vacuum although their angular frequencies differ. The variance ratio and visibility remain one throughout the hold. A force, inertia or equilibrium-pressure calibration alone cannot distinguish these two settings. Measuring radial curvatures, branch-conditioned variances and phase-referenced fringes on separate preparations can. Classical ensembles can also exhibit a changing variance.

## Physical scaling and preparation

If the common length unit is $L$, geometrized $I$ scales as $L$, $K$ as $1/L$ and $\omega$ as $1/L$. Multiply the tabulated frequency by $c/L$ to obtain radians per second. The impedance $Z$ is invariant under this rescaling. Restoring quantum units gives the physical ground-state width $\sqrt{\hbar G/(2c^3 Z_0)}=3.2410852\,\ell_P$. For $L=\ell_P$, its ratio to $R_*$ is 0.324, too large to infer the quadratic response. Taking $L=1000\,\ell_P$ gives a fractional width $3.24\times10^{-4}$ and preserves all normalized signals at correspondingly scaled hold times. For this illustrative scale, the exact static energy shifts at the two endpoints $q=\pm4$ initial rms widths differ from their quadratic values by at most 0.00183 in relative magnitude across the three parameter choices. This samples two points per branch. A quantitative dynamical error budget would also require the wavepacket tails, inertia variation, velocity corrections and material lifetime.

An actual pulse must be short compared with the radial periods and preserve the canonical state through the internal transition. A ramp, recoil, heating or a change of support can prepare a different packet. The assumed common radius calibration, independent work supply, coherent material states and readout contrast would all need experimental checks. The numbers here are model predictions. [Original pressure-law calculation](https://github.com/the-omega-institute/trureturing-experiments/issues/1103#issuecomment-7455136411)

Run `python3 experiments/quantum-geometry/interior-clock-mass/pressure_quench.py` to reproduce both material settings. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1124)

A half-period clock echo tests whether the calibrated radial drive preserves number parity. The signed fringe and a saturating energy detector separate this centered quench from a displaced mode or repeated pinching. [Thermal shell echo](parity-echo.md)
