# Four clock fringes test the radial phase-space distribution

The two scheduled fringes of the coherently displaced shell oscillator can also arise from a positive ensemble of moving, phase-locked classical frequencies. A fresh preparation makes a stronger prediction. Condition on one clock outcome, then randomly choose one of four calibrated displacement measurements on the radial mode. A common positive distribution of its initial position and momentum gives a nonnegative sum of these four fringes. The predicted sum is $-0.11439825$. These are calculations for the shell model. A trapped-ion experiment has demonstrated the corresponding measurement of a motional characteristic function. [Moving-frequency control](https://github.com/the-omega-institute/trureturing-experiments/pull/1332) · [Flühmann and Home, PRL 125, 043602](https://doi.org/10.1103/PhysRevLett.125.043602)

## Preparing a centered pair

Use exterior time and write $\theta=\Omega t$ for the calibrated radial phase. The two clock energies act on one harmonic mode through $H_0/(\hbar\Omega)=N$ and $H_1/(\hbar\Omega)=N+g(a+a^\dagger)$, after removing a known clock carrier. In the shell units the dimensionless force is $g=\mu\sigma_x/(h\Omega)$. Set $g=1/2$ throughout. This choice fixes a load relative to the well inertia, stiffness and zero-point width. The model requires a cold isolated radial mode, sudden coherent pulses, a common oscillator frequency and coherent excursions well inside the measured harmonic region for both loads. Pressure and support forces enter the calibrated response. [Junction, units and range of the sudden-load approximation](sudden-ramsey.md)

A loaded arm sends a coherent amplitude $z$ to $(z+g)e^{-i\theta}-g$. Starting from vacuum, load for $\pi/3$, then unload for $\pi/3$ to center the initial packet at $-g$. Split the clock equally. After a half turn the unloaded and loaded packets lie at $+a$ and $-a$, respectively, with $a=g=1/2$. Remove their relative scalar phase $\pi g^2$ and the carrier using the Ramsey reference. The minus port prepares $(|a\rangle-|-a\rangle)/\sqrt{2(1-c)}$, where $c=e^{-2a^2}$. Its probability is $(1-c)/2=0.19673467$. The plus port prepares the even superposition. Record both preparation counts, announce the flag, then select the analyzer. Each accepted trial uses a fresh probe clock or a reinitialized clock decoupled from the preparation record.

## Realizing the four displacements with the same force

Write $D(\xi)=\exp(\xi a^\dagger-\xi^*a)$ and $\chi(\xi)=\operatorname{Tr}\rho D(\xi)$. A fresh Ramsey probe measures its real part from the signed two-port count after subtracting the scalar phase of that sequence. Vacuum gives a positive real reference $e^{-|\xi|^2/2}$. Calibrate the orientation and scale with a displaced reference of known phase. Both preparations must see the same force, timing and analyzer phases as the heralded trials. The symmetric characteristic function for the odd state is

$$\chi(\xi)=\frac{e^{-|\xi|^2/2}}{1-c}
\left[\cos(2a\operatorname{Im}\xi)-c\cosh(2a\operatorname{Re}\xi)\right].$$

For each target $\xi=d,id,d(1+i),d(1-i)$ with $d=\sqrt3$, let $n=\lceil|\xi|/(4g)\rceil$ and $\theta=2\arcsin(|\xi|/(4gn))$. Wait unloaded by $\varphi=(\arg\xi+\pi/2-\theta/2)\bmod 2\pi$ before splitting the fresh probe. In each full turn swap its arms with a $\pi$ pulse at $\theta$, then swap back at the end. The occupation difference is $+1$ then $-1$. Its displacement over a complete turn is twice that on the first segment because the integral of the unmodulated force vanishes. After $n$ turns the relative operator is $D(2gn e^{i\varphi}(1-e^{i\theta}))=D(\xi)$ up to the scalar Ramsey phase. This takes one turn on the axes and two on the diagonals. It requires reversible energy-selective clock rotations, a phase reference and radial coherence throughout the longest sequence.

## Testing a positive distribution

A classical sample $z$ gives a character $u_\xi(z)=\exp(\xi z^*-\xi^* z)$. For a common positive probability law the average of $|1+u_d+u_{id}+u_{d+id}|^2/4$ is nonnegative. Expanding that square gives a directly measurable quantity

$$W=1+\operatorname{Re}\chi(d)+\operatorname{Re}\chi(id)
+\tfrac12[\operatorname{Re}\chi(d+id)+\operatorname{Re}\chi(d-id)].$$

The four predicted real parts are $-0.43539607,-0.43500286,-0.24399932,-0.24399932$. The even port gives $W=1.49616518$, vacuum gives $1.49604739$ and pooling both heralds gives $1.17931152$. A negative upper confidence limit tests a positive phase-space law with these common linear character readouts. Setting-dependent responses, leakage of the setting into the preparation, or an uncalibrated invasive readout can produce different fringes. The tested degree of freedom is the shell material's radial motion. Attributing quantum dynamics to the gravitational field requires a measurement that distinguishes it from quantum matter evolving in a classical metric.

## How much dilution can be tolerated?

* Vacuum attenuation of the radial mode with power transmission $\eta$ changes its characteristic function to $e^{-(1-\eta)|\xi|^2/2}\chi(\sqrt\eta\,\xi)$. The replay finds a zero at $\eta=0.92800898$ between the ideal herald and vacuum. Thermal noise in that port replaces the exponent's coefficient $1-\eta$ by $(1-\eta)(2\bar n+1)$.
* A separate, unbiased Ramsey visibility $v$ common to all settings gives $W_{\rm obs}=1+v(W-1)$, negative for $v>0.89734527$ in the ideal odd state. A missed count assigned an independent fair sign has this form when its probability is independent of the input and setting. Retain all analyzer outcomes, including assigned misses. Independent calibration is needed for biased or setting-dependent losses.
* If false flags admit only the complementary even preparation, the true odd fraction $f$ among accepted flags gives $W_f=fW_{\rm odd}+(1-f)W_{\rm even}$. Here $f>0.92897004$ gives negativity. For arbitrary false flags satisfying $|\chi|\le1$, $W\le4$ gives the conservative condition $f>4/(4-W_{\rm odd})$. A lower success rate with correct flags increases collection time.
* With $n$ independent accepted binary results at each setting, a one-sided sampling radius is $\sqrt{5\ln(1/\alpha)/n}$ by weighted Hoeffding. Add $\sum_j |w_j|\epsilon_j$ for independently bounded systematic fringe errors with weights $(1,1,1/2,1/2)$. Reject when this combined upper limit on $W$ is negative. At a measured value equal to the ideal prediction and negligible systematic error, 1,760 accepted trials per setting suffice at one-sided 99%. This describes the confidence radius at that observation. Power depends on the true fringes. A common per-fringe bias budget below $0.03813$ leaves some ideal margin before counting uncertainty.

Run [the independent replay](radial_cat_bochner.py) with Python, NumPy and SciPy. It evolves every loaded and unloaded branch from the oscillator matrices at Fock cutoffs 36 and 54, including the initial centering and all echo pulses. It compares the complex readout on a displaced control as well as both heralds and the vacuum with their analytical characteristic functions.
