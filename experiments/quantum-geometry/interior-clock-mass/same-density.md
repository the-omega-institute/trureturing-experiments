# Two equal clock density matrices test a preparation-dependent source law

One Ramsey revival can occur under both quantized motion of a shell and a classical radial force driven by the mean clock energy. Two randomized preparations give a sharper comparison. The observation is a difference of ordinary binary clock probabilities, with all outcomes retained. The shell model and its numerical inputs come from the [sudden-loading experiment](sudden-ramsey.md). The possibility of telling ensembles apart under nonlinear pure-state evolution, unbalanced matter-wave tests of semiclassical forces, and classical models for interferometer revivals have prior treatments. [Ensemble dependence](https://doi.org/10.1103/PhysRevLett.87.170405) · [Unbalanced matter waves](https://doi.org/10.1103/PhysRevD.109.L021904) · [Semiclassical revivals](https://doi.org/10.1103/PhysRevResearch.4.013023)

## Two preparations and their null prediction

Prepare a clock in $|p,\phi\rangle=\sqrt{1-p}|0\rangle+e^{i\phi}\sqrt p|1\rangle$. Use a fresh fair coin for each trial. Group A chooses between $(p,0)$ and $(1-p,\pi)$. Group B chooses between $(p,\pi)$ and $(1-p,0)$. In each group the diagonal entries average to 1/2, and the two off-diagonal entries cancel. Each group supplies exactly $I/2$.

A single linear quantum evolution gives identical binary outcome probabilities for the two groups if their entire accessible inputs agree, including the shell, reference and retained controls. This prediction also holds for a common stochastic linear channel. The preparation label may be recorded behind an isolation boundary for auditing. It must have no route back to the shell, clock or readout. Label-dependent pulse work, timing, radiation or phase-reference states can produce a group difference even under ordinary quantum mechanics. Blind and interleave the groups, reset the shell and reference each trial, and count every outcome. Input mismatch of trace distance $\epsilon$ gives a group difference of at most $\epsilon$ under a common channel and readout. Estimating that mismatch requires independent calibration of the apparatus.

## A specified classical alternative

Use the harmonic approximation on one radial branch and the fixed-radius phase calibration of the linked experiment. Let $C$ be the radial stiffness, $I$ its inertia, $\omega=\sqrt{C/I}$, $h=(m_{\rm Pl}/M_0)^2$, and $\mu$ the excited-state load. Define $\theta=\omega t$, $g^2=\mu^2/(2hC\omega)$, $R=g^2(\theta-\sin\theta)$ and $V=\exp[-g^2(1-\cos\theta)]$. Time t is in $GM_0/c^3$. In the conditional quantum oscillator the coherence multiplier of the clock is $L_Q=V e^{iR}$ for every initial population.

For comparison, let the classical oscillator in each individually prepared pure state feel the force $-p\mu$ and let that clock read the classical potential $\mu x$. Take the initial $x$ and radial momentum to be centered independent Gaussians with the same variance as the ground-state quadratures. The driven solution is $x(t)=x_{\rm free}(t)-(p\mu/C)(1-\cos\theta)$. Integrating the clock phase over the trajectory and averaging the random free motion gives

$$L_p=V\exp(2ipR).$$

This alternative reproduces the balanced quantum signal at every time. If the classical model instead uses the density matrix averaged over the random preparation before evaluating the force, it always uses $p=1/2$ here and predicts identical group probabilities. How the source is assigned on a single trial is part of the alternative being tested.

The group density difference for the per-preparation source has zero diagonal. Its off-diagonal magnitude is $D=\sqrt{p(1-p)}\,|L_p-L_{1-p}|$. Measuring along the corresponding equatorial Bloch direction yields a difference $D$ in a binary event probability. The analyzer phase can be set independently from the balanced calibration. An unknown fixed phase can instead be estimated with two preassigned quadratures and the corresponding statistical analysis. A per-population preparation phase would require its own calibration.

## A numerical setting

Use branch 3, load $10^{-22}$ and $h=10^{-19}$. At one radial period and $p=1/4$, the per-preparation source predicts a phase difference of 2.16206727 radians and **a probability difference of 0.76421937**. Both common linear evolution and the ensemble-averaged source predict **zero**. Measuring only the balanced revival would miss this distinction. A full period is blind if $g^2$ is an integer for this choice of populations.

The integer-seed domain of §39.13 also allows an exact version. Embed the two logical levels into two slots, set the other six entries to zero, and use the seed pairs (2,1),(1,−2) in A and (2,−1),(1,2) in B. Every squared norm is 5. At zero pinching the two equal-weight sums of normalized projectors both give half the identity on this subspace. The equality survives any common linear pinching channel. Starting with these pure seeds gives p=1/5. At one period the per-preparation force predicts a probability difference of **0.77025305** and the common linear process again gives zero. This embedding uses the chapter's rational state coordinates. The outer shell's matter law and the force prescription enter separately.

With a pre-calibrated analyzer and sign, the difference estimator from n independent trials per group obeys a one-sided Hoeffding bound $\exp(-n x^2)$ for error at least x in the adverse direction. Using a threshold halfway between zero and the predicted D, **21 independent resets per group** suffice for each ideal error probability to be at most 5%. This count assumes the specified preparation mixing, independently locked analyzer, fixed predicted gap and zero systematic error. Averaging over unknown phases, learning the readout on the test data, correlations across trials, and leakage would change the calculation.

The replay integrates three classical oscillator trajectories to obtain the mean phase and both noise quadratures. It compares these with the finite oscillator-number evolution and the closed forms at four times. This supplies a test of the stated source rules in an ideal shell well. Establishing that gravity drives such a force in an actual device requires a physical source, coherent energy reference, accessible shell dynamics and control of nongravitational interactions.

Run `python3 experiments/quantum-geometry/interior-clock-mass/preparation_test.py`. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1030)

[Preparing the shell clock with a finite energy reference](battery.md) computes the attainable logical coherence at resonance and tests the ensemble equality with the battery retained.

A [finite rectangular preparation pulse](rectangular-pulse.md) lets the clock force act during preparation. Its ordinary quantum Ramsey imbalance can be bounded using the pulse duration and the chosen hold time.
