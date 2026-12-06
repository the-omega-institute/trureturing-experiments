# How large a shell clock revival can reciprocal classical feedback produce?

At one radial period the uniform quantum force model returns the oscillator to its initial packet and restores a clock's initial Ramsey visibility. Replacing the force with two local measurements whose records drive the other system changes this prediction. The noise needed for that particular classical channel can be calibrated independently. The calculations below use the [radial well and clock frequency](sudden-ramsey.md) and the measurement-and-feedback approach of Kafri, Taylor and Milburn. [Original classical-channel model](https://doi.org/10.1088/1367-2630/16/6/065020)

## An instantaneous noise threshold

Use $Q=(a+a^\dagger)/\sqrt2$, oscillator number $N=a^\dagger a$, clock excited-state projector $n$, dimensionless time $\theta=\omega t$ and $\kappa=\sqrt2g$. Subtract known clock-only phases. The specified Markov generator is
$$
\frac{d\rho}{d\theta}=-i[N+\kappa nQ,\rho]+d_n\mathcal D[n]\rho+d_Q\mathcal D[Q]\rho,
\qquad \mathcal D[A]\rho=A\rho A^\dagger-\{A^\dagger A,\rho\}/2 .
$$
The records have independent, white noise and the dephasing is local to each system. For a generator implementable throughout by local operations and classical communication, the noise rates must obey $d_n d_Q\ge\kappa^2$. To see necessity, start a fresh clock and oscillator in $|+,0\rangle$. To first order in time the partial transpose, compressed to $|-,0\rangle,|+,1\rangle$, has derivative with diagonal entries $d_n/4,d_Q/2$ and off-diagonal modulus $|\kappa|/(2\sqrt2)$. A negative determinant gives a negative expectation for arbitrarily short positive times. For time-dependent rates this test presumes local implementability of each interval on fresh inputs.

For sufficiency use two reciprocal, ideal continuous measurements. In one direction measure $a_0 n$ and use $b_0 Q$ for feedback from the resulting current. Reverse the roles in the other direction. The zero-delay unconditional feedback formula gives local dissipator coefficients $2a_0^2,2b_0^2$ and commutator coupling $2a_0b_0$. The two directional cross terms add to $-2i a_0 b_0[nQ,\rho]$ since n and Q commute. Setting $2a_0b_0=\kappa$ attains the threshold. Adding independent local noise realizes larger products. The construction assumes feedback delay short compared with the resolved time scale. A geometric implementation must respect light travel times. [Continuous measurement and feedback equations](https://arxiv.org/abs/1710.04565)

## The calibrated period

Take a persistent oscillator prepared independently of the balanced clock. At the full harmonic period $T=2\pi$ in the scaled time, the two noiseless radial trajectories close. The clock dephasing alone contributes $\exp[-\int d_n/2]$. A radial momentum kick at time s changes the relative clock phase with response of magnitude $|\kappa|h(s)$, $h(s)=1-\cos(T-s)$. This follows by integrating the kicked harmonic displacement from s to T. Independent Gaussian kicks of variance $d_Q(s)ds$ therefore give the final visibility divided by its initial value as

$$
 \frac{V(T)}{V(0)}=\exp\!\left[-\frac12\int_0^T\{d_n(s)+\kappa^2d_Q(s)h(s)^2\}\,ds\right].
$$

For constant rates, $\int h^2=3\pi$ and the largest possible ratio is $\exp(-\pi\sqrt6\,\kappa^2)$. It is attained by $d_Q=\sqrt{2/3}$ and $d_n=\kappa^2\sqrt{3/2}$. For time-dependent rates, the arithmetic–geometric mean inequality bounds the ratio by $\exp(-2\pi\kappa^2)$ because $\int h=2\pi$. This is a supremum. Equality would require $d_Q=1/h$, with divergent integrated diffusion at the endpoints. The cutoff choice $d_Q=1/\max(h,\epsilon)$, $d_n=\kappa^2\max(h,\epsilon)$ has finite heating at every positive cutoff.

At the branch-3 coupling $g^2=0.3441036926$, an ideal isolated quantum oscillator gives a ratio of **1**. The best constant-rate reciprocal classical channel gives **0.005011793**. Allowing its rates to vary raises the supremum to **0.013245008**. For example, cutoff $\epsilon=0.01$ gives 0.013238132 and adds 28.26 oscillator quanta from diffusion alone. These numbers concern the specified harmonic well. Radial heating must remain inside the well's calibrated domain for its use in an experiment.

Measure the force difference between two localized clock preparations, the clock phase response to a radial displacement, the radial period, and the readout contrast before comparing the models. With the deterministic drive accounted for, the noise adds radial quanta at $d_Q/2$ per unit scaled time. Independent dephasing contributes a clock fringe decay rate $d_n/2$. A measured revival ratio whose lower confidence limit exceeds the appropriate bound would rule out this independently calibrated reciprocal white-noise model. A common linear feedback channel also obeys the [equal-density preparation null](same-density.md). Memory, correlated noise, finite propagation delay and other mechanisms for a revival require separate models. The results here do not supply shell data or a universal upper bound for a classical gravitational field. [Semiclassical gravitational revivals](https://doi.org/10.1103/PhysRevResearch.4.013023)

Run `python3 experiments/quantum-geometry/interior-clock-mass/feedback.py`. The replay evolves coherent oscillator packets with a momentum impulse on both clock branches, computes the phase from their overlap, and integrates the white-noise attenuation. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1044)
