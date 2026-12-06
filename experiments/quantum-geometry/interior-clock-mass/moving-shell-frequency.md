# Can one persistent frequency account for a moving gravitating shell?

Two prepared radial wave packets give the same clock interference at one quarter of a radial period. Half a period later, the same Ramsey receiver gives click probabilities **5/8** and **3/8**. Their full-period fringes both return to one after removing a common carrier. Even with arbitrarily many spectral lines, a positive distribution of frequencies held fixed during each shot cannot reproduce either half/full pair. A classical oscillator whose radius evolves during each shot can reproduce both. The gravitational inputs are the shell stiffness, inertia and radial force of the [sudden-loading experiment](sudden-ramsey.md).

## Two preparations with the same clock state at calibration

Write the unloaded and loaded arm Hamiltonians as $H_0=h\Omega N$ and $H_1=H_0+h\Omega g(a+a^\dagger)+\epsilon_f$, omitting the common zero-point energy. Here $\Omega$ is the radial frequency in exterior time, $h$ the dimensionless Planck constant, and $g=\mu\sigma_x/(h\Omega)$ the force in oscillator units. The spherical junction supplies the calibrated load $\mu$, well width $\sigma_x$ and fixed-radius energy shift $\epsilon_f$. Prepare a coherent radial state $|\beta\rangle$ in both arms. With $\theta=\Omega t$, remove the **linear** carrier $(\epsilon_f-h\Omega g^2)t/h$ from $\langle e^{iH_0t/h}e^{-iH_1t/h}\rangle$. The resulting fringe is
$$
 F_\beta(\theta)=\exp[g^2(e^{-i\theta}-1)]
 \exp[\alpha\bar\beta-\bar\alpha\beta],\qquad
 \alpha=g(1-e^{i\theta}).
$$
The first factor follows by displacing the oscillator Hamiltonian. The second is the coherent-state phase of the displacement $D(\alpha)$. The carrier correction preserves the hypothesis of one persistent frequency by shifting every frequency by the same constant. Relative phase offsets between different hold durations need an independent reference.

Tune $g^2=\log 2$ and let $b=\pi/(8g)$. Prepare $\beta_\pm=\pm b(1-i)$. The two packets have identical radial number probabilities and opposite initial mean displacement and momentum. At $\theta=\pi/2$ their relative displacement phase vanishes. Both give $F=\tfrac12 e^{-i\log2}$. A common Ramsey rotation by $+\log2$ at this calibration makes the coherence real. For the equal superposition of the two clock levels, the calibrated density has diagonal entries $1/2$ and off-diagonal entries $1/4$. This is the chapter's $\eta=1/2$ matrix for a seed supported on these two records. It is a test of that two-record sector.

At the later holds use the linear-carrier frame defined above. Then $F_\pm(\pi)=\pm i/4$ and $F_\pm(2\pi)=1$. A receiver with $P_Y=(1+\operatorname{Im} F)/2$ gives the two cited probabilities. The ground-state control $\beta=0$ has the same quarter-period calibration, $F_0(\pi)=1/4$, and $F_0(2\pi)=1$. Its entire fringe is the characteristic function of a Poisson law on the harmonics. Noncommuting arm Hamiltonians can therefore admit a positive frequency representation for some initial states.

## A test from two later holds

Suppose a single real frequency is drawn from any positive distribution and kept fixed over a shot. Let its random phase at a half period be $\phi$, and use $m_1=\mathbb E e^{i\phi}$, $m_2=\mathbb E e^{2i\phi}$. Nonnegative variance of $\sin\phi$ gives
$$
 W=2(\operatorname{Im} m_1)^2+\operatorname{Re}m_2-1\le0 .
$$
Each moving preparation gives **$W=1/8$**. If simultaneous errors in the two relevant quadratures are at most $0.02$ around the model values, the conservative lower bound is $2(0.25-0.02)^2+0.98-1=0.0858$. Coherence, receiver gains and the clock phase reference enter this comparison. An arbitrary nonlinear rephasing across holds could create a violation. The relation tests the persistent stationary-spectrum premise used in the [eight-record moment analysis](https://github.com/the-omega-institute/trureturing-experiments/pull/1329).

A positive classical ensemble gives an explicit competing explanation. Draw initial complex radius coordinate $z_0$ from a Gaussian with mean $\beta$ and variance $1/4$ in each quadrature. In the potential with the mean of the two arm forces its trajectory is $z(\theta)=(z_0+g/2)e^{-i\theta}-g/2$. Accumulate the instantaneous clock phase $-2g\int_0^\theta \operatorname{Re}z(s)\,ds$, and remove $g^2\theta$ to use the same carrier as above. The Gaussian average of its exponential is exactly $F_\beta(\theta)$. Measuring a positive $W$ rejects a constant-frequency explanation while allowing this moving classical source. Ordered unitary products and their dependence on initial coherence have also been studied in work interferometry. [Experimental work interferometry](https://doi.org/10.1038/s41534-024-00913-x)

## Numerical and physical controls

The standard-library replay initializes the two number-basis arms, propagates the loaded Hamiltonian and compares it with free evolution. It checks all quarter-period amplitudes at 24 levels with 1,024 steps and 32 levels with 2,048 steps. For well 3 and $h=10^{-19}$ the required dimensionless load is $1.41928\times10^{-22}$. The maximum classical excursion plus six radial widths fits inside $|k-k_3|\le6.573\times10^{-6}$. Within that window the existing junction remainder gives a one-arm potential phase error bounded by 0.01840 radians per full period. This interval estimate covers the static potential remainder. A physical test also needs errors for kinetic corrections, wave-packet tails, clock pulses, other radial modes and gravity attribution. No moving shell data were used.

Run `python3 experiments/quantum-geometry/interior-clock-mass/moving_shell_frequency.py` from the repository root. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1331)
