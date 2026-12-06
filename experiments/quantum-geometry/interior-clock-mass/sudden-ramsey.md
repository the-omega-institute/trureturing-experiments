# A Ramsey clock measures the radial response to sudden loading

The eight calibrated shell wells have different exterior-time mechanical frequencies. Prepare the same unloaded radial ground state in both clock arms on a chosen shell branch. A short, coherent clock pulse changes the central mass by $\mu$ in one arm. Two phases of the final Ramsey pulse measure the real and imaginary parts of the clock coherence. The model predicts an observable loss and return of contrast as radial motion records and erases which arm was loaded. The pulse protocol differs from separately preparing the two stationary equilibria used in the [static shell calculation](README.md).

## Converting the shell junction to an oscillator

Use exterior time $t$ in units $GM_0/c^3$, energies in $M_0c^2$, and $h=\hbar c/(GM_0^2)$. Let $x=k-k_j$ be the radius label displaced from equilibrium. The moving junction has energy $\mu+m\sqrt{1-2\mu/R+(dR/d\tau)^2}-m^2/(2R)$, where $\tau$ is shell proper time in the same units. At the unloaded equilibrium $d\tau=k_jdt$, so the kinetic term to quadratic order is $I_j\dot x^2/2$, where $I_j=m_j(R'_j/k_j)^2$. Let $C_j=2k_j u'(k_j)^2$ and $\chi_f=-m_j/R_j^2$ from the stationary junction. Keeping the harmonic well, its linear response to load, and the fixed-radius quadratic energy gives

$$H_0=p^2/(2I_j)+C_j x^2/2,\qquad H_\mu=H_0+\mu x+\epsilon_f,\qquad \epsilon_f=k_j\mu+\chi_f\mu^2/2.$$

Here $[x,p]=ih$, $\Omega=\sqrt{C_j/I_j}$ and $\sigma_x=\sqrt{h/(2I_j\Omega)}$. With $g=\mu\sigma_x/(h\Omega)$ and $\theta=\Omega t$, the conditional force displaces the oscillator by $g(e^{-i\theta}-1)$ in coherent-state coordinates. For the ground state $|0\rangle$ the Ramsey amplitude is

$$L=\langle0|e^{iH_0t/h}e^{-iH_\mu t/h}|0\rangle
=e^{-i\epsilon_f t/h}\exp\{g^2[i(\theta-\sin\theta)-(1-\cos\theta)]\}.$$

The displaced-oscillator solution is established in optomechanics. The inertia, spring, clock-energy gradient and choice of common exterior time here come from the specified gravitating shell. [Marshall et al., *Towards quantum superpositions of a mirror*](https://arxiv.org/abs/quant-ph/0210001)

At short times the phase is $-\epsilon_f t/h+g^2\theta^3/6+O(g^2\theta^5)$ and $-\log|L|=g^2\theta^2/2+O(g^2\theta^4)$. Recovering the fixed-radius signal with high contrast also requires $|g\theta|\ll1$. After one radial period the two wave packets coincide and the phase is $-[k_j\mu+(\chi_f-1/C_j)\mu^2/2]t/h$. The oscillator has returned to its starting state. The phase integrates its coherent excursion around the shifted potential, whose classical minimum has this energy. Different $\Omega_j$ give different revival times.

## A discriminating shallow-well readout

Take branch 3, $\mu=10^{-22}$ and $h=10^{-19}$ as an illustrative mass-scale choice. Assume separately prepared repetitions in this branch. Calibrate the phase of the final pulse against the fixed-radius energy, so $A=e^{i\epsilon_f t/h}L$. The two phase settings can then be chosen to give $P_X=(1+\operatorname{Re}A)/2$ and $P_Y=(1+\operatorname{Im}A)/2$. The probabilities are evaluated at the same exterior time for both clock arms.

| Fraction of branch 3 period | Contrast | $P_X$ | $P_Y$ |
|---|---:|---:|---:|
| 1/4 | 0.70885542 | 0.84761308 | 0.56916752 |
| 1/2 | 0.50247601 | 0.61818650 | 0.72170360 |
| 1 | 1.00000000 | 0.22129168 | 0.91511645 |

An ideal fixed-radius model with the same phase calibration yields $(P_X,P_Y)=(1,1/2)$ at these times. At the exterior time of branch 3's deepest contrast dip, branch 0 retains contrast 0.99998746. Unresolved preparation over different wells mixes their complex Ramsey amplitudes and can reduce the observed contrast independently. A temperature distribution or uncontrolled clock-dependent pulse phase can also change the observed fringe.

## Validity and replay

The example has $C_3=1.38304\times10^{-16}$, $I_3=125.297$, $\Omega_3=1.05062\times10^{-9}$ and $g^2=0.344104$. The largest mean displacement $2\mu/C_3=1.4461\times10^{-6}$ plus six radial widths $6\sigma_x$ is below $5.15\times10^{-6}$, versus a well spacing of $1/28$. Two points on opposite sides of the well at displacements $\pm1/112$ give a lower barrier height of $4.13\times10^{-21}$ above the loaded energy at the initial radius. The radial zero-point plus driving energy above the harmonic minimum is $8.87\times10^{-29}$. The exact momentarily stationary junction and its quadratic potential differ, after removing their respective values at the starting radius, by at most $1.48\times10^{-31}$ throughout $|x|\le5.15\times10^{-6}$ for either load. To bound the difference write $u(k_j+x)=u'(k_j)xP(x)$ with $P(x)=\prod_{l\ne j}(1+x/(k_j-k_l))$. The replay bounds $|P-1|$ by the absolute polynomial coefficients evaluated at the window radius. It uses $E(k,0)=1+ku^2-u^4/(2R)$ and rationalizes the square root in the loaded energy. The additional remainder beyond $\mu(1-m/R)$ has magnitude $2m\mu^2/[R^2(1+\sqrt{1-2\mu/R})^2]<\mu^2$ at each radius. The resulting uniform potential bound amounts to 0.00885 radians per period within the window. Kinetic corrections, wave-packet tails and tunneling need their own control to bound the full time-dependent readout.

Generally the packet and its driven displacement must fit within the range of nearly constant curvature and inertia. Their energy must stay well below the nearest loaded barrier, with tunneling and environmental decoherence times long compared to the hold. Each unmodeled clock energy difference $\delta E$ costs phase $t\,\delta E/h$. The true quadratic expansion about the loaded minimum can also change $\Omega$ and the zero-point splitting by $h[\Omega(\mu)-\Omega(0)]/2$. An appreciable change shifts the revival and can squeeze the radial packet. Resolving the small quadratic energy shift requires these contributions to be bounded or calibrated. A Born–Oppenheimer reduction requires negligible transitions between the chosen internal clock levels and other internal or material modes during the hold. A suddenly loaded radius requires a pulse short on the radial scale while achieving the specified clock rotation. Slow loading can track a different radial ground state; a coherent readout then also depends on the ramp, its phases and recombination. Branch-specific support, drive energy and other source records also enter an actual experiment.

Run from the repository root:

```sh
python3 experiments/quantum-geometry/interior-clock-mass/sudden_ramsey.py
```

The program solves the time-dependent Schrödinger equation in the unloaded number basis independently of the displacement formula. It compares 16 levels and 512 time steps with 24 levels and 1024 steps, checks probability conservation and compares each quarter-period complex amplitude. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1028)

[Reciprocal classical feedback](feedback.md) gives an upper bound on a full-period revival at the same calibrated radial coupling.

[Two preparations of the same clock density matrix](same-density.md) compare the conditional oscillator with a force sourced by the excitation probability of each prepared clock.

[Opposite radial preparations](moving-shell-frequency.md) give the same half-pinched clock state at calibration and distinct later receiver probabilities, with an explicit test of the persistent-frequency hypothesis.
