# A three-branch source for a heralded radiative packet

Can conditional preparation distinguish two radiative states that have the same energy counts and the same linear tidal covariance? A coherent three-way control of an ideal radiative displacement gives an explicit heralding protocol. Exactly half the trials pass. In the matched-mode example below a delayed optical click changes from 0.500000 to 0.504725. The original six-harmonic score stays positive. Retuning the displacement or using eight harmonics at the original displacement gives a negative score. These are predictions for an ideal source and receiver. [Experiment #1370](https://github.com/the-omega-institute/trureturing-experiments/issues/1370) · [The earlier six-harmonic test](https://github.com/the-omega-institute/trureturing-experiments/pull/1368)

## What the source must do

Fix a normalized, outgoing transverse-traceless packet $F$ of the free linearized field about flat space. Quantizing a field linearly driven by a prescribed, conserved classical stress gives a displacement of the vacuum. Here each of three histories must emit the same wave packet and multiply its complex amplitude by $1,\omega,\omega^2$, with $\omega=e^{2\pi i/3}$. An overall source phase $\phi$ is drawn uniformly and recorded relative to the optical phase reference. The stronger preparation assumption is coherent control of the stress histories and recombination of matter and apparatus. Conditional on $\phi$ the ideal joint state immediately before Fourier readout is

$$\frac1{\sqrt3}\sum_{j=0}^2 |j\rangle\,|e^{i\phi}\omega^j F\rangle.$$

Any branch-dependent mechanical action or field displacement phase must be included in that readout. The mean occupation in this example is one over the **whole** emitted packet. A retarded shift of a broadband waveform generally changes its spectral shape. A source needs calibrated complex mode overlap to realize the three specified phases. The three branches could describe one controlled emitter following three histories. Three independent incoherent emitters cannot supply the off-diagonal terms of the joint state. The classical-source calculation and microwave experiments with generalized coherent-state superpositions cover different physical inputs. [Skagerstam, Eriksson and Rekdal, linearized gravity with classical sources](https://doi.org/10.1088/1361-6382/aaf113) · [Itinerant microwave cat-state preparation](https://doi.org/10.1103/PhysRevA.105.063717)

## The Fourier flag and the accepted state

Use the measurement bra $\sum_j\omega^{-kj}\langle j|/\sqrt3$. The unnormalized packet conditional on $k$ is $\sum_{n\equiv k\bmod 3}\sqrt{p_n}e^{in\phi}|n\rangle$, with $p_n=e^{-1}/n!$. The flag probabilities are $P_0=0.429704640$, $P_1=0.383280845$ and $P_2=0.187014516$, independent of $\phi$. Accept a $k=0$ trial with probability $(1+v\cos3\phi)/2$ and every other trial with probability $1/2$, where $|v|\le1$. This rule uses the independently logged source phase and flag before the optical result. The overall success probability is $1/2$. For unbiased preparation use $v=0$.

After averaging and dividing by the acceptance probability, the diagonal is $p_n$. The only off-diagonal entries are

$$\rho_{n,n+3}=\rho_{n+3,n}=\frac v2\sqrt{p_n p_{n+3}},\qquad n=0,3,6,\ldots.$$

Thus $\rho_{03}=0.075093076$ for $v=1$. Every energy count agrees with the uniform phase mixture. A product of at most two linearized tidal observables changes the occupation of $F$ by at most two, so even unequal-time ordered two-point functions match when all orthogonal modes are in the same vacuum. The real-axis Weyl characteristic function also agrees for every displacement. It samples a quadrature whose odd-order term below vanishes. Resetting the unregistered phase reference independently on each trial would erase the third-order coherence.

## Optical readout and a positive-drive test

Let $K$ be the unit receiver filter and $g$ its complex overlap with $F$ in the calibrated displacement convention. The displacement in the incident packet for gain $r$ is $z=rg$. The unnormalized optical fringe is $M(r)=e^{-r^2/2}m(z)$. With $D(z)=\exp(za^\dagger-\bar z a)$, the normalized result is

$$m(z)=J_0(2|z|)+i\,v e^{-1}\operatorname{Im}(z^3)
 \sum_{n\equiv0\bmod3}\frac{L_n^{(3)}(|z|^2)}{(n+3)!}.$$

The number-basis replay evaluates this series and independently integrates the complete three-branch coherent-state kernel at 96 source phases. For the earlier flat narrowband example take $g=\sqrt{1/2}\,e^{i\pi/6}\operatorname{sinc}(\pi/600)$ and use $\sqrt{1/2}$ on the initial axis. At the initial half-fringe gain $r=0.813013726$, $(1+\operatorname{Im}M)/2$ on the delayed arm is 0.504724632 for $v=1$ and 0.5 for $v=0$. A single delayed reading distinguishes these two specified preparations. Testing an independent positive classical drive requires a common phase law across multiple gains. [Geometry and receiver overlap](tt-wave-fringe.md)

Hold the delayed filter fixed and measure $M_k$ at gains $kd$. Let $A=2d|g|$, $x=\sin y/A$, and let $T_j$ be a Chebyshev polynomial of the first kind. The original square uses $F_3=A^3[T_2(x)-T_3(x)]$. The alternative uses $F_4=A^4[T_4(x)+4T_3(x)]$. If $c_k$ are the Fourier coefficients of the real square $F_j^2$, the score is $c_0+2\sum_{k=1}^{2j}\operatorname{Re}(c_k M_k/V_k)$, with separately calibrated $V_k=e^{-(kd)^2/2}$. A common positive drive on an independent, stable blank gives $M_k/V_k=E[e^{iky}]$ and a nonnegative score. The ideal results are

| Harmonics | Step $d$ | Uniform ring | Heralded $v=1$ | Minimum $v$ for negativity | Error multiplier |
|---:|---:|---:|---:|---:|---:|
| 6 | 0.35 | 0.012356469 | +0.001468610 | 1.134885 | 26.58966 |
| 6 | 0.65 | 0.433356304 | −0.144601103 | 0.749807 | 1219.44939 |
| 8 | 0.35 | 0.025288562 | −0.027416705 | 0.479811 | 337.83653 |

The original six settings therefore give no exclusion for this herald. The retuned six-setting scan reaches gain 3.9, with blank fringe 0.000498. The eight-setting scan reaches gain 2.8. With fixed exact blanks, a simultaneous complex absolute error bounded by $\epsilon$ per raw fringe changes the score by at most $\epsilon\,2\sum_{k>0}|c_k|/|V_k|$. The two negative scores require $\epsilon<1.1858\times10^{-4}$ and $\epsilon<8.1153\times10^{-5}$ respectively. With uncertain blanks apply simultaneous errors to the measured complex ratios and sum their Fourier-weighted radii. Signal-dependent added noise, variable coupled modes or selection on the optical result change the tested model.

## Collection, recoherence and an independent counting check

Overlaps of any unsampled outgoing or scattered fields, recoil states and timing records multiply the source branch cross terms. For a collected fraction $f$ of a phase-related coherent displacement of total mean occupation $N$, the modulus of the off-diagonal overlap of the omitted field is $\exp[-3N(1-f)/2]$. The collected displacement has mean $fN$. Aiming for one collected quantum by raising $N=1/f$ then strongly suppresses the branch interference at small $f$. The tabulated overlap and error margins are conditional numerical benchmarks. A real apparatus must measure the mode, emission fraction, lost radiation, recombination visibility and stable threefold phase reference. Near-zone Newtonian tidal control and direct pickup require independent characterization. A passive free-space Michelson has an additional reflection-symmetry limit for a one-sided input packet. [Single-plane collection limit](tt-wave-fringe.md)

An independent test with access to mode-selective number and coherence readouts uses $p_0,p_1,p_2,p_3$ and the bounded matrix elements $\rho_{03},\rho_{14}$. Every positive mixture of coherent states satisfies

$$|\rho_{03}-2\rho_{14}|^2\le p_3(p_0-2p_1+2p_2).$$

Indeed $p_n=E[e^{-I}I^n/n!]$ for $I=|\alpha|^2$. Multiply the left-hand difference by $\sqrt6$ and apply Cauchy–Schwarz to $(1-I)\bar\alpha^3$ with measure $e^{-I}dP$. This gives the displayed bound without enforcing a hard energy cutoff. For the herald, the right-hand side is zero and the left is $v^2 e^{-2}/24$. Finite data require the lower confidence bound on the left to exceed the upper bound on the right. This measurement needs coherent access to the two named number-state transitions relative to the same clock.

Run the [standard-library replay](tt_qutrit_source.py) from the repository root with `python3 experiments/quantum-geometry/interior-clock-mass/tt_qutrit_source.py`.
