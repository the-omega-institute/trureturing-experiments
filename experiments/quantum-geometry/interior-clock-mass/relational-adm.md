# Reading a relational clock at exactly fixed ADM mass

A stationary state in a single ADM mass sector has only a common phase in exterior time. It can nevertheless encode correlations between an internal clock reading and two logical bits. In this shell model the reference itself changes the conditional phase. Its energy levels and geometry supply a direct calibration.

## Outer-junction calibration

Let $m_{ab}$ be the enclosed Schwarzschild mass for logical labels $a,b\in\{0,1\}$. Add a thin spherical reference shell at fixed radius $R$, with positive proper energy $\mu_{ab}$. In $G=c=1$ units the ordinary turning-point junction is
$$
 M_* = m_{ab}+\mu_{ab}\sqrt{1-2m_{ab}/R}-\frac{\mu_{ab}^2}{2R}.
$$
Fix the same exterior mass $M_*$ on all four branches, put $b_*=\sqrt{1-2M_*/R}$ and $a_{ab}=\sqrt{1-2m_{ab}/R}>b_*$. Then $\mu_{ab}=R(a_{ab}-b_*)$. Let $Df=f_{11}-f_{10}-f_{01}+f_{00}$. A clock using proper energies as its generator has conditional logical energies $-\mu_{ab}$ in the Fourier convention below. In particular $-D\mu=-RDa$ is independent of the chosen common $M_*$ at fixed $R$ and inner masses.

Even if $Dm=0$, positive additive interior gaps $u,v$ give $-D\mu>0$. The function $-R\sqrt{1-2m/R}$ has second derivative $1/[R(1-2m/R)^{3/2}]$. Integrating over the rectangle of side lengths $u,v$ bounds the apparent mixed energy between $uv/(Ra_{00}^3)$ and $uv/(Ra_{11}^3)$. Increasing the radius with fixed inner masses gives $-D\mu=Dm+D(m^2)/(2R)+O(R^{-2})$.

For a finite-radius calibration, put $x=\mu_{10}-\mu_{00}$, $y=\mu_{01}-\mu_{00}$ and $d=D\mu$. Inverting the junction gives the exact identity
$$
 Dm=-a_{00}d-\frac{2xy+2(x+y)d+d^2}{2R}.
$$
Thus measured proper level gaps and independently calibrated $R,a_{00}$ determine the inner mixed energy. For two transfers individually compensated to first order at the baseline, the inner first derivatives vanish. The mixed derivative of $-\mu$ is then precisely the inner mixed derivative divided by $a_{00}$. The replay applies this check to the [overlapping compensated shell transfers](shell-transfer-overlap.md) at $R=50$ and finds a factor $1.052681951866$. A Fourier readout additionally needs a calibrated spectrum.

## An additive interior producing a conditional phase of pi

Use a common $R=120$, $Rb_*=76$, and $Ra_{ab}=(119,101,101,79)$ in the order $00,10,01,11$. The proper reference levels are $(43,25,25,3)$. The inner masses are $(239,4199,4199,8159)/240$ with $Dm=0$. Their addition to the shell gives the same $M_*=539/15$ in each case. Every shell has positive surface density and the static junction pressure obeys the dominant energy condition. Maintaining a common radius requires the indicated branch-dependent pressure or a supporting system whose energy is included in the model.

Suppose the reference has 64 orthonormal states with equally spaced proper energies $\mu_n=n\delta$, $\delta=1$ here. Prepare the coherent history $\sum c_{ab}|ab\rangle|n_{ab}\rangle$ with $n_{ab}=\mu_{ab}/\delta$. Postulate that the exterior Hamiltonian is diagonal in these branches with the junction values above. Use tick vectors $|t_j\rangle=64^{-1/2}\sum_n e^{-2\pi ijn/64}|n\rangle$, corresponding to proper-time labels $t_j=2\pi\hbar j/(64\delta)$. Each tick has probability $1/64$. The conditional logical amplitudes are $c_{ab}e^{2\pi i j n_{ab}/64}$, with a mixed phase of $-\pi$ at $j=8$. Equal input amplitudes then give maximal logical concurrence. Only three reference energy labels are occupied, so repeated or indistinguishable clock readings within the history remain possible.

At the same inner masses, varying the shell radius to 240 and 480 reduces the relational mixed energy from 4 to $1.448661422$ and $0.636479076$. This is a branch-spectroscopy comparison at each radius. Exact 64-level Fourier ticks were specified only for $R=120$. A common exterior wait alone leaves every outcome probability of this stationary state constant. [Original relational-time construction](https://doi.org/10.1103/PhysRevD.27.2885)

## What can be measured without changing the total energy?

Let $\Pi_*$ project onto the four matched branches. Within this logical sector, $\Pi_*(I\otimes |t_j\rangle\langle t_j|)\Pi_*=\Pi_*/64$. An energy-conserving joint relational measurement can use effects $\Pi_*(M_o\otimes|t_j\rangle\langle t_j|)\Pi_*$ for any logical POVM $\{M_o\}$. These effects commute with the total Hamiltonian and sum to the identity on the sector. A bare shell tick projector generally connects different exterior energies. Its local implementation and extraction of a freely usable conditional pair would require an explicit phase reference, joint decoder, or compensating work store.

For equal amplitudes the initial history already has 1.5 bits of entanglement entropy across the logical system versus the reference shell. Discarding the shell gives a mixture of $|00\rangle,|\Psi^+\rangle,|11\rangle$ with weights $1/4,1/2,1/4$ and zero minimum partial-transpose eigenvalue. The tick selects correlations from this prepared history. An experiment certifying a dynamical quantum link from a new source to an independent clock must account for the resource used to encode the history and implement the measurement. The nonlinear junction alone specifies neither that preparation nor a law for measurement outcomes.

Run `python3 experiments/quantum-geometry/interior-clock-mass/relational_adm.py` from the repository root. The replay solves all four junctions exactly, checks each clock outcome, reconstructs the discarded-clock density matrix, tests the inversion on changed readings and independently recomputes the compensated inner four-level example. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1247)
