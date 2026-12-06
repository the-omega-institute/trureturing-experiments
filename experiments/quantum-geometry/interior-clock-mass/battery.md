# Preparing the shell clock with a finite energy reference

The two groups in the [equal-density experiment](same-density.md) must be identical on every degree of freedom available to a later linear measurement. A shared encoding can enforce this equality even when energy conservation correlates the clock, radius and a finite work reference. These correlations reduce the interference visible when only the logical clock is read.

## A resonant transfer

Use the radial harmonic approximation on branch 3. In units of one oscillator quantum, let the two logical clock levels have radial Hamiltonians $H_0=a^\dagger a$ and $H_1=(a^\dagger+g)(a+g)$. This assumes that a compensating transition sets the two *displaced* spectral bottoms equal. In the unshifted coordinates the constant term in $H_1$ must then be $g^2$. The ordinary static calibration at the center of a finite wave packet does not supply that correction. A residual noninteger detuning separates the two energy ladders and forbids exact transfer using only an integer-spaced battery and a degenerate input qubit. Finite-linewidth control or an extra transition would need its own energy budget. [Reference-shell energy matching](https://github.com/the-omega-institute/trureturing-experiments/issues/1030#issuecomment-7451095276)

Let the work reference start in the pure state $|b\rangle=\sum_{n=0}^B\sqrt{\pi_n}|n\rangle$, with known phases and spacing one oscillator quantum. Keep the logical-zero branch fixed in $|F\rangle=|0,0_{\rm bare},b\rangle$. The desired logical-one branch $|T\rangle=|1,0_{\rm bare},b\rangle$ would preserve the same radial and battery state. In the loaded oscillator basis the bare radial ground state has probabilities $P_k=e^{-g^2}g^{2k}/k!$. Denote the total-energy projector by $\Pi_n$. The desired branch has energy distribution $q_n=\|\Pi_nT\|^2=\sum_{k=0}^{n}\pi_{n-k}P_k$, with $\pi_m=0$ off its support.

For every energy-preserving encoding of the logical-one branch $|G\rangle$ from that same resource, $\|\Pi_nG\|^2=\pi_n$. The largest possible clock coherence factor after discarding radius and battery is therefore
$$
  A=\max_G |\langle T|G\rangle|
   =\sum_{n=0}^B \sqrt{\pi_n q_n}.
$$
Cauchy–Schwarz within each energy sector proves the upper bound. To attain it, set $G_n=\Pi_nT/\sqrt{q_n}$ for occupied n and $G=\sum_n\sqrt{\pi_n}G_n$. Each occupied sector has $q_n>0$ because $P_0>0$. The desired packet has positive probability above the highest populated battery level when $g\ne0$. Hence a finite battery with this fixed unloaded branch gives $A<1$. This is the same classical probability overlap that bounded radar coherence, now applied to total energy. Pure battery phases, a common time reference and the ability to control the required sector transitions are assumptions. [Timing-record overlap](../redshift-attribution/eraser.md) · [Finite-energy quantum operations](https://doi.org/10.1103/PhysRevX.11.021014)

One common transfer uses a degenerate input qubit. For each occupied n exchange $|1_{\rm in}\rangle|0,0_{\rm bare},n\rangle$ with $|0_{\rm in}\rangle G_n$, fixing the zero-input states. The pairs are orthogonal and lie within single energy eigenspaces, so the direct sum of exchanges commutes with the harmonic system-plus-battery Hamiltonian. A time-independent Hermitian generator for each pair gives the exchange with a common calibrated phase in a finite duration. An input $a|0\rangle+b'|1\rangle$ leaves the input register reset and produces $aF+b'G$ in the interaction picture. This constructs a conserving unitary; realizing its individual transition matrix elements with a local source, pulse and reference remains an experimental requirement.

## Visible coherence and the null

Both fair ensembles of integer seeds $(2,1),(1,-2)$ and $(2,-1),(1,2)$ produce the same joint state $(FF^\dagger+GG^\dagger)/2$. Every common linear measurement gives zero group difference even if it can also access the work reference. The same null holds for an imperfect but common linear transfer applied to genuinely identical ensemble inputs. Any additional preparation record accessible to the measurement belongs in the input comparison.

For $g^2=0.3441036926$ the following are predictions for a reference with eight levels. For the sine preparation the amplitudes are proportional to $\sin[(n+1)\pi/9]$. The bare logical Ramsey visibility before the hold is $2\sqrt{p(1-p)}A=0.8A$ at $p=1/5$. If the logical levels share an excitation between a central clock and an exterior reference, observing this coherence requires joint measurement of that pair or coherent decoding.

| Battery preparation | Maximum A | Initial logical visibility | One-period difference under the specified pure-state rule |
| --- | ---: | ---: | ---: |
| Uniform amplitudes | 0.976895865 | 0.781516692 | 0.752457023 |
| Sine amplitudes | 0.989241428 | 0.791393143 | 0.761966231 |

The last column extends the earlier force rule to the correlated preparations by assigning each actual pure input its own excitation expectation p and preserving its calibrated coherence modulus over a radial period. The relative clock phase is then $4\pi p g^2$ up to a common phase. A complete harmonic cycle makes the time integral of the free radial motion vanish for every initial classical phase point. The resulting group difference is $0.8 A|\sin(1.2\pi g^2)|$. A hypothetical source law for a correlated shell and battery must specify its action on those states before this number applies.

To test whether a source rule is compatible with relativistic causality, share the pure state $(|0\rangle F+|1\rangle G)/\sqrt2$ with a distant observer who holds the first qubit. That observer can choose either integer-seed basis to prepare the corresponding ensemble remotely. If the distant choice and local readout are spacelike separated, local outcome probabilities must be independent of the choice after averaging over its outcomes. A rule applying the last-column dynamics immediately to the remotely selected pure branches would violate that prediction. A model that conditions only on a locally received record, or that uses the unconditioned density, requires a different evolution law. Observing local preparation dependence alone does not establish superluminal signalling. [No-signalling and quantum dynamics](https://doi.org/10.1103/PhysRevLett.87.170405)

Run `python3 experiments/quantum-geometry/interior-clock-mass/battery.py`. The replay compares the energy overlap with the actual transferred amplitudes and verifies the two ensembles entry by entry on the joint code and its reference. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1040)

Two separate local work reservoirs set a [finite battery threshold for transfer to a fresh clock](local-ladder-transfer.md). The reference–receiver test discards the original source.
