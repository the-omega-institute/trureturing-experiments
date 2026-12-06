# How long can reversible mechanics look exactly like clock pinching?

Take four coherent clock labels, and let one step of duration $\tau$ retain each off-diagonal entry by a factor $0<s<1$. One possible dynamics applies the same pinching channel independently at every step. A different dynamics couples the clock continuously to finitely many undamped oscillators through a time-independent Hamiltonian. For any specified number $N\ge1$ of grid intervals, the latter can reproduce the outcome probabilities of **every** clock intervention on that grid and then predict a revival. The readout at a later time distinguishes these two specified models. [Four-label pinching in §39.13](four-branch-pinching.md) · [Collision models and spectral modes](https://doi.org/10.1038/s42005-025-02201-2)

## The frequencies and forces to calibrate

Write $z_A,z_B=\pm1$ for the two clock bits. Assign label $i$ the force coefficients $v_i=(z_A,z_B,z_Az_B)/2$. Their squared norm is $3/4$, and every two distinct vertices have squared separation 2. For each of these three real force directions use $N$ independent oscillator modes, initially in product vacuum and uncorrelated with the clocks and their reference. Put $\Gamma=-\log s$ and
$$
\theta_j=\omega_j\tau=(2j+1)\pi/N,\qquad
\frac{g_j}{\omega_j}=\frac{\sqrt{\Gamma/N}}{|e^{i\theta_j}-1|},
\qquad 0\le j<N.
$$
For a single pair, the total force weight of these frequencies attains the [minimum required for the measured loss history](clock-mode-budget.md). The frequencies and couplings are finite for every finite $N$. The free mechanical Hamiltonian is positive. In branch $i$ use
$$
H_i/\hbar=\sum_{\ell=1}^3\sum_{j=0}^{N-1}
  \big[\omega_j b_{\ell j}^\dagger b_{\ell j}
   -v_{i\ell}g_j(b_{\ell j}+b_{\ell j}^\dagger)\big].
$$
Completing the square gives a finite lower bound. The drives are fixed conditional forces present throughout the hold. Any calibrated branch-diagonal clock Hamiltonian adds the same known clock operation to both comparison models. Its phase is removed in the displayed readouts. Driving or measuring the clocks inside a grid interval changes the experiment.

## Why even adaptive interventions agree on the grid

In the mechanical interaction picture, a constant force in interval $q$ contributes the displacement $v_{i\ell}h_{qj}$, where
$$
h_{qj}=(g_j/\omega_j)(e^{i\theta_j}-1)e^{iq\theta_j}.
$$
The scalar phase of the forced oscillator is $\sum_{\ell j}v_{i\ell}^2(g_j/\omega_j)^2(\theta_j-\sin\theta_j)$ per interval. It is independent of $i$ because the three directions have identical spectra and all four vertices have the same norm. For $0\le p,q<N$,
$$
\langle h_p,h_q\rangle=\frac{\Gamma}{N}\sum_{j=0}^{N-1}e^{i(q-p)\theta_j}
=\Gamma\delta_{pq}.
$$
The geometric series gives zero for every nonzero difference in this range. Its imaginary part vanishes too. There are no relative phases from multiplying displacements belonging to different intervals. At a single interval the overlap of the two conditional environmental records is real and equals $\exp(-\Gamma\|v_i-v_k\|^2/2)$.

Consider a clock history $a_0,\dots,a_{n-1}$ in the ket and $b_0,\dots,b_{n-1}$ in the bra with $n\le N$. Their environmental overlap is exactly $s^{\#\{q:a_q\ne b_q\}}$. This is the coefficient obtained by applying a fresh pinching at each interval. To include arbitrary clock operations between intervals, expand their matrix elements in these same labels. Every history pair in that expansion acquires the same coefficient in both models, even with operator-valued elements on a retained auxiliary system. This gives equal joint probabilities for all adaptive instruments and equal conditional states for nonzero-probability outcomes. It assumes ideal interventions at grid boundaries without access to the oscillators. [Operational Markov condition and interventions](https://doi.org/10.1103/PhysRevLett.120.040405)

## A later clock fringe

For the same bath $h_{q+N}=-h_q$. At step $N+1$ with the clock freely held, the first and last displacements cancel. For any two distinct initial branches the net fringe is $s^{N-1}$, whereas fresh pinching retains $s^{N+1}$. At step $2N$ every displacement cancels. The scalar phases remain common to all four freely held branches. For $N=3$ and $s=3/8$ the resulting ratios to the initial calibrated contrast are

| Free hold | Three-step oscillator construction | Fresh pinching every step |
|---|---:|---:|
| $3\tau$ | $27/512$ | $27/512$ |
| $4\tau$ | $9/64$ | $81/4096$ |
| $6\tau$ | $1$ | $729/262144$ |

The $4\tau$ prediction is for a clock prepared at time zero. Repreparing it at $3\tau$ can leave displaced oscillator states from its previous history. For $N=3$ the replay evolves the nine forced modes in their original Schrödinger coordinates, retaining both the dynamical and displacement phases. It compares all $4^3\times4^3=4096$ complex coefficients to the memoryless model, then evaluates the later free-hold fringes using the same Hamiltonian.

A single linearly coupled radial displacement gives only one force coordinate. In particular two purely additive clock forces cannot supply the independent $z_Az_B$ record. Static shell redshifts can constrain a mixed energy while leaving the three force directions and the nine-mode spectrum undetermined. A physical realization needs branch-resolved forces, mode frequencies, vacuum preparation, a common clock phase reference and control timing. Varying the grid spacing or reading the mechanical quadratures provides additional tests. The exact agreement here holds on a specified finite grid, with a bath chosen for that grid. These calculations give an operational limit on identifying an irreversible law from clock data and a later observation that tests this particular reversible realization. [Independent shell quadrature calibration](https://github.com/the-omega-institute/trureturing-experiments/pull/1109)

Run `python3 experiments/quantum-geometry/interior-clock-mass/finite_clock_process.py` from the repository root. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1110)

For one initially thermal oscillator, the purity of two retained clock outputs and final oscillator occupation supply a separate test even allowing arbitrary joint evolution. [Thermal oscillator purity and energy](thermal-clock-swap.md)
