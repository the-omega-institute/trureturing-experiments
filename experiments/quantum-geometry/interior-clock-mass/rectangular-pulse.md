# How much group imbalance can a finite Ramsey preparation produce?

The equal-density experiment compares two ensembles of individually prepared logical states. Prepare a fair mixture of the logical energy eigenstates with the shell in the same oscillator vacuum. Group $s=+1$ applies $R_y(+\beta)$ to either seed and group $s=-1$ applies $R_y(-\beta)$, with $\cos\beta=1-2p$. Instantaneous pulses give the two ensembles of the [same-density test](same-density.md). During a finite pulse the excited state already exerts its conditional force. We calculate the ordinary linear-quantum difference this can produce.

Use $\delta=\omega\tau$ for the pulse duration in radial units. In a resonant, calibrated rotating frame the rectangular pulse has Hamiltonian $H_s/(\hbar\omega)=N+g(a+a^\dagger)n+s\beta Y/(2\delta)$, where $n=|1\rangle\langle1|$. The pulse area is fixed as the duration varies. Each group forms its density matrix from its two actual output states with weights $1/2$. The preparation coin and the group sign cannot select downstream dynamics or readout. With an energy-exchange reference the measured qubit is logical. Bare center-clock measurements after discarding that reference can lose the logical coherence. A real drive or accessible work store can retain further information. [Finite reference and pulse bandwidth](https://github.com/the-omega-institute/trureturing-experiments/issues/1030)

## The observable after a radial period

Let $D_L$ be the trace distance of the two reduced logical states when the pulse ends. An exact harmonic hold of $2\pi/\omega$ **starting at the end of the pulse** factors into a logical phase and the identity on the oscillator, for every initial joint state. Thus $D_L$ is the largest binary probability difference any logical Ramsey analyzer can access at that time. For $p=1/4$ at the calibrated branch 3 coupling, the preselected analyzer in the same-density test is the negative $Y$ quadrature rotated by that hold phase. At $\delta=0.1$ its signed false probability gap is $0.000027864075$.

Here is a finite bound in the vacuum model. Put $A=2g^2\delta^2$ and let

$$J=\int_0^\delta (\delta-v)\sin v\sin(\beta v/\delta)\,dv.$$

Then the reduced difference has the form $\rho_{L,+}-\rho_{L,-}=-g^2 JY+R$ with $\|R\|_1/2\le\delta A(e^A-1)$. To see this, express the ideal control rotation in the **common final laboratory coordinates**. In these coordinates the force projector at time $u$ is $n_s(u)=[I-Z\cos(\beta(1-u/\delta))-s X\sin(\beta(1-u/\delta))]/2$. The vacuum two-point function of the freely rotating quadrature is $e^{-i(u-v)}$. Its imaginary part and the commutator of the two force projectors give the displayed second-order $Y$ term upon integrating the ordered time triangle.

For the remainder expand the reduced evolution in nested commutators. Odd vacuum moments vanish. At order $2k$ each of the $2^{2k}$ products has $(2k-1)!!$ vacuum pairings. Replacing every two-point function by one is equivalent to a common, static, Gaussian force quadrature. For each value of that classical quadrature the logical evolution is unitary and leaves $I/2$ invariant, so every positive-order coefficient in this reference cancels. In the true evolution each pairing is a unit-modulus phase and differs from one by at most $k\delta$. The logical projectors have norm one, and the time simplex has volume $\delta^{2k}/(2k)!$. The order-$2k$ trace-norm bound for either group is therefore $k\delta A^k/k!$ after subtraction. These bounds converge absolutely. Summing $k\ge2$ and taking half the norm of the group difference gives the claimed remainder. In particular,

$$D_L=g^2\delta^3\frac{2(1-\cos\beta)-\beta\sin\beta}{\beta^3}+O(\delta^5),\qquad 0<\beta\le\pi.$$

## The bound at other readout times

The two joint states obey $\rho_-=Z\rho_+Z$. Their oscillator marginals coincide, while their off-diagonal logical–oscillator blocks have opposite signs. If $B=(\rho_+)_{01}$, the joint trace distance is $D_{LO}=2\|B\|_1$. It bounds any later measurement under a common channel. For $0<\beta\le\pi$ and $0\le\delta\le\pi$,

$$D_{LO}\le |g|\delta\frac{1-\cos\beta}{\beta}[1+2|g|(1-\cos\delta)].$$

Use a common purification of the mixed input in the final control coordinates. The difference of the force projectors is $-X\sin[\beta(1-u/\delta)]$. Duhamel's formula bounds the Euclidean vector distance by the integral of that operator difference times the norm of the force quadrature on the state. The Heisenberg quadrature is its freely evolving value minus $2g\int_0^u \sin(u-v)n_H(v)\,dv$. The free value has norm one on the initial vacuum and $\|n_H(v)\|=1$. Integrating gives the bound above. The vacuum-to-one-quantum block gives the actual leading joint trace distance $|g|\delta(1-\cos\beta)/\beta$. Incomplete revivals, timing errors and joint shell measurements can access joint records. The reduced bound depends on the stated period and the common hold and analyzer.

| $\omega\tau$ | Joint distance | Joint bound | Full-period logical distance | Logical bound |
|---|---:|---:|---:|---:|
| 0.20 | 0.05584593 | 0.05732652 | 0.00022212933 | 0.00037626195 |
| 0.10 | 0.02798688 | 0.02817242 | 0.00002786407 | 0.00003263133 |
| 0.05 | 0.01400145 | 0.01402467 | 0.00000348608 | 0.00000363468 |

Run `python3 experiments/quantum-geometry/interior-clock-mass/rectangular_pulse.py` from the repository root. It evolves both seeds in each group at 8 and 12 oscillator levels with 96 and 192 time steps, checks the signed logical coherence, and obtains the joint trace distance from the two seed Gram matrices. The bounds apply inside the calibrated single-mode pulse model. Pulse detuning, extra modes, anharmonicity and accessible control records require separate error estimates. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1039)
