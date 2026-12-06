# Eight shell radii, one clock, and a visibility revival

The eight slots of §39.13 acquire a physical meaning in the following conditional model. Each label specifies one radial equilibrium of a spherical shell. All have the same exterior Schwarzschild mass. A clock held at the center runs at a different rate in each equilibrium, relative to stationary time at infinity. Assuming coherent control of the shell alternatives and negligible clock backreaction, their proper times determine an explicit unitary. Its reduced channel gives the chapter's world operator at a chosen time and makes a different prediction when the same clock is kept for longer. The shell equation of state, control and clock spectrum are additional physical inputs. Aharonov and collaborators had already proposed controlling internal time evolution with different shell radii. [Original proposal](https://doi.org/10.1103/PhysRevLett.64.2965) [Chapter](https://github.com/the-omega-institute/trureturing-books/blob/dfc2d1cde7a39dc7886b2c0cf33fa71460d5d615/books/quantum-geometry/zh/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md) · [Proper-time visibility](https://arxiv.org/abs/1105.4531)

## Eight equilibria of one material law

Use geometrized units with target ADM mass, $G$ and $c$ set to one. Put $k_j=1/2+j/28$ for $j=0,\ldots,7$. Parameterize areal radius by $R=2/(1-k^2)$, and set
$$
u(k)=\prod_{j=0}^{7}(k-k_j),\qquad m(k)=\frac{2}{1+k}+u(k)^2.
$$
Here $k$ parametrizes configurations. At a target equilibrium it equals the central lapse $\sqrt{1-2/R}$, with time normalized at infinity. The shell has flat interior, Schwarzschild exterior, proper mass $m$, surface energy density $\sigma=m/(4\pi R^2)$, and tangential pressure $p=-m_R/(8\pi R)$ from the no-flux surface work law along one fixed material sequence. The shell energy for radial proper velocity $\dot R$ is $E=m\sqrt{1+\dot R^2}-m^2/(2R)$. These equations and the spherical approximation are the inputs from thin-shell GR. [Martinez](https://doi.org/10.1103/PhysRevD.53.7062) · [LeMaitre and Poisson](https://doi.org/10.1119/10.0000026) · [Two-equilibrium calculation](https://github.com/the-omega-institute/trureturing-experiments/issues/994)

At rest the energy is $1+ku^2-u^4/(2R)$. Each simple zero $k_j$ of $u$ is a strict local minimum of energy one, with second derivative $2k_j u'(k_j)^2>0$. Between adjacent zeros the energy exceeds one, since $|u|\le 4^{-8}$. These minima give stability under radial perturbations, using the positive coefficient $m/2$ of $\dot R^2$ in the energy. At the two outer endpoints the strict inequalities extend to a neighborhood by continuity. A classical solution at the bottom of one well stays there in the absence of a drive.

The same barotropic law $p(\sigma)$ covers the entire interval. To check its admissibility put $t=1-k^2$, $S=4\pi\sigma=mt^2/4$ and $P=4\pi p=-m' t^3/(16k)$, where primes denote $k$ derivatives. For the unperturbed $m_0=2/(1+k)$,
$$
S_0'=-\tfrac12(1-k)(1+3k),\quad P_0/S_0=(1-k)/(4k),\quad
P_0'/S_0'=\frac{(1-k)(1+2k+3k^2)}{4k^2(1+3k)}.
$$
On the stated interval $P_0\ge1/256$, $S_0-P_0\ge9/256$, $-S_0'\ge5/16$ and $11/117\le P_0'/S_0'\le67/80$. Write $d=u^2$. The product rule gives bounds $4^{-8},8\cdot4^{-7},56\cdot4^{-6}$ for $|u|,|u'|,|u''|$. Substitution in $S,P$ bounds the four perturbations in $S,P,S',P'$ by $|d|/4,|d'|/8,|d'|/4+|d|,(|d''|+8|d'|)/8$, respectively. Each is below $10^{-5}$. Hence $0<P<S$ and $S'<P'<0$. Density is invertible along the sequence, the dominant energy condition holds and $0<dp/d\sigma<1$. This supplies radial equilibria of an engineered matter model. Their barriers can be very small. Long-lived quantum branches, coherent preparation, nonspherical stability and clock backreaction need separate physics.

[Loading the shell with an interior mass](interior-clock-mass/README.md) gives the first two derivatives of the energy at each equilibrium and their effect on the predicted revival.

## Clock control and the next-time prediction

Let $H|n\rangle=n\Delta E|n\rangle$, $n=0,\ldots,7$, and give the clock initial pure amplitudes $\sqrt{w_n}$ with $w_n=s\delta_{n0}+(1-s)/8$, $0\le s\le1$. Choose $T\Delta E/(28\hbar)=2\pi/8$. Compare branches over the same exterior stationary-time interval. The assumed controlled evolution is $\sum_j|j\rangle\langle j|\otimes\exp(-ik_j Ht/\hbar)$. Any independent shell phases must be calibrated at recombination. Interior clocks can measure the lapse by comparison with an outside reference. Local curvature throughout the common flat interior vanishes.

After tracing out the clock, entry $(i,j)$ of the shell density is multiplied by $\sum_n w_n e^{in(k_j-k_i)t\Delta E/\hbar}$. For an integer $a\ge0$ and $t=aT$, the finite Fourier sum gives
$$
G_{ij}(aT)=s+(1-s)\,\mathbf{1}_{8\mid a(i-j)} .
$$
At $T$ the reduced channel is exactly $s\rho+(1-s)\Delta(\rho)$ on arbitrary input densities. For a pure real seed it reproduces the chapter's $\Omega$ at $\eta=1-s$. For $s<1$ the marker Gram ranks at $T,2T,4T,8T$ are $8,4,2,1$. Indeed the $8/\gcd(a,8)$ distinct blocks correspond to the residues of $ai$ modulo eight and their reduced Gram has positive diagonal contrast $1-s$ when there is more than one class. At $2T$, paths four labels apart regain their full coherence. At $8T$, every path pair does.

With $s=1/2$, an adjacent-pair Ramsey fringe of unit initial visibility has visibility **one at $8T$** with the persistent clock. Interacting with a fresh identical clock in each of eight intervals gives **$1/256$**. Use the same preparation, phase reference, independently calibrated contrast and readout in both runs. Drawing a classical energy label $n$ once with probabilities $w_n$ and applying the corresponding diagonal shell phase reproduces the persistent-clock reduced channel at every time. Drawing a new label at each step reproduces the reset case. Shell-only revivals diagnose this temporal memory. They leave the nature of the clock record undetermined.

## A joint readout

Use a uniform coherent shell input and the specified pure clock at $s=1/2$. At $T$, after known local basis and phase changes, the joint state is $\sum_n\sqrt{w_n}|n,n\rangle$, with amplitudes $3/4$ at zero and $1/4$ at the other seven labels. Measure the probability $C_Z$ of matching labels in this Schmidt basis and $C_X$ of matching labels in a Fourier basis on one side and its conjugate on the other. The model predicts $C_Z=1$ and $C_X=(\sum_n\sqrt{w_n})^2/8=25/32$. A classical mixture of the same eight correlated labels gives $C_Z=1$ and $C_X=1/8$.

For independent trusted measurements every separable state satisfies $C_Z+C_X\le1+1/8$. To see this, the two matching-outcome projectors have product $|\Phi_8\rangle\langle\Phi_8|$ for $|\Phi_8\rangle=\sum_n |n,n\rangle/\sqrt8$, by Fourier orthogonality. Thus their sum is bounded by $I+|\Phi_8\rangle\langle\Phi_8|$ and the squared overlap of a product state with $\Phi_8$ is at most $1/8$. This test requires coherent shell recombination, independent clock measurements and control of common preparation or measurement leakage. Attribution to gravity further requires excluding other path-dependent interactions. The conditional unitary supplies no preparation of a superposition of metrics and no self-consistent quantum stress tensor. No shell or joint-clock data are supplied by the replay.

Run `python3 experiments/quantum-geometry/replay/world-operator-shell-clock.py` to check the material margins and all clock entries in exact rational and eighth-root arithmetic. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/995)

A [moving shell with conserved surface stress](interior-clock-mass/timed-shell.md) reproduces all seven clock-gap coherences on a fixed time grid and makes a different prediction at a common-radius midpoint.

A [binary readout of the central clock](interior-clock-mass/shell-clock-bit.md) resolves shell-index parity with probability 0.9330 at four intervals. At the same hold the first four radii and last four give identical clock ensembles.
