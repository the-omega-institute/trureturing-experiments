# Can the same shell modes produce both the fringe loss and the measured phase?

Prepare two clocks with identical force differences on a stationary passive set of independent harmonic modes. Repeat the sudden hold from the same initial thermal state for durations $0,\Delta,\ldots,N\Delta$. Measure the one-transfer visibility $V_k>0$ and the unwrapped two-clock conditional phase $\Theta_k$. The duration of each run is fixed independently of the measurement result. A time-independent direct mixed energy adds a linear phase. The question is whether the **same stationary forces** explain both time series. A single bin of the chapter's pinching model gives a visibility multiplier but does not specify these forces.

## Positive moments from measurable differences

In each mode put $u_j=\omega_j\Delta>0$, let $n_j\ge0$ be its thermal occupation and $A_j\ge0$ its force coefficient, proportional to the square of the force divided by its inertia and $\omega_j^3$. With $L_k=-\log V_k$, the harmonic hold gives

$$
 L_k=\frac12\sum_j A_j(2n_j+1)(1-\cos ku_j),\qquad
 \Theta_k=\beta k+\sum_j A_j(ku_j-\sin ku_j).
$$

The same formulas integrate against a nonnegative mode distribution whenever the signals are finite. Here $\beta$ is a constant direct phase per step. The visibility must isolate the common radial contribution or include separately characterized noise. An independently calibrated exponential visibility factor adds a nonnegative diagonal term to the moment matrix. A waveform that changes with the chosen hold duration can produce a different response. [Two-shell forces and radial records](https://github.com/the-omega-institute/trureturing-experiments/blob/b413745e2a891a76ea7ccbb9076308176bd1e54b/experiments/quantum-geometry/interior-clock-mass/released-shell-clock.md) · [Related multiqubit quantum-noise spectroscopy](https://doi.org/10.1103/PhysRevA.95.022121)

Extend $L_{-k}=L_k$, $\Theta_{-k}=-\Theta_k$ as algebraic symmetries. Define $\delta^2 f_k=f_{k+1}-2f_k+f_{k-1}$ and $C_k=\delta^2 L_k+i\delta^2\Theta_k/2$. Then

$$
 C_k=\sum_j A_j(1-\cos u_j)\big[(n_j+1)e^{iku_j}+n_je^{-iku_j}\big].
$$

The constant direct rate has dropped out. For all $N$ measured holds the matrix $T_{ab}=C_{a-b}$ for $a,b=0,\ldots,N-1$ must be positive semidefinite. Each exponential contributes a positive rank-one matrix. Thus any vector with negative quadratic form gives an observable inconsistency with the model. The test uses both clock quadratures and the sign convention for their relative phase.

## Sharp finite-horizon test

Suppose $V_k=s^k$ for $k=0,\ldots,N$, with $\ell=-\log s\ge0$, and $\delta^2\Theta_k=d$ for $k=1,\ldots,N-1$, $N\ge2$. The matrix has diagonal $2\ell$ and entries $+id/2$ below and $-id/2$ above it. The normalized vectors $(1,z,\ldots,z^{N-1})/\sqrt N$ with $z=e^{i(2j+1)\pi/N}$ are orthonormal. Summing the geometric series in each row with $z^N=-1$ gives their eigenvalues
$$
 \lambda_j=2\ell+\frac d2\cot\frac{(2j+1)\pi}{2N}.
$$

Consequently the exact attainable interval, when the spectrum and constant direct rate are free, is
$$
 |d|\le4\ell\tan\frac{\pi}{2N}.
$$

For sufficiency choose ground-state modes of positive frequencies $u_j/\Delta=(2j+1)\pi/(N\Delta)$ with $A_j=\lambda_j/[N(1-\cos u_j)]$. A zero-weight mode may be omitted. Spectral decomposition gives all target moments. Since $L_0=0$ and $C_0=2L_1$, integrating the second differences restores $L_k=k\ell$. The free $\beta$ matches the first phase and fixes the rest. This is attainability over unrestricted passive harmonic modes. A particular shell's measured spectrum, force strengths, temperature and available direct phase can narrow the interval. Prescribing nonzero $d$ forever at exactly fixed per-bin retention is inconsistent with this family.

## Two separately calibrated force strengths

If the two clocks couple differently to the same modes, separately measure $L^A_k$ and $L^B_k$. In a mode let $f_A,f_B$ be real signed amplitudes in the normalization in which $A=f_i^2$ for a single clock. In the mixed phase use $f_A f_B$. Write $T_i$ for the real Toeplitz matrix of $\delta^2L^i_k$, and $H$ for the real antisymmetric matrix with entries $\delta^2\Theta_{a-b}/2$. The observable block matrix
$$
 \begin{pmatrix}T_A&iH\\ (iH)^\dagger&T_B\end{pmatrix}
$$
is positive semidefinite. Indeed the full clock-indexed spectral matrix $Q$ is a sum of rank-one positive matrices built from $f_i e^{\pm iku_j}$ and the nonnegative thermal weights. Complex conjugation followed by multiplication on both sides by $S=\operatorname{diag}(I_N,-I_N)$ preserves positivity. The displayed observable is $(Q+S\bar Q S)/2$. The unknown real cross and imaginary single-clock entries cancel.

For $L^A_k=k\ell_A$, $L^B_k=k\ell_B$ and constant second phase difference $d$, Fourier diagonalization now gives two-by-two blocks with diagonal $(2\ell_A,2\ell_B)$ and cross entry $(d/2)\cot[(2j+1)\pi/(2N)]$. Their determinants yield the sharp bound
$$
 |d|\le4\sqrt{\ell_A\ell_B}\tan\frac{\pi}{2N}.
$$
For positive losses start with the single-clock construction at $\ell=\sqrt{\ell_A\ell_B}$, use the same force directions, and multiply its amplitudes by $(\ell_A/\ell_B)^{1/4}$ for A and the reciprocal factor for B. All target time differences follow. If either loss is zero, $d=0$ and the other clock can couple to its own modes. The bound covers mode-dependent relative signs without requiring access to the common source.

## Where seven holds change the answer

Take $s=3/8$ and $d=1$ radian for the second difference of the sampled phase. Six holds permit up to $1.051249625$ rad, and seven permit only $0.895471506$ rad. These numbers refer to the same $\Delta$ and use the sample at time zero as well. At $N=7$ the last Fourier vector gives a normalized quadratic form $-0.228984628$.

Suppose the simultaneous errors of the measured $L_k$ and unwrapped $\Theta_k$ relative to those target curves are each at most 0.005, with the zero-time values fixed. The diagonal perturbation is at most 0.010. Each off-diagonal perturbation has magnitude at most $4(0.005)+2(0.005)$. The row sum is at most $0.190$ and the measured witness still excludes the model. If phases are measured only modulo $2\pi$, possible integer lifts require examination. For this example every positive moment matrix requires $|\delta^2\Theta_k|\le 2C_0\le4(\ell+0.005)$ from a two-by-two minor. Only the lift near one radian satisfies this condition given the stated phase error. Arbitrary individual phase errors modulo $2\pi$ within 0.005 of the target can first be represented near that target, after which the same second-difference check applies.

At the last time the target visibility is only $(3/8)^7\simeq0.001043$. An absolute error of 0.005 in the log requires a visibility error of roughly $5.2\times10^{-6}$ there. The numeric example specifies a falsifiable measurement precision. No laboratory data are fitted. A failed test can exclude this common equilibrium harmonic source while leaving the one-clock pinching law and other source dynamics open.

Run `python3 experiments/quantum-geometry/interior-clock-mass/clock_noise_response.py` from the repository root. The replay reconstructs 68 vacuum spectra including both sharp endpoints for $N=2$ through 18, checks the positive-frequency and negative-frequency contributions of three asymmetric thermal modes, and evaluates the seven-hold error margin. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1252)

When the individual force strengths have calibrated total budgets, three holds also constrain the overlap of the two clocks' active spectra. Different marginal losses can then force zero cross response or a finite extra resource cost for a measured phase. [Joint resource test and two-mode boundary](joint-clock-budget.md)

When a separate spectrum and temperature measurement resolve the mechanical band, a [stable two-shell test](bandlimited-clock.md) uses the first three holds to predict the fourth visibility.
