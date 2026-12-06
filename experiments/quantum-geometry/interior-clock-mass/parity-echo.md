# What must a thermal shell absorb to suppress a clock echo?

A bounded energy detector and a phase-referenced Ramsey measurement can test whether one persistent mechanical mode accounts for a clock's loss of contrast. In the example below, the detector clips at six oscillator quanta. A measured increase of at most 0.10 quanta implies a signed echo of at least **0.36875**. Fresh pinching with a separately measured single-step coherence of $3/8$ gives **0.140625**. The numbers are predictions for repeated preparations, with no shell data used. [Finite clock histories and revivals](finite-clock-process.md)

## A clock swap and a bounded detector

Prepare an independently characterized radial mode with number probabilities $p_n=(1-q)q^n$, $0<q<1$, in the energy basis of a harmonic reference of angular frequency $\omega$. Its mean occupation is $\bar n=q/(1-q)$. Let one logical clock branch implement $V=e^{-i\pi N}$ during a half period, $N|n\rangle=n|n\rangle$. Let the other branch implement an arbitrary fixed unitary $U$ on that same mode. The reference is the free evolution of the mode prepared in its equilibrium coordinates. Prepare the clock coherently, hold for a half period, exchange the two labels, and repeat the hold. Each history sees each branch once. Calibrate phases and contrast against the control sequence, and read the **signed in-phase Ramsey component**.

The two histories produce $VU|n\rangle$ and $UV|n\rangle$. Tracing their overlap over the initially thermal mode gives
$$
C=\sum_{m,n}p_n |U_{mn}|^2(-1)^{m-n}=1-2P_{\rm odd}.
$$
Here $P_{\rm odd}$ is the probability for a change of oscillator number by an odd integer in a separate application of $U$. The echo is real at the calibrated half period. With $V=e^{-i\phi N}$ the same histories measure the characteristic function of the number change, up to complex conjugation set by the chosen Ramsey phase. Work interferometry under a cyclic reference Hamiltonian provides the underlying identity. [Dorner et al.](https://doi.org/10.1103/PhysRevLett.110.230601)

In matched single-branch trials read $N_K=\min(N,K)$ before the drive on fresh preparations and after one $U$ on another set. Let $Q_K$ be the final minus the initial mean of this bounded readout. It is measured in quanta. A detector that reports all numbers above $K$ as $K$ measures this quantity directly. The unbounded mean excitation increase $Q$ equals energy supplied to the bare mode divided by $\hbar\omega$ when both means exist.

## Bound and attainable detector threshold

Write $T_{mn}=|U_{mn}|^2$. Its rows and columns sum to one. At any cut $k$ the unweighted sum of entries from $n\le k$ to $m>k$ equals the sum from $n>k$ to $m\le k$. Each sum equals $k+1-\sum_{m,n\le k}T_{mn}$. After weighting each entry by its initial $p_n$, denote the two sums by $A_k$ and $B_k$. Every downward transition starts with probability at most $q p_k$ and every upward one with probability at least $p_k$. Thus $B_k\le q A_k$. With $c_q=(1-q)/(1+q)=1/(2\bar n+1)$,
$$
Q_K=\sum_{k=0}^{K-1}(A_k-B_k)
\ \ge\ c_q\sum_{k=0}^{K-1}(A_k+B_k)
=c_q\,\mathbb E\big|\min(m,K)-\min(n,K)\big|.
$$
An odd jump changes the clipped number by at least one unless both endpoints are at or above $K$. The probability of that exception is bounded by the measured thermal tail $q^K$. Consequently
$$
\operatorname{Re}C\ge 1-2q^K-2Q_K/c_q .
$$
The bound also respects $C\ge-1$. Taking all cuts for finite final mean gives $Q\ge c_q(1-C)/2$. The clipped version needs no assumption on the final high-energy tail. An experimental rejection can compare an upper confidence limit on the signed echo to the lower bound obtained from an upper confidence limit on $Q_K$ and the allowed thermal calibration interval.

For **even** $K$, pair the levels $(0,1),(2,3),\ldots$. Below $K$ rotate each pair by the same angle, with jump probability $x$. At and above $K$ exchange the levels in every pair. This unitary has $P_{\rm odd}=q^K+(1-q^K)x$ and $Q_K=c_q(1-q^K)x$. It attains every nontrivial point of the clipped bound as $x$ runs from zero to one. These rotations establish sharpness over all conditional unitaries. Realization by a particular mechanical force needs its own control calibration.

At $q=1/2$ and $K=6$, fresh independent pinching with single-step retention $s=3/8$ predicts $C=s^2=9/64$ for the swap echo. A unitary on the independent thermal mode needs $Q_K\ge53/384$ to reproduce it. At equality it needs $Q=55/384$ in this construction. Diagonal phases applied to the incoming levels preserve the energy readout and the echo. The replay sets these phases so the same unitary gives single-step magnitude exactly $3/8$. Thus the example can match both clock observations at the stated clipped cost. If the measured $Q_K$ is at most $1/10$, the predicted lower limit is $59/160$. It is enough to use the two histories and separate energy trials. Matching a clock record at one holding time alone allows other processes.

## Two shell response laws at half a period

* For a branch-dependent constant force difference, assume common radial inertia and stiffness and the same equilibrium reference state before both preparations. Write the driven propagator as $U=e^{i\chi}D(\alpha)V$. In oscillator units $Q=|\alpha|^2$. The single-step magnitude is $s_{\rm force}=e^{-(2\bar n+1)Q/2}$ and the signed echo is $e^{-2(2\bar n+1)Q}=s_{\rm force}^4$. The fixed-mass thin-shell energy gives a candidate force difference which must include the support work when applied to an apparatus. [Branch force and quadrature calibration](shell-record.md)
* For the centered pressure-supported quench, a branch can change both radial inertia and stiffness while keeping the equilibrium radius fixed. A quadratic Hamiltonian in the common displacement and momentum with no linear term preserves oscillator parity. Hence $[U,V]=0$ and $C=1$, even when the radial variance changes. The pressure slopes and the prepared canonical packet are independent inputs. [Pressure quench and predicted variances](pressure-quench.md)

The protocol assumes a product thermal preparation, one relevant mode, identical conditional dynamics in both holds, and a clock-only exchange with negligible duration or a calibrated action. Timing errors, another mode, or a branch-dependent impulse from a support change the two ordered histories. Mode-resolved spectroscopy, thermometry and conditional energy readout determine whether those assumptions apply. Neither the conditional-unitary bound nor a Ramsey signal by itself identifies gravity as the source of the drive.

Run `python3 experiments/quantum-geometry/interior-clock-mass/parity_echo.py` from the repository root to replay the complex histories, all six-level permutations and the clipped-energy endpoint example. [Registered experiment](https://github.com/the-omega-institute/trureturing-experiments/issues/1143)

With two projective number measurements, [three thermal jump frequencies](three-thermal-frequencies.md) can distinguish a fixed oscillator unitary from a randomly chosen pulse even at finite readout precision.
