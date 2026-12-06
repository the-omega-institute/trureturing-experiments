# How many prepared shell histories reproduce independent dephasing?

The [autonomous scalar shell](scalar-shell.md) encodes a finite clock history in its prepared scalar position. A single clock observed only at the last time loses information about that history. An observer who keeps each output clock can test a stronger statement. Here each conditional source history produces unitary clock phases, and the source receives no new randomness or information from clock interventions. The target applies $W_s(\rho)=s\rho+(1-s)\Delta\rho$ independently in each of $n$ intervals, in the same eight-label basis, with $0<s<1$.

## The exact cost at finite precision

Prepare the uniform pure clock $|+\rangle=\sum_{j=0}^7|j\rangle/\sqrt8$ afresh each interval and keep the outputs. The target output has product spectrum $p^{\otimes n}$, where $p_0=(1+7s)/8$ and $p_1=\cdots=p_7=(1-s)/8$. Given a prepared program the stored output is pure, so a mixture of $m$ programs has rank at most $m$. Its support projector has probability one for the simulator. For the target its probability is at most the sum of the $m$ largest eigenvalues: in the eigenbasis the projector's diagonal entries lie in $[0,1]$ and sum to at most $m$. Thus the trace distance (half the trace norm) is at least the omitted probability $t_m$. This is also a lower bound on the worst observable discrepancy over all interventions.

Draw a string of Fourier phases $2\pi j/8$ with probabilities $p^{\otimes n}$. In each interval the chosen phase acts on level $\ell$ as $e^{2\pi i j\ell/8}$. The exact mixture implements the target, and the pure stored outputs for distinct strings are orthogonal. Keep just the $m$ most probable strings and renormalize. This changes the classical string law by total variation $t_m$. Any adaptive experiment with arbitrary clock controls at interval boundaries is a common processing of that classical label and the same measurement operations, so its outcome discrepancy is at most $t_m$. The rank witness attains this value. A finite family of such strings can be encoded in disjoint field intervals as in the scalar shell. Nothing in this comparison requires access to the program itself.

Consequently $m_{\min}$ at tolerance $\epsilon$ is the smallest list carrying probability at least $1-\epsilon$. Exact reproduction needs $8^n$ histories. At $s=3/8$, zero has weight $29/64$ and every other phase $5/64$. For $\epsilon=0.05$:

| Stored clocks | Fewest prepared histories |
|---:|---:|
| 2 | 56 |
| 4 | 2,754 |
| 8 | 5,794,485 |
| 10 | 290,228,316 |

The exact Shannon entropy required of a **discrete** initial program is at least $nH(p)$, attained by the independent phase strings, or 2.528922935 bits per interval here. To see the lower bound, form the matrix whose columns are the normalized conditional output vectors multiplied by the square roots of their probabilities. Its adjoint times itself has those probabilities on the diagonal, and its nonzero eigenvalues equal those of the average output. Concavity of Shannon entropy under diagonal mixing proves the bound (or apply finite truncation for a countable program with finite entropy). The finite-$n$ list sizes use the full product spectrum. [Schumacher, *Quantum coding*](https://doi.org/10.1103/PhysRevA.51.2738)

## A continuous initial field coordinate

An arbitrary real number can store many labels. Suppose an independent calibration restricts the sole variable initial coordinate $\varphi_0$ to an interval of width $W$ and bounds the trace-distance change of the conditional stored-clock state per unit field by $K$ on that interval. Other initial data are fixed. Partition the interval into $m$ equal cells and replace each occupied cell by its midpoint. The simulated average output changes by at most $KW/(2m)$. Applying the rank test to the midpoint mixture shows
$$
 KW\ \ge\ \max_{m\ge1} 2m(t_m-\epsilon) .
$$
This is a necessary lower bound on the product of calibrated field range and sensitivity. It makes no assertion that the lower bound is attainable under a specified material action, or that the number of bits fixes a thermodynamic energy cost.

For phase functions $\theta_i(\varphi_0)$ acting on the fresh clock in each interval, a bound $|\theta_i'|\le\kappa$ throughout the range gives $K\le\sqrt{21n/4}\,\kappa$. Indeed the uniform clock has number variance $21/4$. The squared projective speed of the pure product state is the sum of the individual variances times $\theta_i'^2$. Its trace distance along a field interval is bounded by the integrated speed. At eight intervals the rank test at $m=2,330,175$ implies $KW>506,971$, or $\kappa W>78,200$ radians. A source model with sufficiently small independently established range and phase sensitivities is thereby excludable even with a continuous initial field. Checking only the eight prepared field values supplies no bound between them. The stored-clock protocol presumes trusted preparations, a common phase reference, and coherent storage. Constructing the optimal joint measurement for a general unknown alternative may be experimentally demanding.

Run *python3 experiments/quantum-geometry/interior-clock-mass/scalar_program_size.py*. The replay calculates integer multiplicities and exact rational tails, then directly enumerates all strings for up to three clocks. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1191)
