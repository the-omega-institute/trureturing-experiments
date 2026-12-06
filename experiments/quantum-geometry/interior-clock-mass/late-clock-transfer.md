# Can a late-prepared source transfer coherence to a fresh clock?

Initialize the receiving clock B independently of the source and its reference R. After fixing the shell preparation, load A with one half of a trusted Bell pair RA. The apparatus can run the same two pulses on every trial. Discard A, store B, and choose the measurement bases for R and B after transfer. Equivalently, measuring R in a randomly chosen basis prepares a labeled ensemble at A, provided the apparatus receives neither basis nor outcome. Each basis prepares the same unconditioned state $I/2$ at A. Every fixed linear channel consequently gives the same unconditioned B probabilities. The observable is the correlation obtained when R and B compare their records.

## What a classical source can transmit

With an independent receiver and only classical communication across the source–receiver cut, the channel from A to B measures an effect $E_j$ and prepares a state $\sigma_j$ conditional on the complete classical history $j$. The normalized Choi state is $J=\sum_j E_j^T\otimes\sigma_j/2$. This is separable for arbitrary histories and shared classical randomness. Local feedback with many rounds preserves separability across $(RA)|B$ at every round, hence also across $R|B$ when A is discarded. Pre-shared entanglement across the cut or other quantum communication changes the benchmark. A classical field that drives the **original input clock** can preserve its coherence. In this test all readouts use a **different** clock. [Entanglement-breaking channels](https://arxiv.org/abs/quant-ph/0302031) · [A classical-channel gravitational model](https://doi.org/10.1088/1367-2630/16/6/065020)

## Two finite conditional phases

Suppose each pulse returns its mediator and supports to a common state and implements $C_\theta=\operatorname{diag}(1,1,1,e^{i\theta})$ on A,B, up to calibrated local phases. Dress the first pulse by a Hadamard on B on both sides. Apply energy-basis dephasing on A with real coherence multiplier $0\le s\le1$. Dress the second pulse $C_\phi$ by a Hadamard on A on both sides. B is initially diagonal in its energy basis with populations $(t,b)=(1-b,b)$ with $0\le b\le1/2$. If the second interaction is omitted, the first is controlled by an unchanged A label. Tracing out A then exactly implements a classical measurement of that label followed by conditional preparation of B.

Put $a=(1+e^{i\theta})/2$, $v=(1-e^{i\theta})/2$, $c=(1+e^{i\phi})/2$, $w=(1-e^{i\phi})/2$, $x=|v|^2$, $y=|w|^2$. For initial clock bit $j$, the first pulse leaves $|0,j\rangle$ unchanged and sends $|1,j\rangle$ to $a|1,j\rangle+v|1,1-j\rangle$. The second pulse applies $\left(\begin{smallmatrix}c&w\\w&c\end{smallmatrix}\right)$ on A whenever B is 1. Tracing A and averaging the two initial populations gives the normalized Choi matrix in the $R,B$ order $00,01,10,11$,

$$
2J=\begin{pmatrix}
t&0&0&h\\0&b&k&0\\0&k^*&e&d\\h^*&0&d^*&1-e
\end{pmatrix},\qquad
\begin{aligned}
 e&=t(1-x)+bx,& d&=(ta\bar v+bv\bar a)\bar c,\\
 h&=st\,\overline{vw},& k&=sb\,\bar v w .
\end{aligned}
$$

For $b>0$, partially transpose R and eliminate the positive diagonal block $\operatorname{diag}(t,b)$ of $2J^{T_R}$. The resulting two-by-two matrix has diagonal entries

$$
A=e-s^2xy\,t^2/b,\qquad B'=1-e-s^2xy\,b^2/t
$$

and off-diagonal entry $d$ with $|d|^2=(1-2b)^2 x(1-x)(1-y)$. The channel is entanglement breaking **if and only if** $A\ge0$, $B'\ge0$ and $AB'\ge |d|^2$, by the two-qubit positive partial transpose criterion. At $b=0$ the $01,10$ principal minor of $2J^{T_R}$ equals $-s^2xy$. Whenever $sxy=0$ the Choi matrix is block diagonal in R and separable. Thus every pair of nonzero phase strengths modulo $2\pi$ can in principle transfer entanglement to an initially cold clock B when $s>0$. Arbitrarily weak transfer requires arbitrarily fine readout. [Two-qubit separability criterion](https://arxiv.org/abs/quant-ph/9605038)

For two $\pi$ pulses a basis input $(i,j)$ finishes at $(j,i\mathbin{\oplus}j)$. The resulting channel dephases by $s$ and flips the output bit with probability $b$. Its smallest partially transposed Choi eigenvalue is $[b-s(1-b)]/2$. For the chapter's example $s=3/8$, a receiver population below $3/11$ preserves reference–clock entanglement. At $b=1/4$ the eigenvalue is $-1/64$. The Bell fidelity is $33/64$, above the separable ceiling $1/2$. At equality the channel is entanglement breaking. For two $\pi/2$ pulses at the same $s$ and $b=1/12$, both diagonal tests pass ($149/1024$ and $5629/11264$), while the Schur determinant is $-1462711/103809024$. Population and a single coherence bound alone can miss the transfer.

## Which pulse should carry the stronger interaction?

Write $u=xy$, $p=b(1-b)$, $z=1-2b$, and $D(x,y)=\det(2J^{T_R})$. Expanding the Schur determinant gives

$$
\begin{aligned}
D(x,y)-D(1,u)&=uz^2(1-x)[p+(1-p)s^2],\\
D(1,u)&=[b^2-t^2s^2u][t^2-b^2s^2u].
\end{aligned}
$$

At $0<b<1/2$, $B'\ge b(1-x)+x(t-b^2/t)>0$, so a negative determinant is necessary and sufficient for transmission of entanglement. At a fixed product $u$, putting the full $\pi$ pulse first and choosing $y=u$ minimizes this determinant. Thus **no angles work when $b\ge s/(1+s)$**, and both $\pi$ pulses reach every population below this boundary for $s>0$. At $b=1/2$ the Schur off-diagonal vanishes and its diagonals are nonnegative for all angles. The cold endpoint follows from the principal minor above.

This supplies a necessary hold time if both phase rates have calibrated magnitude $g=|D_E|/\hbar$, $g>0$. In the principal range $0\le\theta,\phi\le\pi$, negativity requires $\sqrt{xy}>b/(st)$. The product of sines is at most $\sin^2[(\theta+\phi)/4]$, hence the total hold time must satisfy $gT>4\arcsin\sqrt{b/(st)}$ when $0<b<s/(1+s)$. For $s=3/8$, $b=1/4$ the lower bound is $4.92384$. The angles $(2.8,2.4)$ radians already work at $gT=5.2$, with Schur determinant $-0.002718$. These bounds exclude the time needed for local controls and assume $s$ stays fixed across the compared pulse durations.

## Readout and physical scope

For the $\pi$ protocol measure $X_RX_B,Y_RY_B,Z_RZ_B$ on separate randomized trials. The Bell fidelity is $(1+\langle XX\rangle-\langle YY\rangle+\langle ZZ\rangle)/4$. At $s=3/8$, $b=1/4$ its margin of $1/64$ survives simultaneous absolute correlation errors strictly below $1/48$. For general phases, reconstruct the density matrix using trusted local Pauli measurements and propagate simultaneous errors to its partial transpose. A single common herald preceding the choices defines a subnormalized separable output under the classical null. Use unnormalized success-weighted correlations and compare their signed sum with the common success probability. Basis-dependent retention or a preparation label reaching the controller can fake a violation. For instance a controller told the preparation basis can measure A in that basis and reproduce its eigenstate at B in every trial.

Before the transfer, independently calibrate $s$ from source-only fringes. At the two $\pi$ pulses the transfer model then predicts $(\langle XX\rangle,\langle YY\rangle,\langle ZZ\rangle)=(s,-s(1-2b),1-2b)$. At $b=1/4$ and $s=3/8$ these are $(3/8,-3/16,1/2)$. Sweeping the receiver temperature tests whether the independently measured $s$ governs the transferred coherence. Ordinary source dephasing with the same multiplier gives identical data. A mixture of a classical-record channel with an unrestricted quantum path of trial fraction $\ell$ can attain Bell fidelity at most $(1+\ell)/2$. The nominal $33/64$ therefore requires at least $1/32$ contamination in this particular mixture model to explain the whole excess. Coherent parasitic coupling requires its own amplitude bound.

In the supported shell calculation, four branch energies give $D_E=E_{11}-E_{10}-E_{01}+E_{00}$ and a coherent hold would give $\theta=-D_E T/\hbar$. The two transfers $1\to3$ and $2\to4$ have an overlapping interval with nonzero quadratic cross energy. Adjacent transfers give a control with residual higher-order coupling. A physical test requires the complete energies of supports, drives and work stores, calibrated local rotations, a causal interaction interval, independent noise characterization on entangled inputs, and constraints on alternative quantum paths. An electromagnetic conditional phase of the same strength reproduces the entire circuit. Equal complete branch energies give zero phase for such a stationary hold. The relativistic calculation supplies candidate phase scales. Treating these energies as a coherent interaction and assigning the intermediate dephasing law are additional dynamics. The replay predicts probabilities for that model. [Four-level shell energies](shell-transfer-overlap.md) · [Closed-loop phase calibration and direct-interaction control](two-clock-phase.md) · [Existing shell steering and causality example](battery.md) · [Related gravitational entanglement proposal](https://arxiv.org/abs/1707.06050)

Run `python3 experiments/quantum-geometry/interior-clock-mass/late_clock_transfer.py` from the repository root. The standard-library replay evolves eight amplitudes for each component of the mixture, traces out A, compares every matrix element with the formula, and tests positivity using all 15 principal minors on 480 circuits. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1202)

The [finite-coherence hold calculation](shell-hold-linewidth.md) puts noise in the bare energy basis during each pulse and compares the required phase rate with an optical excitation in a weakly compact shell.
