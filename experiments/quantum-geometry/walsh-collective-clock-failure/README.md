# Sharp attempt thresholds for retained-failure Walsh whitening

The maximal square-root completion of the controlled clock transport supplies, per attempt and conditional on the original Walsh spin $s$, the flagged state
$$
\omega_s=p\,\sigma_s\oplus(1-p)\,|f_s\rangle\langle f_s|.
$$
The success state $\sigma_s$ is full rank and the failed state is pure. Write $c=|\langle f_0,f_1\rangle|$. The two herald probabilities are equal. In the shear family of interest, $0<p,c<1$ at every finite offset $x$, and each flag sector admits a unitary involution exchanging the two states. The first sector contains the carried-clock qubit and the second contains the failed-clock qubit. The experiment supplies $N$ fresh independent attempts controlled by one original classical Walsh eigenlabel before specimen pinching. Conditional on that label, the input after pinching is one specimen and the product $\omega_s^{\otimes N}$. Clock operations can read the flags and access both kinds of quantum output. [Research issue #1150](https://github.com/the-omega-institute/trureturing-experiments/issues/1150) · [Heralded transport](../heralded-clock-transport/README.md) · [Retained failure instrument](../walsh-retained-clock-failure/README.md)

The joint access model allows any deterministic quantum channel on the specimen and attempted clocks. The fixed side-first model applies one POVM to all attempted clocks, keeps only its classical outcome, and then processes the specimen. Both must output the exact spin-whitened state for every label. Put $P=1-\eta/2$, $Q=\eta/2$, and $k=(P-1/2)/P$, where $0<\eta<1$. The joint threshold is $1-[p+(1-p)c^2]^N\ge k$. For fixed side-first access the threshold is that unambiguous discrimination of the flagged product states can identify either spin with probability at least $k$.

## Exact whitening forces unambiguous spin flips

Measure the input and dephase the output in the product Walsh basis. The input and every target are already diagonal there. Any joint channel on this ensemble now gives side-register POVM effects for every measured specimen label, since the adjoint channel maps each output basis effect to a positive operator and completeness is preserved. After reading the specimen, the classical spin and spectator postprocessing in the side-first model is obtained by processing one fixed side POVM.

Average the channel over independent spectator permutations within each specimen spin. These permutations act simultaneously on the input and output, taking the targets to their corresponding relabeled targets. The average preserves both access models. For the true spin $s$ and a measured spin $s$, let $a_s$ be the probability of retaining both spin and spectator and $b_s$ the probability of retaining spin but changing to one specified different spectator. These probabilities are conditional on the side state for true spin $s$. For this spin, the matching-spectator contrast in the input is $1-\eta$ times the contrast of a single labeled basis input. Uniform backgrounds give equal output probabilities across spectators. The target contrast is $(1-\eta)/(2P)$, so $a_s-b_s=1/(2P)$. If $g_s$ is the probability of a flip into spin $s$ given measured spin $1-s$ under the same true spin, the output spin mass obeys
$$
\frac12=P(a_s+3b_s)+Qg_s=\frac12+4P b_s+Qg_s .
$$
Both $b_s$ and $g_s$ vanish as probabilities on the side state for true spin $s$. The proof uses positivity and permits these outcome effects to act on its kernel. Thus a measured spin must flip with probability $k$ when it equals the true spin and with probability zero otherwise. Conversely, these flip probabilities suffice. Retain the measured spectator when keeping the spin and choose it uniformly when flipping. The matching spin then has mass $P(1-k)=1/2$ and its original conditional spectator law. The opposite spin has mass $Q+Pk=1/2$ and a uniform spectator. This is the full target for every label. [Walsh inputs and targets](../walsh-state-selected-clock/README.md)

## Joint threshold

The flip effect for measured spin $s$ must have zero probability under the side state for $1-s$. An effect with zero expectation on a positive state vanishes on its support. The maximal effect satisfying the condition is the projector onto the orthogonal complement of that support. Flags make the side states block diagonal. In a pattern with $m$ failures, the successful positions span their whole space. The projection of $f_s^{\otimes m}$ onto $f_{1-s}^{\otimes m}$ has squared norm $c^{2m}$. Born's rule gives conditional maximum flip probability $1-c^{2m}$, including zero in the all-success sector. The binomial average gives
$$
J_N=1-[p+(1-p)c^2]^N.
$$
The two spin-dependent kernel projections can be applied after reading the specimen. Scaling each by $k/J_N$ realizes the required flips whenever $J_N\ge k$.

## A single side-register measurement

Under a fixed side POVM, the two flip effects are classical postprocessings of the same measurement. Averaging the postprocessing over spectators makes its conditional flip probabilities depend only on the measured spin and the POVM outcome. Refine the outcomes to give both possible flip decisions. For any original outcome with conditional flip probabilities $u_0,u_1$, sample the pair of decisions independently with marginals $u_0,u_1$. This preserves both flip effects. The common-flip outcome has probability zero under either true spin, since it would imply a wrong flip. Assign it to the inconclusive outcome. The other two flip outcomes give a three-outcome unambiguous discrimination POVM. Conversely, any such POVM with identification probability at least $k$ for each spin can be followed by the specimen flip rule with a separate calibration for each true-spin outcome. Conjugate the POVM by the product of the supplied spin-swapping involutions and interchange its two conclusive outcomes. Averaging it with the original POVM makes both identification probabilities equal to the former mean. Maximizing the mean therefore gives the sharp common threshold.

Reading the flag pattern first preserves all outcome probabilities through block diagonal compression. The all-success pattern has full support for both states, so its inconclusive probability must be one. For a pattern with $m>0$ failures, put $C=c^m$ and write $\rho_0,\rho_1$ for the two normalized product states on the successful positions. The two support isometries $J_s$ map a successful-position vector $v$ to $v\otimes f_s^{\otimes m}$. Phases can be chosen so that $J_0^\dagger J_1=CI$. With $W=(J_0\ \ J_1)$,
$$
W^\dagger W=\begin{pmatrix}I&CI\\CI&I\end{pmatrix}.
$$
This Gram matrix is positive definite. Compressing the three effects by $W$ gives
$$
B_0=\begin{pmatrix}I-T&0\\0&0\end{pmatrix},\qquad
B_1=\begin{pmatrix}0&0\\0&I-S\end{pmatrix},\qquad
B_{?}=\begin{pmatrix}T&CI\\CI&S\end{pmatrix}.
$$
The zero blocks follow from vanishing on the entire wrong support. These are also sufficient. If the blocks are positive and sum to $W^\dagger W$, then $(W^{-1})^\dagger B_y W^{-1}$ defines complete positive effects on the joint support span, with the inverse taken on that span. Use the identity on its orthogonal complement for the inconclusive effect. This gives the physical POVM for any admissible blocks. [Unambiguous discrimination of two density operators](https://arxiv.org/abs/quant-ph/0304179)

The diagonal blocks obey $T,S\le I$. Since $C>0$, positivity of $B_{?}$ implies $T>0$. The Schur complement is $S\ge C^2 T^{-1}$, so $C^2 I\le T\le I$. The objective for equal prior weights is increasing in $S$. Thus the optimal conditional inconclusive probability is
$$
\min_{C^2 I\le T\le I}
\frac12\left(\operatorname{Tr}(\rho_0T)+C^2\operatorname{Tr}(\rho_1 T^{-1})\right).
$$
The compact feasible set includes the minimizing effect. Averaging these conditional inconclusive probabilities over the common flag law and subtracting from one gives the optimal probability $F_N$ for the fixed side-first threshold $F_N\ge k$.

## Closed expression at the commuting midpoint

For $x=0$ the successful clocks have a common eigenbasis in which their probabilities are $(3/4,1/4)$ and $(1/4,3/4)$. The herald and failed-state overlap are $p=(9-\sqrt{17})/7$ and $c=1/\sqrt{17}$. Pinch the pair $T,S$ in the common product eigenbasis before minimization. This preserves the Gram off-diagonal block $CI$, feasibility and both trace terms. Each common eigenoutcome with weights $a,b$ now contributes half the minimum of $at+bs$ with $t,s\le1$ and $ts\ge C^2$. Set $s=C^2/t$ and minimize over $C^2\le t\le1$. The unconstrained stationary point is $t=C\sqrt{b/a}$. Clipping it gives the three likelihood-ratio branches
$$
G_C(a,b)=
\begin{cases}
a C^2+b & b/a<C^2,\\
2C\sqrt{ab} & C^2\le b/a\le C^{-2},\\
a+b C^2 & b/a>C^{-2}.
\end{cases}
$$
The formulas agree at equality. For $m>0$ failures, set $d=N-m$ and $C=17^{-m/2}$. Among the $d$ successes, the product eigenoutcomes with $j$ occurrences of the first eigenvector have weights $a=3^j/4^d$, $b=3^{d-j}/4^d$, and multiplicity $\binom{d}{j}$. The exact inconclusive probability is
$$
1-F_N=p^N+
\sum_{m=1}^N \binom{N}{m}(1-p)^m p^{N-m}
\frac12\sum_{j=0}^{N-m}\binom{N-m}{j}\,
G_{17^{-m/2}}\left(\frac{3^j}{4^{N-m}},\frac{3^{N-m-j}}{4^{N-m}}\right).
$$
With $N\le3$ every positive-failure term uses the middle branch and the expression simplifies to $p^N+[p\sqrt{3}/2+(1-p)c]^N-(p\sqrt{3}/2)^N$. At $N=4$ both outer branches occur with $m=1$, since the extreme likelihood ratios are $27$ and $1/27$, beyond the cutoffs $17$ and $1/17$. [Two-state unambiguous discrimination with unequal weights](https://myreadingroom.library.pitt.edu/objects/Aad6WevQePYmxtcFqSFbbT)

The repeated measurement from the earlier experiment has conclusive probability $R_N=1-[p+(1-p)c]^N$. At $N=2$, the one-success and one-failure sector improves its single-sector inconclusive probability from $c$ to $c\sqrt{3}/2$. The successful clock tells the fixed POVM which of the two unambiguous outcomes to favor. The full capacities are $R_2\approx0.406699$, $F_2\approx0.420431$, and $J_2\approx0.489432$. Each capacity is nondecreasing in $N$ because the operation can ignore further attempts. Comparing with the required flip probabilities certifies the minimum attempt counts.

| Pinching strength $\eta$ | Required flip probability $k$ | Joint | Collective side first | Repeated measurement |
|---:|---:|---:|---:|---:|
| $2/3$ | $1/4$ | 1 | 2 | 2 |
| $2/7$ | $5/12$ | 2 | 2 | 3 |
| $2/11$ | $9/20$ | 2 | 3 | 3 |

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-collective-clock-failure/walsh_collective_clock_failure.py
~~~

The replay checks the midpoint parameters from the carried matrices and evaluates the grouped expression with rational enclosures for square roots. It independently enumerates the flag strings and successful eigenoutcomes, verifies positive Gram blocks for the weighted two-state measurements, and supplies matching dual bounds for all three likelihood-ratio branches. It certifies the strict finite-copy thresholds and reconstructs the eight deterministic output rows for each attainable protocol in the table.
