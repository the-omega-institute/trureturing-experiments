# Quantum side-register advantage for exact Walsh whitening

At pinching strength $\eta=1/2$, a fixed joint operation on the specimen and a qubit side register can achieve exact heralded whitening with worst-label success $6/25$. If the side register is measured first by a fixed POVM and only its classical outcome is kept, the optimal success is $3/20$. These probabilities concern all eight product Walsh labels in the supplied common coordinates. [Research issue #1081](https://github.com/the-omega-institute/trureturing-experiments/issues/1081)

Write the label as $a=(s,t)$, with spin $s\in\{0,1\}$ and four spectator labels $t$. The input is the product $\rho_a\otimes\sigma_s$, where $\rho_a=(1-\eta)|a\rangle\langle a|+\eta I_8/8$ and the independently prepared side states are
$$
\sigma_0=\frac15\begin{pmatrix}4&1\\1&1\end{pmatrix},
\qquad
\sigma_1=\frac15\begin{pmatrix}4&-1\\-1&1\end{pmatrix}.
$$
Both have determinant $3/25$ and are positive definite. Exactness means that the normalized successful specimen output equals the unflagged target $\tau_a$. The target has spin marginal $I_2/2$. Within each spin, its Walsh weights are the original specimen weights divided by twice the input's total mass on that spin. In the input the true spin has mass $P=3/4$ and the opposite spin has mass $Q=1/4$. Each Walsh entry contains white noise of mass $b=1/16$. [Whitening targets](../walsh-state-selected-clock/README.md)

## Reduction of arbitrary joint operations

Let $\Lambda$ be a joint CP trace-nonincreasing success map with specimen output. Dephasing its output in the common basis preserves both exactness and success. For every input specimen basis label $y$ and output label $x$, define the side-register effect
$$
E_{x|y}=(\langle y|\otimes I_2)\Lambda^*(|x\rangle\langle x|)(|y\rangle\otimes I_2).
$$
These effects are positive and $\sum_x E_{x|y}\leq I_2$. The input is diagonal on the specimen, so the output weight at $x$ is $\sum_y(\rho_a)_{yy}\operatorname{Tr}(\sigma_sE_{x|y})$. Conversely, such effects can be implemented by measuring the specimen in its common Walsh basis, choosing the side POVM from the result $y$, and preparing the output $x$ on success. The complementary side effect labels failure.

Average the joint maps over simultaneous permutations of the spectator labels. For exact maps, every relabeled unnormalized successful output is a positive multiple of the same target. Their average remains exact and its smallest success is at least the original worst-label success.

For a fixed true spin $s$, let $M$ denote the successful mass on output spin $s$ and $W$ the mass of its three wrong spectator outcomes, before normalization. Spectator symmetry makes the probability of routing measured spin $u$ to $s$ independent of the measured spectator. From measured spin $s$, its white-noise part contributes a fraction $3b/P$ of the mass it sends to spin $s$ to those three misses. Routing any signal to a wrong spectator increases $W$. From measured spin $1-s$, the specimen distribution is entirely uniform over spectators, so its contribution to $W$ is a fraction $3/4>3b/P$ of the mass it sends to spin $s$. Thus $W\geq (3b/P)M$. The target saturates this bound.

Exactness consequently forces zero side expectation for every transition from measured spin $1-s$ to output spin $s$, and for every transition within spin $s$ that changes the spectator. For the latter, apply equality to each possible true spectator $t$, so the signal visits each corresponding input basis label. Since $\sigma_s$ is positive definite and each transition effect is positive, zero expectation forces the effect to vanish. Applying this argument to both spins leaves only exact retention of the measured label. Spectator symmetry reduces its success effects to $F_0,F_1$, with $0\leq F_j\leq I_2$, one for each measured spin $j$.

## The two exact success effects

Balancing the successful probability of the two spins for each true spin requires
$$
\operatorname{Tr}(\sigma_0 F_1)=3\operatorname{Tr}(\sigma_0 F_0),\qquad
\operatorname{Tr}(\sigma_1 F_0)=3\operatorname{Tr}(\sigma_1 F_1).
$$
For a retaining instrument these balances suffice, because the success multiplier is constant over spectators at each measured spin.

The matrices $3\sigma_0-\sigma_1$ and $3\sigma_1-\sigma_0$ are positive rank one, with kernels spanned respectively by $v_-=(1,-2)^\mathsf{T}/\sqrt5$ and $v_+=(1,2)^\mathsf{T}/\sqrt5$. Thus $\operatorname{Tr}(\sigma_1F_0)\leq 3\operatorname{Tr}(\sigma_0F_0)$ and $\operatorname{Tr}(\sigma_0F_1)\leq 3\operatorname{Tr}(\sigma_1F_1)$. Combined with the balances, the two inequalities imply $\operatorname{Tr}(\sigma_0F_0)=\operatorname{Tr}(\sigma_1F_1)$. Both inequalities must be tight. A positive effect having zero trace against a positive rank-one matrix is supported on its kernel. Consequently $F_0=\alpha P_-$ and $F_1=\alpha P_+$ for one common scale $\alpha>0$, where $P_\pm=v_\pm v_\pm^\dagger$. The equality of scales follows because the matching-spin expectations of these projectors are both $4/25$. The opposite-spin expectations are both $12/25$.

Each label succeeds with probability $2P(4\alpha/25)=6\alpha/25$. A joint operation can use $\alpha=1$ by reading the specimen basis label and choosing the corresponding binary side measurement. The upper bound $\alpha\leq1$ follows from the individual effect bounds. This gives the joint optimum over all CP success maps.

## Fixed POVM first

If the side register is measured by a fixed POVM with effects $M_m$, the two effective accepting effects are $F_j=\sum_m f_j(m)M_m$, with $0\leq f_j(m)\leq1$. Here $f_j(m)$ is the accepting probability of the effective retaining instrument for measured spin $j$. The same compression and spectator averaging establish this representation, since the first POVM is common to every specimen label. The effective pair must be jointly measurable as binary effects. In one direction, from each outcome $m$ draw two bits with respective one-probabilities $f_0(m), f_1(m)$ to obtain a common four-outcome POVM. In the other direction, the first measurement can output the two bits and the decoder accepts using the bit for the measured specimen spin. This grouping also works with integrals for a POVM on a general outcome space. [Rank-one effect compatibility, Heinosaari, Kiukas and Reitzner, Proposition 10 and Example 4](https://arxiv.org/abs/1309.5248)

The common both-accept effect is dominated by $F_0$ and $F_1$. Their distinct one-dimensional supports have zero intersection, forcing that effect to vanish. The joint POVM condition is therefore $F_0+F_1\leq I_2$. Since $P_-+P_+=\operatorname{diag}(2/5,8/5)$, the condition holds exactly for $\alpha\leq5/8$. The fixed measurement with effects $(5/8)P_-$, $(5/8)P_+$, and $I_2-(5/8)(P_-+P_+)$ attains the bound. The decoder accepts if the first or second outcome agrees with the corresponding measured spin. The resulting success is $(6/25)(5/8)=3/20$.

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-quantum-side-clock/walsh_quantum_side_clock.py
~~~

The replay verifies the two positive, full-rank side states, the rank-one slack matrices and their kernels, the exact compatibility bound, and the normalized successful output on each of the eight labels for both constructions.
