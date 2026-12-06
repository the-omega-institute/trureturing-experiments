# One-copy Walsh discrimination with a state-selected spin clock

For eight equally likely Walsh inputs under computational-basis partial pinching, assign each pinched state its determinant-one spin clock and express the resulting Born states in a supplied common frame. The optimal one-copy probability of recovering the original label is
$A_\eta=(8-7\eta)/[8(2-\eta)]$ for $0<\eta\leq1$. A separately supplied perfect clock mark raises it to $A_\eta+1/8$ for $0<\eta<1$. At full pinching both readouts give $1/8$. These scores use the finite $\mathbb C^2\otimes\mathbb C^4$ model. [Experiment #1031](https://github.com/the-omega-institute/trureturing-experiments/issues/1031)

## Effective Born states

Use the same fixed spin/spectator factorization, phase convention, product Walsh basis, and POVM coordinates for every label $a=(s,t)$, where $s$ is the spin Walsh label and $t$ is the spectator Walsh label. The common representation sends the metric $h_a$ of each input to the usual inner product by its positive square root, with no further label-dependent unitary. The frozen one-copy result for the original state $\rho_a=(1-\eta)|s,t\rangle\langle s,t|+\eta I_8/8$ gives $1-7\eta/8$ before whitening. Here $|s,t\rangle$ denotes a product Walsh vector. [Frozen Walsh result](https://github.com/the-omega-institute/trureturing/pull/40541)

The spin marginal $\sigma_s$ has eigenvalue $p=1-\eta/2$ on Walsh line $s$ and $q=\eta/2$ on the other. Its unique positive equivariant determinant-one metric is $h_s=\sqrt{pq}\,\sigma_s^{-1}$. Applying $h_s^{1/2}\otimes I_4$ on both sides of $\rho_a$ and normalizing gives the effective state $\widetilde\rho_a$. The trace before normalization is $2\sqrt{pq}$, so the $(u,v)$ diagonal entry divides the corresponding original weight by twice the spin marginal's eigenvalue on $u$. Every effective state is diagonal in the common product Walsh basis. [Proof of the clock rule](../state-selected-spin-clock/README.md)

| Outcome $(u,v)$ relative to input $(s,t)$ | Weight in $\widetilde\rho_{s,t}$ |
| --- | --- |
| $u=s,\ v=t$ | $A_\eta=(8-7\eta)/[8(2-\eta)]$ |
| $u=s,\ v\ne t$ | $B_\eta=\eta/[8(2-\eta)]$ |
| $u\ne s$, any $v$ | $1/8$ |

Each effective spin marginal is $I_2/2$. In the observed spin branch matching $s$, the spectator distribution favors $t$ when $\eta<1$. In the other branch it is uniform.

## Optimal measurement with and without the mark

For any POVM $\{M_a\}$, let $m_{a|u,v}=\langle u,v|M_a|u,v\rangle$. These are nonnegative real numbers with $\sum_a m_{a|u,v}=1$. Since the states are diagonal, the score is $\frac18\sum_{u,v}\sum_a m_{a|u,v}(\widetilde\rho_a)_{(u,v),(u,v)}$. For each outcome the inner sum is bounded by the largest weight among eligible labels. This maximum is attained by a diagonal POVM that measures the fixed Walsh basis and reports a maximizing label.

With the clock hidden, the maximum for each outcome is $A_\eta\geq1/8\geq B_\eta$. Reporting the full observed label attains $A_\eta$ on every input. If the mark reveals the exact metric in the supplied frame, it determines $s$ for $\eta<1$ because $p\ne q$. With that mark the four possible spectators are equally likely. The four observed labels with $u=s$ have maximum $A_\eta$, and the other four have maximum $1/8$. Dividing their sum by four gives $A_\eta+1/8$. An attaining rule uses the observed spectator for $u=s$ and guesses the spectator uniformly for $u\ne s$. This gives the same conditional success on every input label.

At $\eta=1$, both metrics are $I_2$ and every effective state is $I_8/8$. The mark has a single value, so the marked probability is also $1/8$, even though its limit from $\eta<1$ is $1/4$. A separate copy of the original spin label would still carry a bit at $\eta=1$ and would give $1/4$ under that different assumption. As $\eta\to0^+$, the hidden and marked optima tend to $1/2$ and $5/8$. The clock eigenvalues $\sqrt{q/p}$ and $\sqrt{p/q}$ tend to zero and infinity. At $\eta=0$ the spin marginal is rank one, where the positive equivariant metric is undefined.

## Operational scope

The marked result assumes a classical value supplied by preparation or a side channel. A single fixed positive linear map on the pinched quantum input cannot realize this whitening on the eight-label ensemble for $0<\eta<1$. Both the original and effective uniform ensembles average to $I_8/8$, so any such map would be unital. Positivity would then send $\rho_a\succeq\eta I_8/8$ to an output with the same lower bound, yet $\widetilde\rho_a$ has eigenvalue $B_\eta<\eta/8$.

The same lower-eigenvalue gap excludes a fixed positive linear map $\Lambda$ with a postselected success branch $\Lambda(\rho_a)=p_a\widetilde\rho_a$ of nonzero total weight. For each $a=(s,t)$ use the Walsh outcome $f(a)=(s,t\mathbin{\mathrm{xor}}1)$, which has weight $B_\eta$ in $\widetilde\rho_a$. Positivity gives $p_a B_\eta\geq(\eta/8)\langle f(a)|\Lambda(I_8)|f(a)\rangle$. Since $f$ is a permutation and $\sum_a\rho_a=I_8$, summing gives $B_\eta\sum_a p_a\geq(\eta/8)\sum_a p_a$, a contradiction.

The whitening rule itself gives different results when mixing and calibrating in opposite orders. Take two opposite spin labels with the same spectator label $t$. Their equal mixture has spin marginal $I_2/2$, so its calibrated probability of spectator $t$ is $1-3\eta/4$. Whitening the original labels individually and then averaging gives $A_\eta+1/8$. Their difference is $3(1-\eta)^2/[4(2-\eta)]$.

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-state-selected-clock/walsh_state_selected_clock.py
~~~

The replay constructs the eight matrices in computational coordinates, conjugates them into the real Walsh basis, and checks all off-diagonal entries, effective weights, clock-mark classes, and attaining scores with rational arithmetic. It also verifies the eigenvalue obstruction and the mixing gap. The replay includes rates near each endpoint and full pinching. For example, at $\eta=4/7$ the hidden and marked optima are $7/20$ and $19/40$.
