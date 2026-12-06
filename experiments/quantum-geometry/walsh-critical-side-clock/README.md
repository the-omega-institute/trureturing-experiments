# Critical-rate success in approximate Walsh whitening

Use the common Walsh representation with one specimen and $n$ side copies. For true label $a=(s,t)$, the input is $\rho_a\otimes\sigma_s^{\otimes n}$, where $\rho_a=(1-\eta)|a\rangle\langle a|+\eta I_8/8$, $s$ is the spin label, and $0<\eta<1$. The two side states are distinct, finite dimensional, full rank, and exchanged by a unitary involution $U$. Let $S_n(\epsilon_n)$ be the supremum of the worst-label success of joint CP trace-nonincreasing maps whose normalized successful specimen outputs are within trace distance $\epsilon_n$ of the respective whitened targets. [Research issue #1111](https://github.com/the-omega-institute/trureturing-experiments/issues/1111) · [Whitening model and first-order bounds](../walsh-approximate-side-clock/README.md)

Write $D=\operatorname{Tr}[\sigma_0(\log\sigma_0-\log\sigma_1)]$ and $V=\operatorname{Tr}[\sigma_0(\log\sigma_0-\log\sigma_1-DI)^2]$. Full rank and distinctness imply $V>0$. Otherwise the squared Hermitian operator has zero expectation against a positive definite state, so $\log\sigma_0-\log\sigma_1=DI$. This would make the trace-one states equal. For a real $\xi$ and a tolerance with
$$
-\log\epsilon_n=nD+\sqrt n\,\xi+o(\sqrt n),
$$
the limiting success is
$$
\lim_{n\to\infty} S_n(\epsilon_n)=
\min\!\left(1,\eta+(2-\eta)\,[1-\Phi(\xi/\sqrt V)]\right),
$$
where $\Phi$ is the standard normal distribution function. Logarithms are natural.

## Converse

Put $P=1-\eta/2$, $Q=\eta/2$, $L=P/Q$, and $\gamma=3(\eta/8)(1-1/L)$. Let $\beta_n(p)$ be the smallest type-II error of a side-register test with power at least $p$ under $\sigma_0^{\otimes n}$. The second-order quantum Stein theorem for fixed $p\in(0,1)$ gives
$$
-\log\beta_n(p)=nD+\sqrt{nV}\,\Phi^{-1}(1-p)+o(\sqrt n).
$$
[Ke Li, Theorem 2](https://arxiv.org/abs/1208.1400) · [Tomamichel and Hayashi](https://arxiv.org/abs/1208.1478)

The spin-flip effect $F$ of the symmetrized whitening map has expectations $f_A$ and $f_B$ under $\sigma_0^{\otimes n}$ and $\sigma_1^{\otimes n}$. Symmetrization averages the unnormalized successful outputs and preserves the conditional error budget and at least the original minimum success. The finite inequalities give $\gamma f_B\le T_n\epsilon_n$ and $P f_A\ge (1/2-\epsilon_n)T_n-Q$, where $T_n$ is the averaged map's success. [Spin-flip inequalities](../walsh-approximate-side-clock/README.md)

Let $p_\xi=1-\Phi(\xi/\sqrt V)$. Any fixed testing power $p>p_\xi$ needs type-II error at least $\beta_n(p)$, which exceeds $\epsilon_n/\gamma$ for all sufficiently large $n$. Thus $\limsup_n f_A\le p_\xi$ for every sequence of admissible maps. Combining this with the success inequality gives $\limsup_n S_n(\epsilon_n)\le\min(1,2Q+2Pp_\xi)$.

## Construction with a preliminary spin guess

Fix $\eta<T<\min(1,2Q+2Pp_\xi)$ and a power $p$ strictly between $(T/2-Q)/P$ and $p_\xi$. Reserve $m\to\infty$ side copies for a preliminary guess, with $m=o(\sqrt n)$, and write $d=n-m$ for the test block size. A symmetric one-copy binary guess is the positive spectral projector of $\sigma_0-\sigma_1$ with a fair coin on its kernel. Conjugation by $U$ exchanges its two outcomes. Its correct probability exceeds $1/2$, so majority vote with fair ties gives a preliminary agreement effect $M$ with probabilities $m_A\to1$ and $m_B\to0$ under the two states. Here agreement means guessing the measured specimen spin. The probability pair applies when the measured spin is zero, and conjugating by $U^{\otimes m}$ handles spin one. [Symmetric preliminary test](../walsh-repeated-side-clock/README.md)

Use a directed Stein effect $E$ on the $d$ copies with power $p$ and type-II probability $b_d=\beta_d(p)$. Its power may be set to $p$ by scaling because the test minimizes positive type-II probability. Conjugation by $U^{\otimes d}$ handles measured spin one. Since $n-d=o(\sqrt n)$ and $p<p_\xi$, we have $b_d=o(\epsilon_n)$.

First measure the specimen in the common Walsh basis. For measured spin zero, use the flip effect $I\otimes\alpha E$ and the retain effect $(I-\beta M)\otimes(I-\alpha E)$ on the preliminary and test blocks. On a flip, change spin and draw a uniform spectator. On a retain, output the measured label. The third outcome rejects. For measured spin one, use the side involution to exchange the effects. If $0\le\alpha,\beta\le1$, these are legal operations because the sum of the flip and retain effects is at most identity. The preliminary decision can only cause rejection.

The unnormalized true-spin and opposite-spin masses for true spin zero are
$$
M_n=P(1-\alpha p)(1-\beta m_A)+Q\alpha b_d,\qquad
O_n=P\alpha p+Q(1-\alpha b_d)(1-\beta m_B).
$$
Set $\beta=(1-T)/(1-T/2)$ and solve $M_n=O_n$ by taking
$$
\alpha=
\frac{P(1-\beta m_A)-Q(1-\beta m_B)}
     {Pp(2-\beta m_A)-Qb_d(2-\beta m_B)}.
$$
This tends to $(T/2-Q)/(Pp)\in(0,1)$, so the instrument is legal for sufficiently large $n$. Its success $T_n=2O_n$ tends to $T$, and the two output spin masses are each $T_n/2$ exactly.

The opposite-spin entries are uniform. The total normalized surplus on the three true-spin misses is $\gamma\alpha b_d/T_n$, and the correct entry has the opposite difference. To see this, the unnormalized miss mass is $3(\eta/8)$ times the sum of the true-spin retain probability and the opposite-spin flip probability. Subtracting $(3\eta/(8P))M_n$ leaves exactly $\gamma\alpha b_d$. The trace distance therefore equals $\gamma\alpha b_d/T_n=o(\epsilon_n)$. These protocols give a limit inferior at least every such $T$, including arbitrarily close to one when the formula saturates. If $p_\xi>1-1/(2P)$, the deterministic rule also gives unit success for all sufficiently large $n$. [Deterministic rule](../walsh-approximate-side-clock/README.md)

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-critical-side-clock/walsh_critical_side_clock.py
~~~

The replay uses $\eta=1/2$ and the rational side laws $(2/3,1/3)$ and $(1/3,2/3)$. It checks the effect sums at every preliminary and test count, the exact spin balance, success on all eight labels, and the trace-distance identity. The finite results give the achieved success for each block size. The asymptotic formula uses the analytic second-order theorem.
