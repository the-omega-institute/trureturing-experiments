# Critical-rate Walsh whitening with a fixed first measurement

Use one partially pinched specimen with eight Walsh labels and $n$ independently prepared copies of the side state for its true spin. Retain the assumptions of the joint-operation result, including fixed $0<\eta<1$ and distinct full-rank side states $\sigma_0,\sigma_1$ exchanged by a unitary involution $U$. First measure the entire side register with one fixed POVM. The specimen decoder then uses its classical outcome. Let $S_n^{\mathrm{first}}(\epsilon_n)$ be the best worst-label success subject to conditional trace distance at most $\epsilon_n$ for each label. [Research issue #1120](https://github.com/the-omega-institute/trureturing-experiments/issues/1120) · [Joint-operation result](../walsh-critical-side-clock/README.md)

For $-\log\epsilon_n=nD+\sqrt n\,\xi+o(\sqrt n)$, the limit is
$$
\lim_{n\to\infty} S_n^{\mathrm{first}}(\epsilon_n)
=\min\bigl(1,\eta+(2-\eta)p_\xi\bigr),
\qquad p_\xi=1-\Phi(\xi/\sqrt V).
$$
Here $D=D(\sigma_0\Vert\sigma_1)$, $V>0$ is their directed relative entropy variance, and $\Phi$ is the standard normal distribution function. A fixed first measurement followed by a specimen decoder defines a joint instrument, so the joint result gives the upper bound.

## One fixed POVM

Put $P=1-\eta/2$, $Q=\eta/2$, $L=P/Q$, and $\gamma=3(\eta/8)(1-1/L)$. Reserve $m\to\infty$ preliminary side copies with $m=o(\sqrt n)$ and use $d=n-m$ copies for the data test. On the preliminary block the symmetric majority measurement has effects $M_0,M_1$ for its two guesses. Its probability of guessing zero is $m_A\to1$ under $\sigma_0^{\otimes m}$ and $m_B\to0$ under $\sigma_1^{\otimes m}$. The side involution swaps the two effects. [Symmetric majority measurement](../walsh-repeated-side-clock/README.md)

Fix $0<p<p_\xi$. On the data block, choose an effect $E_0$ of exact power $p$ under $\sigma_0^{\otimes d}$ and minimum type-II probability $b_d=\beta_d(p)$ under $\sigma_1^{\otimes d}$. A minimizing effect has exact power since scaling lowers its type-II probability whenever its power exceeds $p$. Use $E_1=U^{\otimes d}E_0(U^{\otimes d})^\dagger$ for guess one. At this power, second-order quantum Stein testing gives $b_d=o(\epsilon_n)$ because $p<p_\xi$ and $d=n-o(\sqrt n)$. [Ke Li, Theorem 2](https://arxiv.org/abs/1208.1400) · [Tomamichel and Hayashi](https://arxiv.org/abs/1208.1478)

The fixed side POVM consists of the four effects
$$
M_g\otimes E_g,\qquad M_g\otimes(I-E_g),\qquad g\in\{0,1\}.
$$
They are positive and sum to identity. The outcome records the guess $g$ and the test result. After the specimen's Walsh measurement, flip the measured spin with probability $\alpha$ only if it equals $g$ and the test passed. A flip chooses a uniform spectator. On a nonflip with spin equal to $g$, reject with probability $\beta$. Every other trial retains the measured label. All choices after the first POVM use classical data.

## Exact balance and conditional error

For a measured specimen spin of zero, let $a=m_Ap$ and $b=m_Bb_d$. The flip probabilities under the two true spins are $\alpha a,\alpha b$. The corresponding retain probabilities are
$$
k_A=1-\beta m_A-\alpha(1-\beta)a,\qquad
k_B=1-\beta m_B-\alpha(1-\beta)b .
$$
The side involution exchanges the roles for measured spin one. For true spin zero the unnormalized masses on its matching and opposite spin are $Pk_A+Q\alpha b$ and $P\alpha a+Qk_B$.

Choose an interior target $\eta<T<\min(1,2Q+2Pp_\xi)$ and then choose $p$ with $(T/2-Q)/P<p<p_\xi$. Set
$$
\beta=\frac{1-T}{1-T/2},\qquad
\alpha=\frac{P(1-\beta m_A)-Q(1-\beta m_B)}{(2-\beta)(Pa-Qb)}.
$$
This makes the two spin masses equal. As $n\to\infty$, $\alpha\to(T/2-Q)/(Pp)\in(0,1)$, so the probabilities are legal eventually. The total success $T_n=2(P\alpha a+Qk_B)$ tends to $T$.

The opposite-spin block is uniform because original noise is uniform over spectators and a flip randomizes the spectator. In the matching-spin block the three wrong-spectator entries have equal surplus over the target. The total unnormalized miss mass is $3(\eta/8)(k_A+\alpha b)$. Subtracting $3(\eta/8)/P$ times the matching-spin mass leaves $\gamma\alpha b$. Dividing by $T_n$ gives the conditional trace distance, since the correct label has the compensating deficit and the opposite-spin block is exact. Thus the distance is $\gamma\alpha b/T_n=o(\epsilon_n)$. Taking $T$ up to the limiting upper bound proves the formula.

If $p_\xi>1-1/(2P)$, choose $p$ strictly between those two values and set $T=1$, so $\beta=0$. Then $\alpha$ tends to $(1/2-Q)/(Pp)<1$, the balance still holds, and every trial succeeds for all sufficiently large $n$. If $p_\xi=1-1/(2P)$, the interior construction gives success tending to one by taking $T\uparrow1$. The two protocols' limiting efficiencies agree while their finite-copy optima can differ. [Finite-copy separation](../walsh-quantum-side-clock/README.md)

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-critical-fixed-first/walsh_critical_fixed_first.py
~~~

At $\eta=1/2$, the replay uses the binomial side states of the repeated-register experiment and 33 preliminary plus 151 test copies. It checks the four effects and the decoder probabilities on every pair of counts, then verifies exact balance and the conditional error on all eight specimen labels. It exercises nominal interior success $2/3$ and exact unit success with $\beta=0$. The numerical display rounds the rational values after verification.
