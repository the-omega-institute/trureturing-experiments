# Deterministic Walsh whitening with retained clock failures

A maximal heralded clock transport has two outputs. In the fixed-distortion shear family, the failed clock from the square-root completion is a pure state that depends on the true Walsh spin. A fixed measurement of finitely many attempted clocks can use these failure outputs to implement exact deterministic whitening. The experiment uses one original classical Walsh eigenlabel and fresh, independent base clocks under that label's control before specimen pinching. The pinched specimen and the attempted clock registers are product states conditional on the original label. [Research issue #1137](https://github.com/the-omega-institute/trureturing-experiments/issues/1137) · [Heralded transport](../heralded-clock-transport/README.md) · [Fixed-distortion family](../walsh-fixed-clock-distortion/README.md)

## Herald and failure state

Use $h=\operatorname{diag}(1,3/4)$, $\rho=h/\operatorname{Tr}h$ and $z_0=-1/2+ix,\ z_1=1/2+ix$ for real $x$. Write $N(z)=\begin{pmatrix}1&z\\0&1\end{pmatrix}$ and $A_s=(N(z_s)^{-1})^\dagger$. The carried form is $g_s=A_shA_s^\dagger$ and the successful clock is $\sigma_s=g_s/(2+x^2)$. Their common trace is $2+x^2$, and the relative return parameter $q$ stays $4/3$.

Set $u=x^2+1/4$ and $\Delta=\sqrt{u(u+4)}$. The Gram matrices and their common eigenvalues are
$$
G_s=A_s^\dagger A_s=
\begin{pmatrix}1+u&-z_s\\-\overline{z_s}&1\end{pmatrix},
\qquad
\lambda_\pm=\frac{2+u\pm\Delta}{2}.
$$
Their trace is $2+u$ and their determinant is one. Both fixed-spin weights $\operatorname{Tr}(\rho G_s)$ are $4(2+x^2)/7$. The maximal uniform herald probability of the specified congruences is
$$
p=\frac{4(2+x^2)}{7\lambda_+}.
$$
Each successful branch is proportional to $X\mapsto A_sXA_s^\dagger$ on all inputs $X$. Its rank-one Choi matrix forces any successful Kraus representation to have the same aggregate scalar multiplying that congruence. Trace nonincrease requires that scalar to be at most $1/\lambda_+$, attained by the single Kraus operator $K_s=A_s/\sqrt{\lambda_+}$. The spin-controlled Kraus operators use these blocks in the true Walsh spin basis and act as the identity on the spectator. Since $\lambda_+<2+u$, $p>32/63$ for every $x$. Dividing $\lambda_+$ by $u$ and taking $u\to\infty$ gives $p\to4/7$. At $x=0$ the exact value is $64/[7(9+\sqrt{17})]$.

Pin the failure instrument to the single Kraus block $L_s=(I-K_s^\dagger K_s)^{1/2}$, with the positive square root and its output kept. If $F_s$ is the bottom eigenprojector of $G_s$, then
$$
I-K_s^\dagger K_s=\frac{\Delta}{\lambda_+}F_s,
\qquad
L_s=\sqrt{\frac{\Delta}{\lambda_+}}F_s.
$$
The top eigenspace has zero failure weight. Full rank of $\rho$ gives $0<p<1$, and the failed clock conditioned on spin $s$ is exactly $F_s=L_s\rho L_s^\dagger/(1-p)$. Replacing that output with a common state gives a different failure channel even though the herald probability is the same.

The expression $F_s=(\lambda_+ I-G_s)/\Delta$ and $|z_1-z_0|=1$ give
$$
\operatorname{Tr}(F_0-F_1)^2=\frac{2}{\Delta^2},\qquad
c^2=\operatorname{Tr}(F_0F_1)=1-\frac{1}{u(u+4)},
$$
where $c$ is the modulus of the two failure vectors' overlap. Thus $0<c<1$ for every finite $x$, and $c^2=1/17$ at $x=0$.

## Fixed side-first measurement and exact output

On failure, use the two unambiguous identification effects
$$
E_s=\frac{I-F_{1-s}}{1+c}
$$
and the inconclusive effect $I-E_0-E_1$. The sum of the two rank-one complements has eigenvalues $1\pm c$, so the inconclusive effect is positive. Under $F_s$, $E_{1-s}$ has probability zero and $E_s$ has probability $(1-c^2)/(1+c)=1-c$. The measurement on each flagged attempt has three outcomes. It returns the corresponding spin if a failure effect identifies it and returns inconclusive on all successful clocks and inconclusive failures. This is a fixed POVM on the flag and the clock and can run before reading the specimen. [Two-state unambiguous discrimination](https://arxiv.org/abs/quant-ph/0007063)

Take $N$ independent attempts and report one identified spin when at least one attempt identifies it. The other outcome is inconclusive. The identification probability on either spin is
$$
d_N=1-\bigl[p+(1-p)c\bigr]^N.
$$
All conclusive outcomes equal the true spin. Write $P=1-\eta/2$ and $Q=\eta/2$ for the spin masses of the pinched specimen when $0<\eta<1$. Let $k=(P-1/2)/P$. Choose finite $N$ with $d_N\ge k$. Read the specimen in the product Walsh basis. When the measured spin equals an identified spin, flip it with probability $k/d_N$ and choose a uniform spectator for the flipped outcome. Otherwise retain the measured label. The specimen and clock attempts are independent conditional on the original label, so the true-spin part of the input is retained with probability $1-k$ at each spectator. Its mass is $P(1-k)=1/2$. The opposite-spin part has a uniform spectator and receives additional uniform mass, for a total of $Q+Pk=1/2$. These are precisely the two input spectator distributions with their spin masses reset to $1/2$, which gives the full target row for every Walsh label. There is no rejection outcome. Joint access permits the same operation. [Pinched Walsh inputs and targets](../walsh-state-selected-clock/README.md)

## Erasing the failed clock

If the flag is retained and the quantum output on failure is erased, each attempted clock instead supplies $\omega_s=p\sigma_s\oplus(1-p)|e\rangle\langle e|$, with a one-dimensional erasure sector. For $N$ fresh attempts the side input is $\omega_s^{\otimes N}$. Each such input is full rank on its direct-sum space, and the involution on the successful clocks extends by the identity on the erasure sector. Therefore the optimal exact success approaches $\eta$ and its deficit exponent is $D(\omega_0\Vert\omega_1)$. The repeated-register second-order result uses $V(\omega_0\Vert\omega_1)$. [Repeated exact success](../walsh-repeated-side-clock/README.md) · [Second-order success with a fixed POVM](../walsh-critical-fixed-first/README.md)

The log-likelihood operator is $(\log\sigma_0-\log\sigma_1)\oplus0$ because both flag weights are common to the two spins. The mean and second uncentered moment thus get multiplied by $p$. In terms of the information quantities $D,V$ for a successful clock, those per independent attempt are
$$
D_{\rm erased}=pD,\qquad V_{\rm erased}=pV+p(1-p)D^2.
$$
Both vanish along the fixed-$q$ family as $|x|\to\infty$, even though the herald probability has a positive limit.

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-retained-clock-failure/walsh_retained_clock_failure.py
~~~

The replay multiplies Gaussian rational Gram matrices and checks their spectral and overlap identities. It bounds the positive radicals with rational endpoints verified by squaring. The three fixtures are at $\eta=1/2$, so $k=1/3$. Each uses a scaled version of the same POVM with a certified rational conclusive probability per attempt. Scaling preserves the zero probability of wrong identification and positivity of the inconclusive effect.

| $x$ | $c^2$ | Conclusive probability per attempt in the replay | Attempts for exact output |
|---:|---:|---:|---:|
| 0 | $1/17$ | $9/40$ | 2 |
| 1 | $89/105$ | $13/400$ | 13 |
| 2 | $545/561$ | $627/100000$ | 65 |

At each fixture the replay verifies the full output transition on all eight labels in rational arithmetic. It also verifies that even the unscaled measurement falls short of $k$ with one fewer attempt, for this repeated measurement and flip rule. It reuses the earlier logarithm enclosures to bound the erased information quantities.
