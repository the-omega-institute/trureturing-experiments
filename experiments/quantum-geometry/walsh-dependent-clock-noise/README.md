# Retained-clock noise with identical single-clock marginals

Three noise models on the failed clocks give the same single-clock depolarizing channel. In one rational four-attempt fixture, the optimal deterministic joint whitening error is zero with a shared Pauli draw, of order $\delta^4$ with independent draws, and of order $\delta$ with one shared replacement event. The difference comes from the joint failed-clock states seen by the whitener. [Research issue #1249](https://github.com/the-omega-institute/trureturing-experiments/issues/1249) · [Retained failure instrument](../walsh-retained-clock-failure/README.md) · [Independent noise rates](../walsh-critical-noise-tiers/README.md)

## Same marginal channel

Use the retained square-root completion before pinching. As in the independent model, the original classical Walsh spin $s$ controls $N$ fresh clock attempts. The flag law is independent across attempts conditional on the spin. Each attempt has success probability $p$ and failure probability $q=1-p$ for either spin. In a pattern with $m$ failures, retain the full-rank successful states $\sigma_s^{\otimes(N-m)}$. Before noise, the failed clocks have state $|f_s\rangle\langle f_s|^{\otimes m}$. After the flags are produced, apply one of these channels to the failed positions.

- Independent noise applies the qubit channel $\mathcal D_\delta(X)=(1-\delta)X+\delta\,\operatorname{Tr}(X)I/2$ independently to each failed clock.
- The shared replacement event replaces all failed clocks by $I/2^m$ with probability $\delta$ and otherwise preserves them.
- The shared Pauli draw chooses one $P\in\{I,X,Y,Z\}$ with weights $(1-3\delta/4,\delta/4,\delta/4,\delta/4)$ and applies $P^{\otimes m}$ to the failed clocks.

In all three models the receiver gets the flags and the clock outputs, with the noise draw private. Each clock's marginal channel is $\mathcal D_\delta$, since averaging all four Pauli conjugations is complete depolarization. This also holds for an arbitrary joint input to the failed positions, by taking its reduced density after the channel. We use $0<\delta\le1$. [Correlated Pauli channels](https://arxiv.org/abs/quant-ph/0107052)

## Shared Pauli projection

Fix the Pauli frame using the two input rays together. Choose $f_0=|0\rangle$ and $f_1=a|0\rangle+b|1\rangle$ with $a=\sqrt t$, $b=\sqrt{1-t}$, and $t=|\langle f_0,f_1\rangle|^2\in(0,1)\setminus\{1/2\}$. This is one fixed basis for both spin hypotheses. Since every noise weight is positive, each noisy failure state has support equal to the span of the orbit $\{(P f_s)^{\otimes m}:P\in\{I,X,Y,Z\}\}$. The support is invariant under every $P^{\otimes m}$. Hence for a given true spin the weight outside the opposite support is the same on each of its four orbit vectors and is independent of $\delta$.

The exact deterministic whitening reduction requires a flip of measured spin $s$ with probability $k=(1-\eta)/(2-\eta)$ under true spin $s$ and zero under true spin $1-s$. This continues to hold for correlated flagged states because the specimen is independent of the flagged outputs given the original label. For joint processing the maximal flip effect with zero wrong-spin weight is the projection onto the kernel of the opposite flagged state. Each nonempty pattern contributes its own orthogonal projection. The full-rank success factors multiply the opposite failed support by the entire success space. The all-success pattern gives zero directed flip weight. Each of the two separate effects can be scaled to attain a common $k$ up to the smaller directed capacity. [Exact spin-flip reduction](../walsh-collective-clock-failure/README.md)

For $m\ge1$, the spin-zero orbit consists of the endpoint tensors $|0\rangle^{\otimes m}$ and $|1\rangle^{\otimes m}$ up to phases. The spin-one orbit spans the degree-$m$ symmetric tensors of the signed pairs $(a,\pm b)$ and $(b,\pm a)$. For $m\le3$, this orbit fills the symmetric space. In detail, the sign sums and differences separate the even and odd weights of the computational words. If a parity has two possible weights $j,j+2$, the ratio of the swapped and original coefficients changes by a factor $(a/b)^4$ between the two weights. Both coefficients are nonzero, and $a\ne b$, so the two orbit vectors projected into that parity are linearly independent. A parity with one weight is spanned by a single nonzero projection. Thus the true spin-zero orbit lies in the opposite support for every pattern with at most three failures.

At $m=4$, the odd-weight sector is again spanned. In the even-weight sector use the normalized weight-two Dicke vector $D_2$ and the two endpoint combinations $g_\pm=(|0000\rangle\pm|1111\rangle)/\sqrt2$. Bit complementation gives the spin-one orbit a nonzero component along $g_-$, and in the span of $(g_+,D_2)$ its component is the single ray with coordinates
$$
\left(\frac{t^2+(1-t)^2}{\sqrt2},\sqrt6\,t(1-t)\right).
$$
The even sector contains the spin-zero vector $|0000\rangle=(g_++g_-)/\sqrt2$. Its weight outside the spin-one orbit is therefore
$$
L_0=\frac{6r^2}{(1-2r)^2+12r^2},
\qquad r=t(1-t).
$$
In the opposite direction, the spin-one vector has squared projections $t^4$ and $(1-t)^4$ onto the two endpoint tensors. Its outside weight is $L_1=1-t^4-(1-t)^4$. The smaller of $L_0,L_1$ gives the common contribution. This argument only uses covariance within each Pauli orbit. It allows different calibrations for the two measured spins.

## A four-attempt separation

Take the shear fixture at $x^2=1/60$, giving $p=121/175$ and $t=31/256$. The directed weights at four failures are
$$
L_0=\frac{145951875}{1622461448},
\qquad
L_1=\frac{865576575}{2147483648}.
$$
The sharp four-attempt joint capacity is $q^4L_0$. Indeed the spin-zero directed capacity receives contributions from the all-fail sector alone, while spin one can already reach $q^4L_1>q^4L_0$ using that same sector. Any positive common threshold is infeasible with at most three attempts. Choose $k=1/2000$ via the specimen pinching $\eta=1998/1999$, independently of the clock preparation. Then $k<q^4L_0$. On the all-fail flag, scale the two opposite-support projections by $k/(q^4 L_s)$, keep the measured spectator when retaining spin, and choose a uniform spectator for a flip. All eight outputs are exact at every positive $\delta$ in the model. [Rational shear parameters](../walsh-critical-noise-tiers/README.md)

Independent noise gives full support under either spin at every positive $\delta$. Its tier-four capacity at zero noise is $q^4(1-t)^4>k$ and its tier-five capacity is zero. The independent noise result gives optimal error $\Theta(\delta^4)$ as $\delta\downarrow0$. An explicit upper witness uses the product of the four wrong-spin complement rays in the all-fail sector. Its unscaled correct and wrong conditional probabilities in that sector are $[(1-\delta)(1-t)+\delta/2]^4$ and $(\delta/2)^4$.

For the shared replacement event, write $\lambda>0$ for the smaller minimum eigenvalue of the two success states. In a pattern with $m\ge1$ failures the wrong state dominates $\delta 2^{-m}\lambda^{N-m}$ times the identity, and therefore dominates that multiple of the correct density operator. In the all-success sector the same bound holds with coefficient $\lambda^N$, without a replacement event. For example, the common lower factor $\delta\,2^{-N}\lambda^N$ holds in every sector for $0<\delta\le1$. The flag weights are common across spins, so the two full flagged states satisfy the same operator inequality in both directions. Thus a flip effect with correct acceptance tending to $k>0$ has wrong acceptance at least a positive constant times $\delta$. The approximate spin-flip reduction bounds wrong acceptance by a constant times the worst-label error. This proves a linear lower bound for small $\delta$. The noiseless four-failure projector witness also gives a linear upper bound. Its signal remains above threshold for sufficiently small $\delta$ and its only wrong contribution is $\delta/16$ in the all-fail sector before scaling. The optimal error is therefore $\Theta(\delta)$ in this model. [Approximate spin-flip reduction](../walsh-depolarizing-failures/README.md)

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-dependent-clock-noise/walsh_dependent_clock_noise.py
~~~

The replay checks the orbit ranks and verifies both four-failure projection weights with exact Gram matrices. It verifies the single-clock action on all Pauli basis directions and replays all eight output rows at three positive rational noise strengths. The correction probabilities enforce the same correct-spin flip threshold in all three models. The observed trace-distance bounds for the two noisy witnesses have the sharp powers proved above.
