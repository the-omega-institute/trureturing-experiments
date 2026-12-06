# Error tolerance in whitening with repeated side registers

Use one partially pinched specimen and $n$ independent copies of its side state in the eight-label Walsh model. For true label $a=(s,t)$ the input is $\rho_a\otimes\sigma_s^{\otimes n}$, where $\rho_a=(1-\eta)|a\rangle\langle a|+\eta I_8/8$ in the common Walsh basis and $0<\eta<1$ is fixed. The two side states are distinct, full rank, and exchanged by a unitary involution. After a fixed joint CP trace-nonincreasing operation, compare each normalized successful output to its unflagged whitened target in trace distance. Let $S_n(\epsilon_n)$ be the best worst-label success under an error budget $\epsilon_n\to0$. [Research issue #1101](https://github.com/the-omega-institute/trureturing-experiments/issues/1101) · [Exact repeated-register benchmark](../walsh-repeated-side-clock/README.md)

Write $D=D(\sigma_0\Vert\sigma_1)$. If $\limsup_n -(\log\epsilon_n)/n<D$, then $S_n(\epsilon_n)=1$ for all sufficiently large $n$. If $\liminf_n -(\log\epsilon_n)/n>D$, then $S_n(\epsilon_n)\to\eta$. Use $-\log 0=+\infty$. The strict regimes compare the tolerance with the directed quantum Stein exponent. The exact full-rank success limit is $\eta$, while an orthogonal side mark permits success one at zero error.

## Necessary spin discrimination

Let $P=1-\eta/2$, $Q=\eta/2$, $L=P/Q$, $b=\eta/8$, and $\gamma=3b(1-1/L)>0$. In the target, the true spin has mass $1/2$ and the three true-spin wrong-spectator outcomes have total mass $3b/(2P)$. Let $A=\sigma_0^{\otimes n}$ and $B=\sigma_1^{\otimes n}$.

Dephase the output in the common Walsh basis and compress the adjoint map to each diagonal input specimen block as in the joint-register reduction. Average the maps over spectator permutations and over the global specimen spin flip combined with the side involution. A normalized output of this average is a mixture of the relabeled normalized outputs, weighted by their original success traces. Convexity preserves the trace-distance budget, and the common success $T$ of the averaged operation is at least the original minimum. [Joint-register reduction](../walsh-quantum-side-clock/README.md)

After the average, for measured spin zero let $K$ be the sum of successful output effects retaining spin and $F$ the sum flipping it. Spectator symmetry makes the effects independent of the measured spectator and $K+F\le I$. For measured spin one the two effects are their conjugates by the side involution. Put $k_A=\operatorname{Tr}(AK)$, $f_A=\operatorname{Tr}(AF)$, and define $k_B,f_B$ using $B$. For true spin zero the unnormalized masses satisfy
$$
T=P(k_A+f_A)+Q(k_B+f_B),\qquad
M=Pk_A+Qf_B,\qquad
W\ge 3b(k_A+f_B).
$$
Here $M$ is the true-spin mass and $W$ is its wrong-spectator part. The inequality uses the uniform contribution of the white noise to all spectators and the nonnegative signal contribution to $W$. It implies $W-(3b/P)M\ge\gamma f_B$. The effect with weight one on true-spin misses, weight zero on the correct label, and weight $3b/P$ on the opposite spin has target expectation $3b/P$. Its expectation gap on the normalized output is $[W-(3b/P)M]/T$. Trace distance bounds that gap above. Also, the opposite-spin mass $T-M\ge(1/2-\epsilon_n)T$ has at most $Q$ from the originally opposite spin. These two observations give
$$
\gamma f_B\le T\epsilon_n,\qquad
P f_A\ge(1/2-\epsilon_n)T-Q .
$$

If success remains above $\eta$ by a fixed amount along a subsequence, then $F$ tests $A$ against $B$ with power $f_A$ bounded below by a positive constant. The fixed-power Stein converse bounds the type-II exponent of $f_B$ by $D$, including along that subsequence. The first inequality rules this out when the tolerance has a strictly larger exponential rate. Thus $\limsup_n S_n(\epsilon_n)\le\eta$ in that regime. The exact protocol gives limit inferior at least $\eta$.

## Deterministic construction

Set $a_*=1-1/(2P)$. Choose a fixed power $p\in(a_*,1)$ and a directed Stein test $E$ of power at least $p$ with type-II error $\beta_n(p)$. For sufficiently large $n$, this error tends to zero and $\operatorname{Tr}(AE)-\operatorname{Tr}(BE)/L\ge a_*$. Scale $E$ down to an effect $F$ satisfying $f_A-f_B/L=a_*$. Measure the specimen in the common Walsh basis, then use $F$ for spin zero and its side-conjugate for spin one. On acceptance of that effect flip the measured spin and choose a uniform spectator. On the complementary outcome keep the measured label. Both branches return an output.

The true-spin mass is $P(1-f_A)+Qf_B=1/2$. The opposite-spin weights are all $1/8$. Each true-spin miss has excess $b(1-1/L)f_B$ over its target, and their total excess equals the shortage on the correct label. Hence the trace distance is exactly $\gamma f_B\le\gamma\beta_n(p)$ on each label. The direct Stein exponent proves feasibility for every tolerance of strictly smaller exponential rate than $D$. [Hiai and Petz, direct bound](https://doi.org/10.1007/BF02100287) · [Ogawa and Nagaoka, Theorem 2](https://arxiv.org/abs/quant-ph/9906090)

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-approximate-side-clock/walsh_approximate_side_clock.py
~~~

The replay uses $\eta=1/2$ and the binomial side laws from the repeated-register benchmark. At each printed copy count it constructs a deterministic rule by solving the exact gain constraint with rational masses. It checks the normalized outputs for all eight labels, the attained trace distance, and the two inequalities for two additional heralded rules. At one copy the deterministic rule has error $1/40$. The proof above gives the exponent $(\log 2)/3$ for the fixture.
