# Deterministic Walsh whitening under failure depolarization

At the commuting shear midpoint, two retained clock attempts give a quadratic optimal whitening error under joint processing and a linear optimal error under a fixed side-first measurement. The gap occurs for $\eta=21/23$, where the correct-spin flip probability for exact whitening is $2/25$. The result concerns a deterministic operation and the worst-label trace distance to the eight specified targets. The estimate holds for all sufficiently small positive noise strengths. [Research issue #1203](https://github.com/the-omega-institute/trureturing-experiments/issues/1203) · [Retained failure instrument](../walsh-retained-clock-failure/README.md) · [Collective access models](../walsh-collective-clock-failure/README.md)

## Noise model and approximate spin flips

Use the maximal square-root completion and the independent attempted clocks of the retained-failure experiment. The original classical Walsh eigenlabel controls setup before the specimen is pinched. Conditional on its true spin, each attempt has the same success probability $p$, a full-rank success clock $\sigma_s$, and a pure failed clock with ray $f_s$. After the classical flag is produced, apply the spin-independent depolarizing channel on each failed clock. With $0<\delta\le1$, the failed state becomes
$$
\xi_s(\delta)=(1-\delta)|f_s\rangle\langle f_s|+\delta I/2.
$$
The success sectors and the flag law are as before. Each noise use is independent conditional on the spin. As a trace-preserving channel on the failed clock alone, this extra channel preserves the reduced control spin on the failure probe after tracing the clock. The receiver gets the pinched specimen, the flags and all the clock outputs. In the fixed side-first model, one POVM reads the flagged clocks and sends its classical output to the specimen operation.

Write $P=1-\eta/2$, $Q=\eta/2$, $\alpha=1-\eta$, and $k=(P-1/2)/P$. Dephase the output in the Walsh basis and average over the independent spectator permutations within each spin, as in the exact reduction. The input is diagonal, and contractivity and convexity ensure that these operations can only reduce the worst-label error. Trace distance of the dephased output is total variation. For the true spin $s$ and measured spin $s$, let $a$ be the probability of retaining the spin and the measured spectator, $b$ the probability of retaining the spin and changing to one specified different spectator, and $f=1-a-3b$ the total flip probability. Let $g$ be the probability of flipping from measured spin $1-s$ under true spin $s$. These are probabilities averaged over the side state. The following estimates hold for each true spin.

If the error is at most $\varepsilon$, the difference between the output probabilities for the labeled spectator and one other spectator in the true-spin sector implies $|a-b-1/(2P)|\le2\varepsilon/\alpha$. The true-spin mass differs from $1/2$ by at most $\varepsilon$, so
$$
4P b+Qg\le (1+2P/\alpha)\varepsilon,\qquad
|P(f-k)-Qg|\le\varepsilon .
$$
Thus $g=O(\varepsilon)$ and $f=k+O(\varepsilon)$, with constants depending only on $\eta$. This also proves that exact deterministic whitening at any positive $\delta$ is impossible. All the flagged side inputs then have full support. Any effect with zero wrong-spin flip probability must vanish, whereas exactness requires a positive correct-spin flip probability. [Exact spin-flip reduction](../walsh-collective-clock-failure/README.md)

## Sharp powers away from capacity boundaries

Fix a finite number $N$ of attempts and assume $p,q>0$, where $q=1-p$. In a flag pattern with $m$ failures, decompose the wrong-spin failed register into tensor subspaces indexed by $j$, the number of factors along the orthogonal ray $f_{1-s}^{\perp}$ for a flip of measured spin $s$. On the subspace indexed by $j$ the wrong-spin failure eigenvalue is $(1-\delta/2)^{m-j}(\delta/2)^j$. Include the full success-clock space in each subspace. The success state is fixed and full rank, and the flag pattern has fixed positive probability.

For each access mode, define $C_\ell$ to be the largest common correct-spin flip probability at $\delta=0$ among effects supported, in each pattern, on the union of wrong-spin subspaces indexed by $j\ge\ell$. In joint access the two spin-dependent effects are independent. In fixed side-first access they must be compatible. A parent POVM with four outcomes suffices for two binary effects. For any original POVM outcome, the two conditional flip probabilities can be encoded as the marginals of a pair of binary decisions. The fixed side-first feasible effects therefore form a compact set. The spin-swapping symmetry exchanges the two states and the two support constraints, so averaging makes the two correct-spin probabilities equal when maximizing the smaller one.

For joint access, the maximizing effects are the respective support projections. With $c=|\langle f_0|f_1\rangle|$ and $q=1-p$, the explicit capacity is
$$
C_\ell^{\rm joint}=
\sum_{m=\ell}^N\binom Nm p^{N-m}q^m
\sum_{j=\ell}^m\binom mj(1-c^2)^j c^{2(m-j)}.
$$
At zero noise the correct-spin state in a pattern has $m$ copies of its pure failed ray, hence this binomial overlap with the wrong-spin subspaces.

For an integer $1\le\ell\le N$, suppose $C_{\ell+1}<k<C_\ell$ in the access mode under consideration. Then the optimum worst-label error is $\Theta(\delta^\ell)$ as $\delta\downarrow0$. To attain the upper rate, take symmetric maximizing effects at zero noise. At positive small noise their correct-spin acceptance remains strictly above $k$. Scale both by the ratio of $k$ to that acceptance, preserving positivity and compatibility. The wrong-spin acceptance is $O(\delta^\ell)$. Keep the measured spectator when retaining spin and use a uniform spectator when flipping. At correct flip probability $k$, the sole error transfers uniform mass $Qg$ from the opposite spin to the true spin. The error is exactly $Qg$.

For the lower rate, suppose a sequence $\delta\downarrow0$ achieves $\varepsilon/\delta^\ell\to0$. In the fixed side-first mode take one convergent subsequence of the compact four-effect parent POVMs. In joint access take a convergent subsequence of the pairs of effects. Flags can be compressed to their diagonal blocks without changing any outcome probabilities. In a fixed pattern and a wrong-spin subspace with index $j\le\ell$, the side state has a uniform positive lower bound times $\delta^j$ on that subspace for $0<\delta\le\delta_0$ with fixed $\delta_0<1$. Since the wrong flip expectation is $o(\delta^\ell)$, the limit has zero trace on every such subspace. Positivity forces the effect to annihilate each of them, including the off-diagonal blocks into them. The limit still has correct flip probability $k$. This contradicts $C_{\ell+1}<k$, and proves a positive lower constant for all sufficiently small $\delta$. The argument uses strict capacity inequalities.

## Two attempts at the midpoint

At $x=0$, $p=(9-\sqrt{17})/7$ and $c^2=1/17$. For two attempts and $\ell=2$, only the both-fail pattern contributes. Each flip effect is supported on the product of the two wrong-spin orthogonal rays. The unit rays for the two flip effects have overlap $c^2$. Put $B=1-c^2=16/17$. The capacities are
$$
C_2^{\rm joint}=q^2B^2,\qquad C_2^{\rm first}=\frac{q^2B^2}{1+c^2}.
$$
For the fixed measurement, a common-click effect would have to lie in the intersection of two distinct rays and is zero. The sum of the two effects is therefore bounded by the identity. Spin symmetry gives equal weights on the rays, and the sum of their projectors has largest eigenvalue $1+c^2$. Scaling both by its reciprocal attains the stated capacity. Using the two orthogonal-ray tests on just the first attempted clock, each with weight $1/2$, certifies $C_1^{\rm first}\ge qB/2$.

At $\eta=21/23$, $P=25/46$, $Q=21/46$ and $k=2/25$. The strict inequalities are
$$
C_2^{\rm first}<k<C_2^{\rm joint},\qquad k<C_1^{\rm first}.
$$
Since $C_3^{\rm joint}=0$, the rate criterion yields the claimed quadratic and linear powers.

## Leading joint constant in the fixture

For given flip probabilities, define $x_f=f-k$, $\Delta=Qg-Px_f$, and $A=\alpha(x_f+4b)$. The output deviations at the labeled spectator, each other true-spin spectator, and each opposite-spin spectator are respectively $(\Delta-3A)/4$, $(\Delta+A)/4$, and $-\Delta/4$. The total variation is
$$
\frac{|\Delta-3A|+3|\Delta+A|+4|\Delta|}{8}.
$$
At a fixed $g$, its minimum over feasible $x_f$ and $b\ge0$ occurs at $b=0$ and $\Delta=0$. For $x_f<0$, the total variation is at least $\Delta\ge Qg$. For $x_f\ge0$, the expression is nondecreasing in $A\ge0$ at fixed $\Delta$, so choosing $b=0$ minimizes it. As $x_f$ increases, the resulting piecewise linear expression decreases up to $\Delta=0$ and increases thereafter, since $P>\alpha$. The minimum is $3\alpha Qg/(4P)$.

An error of order $\delta^2$ forces limiting joint effects to annihilate the subspaces with $j=0,1$, by the same compactness proof. For each true spin the limiting effect on the both-fail ray must have coefficient $k/(q^2 B^2)$ to give correct acceptance $k$. The wrong state has eigenvalue $(\delta/2)^2$ on that ray. It follows that $\liminf g/\delta^2\ge k/(4B^2)$. This lower bound applies along every sequence approaching the optimal error, by taking subsequences of its bounded effects.

For attainment, on the both-fail pattern use the same rank-one projection with a coefficient chosen to enforce $P f-Q g=P k$. If $B_\delta=(1-\delta)B+\delta/2$ and $d=\delta/2$, the coefficient is
$$
\frac{P k}{q^2(P B_\delta^2-Q d^2)}.
$$
This is at most one for sufficiently small positive $\delta$ by the strict joint capacity margin. The construction has $b=0$, $\Delta=0$ and attains the lower leading constant. Thus the optimal joint error $\varepsilon_{\rm joint}$ obeys
$$
\lim_{\delta\downarrow0}\frac{\varepsilon_{\rm joint}(\delta)}{\delta^2}
=\frac{3\alpha Q}{4P}\,\frac{k}{4B^2}
=\frac{18207}{14720000}.
$$

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-depolarizing-failures/walsh_depolarizing_failures.py
~~~

The replay verifies the strict zero-noise capacities with rational radical bounds. It checks positive scaling slack up to $\delta_0=1/100$ for both access modes. For three positive rational strengths it reads all eight input labels, applies the calibrated noisy flip, and checks the exact total variation and the limiting joint coefficient.
