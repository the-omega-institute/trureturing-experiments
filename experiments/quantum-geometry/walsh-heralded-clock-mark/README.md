# Heralded whitening with a noisy Walsh clock mark

Use the eight product Walsh labels $a=(s,t)$ in the fixed $\mathbb C^2\otimes\mathbb C^4$ representation. For $0<\eta\leq1$ the input is $\rho_a=(1-\eta)|a\rangle\langle a|+\eta I_8/8$. A separate classical bit $m$ equals the original spin $s$ with probability $r\in[1/2,1]$, independently of the quantum preparation given $a$. The bit selects a fixed completely positive, trace-nonincreasing success map $\Lambda_m$. For each label, the output is the mixture of the unnormalized successful branches over $m$, normalized by its total success probability. The target is the unflagged whitened state $\tau_a$. [Research issue #1062](https://github.com/the-omega-institute/trureturing-experiments/issues/1062) · [Deterministic benchmark](../walsh-noisy-clock-mark/README.md)

Write $\lambda=1-\eta$, $k=2r-1$, and $b=\eta/8$. For $0<\eta<1$, the optimal worst-label conditional trace distance is
$$
g=\frac{3b\max(\lambda-k,0)}{(1+\lambda)(1+k)}.
$$
Exact conditioning is possible when $r\geq1-\eta/2$. Among rules attaining the minimum error, the highest worst-label success probability is
$$
T_{\max}=
\begin{cases}
\displaystyle\frac{\lambda(1-k^2)}{\lambda+k}, & 0\leq k<\lambda,\\[5pt]
\displaystyle\frac{k(1-\lambda^2)}{\lambda+k}, & \lambda\leq k<1,\\[5pt]
1, & k=1.
\end{cases}
$$
The same rule attains this probability for every label. At full pinching the identity succeeds with probability one and has zero error for every $r$. For fixed $0<\eta<1$, the maximal exact success tends to $\eta$ as $r\to1^-$ and equals one at $r=1$.

## Reduction of the success maps

Dephasing the output in the common Walsh basis preserves success traces and contracts the conditional trace distance to the diagonal target. On the diagonal inputs each success map then acts by a substochastic matrix. Such a matrix is implemented by measuring in the Walsh basis, choosing a successful output basis label with the prescribed subprobabilities, and assigning the remaining probability to a failure outcome. For each of the two marks this is a fixed instrument on arbitrary quantum inputs.

Average the maps over simultaneous spectator permutations and a global spin flip of the input, output and mark. Each relabeling permutes the eight pairs of unnormalized output and success trace. After averaging, each conditional output is a mixture of relabeled conditional outputs, weighted by their success traces. Convexity bounds its distance by the original worst-label distance. The common success trace is the original mean success, which is at least the original worst-label success. Therefore a bound on success for symmetric minimizers also bounds the worst-label success of any minimizer.

## Conditional error bound

Write $P=(1+\lambda)/2$ and $Q=(1-\lambda)/2$ for the probabilities that the input Walsh measurement has the true and opposite spin. The probabilities that the measured spin agrees or disagrees with the mark are $U=(1+k\lambda)/2$ and $V=(1-k\lambda)/2$.

Let $M$ be the conditional mass on the true spin, and let $W$ be the conditional mass on the three outcomes with the true spin and a wrong spectator. In the target these quantities are $1/2$ and $3B$, where $B=b/(1+\lambda)$ is the weight per miss. The symmetric success rule has four types of accepted transition, according to whether the measured spin agrees with the mark and whether the output retains the measured spin. When a transition sends the $\lambda$ signal component to the true spin, preserving its spectator minimizes $W$. The white-noise component is uniform over spectators within each spin. The table gives the true-spin mass and minimum miss mass for each transition, normalized by its own positive success trace.

| Accepted transition | $M$ | Minimum $W$ |
| --- | --- | --- |
| Agree and retain | $rP/U$ | $3br/U$ |
| Agree and flip | $(1-r)Q/U$ | $3b(1-r)/U$ |
| Disagree and retain | $(1-r)P/V$ | $3b(1-r)/V$ |
| Disagree and flip | $rQ/V$ | $3br/V$ |

The pair $(M,W)$ of a symmetric rule is a convex combination of its transition pairs weighted by their shares of success. Its $W$ is at least that of the same combination of table entries. Both retain entries lie on the line $W=(3b/P)M$, and both flip entries lie on $W=(3b/Q)M$.

For $0\leq k<\lambda$, take the line through the agree-and-flip and disagree-and-retain entries. Its slope is $c=6bk/(1+k)$. The other retain entry is at least as far right as disagree-and-retain, and the other flip entry is at least as far right as agree-and-flip. Since $c$ is below both line slopes, all four entries are on or above the chosen line. Its value at $M=1/2$ is $3B+g$, giving
$$
W-3B-c(M-1/2)\geq g.
$$
That expression is the probability difference for an effect that gives weight one to the three true-spin misses, weight $c$ to the opposite spin, and weight zero to the correct label. Because $0\leq c<1$, the conditional trace distance is at least the probability difference. When $k\geq\lambda$ the lower bound zero already suffices.

## Attaining instrument and optimal success

For $0<\eta<1$ and $k<1$, first measure the common Walsh basis. If the spin differs from the mark, accept and output the measured label. If it agrees, accept with probability $|\lambda-k|/(\lambda+k)$. For $k\geq\lambda$, output the measured label when accepted. For $k<\lambda$, output the flipped spin with a uniformly drawn spectator when accepted.

The success trace is $U|\lambda-k|/(\lambda+k)+V$, yielding the two fractions in $T_{\max}$. In each case $M=1/2$. The opposite spin is uniform over its four spectators because signal reaching it by a flip is randomized. In the $k<\lambda$ case, the rule mixes the two entries on the supporting line. The three misses are equal and have total excess $g$ over the target, giving trace distance $g$. In the $k\geq\lambda$ case, the rule uses only retain transitions, giving exactly $W=3B$. The equal misses, total mass and uniform opposite spin give the target. At $k=1$ the deterministic instrument of the previous experiment gives the target with success one. At $\eta=1$ the input already equals the target. [Deterministic attaining rule](../walsh-noisy-clock-mark/README.md)

To maximize success at the optimal error when $0<k<\lambda$, both unused table entries are strictly above the supporting line. Equality forces the rule to use only agree-and-flip and disagree-and-retain. It also forces zero deviation on the opposite spin because the effect has intermediate weight $0<c<1$ there. Thus $M=1/2$, and the agree acceptance must be $(\lambda-k)/(\lambda+k)$ times the disagree acceptance. The latter is at most one. This gives the stated maximal success. At $k=0$ the attaining rule already succeeds with probability one.

For $\lambda\leq k<1$, exactness requires equality in $W\geq(3b/P)M$. Both flip entries are strictly above that line. Exact symmetric rules therefore only retain spin, and $M=1/2$ forces agree acceptance to be $(k-\lambda)/(\lambda+k)$ times disagree acceptance. Again the latter is at most one. This proves the remaining success bound. For every fixed pair of parameters in the exact regime, the success probability is positive uniformly over labels. At the threshold $k=\lambda$ it is $(1-\lambda^2)/2$, which tends to zero as $\eta\to0^+$.

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-heralded-clock-mark/walsh_heralded_clock_mark.py
~~~

The replay reuses the rational input and target matrices from the one-copy experiment. It computes the eight unnormalized successful distributions, conditional distances, and success probabilities. At each sampled partial pinching strength it tests the four transition entries below, at and above the threshold, as well as at random and perfect marks. Full pinching gives an independent endpoint control. For example, with $\eta=4/7$ exactness starts at $r=5/7$, where an optimal instrument succeeds with probability $20/49$.
