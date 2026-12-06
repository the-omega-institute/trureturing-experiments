# Collective completion at prescribed aggregate failure visibility

A visibility floor for the event that at least one clock failed allows the completion to allocate coherence across the recorded flag patterns. In the supplied Walsh clock model, the optimal overlap of the failed clock states depends on the number of failures. At the commuting shear midpoint, a pattern-dependent completion makes two-attempt deterministic joint whitening possible at a visibility floor where independent single-attempt completions fall short. [Research issue #1179](https://github.com/the-omega-institute/trureturing-experiments/issues/1179) · [Single-attempt tradeoff](../walsh-failure-visibility/README.md) · [Deterministic joint threshold](../walsh-collective-clock-failure/README.md)

## Flagged instrument and probe

Prepare $N\ge1$ independent copies of the base clock $\rho=\operatorname{diag}(4/7,3/7)$. In the whitening ensemble one original classical Walsh eigenlabel supplies the spin $s$ that controls the instruments before specimen pinching. The fixed success operation on each clock is the Kraus block $K_s=A_s/\sqrt{\lambda_+}$ from the maximal common herald. Its probability is $p=\operatorname{Tr}(K_s\rho K_s^\dagger)$ for either spin. Write $q=1-p$. The residual effect is $\alpha|e_s\rangle\langle e_s|$ with $\alpha=\Delta/\lambda_+$. Record the full classical flag pattern $I$ of failed positions. On success positions keep the clock outputs of $K_s$. In the all-success event the instrument is the tensor product of the specified success blocks.

In a pattern with $m=|I|>0$, the completion may use a coherent spin-controlled channel on the failed clocks and a private environment. It acts as the identity on the successful clocks and on the spectator. To implement this, first use the prescribed square-root residual blocks to generate the classical flags, then apply the controlled channel on the failed clocks for that pattern. The residual effect on those factors is $\alpha^m|e_s^{\otimes m}\rangle\langle e_s^{\otimes m}|$. Every normalized dilation on that ray has a unit output $F_{s,I}$ on the failed clock space and private environment. The corresponding unnormalized block is $\alpha^{m/2}|F_{s,I}\rangle\langle e_s^{\otimes m}|$, tensored with the fixed success blocks. Conversely every such choice is implementable by a spin-controlled unitary on the failed outputs and an initialized environment. It preserves the product pattern effects, whose sum is the identity.

The flags have independent Bernoulli probabilities conditional on either classical spin. The prepared spin and the clock factors give pattern probability $\pi_I=p^{N-m}q^m$. Conditional on the pattern and spin, the receiver gets
$$
\sigma_s^{\otimes(N-m)}\otimes\xi_{s,I},
\qquad
\xi_{s,I}=\operatorname{Tr}_{\mathrm{env}}|F_{s,I}\rangle\langle F_{s,I}|.
$$
The successful clocks still have a product law because the completion acts on failed factors only. The failed clock states may depend on the entire pattern and may be correlated within it. The joint whitener receives the pinched specimen, the recorded flags and all clock outputs.

For the separate visibility probe, prepare a balanced coherent spin in the same instrument. In a success factor the normalized off-diagonal spin multiplier is
$$
\gamma=\frac{\operatorname{Tr}(K_0\rho K_1^\dagger)}{p},\qquad
\mu=|\gamma|.
$$
For the shear parameters $z_0=-1/2+ix$ and $z_1=1/2+ix$, this gives $\mu=|x^2+3/2-ix|/(x^2+2)$. Each failed factor supplies the intrinsic factor $\nu=|\langle e_0|\rho|e_1\rangle|/\sqrt{\langle e_0|\rho|e_0\rangle\langle e_1|\rho|e_1\rangle}$ of the earlier single-attempt result. Thus the magnitude of the normalized spin multiplier in pattern $I$ is
$$
a_m d_I,\qquad a_m=\mu^{N-m}\nu^m,\qquad
d_I=|\langle F_{1,I}|F_{0,I}\rangle|.
$$

Measure aggregate visibility on the spin conditioned on at least one failure, tracing all clocks and the detailed flag pattern. The probability of the conditioning event is $M=1-p^N$, independent of the probed spin. The conditional visibility is the modulus of the weighted sum of complex multipliers divided by $M$, so it is at most $M^{-1}\sum_{I\ne\varnothing}\pi_I a_{|I|}d_I$. A relative phase between the two controlled failure blocks can be chosen in each nonempty pattern. Choose these phases to align all terms and attain this bound. The visibility probe discards the detailed flags. The whitening receiver uses those flags.

## Optimal joint completion

Exact deterministic whitening requires flips of the measured spin with probability $k=(1-\eta)/(2-\eta)$ under the matching true spin and zero probability under the opposite spin. The zero constraint holds in each flag sector of positive probability. The flip effect is bounded there by the projection onto the complement of the opposite flagged state's support. The successful factors have full support. If $\Pi_{1-s,I}$ projects onto the support of $\xi_{1-s,I}$, then
$$
\operatorname{Tr}(\Pi_{1-s,I}\xi_{s,I})
=\|(\Pi_{1-s,I}\otimes I)F_{s,I}\|^2
\ge |\langle F_{1-s,I}|F_{s,I}\rangle|^2=d_I^2 .
$$
Thus the maximal conditional flip probability in a nonempty pattern is at most $1-d_I^2$. Pure accessible failure outputs attain the bound for either spin, with arbitrary specified overlap $d_I$. For example, use one failed clock for the two output rays and a common pure state on any other failed clocks in that pattern. The all-success input states have the same full support and supply zero flip probability. The visibility alignment and pure output choices can be implemented together. [Exact spin-flip reduction](../walsh-collective-clock-failure/README.md)

Let $v_{\min}$ be the aggregate floor and $w_m=\binom Nm p^{N-m}q^m$. At a common failure count, averaging the overlaps across the patterns of that count preserves the weighted visibility constraint and decreases their quadratic loss. The optimal capacity $J$ is therefore
$$
J=M-\min\left\{\sum_{m=1}^N w_m r_m^2:
0\le r_m\le1,\quad
\sum_{m=1}^N w_m a_m r_m\ge Mv_{\min}\right\}.
$$
The necessary and sufficient criterion is $J\ge k$. When feasible, scale the matching spin's kernel projections by $k/J$ and use a uniform spectator on a flip. The probabilities are then exactly those required for each of the eight output labels.

The attainable floors run from zero to $v_{\max}=M^{-1}\sum_{m=1}^N w_m a_m$. For a floor in this interval, the minimizing profile is
$$
r_m^*=\min(1,\lambda a_m),\qquad
\sum_{m=1}^N w_m a_m r_m^*=Mv_{\min}.
$$
The sum varies continuously from zero to its maximum as $\lambda$ increases, and is strictly increasing until every term saturates. To verify optimality, for any feasible profile $r$ expand its loss difference as
$$
\sum_m w_m(r_m-r_m^*)^2
+2\lambda\sum_m w_m a_m(r_m-r_m^*)
+2\sum_m w_m(r_m^*-\lambda a_m)(r_m-r_m^*).
$$
The second sum is nonnegative by the floor. The last sum vanishes on unsaturated coordinates. On saturated coordinates its two signed factors are both nonpositive. The first sum gives uniqueness of the profile. The zero and maximum floors give the all-zero and all-one profiles.

## Independent completions

For comparison, give each attempt its own independent single-attempt failure completion and use no shared randomness. If $t_i$ is the overlap of its normalized failure purifications, then a pattern has overlap $\prod_{i\in I}t_i$. The maximum feasible visibility numerator and its corresponding minimum loss are
$$
\begin{aligned}
Mv&=\prod_{i=1}^N(p\mu+q\nu t_i)-(p\mu)^N,\\
M-J&=\prod_{i=1}^N(p+q t_i^2)-p^N.
\end{aligned}
$$
For arbitrary completions the first expression upper bounds the achieved visibility and the second lower bounds the loss. Pure failure outputs attain both bounds. Their single-attempt failure phases can all match the success phase, aligning the phases of all products without pattern-dependent operations.

In this family $p>1/2$. At fixed sum $t_i+t_j$, replacing a pair by their average increases their product $A=t_it_j$, thus increasing the visibility expression. The two relevant loss factors multiply to $p^2+pq[(t_i+t_j)^2-2A]+q^2 A^2$, which strictly decreases with $A$ because $p>q$ and $A\le1$. The other factors are positive. By compactness the loss has a minimizer at any feasible floor. Any unequal pair can be averaged to improve it, so a minimizer uses identical overlaps. The best independent strategy uses the smallest common overlap that meets the floor.

## Two-attempt separation

At the commuting midpoint $x=0$ let $N=2$, $\mu=3/4$, $\eta=2/3$ and hence $k=1/4$. Set the aggregate floor by the independent completion with overlap $t=3/4$:
$$
v_{\min}=\frac{w_1 a_1(3/4)+w_2 a_2(3/4)^2}{M}.
$$
For this floor, the independent joint capacity is in $(0.2477,0.2479)$ and the optimal pattern-dependent joint capacity is in $(0.2670,0.2672)$. The overlap profile is unsaturated. Independently of computing the optimum, the rational overlaps $(77/100,11/100)$ meet the floor and give joint capacity above $1/4$. The separation persists when the independent attempts may use different single-attempt completions. A second floor, computed from profile $(1,1/2)$, exercises the saturated case. Here $a_1/a_2=\mu/\nu>2$, so $\lambda=1/(2a_2)$ gives exactly that profile.

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-aggregate-failure-visibility/walsh_aggregate_failure_visibility.py
~~~

The replay checks the successful multiplier from the complex transport matrices and reuses the rational enclosures for $p$ and $\nu$. It verifies both saturation regimes and the strict two-attempt inequalities. It calibrates the rational witness against all eight target rows.
