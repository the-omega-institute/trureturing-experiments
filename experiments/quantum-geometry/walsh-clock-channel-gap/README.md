# Nearest fixed channel to the state-selected Walsh clock

Run `python3 experiments/quantum-geometry/walsh-clock-channel-gap/walsh_clock_channel_gap.py` from the repository root. The replay imports the rational Walsh input and target construction from the [one-copy calibration experiment](../walsh-state-selected-clock/).

In the fixed common Walsh representation, let $a=(s,t)$ label the spin and spectator bits, with two spin values and four spectator values. The original pinched state is $\rho_a=(1-\eta)|a\rangle\langle a|+\eta I_8/8$, for $0<\eta\le1$. The target $\tau_a$ after spin clock whitening is diagonal. Its weight at $a$ is $A=(8-7\eta)/[8(2-\eta)]$. Its weight at each of the three outcomes $(s,t')$ with $t'\ne t$ is $B=\eta/[8(2-\eta)]$. At each of the four opposite-spin outcomes its weight is $1/8$.

## Lower bound for a fixed positive map

Let $\Lambda$ be a positive linear map representing a fixed channel or one fixed successful branch. Write $p_a=\operatorname{tr}\Lambda(\rho_a)$ and $\sigma_a=\Lambda(\rho_a)/p_a$ if $p_a>0$. Assume at least one success weight is positive. In the physical interval $\rho_a\ge\eta I_8/8$, so positivity implies $p_a\ge(\eta/8)\operatorname{tr}\Lambda(I_8)>0$ for every label.

Let $D_a$ project onto the three matching-spin, wrong-spectator outcomes. The test has $\operatorname{tr}(D_a\tau_a)=3B$. Each Walsh outcome lies in three such projectors, hence $\sum_aD_a=3I_8$. By the trace-distance bound on probability differences and the white-noise floor of the inputs,

$$
\begin{aligned}
\sum_a p_a\, d_{\rm tr}(\sigma_a,\tau_a)
&\ge \sum_a \operatorname{tr}\bigl(D_a\Lambda(\rho_a)\bigr)-3B\sum_a p_a\\
&\ge \frac{\eta}{8}\operatorname{tr}\left(\sum_aD_a\,\Lambda(I_8)\right)-3B\sum_a p_a\\
&=3(\eta/8-B)\sum_a p_a.
\end{aligned}
$$

The last step uses $\sum_a\rho_a=I_8$. The worst conditional error is at least this success-weighted average. The argument uses positivity alone and applies to channels with coherent output as well as to variable success probabilities. Trace distance is half the trace norm.

## Attainment by one mixed-unitary channel

A computational-basis Walsh phase flip shifts the Walsh label by the corresponding binary vector. Keep the state with probability $1/2$ and apply each of the four shifts that flip the spin bit with probability $1/8$. This defines a channel independent of $\eta$. Its diagonal output has weight $(1-\eta)/2+\eta/8$ at $a$, weight $\eta/8$ at the three matching-spin, wrong-spectator outcomes, and weight $1/8$ on the opposite spin. The three wrong-spectator weights account for all positive differences from the target. Normalization gives the corresponding negative difference at $a$.

Thus the worst one-copy error, minimized over fixed channels or fixed heralded branches, is exactly

$$
3(\eta/8-B)=\frac{3\eta(1-\eta)}{8(2-\eta)}.
$$

It is positive for $0<\eta<1$ and vanishes at full pinching. The replay checks the attaining output against all eight targets at six exact rates. A diagonal success operation with unequal success weights checks the success-weighted inequality independently in a second family. The endpoint $\eta=0$ is outside the positive-clock prescription. [Research scope #1035](https://github.com/the-omega-institute/trureturing-experiments/issues/1035)
