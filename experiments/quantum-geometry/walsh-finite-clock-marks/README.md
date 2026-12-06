# Exact Walsh clock whitening with a finite mark alphabet

Fix $0<\eta<1$ and the common product Walsh representation with labels $a=(s,t)\in\{0,1\}\times\{0,1,2,3\}$. The input is $\rho_a=(1-\eta)|a\rangle\langle a|+\eta I_8/8$. Conditional on true spin $s$, a separately supplied mark $m$ has law $\mu_s$ and is independent of the quantum preparation. Each mark selects a fixed CP trace-nonincreasing success map. Average the unnormalized successful outputs using $\mu_s$, then divide by their total positive trace. The goal is to obtain the unflagged whitened target $\tau_a$ on every label. [Research issue #1068](https://github.com/the-omega-institute/trureturing-experiments/issues/1068) · [Whitening targets](../walsh-state-selected-clock/README.md)

Put $P=1-\eta/2$, $Q=\eta/2$, and $L=P/Q>1$. On a common support, including after discarding marks of zero probability under both laws, exact whitening is possible precisely when
$$
\frac{\max_m\{\mu_0(m)/\mu_1(m)\}}{\min_m\{\mu_0(m)/\mu_1(m)\}}\geq L^2 .
$$
If the supports differ, exact whitening is always possible. The constructions below have strictly positive success for each label at each fixed permitted choice of parameters.

## Reduction and balance

Dephase the output in the common Walsh basis. This retains exactness and success traces because $\tau_a$ is diagonal. The dephased channel acts on the diagonal inputs by a substochastic matrix for each mark. Average those matrices over simultaneous spectator permutations. For any label all the relabeled unnormalized successful outputs are multiples of the same target. Their average is again a positive multiple of that target. This averaging does not interchange the two spins and so applies to arbitrary laws $\mu_0,\mu_1$.

Write $b=\eta/8$. Before postselection the input spin masses are $P$ on $s$ and $Q$ on $1-s$. The input has a white-noise weight $b$ on every outcome and extra signal mass $1-\eta$ at $a$. In the target the total mass $M$ on spin $s$ is $1/2$, and the total mass $W$ of the three same-spin wrong-spectator outcomes is $3b/(2P)$.

For each mark, spectator symmetry makes the probability of sending measured spin $u$ to output spin $s$ independent of the measured spectator. The contribution routed from measured spin $s$ therefore has wrong-spectator mass at least $3b/P$ times its total mass. The white-noise part is uniform over spectators, and misrouting any signal only increases the wrong-spectator mass. For a contribution from measured spin $1-s$, the spectator mass is entirely uniform, so the ratio is $3/4=3b/Q>3b/P$ whenever it contributes nonzero mass. These bounds survive averaging with $\mu_s$ and dividing by total success. Thus $W\geq(3b/P)M$. Exactness saturates the inequality, forcing each mark with $\mu_s(m)>0$ to have zero flips into $s$ and to preserve the spectator on accepted transitions within $s$. On common support this holds for both spins.

For filters that preserve the full measured label, write $f_j(m)\in[0,1]$ for the probability of accepting measured spin $j$ under mark $m$. Such a filter is a fixed instrument on arbitrary states. It measures the common Walsh basis and accepts the result with the given probability, preparing that basis state on success. Its success and failure branches therefore form a quantum instrument. The two balances required for exactness are
$$
\mu_0\cdot f_1=L\,\mu_0\cdot f_0,\qquad
\mu_1\cdot f_0=L\,\mu_1\cdot f_1.
$$
Indeed, each balances the successful masses of the two output spins. Within each spin, every spectator weight is scaled by the same factor. Balancing the spins thus divides each original row entry by twice its corresponding spin mass, which is exactly the whitening rule.

## Common support

The ratios $R_j=(\mu_0\cdot f_j)/(\mu_1\cdot f_j)$ must be positive and finite because exact outputs have positive success and nonzero mass on both spins. The balances imply $R_1=L^2 R_0$. Each $R_j$ is a weighted average of the pointwise ratios $\mu_0(m)/\mu_1(m)$ with weights proportional to $\mu_1(m)f_j(m)$. This proves necessity.

For sufficiency, let $\ell$ and $h$ be the minimum and maximum pointwise ratios. Support $f_0$ at a minimizing mark and initially set its total $\mu_1$ weight to one. Mix the two extremal marks for $f_1$ with total $\mu_1$ weight $1/L$ and mean pointwise ratio $L^2\ell$, which lies in $[\ell,h]$. Both balances then hold. Scale every acceptance by the same sufficiently small positive factor to bring the probabilities into $[0,1]$. This preserves both balances and gives positive successes. For the symmetric binary laws at accuracy $r<1$, the ratio diameter is $(r/(1-r))^2$, recovering the threshold $r\ge P$.

## Different supports

Suppose first that an exclusive mark $e$ identifies spin zero and there is a shared mark $c$. Use unscaled acceptances $f_0(c)=L$, $f_1(c)=1$, and $f_1(e)=(L^2-1)\mu_0(c)/\mu_0(e)$, with all other acceptances zero. The shared mark balances spin one. The exclusive mark supplies the extra spin-one output mass needed for true spin zero. A common positive rescaling makes all acceptances legal. If only spin one has an exclusive mark, interchange spin labels. If the supports are disjoint, choose one exclusive mark $e_s$ per spin and set $f_s(e_s)=1/L$ and $f_{1-s}(e_s)=1$. Each construction gives both spins positive success.

## Mark generated from the specimen

An instrument $\{\Gamma_m\}$ acting on the same pinched specimen can generate a mark and a residual quantum state. Composing each branch with its chosen success map and summing gives one fixed CP trace-nonincreasing map $\sum_m\Lambda_m\circ\Gamma_m$. The unmarked lower bound for its normalized outputs is $3\eta(1-\eta)/[8(2-\eta)]$, which is positive in this interval. [Unmarked success-map bound](../walsh-clock-channel-gap/README.md)

For a concrete control, take the mark to equal the spin read out from a Walsh measurement on the specimen. Its marginal accuracy is $P$, the exact threshold for an independent binary mark. Here the measured spin always agrees with the mark. The external threshold filter accepts only disagreement, so in this control it has zero acceptance. Accepting every internal outcome and preparing the measured basis state instead succeeds with probability one and gives trace-distance error $(1-\eta)/2$. The marginal mark law alone cannot substitute for the stipulated external preparation.

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-finite-clock-marks/walsh_finite_clock_marks.py
~~~

The replay checks all eight label outputs and positive successes for feasible rational examples. It covers asymmetric three-letter laws below, at and above threshold, one-sided exclusive marks in both orientations, disjoint supports, the symmetric binary threshold, and the same-specimen control. At the asymmetric threshold example $\eta=1/2$, the two spin-conditioned success probabilities of the displayed construction are $3/16$ and $1/4$.
