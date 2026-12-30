# Recovering a two-factor Hurwitz clock without phase labels

On the fixed two-factor Hurwitz edge, exact phase-blind observations suffice to recover the tick spacing, the least period of the normalized history, and the mixed and midpoint counts used to reconstruct that history. The product of the period and the initial mean slope also separates the ten-crossing two-factor clock from every one-step path confined to the same two endpoints. The mean pair deficit has its first positive slope break at one tick. The ordered three-point deficit events select the needed starting phase by their values. A replay with the original integer guards reconstructs three calibrated clocks from these inputs at either observation origin. The reconstruction uses the endpoint spectral conditions and the antipodal midpoint relations for the respective clocks.

## Fixed edge and clock model

The two endpoint states are $E_0=(0,1,2,-3)$ and $E_1=(0,-2,3,1)$. The two midpoint states are $M_0=(2,1,3,0)$ and $M_1=(-2,1,3,0)$. All four have squared norm 14, and the deficit between states $x,y$ is $D(x,y)=1-\langle x,y\rangle/14$. The deficit is zero for equal states, $13/14$ between different endpoints, $4/7$ between different midpoints, and $1/2$ between an endpoint and a midpoint. These values follow directly from the four vectors. The two orders of the fixed left and right Hurwitz factors give the two midpoints for the same endpoint action. The original prime-tag construction executes either order with integer guards. [Fixed factors and phase-independent integer return](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#preserving-the-reading-at-each-literal-chiral-half-step)

At time $2i\Delta$ put the chosen coarse endpoint $E_{w_i}$, where $w_i\in\{0,1\}$, and keep each microscopic state for a common duration $\Delta>0$. At time $(2i+1)\Delta$ put the endpoint again if $w_i=w_{i+1}$ and the chosen midpoint otherwise. Assume a nonconstant periodic word and let $N$ be the least period of the normalized microscopic word. Since every shift preserving the word sends midpoints to midpoints and a midpoint occurs only at an odd tick, $N=2p$ is even. Set $c_i=1_{\{w_i\ne w_{i+1}\}}$, $s_i=(-1)^{w_i}$ and $C=\sum_{i=0}^{p-1}c_i$. The observer averages over a uniform start on one period and retains the order of the lags and of the pair deficits. Tick parity and absolute time origin are absent from this observation.

## Recovering the spacing and period from the mean

Let $\mu(t)$ be the mean deficit at real lag $t\ge0$ and let $D_j=\mu(j\Delta)$. Write a uniform start as a uniform discrete tick and an independent fractional offset in $[0,\Delta)$. At lag $(j+\theta)\Delta$ the endpoint lies $j$ ticks later with probability $1-\theta$ and $j+1$ ticks later with probability $\theta$. Thus $\mu((j+\theta)\Delta)=(1-\theta)D_j+\theta D_{j+1}$. For integer-multiple lags, the same fractional offset is preserved at every queried time. This gives the same ordered deficit distribution as a uniform discrete start.

There are $2C$ nonconstant steps, each of deficit $1/2$. Hence $D_1=C/N$. A two-step window with at most one nonconstant step contributes zero to the sum of the two individual deficits minus the net deficit. Every crossing has one two-step window of deficit $13/14$ whose steps each have deficit $1/2$. Its contribution is $1/14$. The remaining two-step windows with two nonconstant steps have a midpoint at each end. They occur precisely at consecutive coarse crossings and contribute at least $1-4/7>0$. Therefore
$$
2D_1-D_2\ge\frac{C}{14N}=\frac{D_1}{14}.
$$
Equality holds exactly when there are no consecutive coarse crossings. The affine function on the first cell has slope $D_1/\Delta>0$ and the second cell has smaller slope. The first positive slope break is at $\Delta$, and its drop is at least one fourteenth of the initial slope.

A discrete mean $D_j$ vanishes if and only if the shift by $j$ fixes every state, by nonnegativity and the equality case of $D$. So the zero indices are precisely the multiples of $N$. Between grid points the interpolation can vanish only when both endpoint means vanish. Since $N>1$, the first positive zero is $N\Delta$. This period belongs to the observed normalized states. Prime tags and absolute time origin have no role in its recovery.

If a positive lower bound $L\le\Delta$ is available, the first break can also be found with finitely many exact mean queries. Set $s=\mu(L)/L$ and double the query lag starting from $L$ until the first $t$ with $\mu(t)<st$. This first sample above $\Delta$ belongs to $(\Delta,2\Delta]$. If $b=st-\mu(t)$ and $\kappa$ is the slope drop, then $b=\kappa(t-\Delta)$ and $0<\kappa\le2s$, by $D_2\ge0$. Hence $t'=t-b/(4s)$ lies inside $(\Delta,t)$. One more query determines $\kappa=[b-(st'-\mu(t'))]/(t-t')$ and $\Delta=t-b/\kappa$. Including the start sample, the query count is $\lfloor\log_2(\Delta/L)\rfloor+3$. Querying consecutive positive multiples of $\Delta$ then finds the first zero.

There is also a stability bound between admissible curves. Let their tick spacings satisfy $\Delta_1<\Delta_2$, write $D_{1,1}=\mu_1(\Delta_1)$, and set $h=\min(\Delta_1,\Delta_2-\Delta_1)$. On $[0,\Delta_1+h]$ the second curve is affine. At $\Delta_1$ the first curve is above its chord by $\kappa_1\Delta_1h/(\Delta_1+h)$, where $\kappa_1\ge D_{1,1}/(14\Delta_1)$. If $\epsilon$ bounds the absolute difference of the curves on this interval, the two chord excesses differ by at most $\epsilon(1+\Delta_1/(\Delta_1+h))$, since both curves start at zero. Therefore
$$
\epsilon\ge \frac{D_{1,1}h}{14(2\Delta_1+h)}.
$$
In particular, if $\epsilon<D_{1,1}/42$, then $h=\Delta_2-\Delta_1$ and $\Delta_2-\Delta_1\le28\epsilon\Delta_1/(D_{1,1}-14\epsilon)$.

## A period invariant separates one-step and two-step paths

For a nonconstant periodic step path with finitely many jumps per least period $P$, let $A$ be the sum of the deficits across its jumps in one period and let the gaps between successive jumps be positive. For $0\le t$ below the smallest gap, the start intervals whose lag-$t$ windows cross the respective jumps are disjoint and each has length $t$. Consequently $\mu(t)=tA/P$. The first positive zero of $\mu$ is the least period $P$. In fact, if $\mu(t)=0$, translation by $t$ preserves the path almost everywhere by nonnegativity and the equality case of $D$. Taking its right-continuous representative gives equality at every time. Thus the phase-blind observation determines the invariant
$$
P\mu'(0^+)=A.
$$
The formula applies with unequal holding durations as well.

On a two-factor path with $C$ coarse crossings in the least period, $A=C$, because each crossing contributes two deficits of $1/2$. On a one-step path confined to the same two endpoints, there are $2j$ endpoint changes in a least period for an integer $j\ge1$. Its invariant is $13j/7$. Equality of the two mean curves would require $C=13j/7$. Since $C$ is even, this forces $26\mid C$. In particular a ten-crossing calibrated path cannot have the same phase-averaged mean curve as any such one-step path, even if the latter can change its holding times or its period. Its invariant is 10, at distance at least $5/7$ from every value $13j/7$, and the nearest value is $65/7$.

The arithmetic condition is necessary for equality of the entire curves. At a common known period $P$, an error bound can also be read off using any positive $t$ smaller than the minimum jump gap of both curves. Their absolute mean difference is at least $5t/(7P)$ for a ten-crossing path. The result compares the two gate descriptions on this prescribed edge using only an exact phase-averaged pair observation. It applies independently of the subsequent endpoint and midpoint inversion.

A second scalar distinction avoids differentiating the mean. If $\pi_x$ is the fraction of time spent at state $x$, averaging $\mu(t)$ over a full period gives $\sum_{x,y}\pi_x\pi_yD(x,y)$. Given the starting time, a uniform lag over a period makes the ending time uniform independently of the start. For a one-step path on the two endpoints this scalar is $(13/7)u(1-u)\le13/28$, where $u$ is the occupation fraction of one endpoint. The bound is attained at $u=1/2$ with arbitrary holding durations that give those fractions.

For the first and second replayed two-factor histories, the occupancies of $(E_0,E_1,M_0,M_1)$ are respectively $(2955,2867,4,6)$ and $(2941,2881,4,6)$ in $N=5832$ ticks. Substitution in the four-state deficit table gives positive excesses $15236/(28N^2)$ and $69108/(28N^2)$ over the one-step ceiling. The third replay has occupancies $(3011,2811,4,6)$ and falls below that ceiling. The initial-slope invariant separates all three histories, and the period-mean test separates the two stated witnesses.

## Extracting both reconstruction inputs

To obtain the endpoint input, take the ordered microscopic offsets $(0,2a-1,2b-1)$, interpreted modulo $N$. Let $H(a,b)$ be the count of observations over all $N$ possible starts with ordered deficits $(D_{01},D_{02},D_{12})=(1/2,1/2,13/14)$. The last deficit forces two different endpoints. The first two deficits then force a midpoint at the start. Such a start is an odd tick $2i+1$ with $c_i=1$, and its other two states are the endpoints at coarse positions $i+a,i+b$. Hence the endpoint input is
$$
F(a,b)=\sum_i c_i s_{i+a}s_{i+b}=C-2H(a,b).
$$
The adjacent deficit law measures $C$ because $D_1=C/N$. Multiplying an event's probability by $N$ gives its count.

For midpoint recovery use microscopic offsets $(0,2a,2b)$ and the event $D_{01}=4/7,\ D_{02}\in\{0,4/7\}$. The first comparison forces two different midpoints. The second comparison then forces a third midpoint. The count over all starts is therefore exactly
$$
G_a(b)=\#\{i:c_i=c_{i+a}=c_{i+b}=1,\ \ell_i\ne\ell_{i+a}\},
$$
where $\ell_i$ is the midpoint label at a crossing. Both events infer the relevant phase from the observed values.

For the endpoint inversion at $p=2916$, put $S_k=\sum_i s_i r^{ki}$ and $C_k=\sum_i c_i r^{ki}$ with primitive root $r=69$ in $\mathbb F_{58321}$. The two-lag transform of $F$ is $S_kS_l C_{-k-l}$. If $z$ of the $C_k$ vanish, require $S_k\ne0$ for $1\le k\le z+3$, no two consecutive zeros of $S_k$ in cyclic order, and $C_k\ne0$ for $k=-4,\ldots,-(z+4)$. Then the $z+3$ slices in the second frequency suffice by the pinned frequency-marching proof. The original replay covers $z=0,1,2$. The parity theorem recovers the ten midpoint labels from six parities once the endpoint word gives the crossing positions and the three antipodal pairs are known to carry opposite labels. The remaining equivalence is common cyclic translation and independent global exchanges of the endpoint labels and midpoint labels. [Mixed-count decoder and marker-hole conditions](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#recovering-ten-crossing-midpoints-with-six-pair-readings) · [Three-point parity proof](https://github.com/the-omega-institute/trureturing-experiments/blob/0ddf1133857fb42e88d2b44e683b33b8ed30aa67/experiments/omega-waist-triple-period/midpoint-parity-proof.md)

For the published zeta calibration, the coarse step is $76276432545/10^{18}$ and the microscopic step is half of it. At coarse lag 610902 the pinned spectral enclosure and the normalized mismatch $686/729$ agree within $10^{-6}$. The observed mean deficit is $(13/14)(686/729)=637/729$. The replay includes a word whose two phases disagree at that lag while its full mean has the calibrated value. This uses the frozen classical Riemann hypothesis through the pinned spectral comparison. The phase extraction and period tests use the geometry and the observation law. [Spectral comparison and rational enclosure](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#recovering-the-calibration-reading-from-a-finite-record) · [Frozen classical Riemann hypothesis](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Zeros/GRH.lean#L18)

## Errors and finite acquisition

Coordinatewise error strictly below $1/28$ permits exact classification of a single observed deficit by its nearest allowed value. This follows from the smallest gap $1/14$ between the four possible values. For the midpoint event this local threshold is sharp. The ordered triples $(4/7,0,4/7)$ and $(1/2,0,1/2)$ have opposite event values and their componentwise midpoint is consistent with either under error $1/28$.

A time-lag error changes a different part of the observation. Coupling two triple queries at the same uniform start, the probability that the second or third state changes is at most $2C(|u-u'|+|v-v'|)/(N\Delta)$. Indeed, moving one time by $\delta$ can cross a nonconstant step only on the union of $2C$ intervals of length $|\delta|$. This bounds the difference of every event probability and the total variation distance of the ordered deficit laws. At intended lags $(u,v)=(k\Delta,l\Delta)$, using $\widehat\Delta$ with spacing error $\eta$ incurs event probability bias at most $2C(|k|+|l|)\eta/(N\Delta)$. A single displaced time changes a mean pair deficit by at most $(13/14)2C|\delta|/(N\Delta)$.

For a noisy period test suppose $N\le B$ and the proposed spacing $\widehat\Delta$ differs from $\Delta$ by at most $\eta$. Every nonzero exact mean at a discrete lag is at least $1/N$: a cyclic shift that changes the word has at least two changed states, by equality of the state multisets, and the minimum nonzero deficit is $1/2$. Suppose the measured means at $j\widehat\Delta$, $1\le j\le B$, have absolute error at most $\epsilon_0$. If
$$
\epsilon_0+\frac{13C B}{7N}\frac{\eta}{\Delta}<\frac{1}{2B},
$$
then the first measured mean below $1/(2B)$ occurs exactly at $j=N$. The time-shift inequality bounds the total error at every tested lag relative to its discrete value. The strict threshold separates all discrete zeros from all nonzeros.

For exact lag settings, a full period yields the integer event counts directly. With independent uniform starting phases, a different sufficient guarantee follows from Bernstein's inequality. Each mixed or midpoint event has probability at most $C/N$, because it requires a midpoint start. Taking $m\ge(8C+4/3)N\log(2J/\delta)$ samples per query makes the empirical frequency of each of $J$ such queries fall within $1/(2N)$ of its true probability, jointly with probability at least $1-\delta$. Indeed the indicator variance is at most $C/N$ and the Bernstein exponent at deviation $1/(2N)$ is at least $m/[(8C+4/3)N]$. Rounding $N$ times each frequency then returns the exact integers. This estimate uses known $N$ and an upper bound for $C$, exact event classification, and fresh independent samples for every query.

## Reproduction

The [Rust driver](phase-blind-clock-replay.rs) appends to the pinned [integer executor](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibration-replay.rs). It replays three 5832-state guarded returns and checks the first zero, the first slope drop and the period-mean deficit. It also recovers the assigned tick spacing from finite exact mean queries. In each example the step-one deficit numerator is 140 and the slope-drop numerator is 10. It then constructs the mixed counts and six midpoint parity observations without supplying phase labels to the decoders. It reconstructs each endpoint word and every midpoint label from those observations, before comparing the result against the emitted integer history up to the stated equivalence. Each reconstruction runs at the original origin and after a one-tick rotation. An extra comparison evaluates both exact three-point events at 36 ordered lag pairs for each run.

```sh
phase_run=$(mktemp -d)
git show 61c7a4fde7f579d42394f75d6441b0f7eebce221:experiments/omega-waist-triple-period/calibration-replay.rs \
  | sed 's/^fn main()/#[allow(dead_code)]\nfn calibration_main()/' > "$phase_run/replay.rs"
cat experiments/omega-waist-triple-period/phase-blind-clock-replay.rs >> "$phase_run/replay.rs"
rustc --edition=2024 -O -C overflow-checks=yes -D warnings "$phase_run/replay.rs" -o "$phase_run/replay"
"$phase_run/replay"
```
