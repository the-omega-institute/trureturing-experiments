# Simultaneous exact up and charm probabilities impose a height exclusion

Assume classical RH and the fixed cut-9 three-window model. Suppose the same positive probability on actual zeta ordinates gives both reference quark means $\mathbb E|V_{ub}|^2$ and $\mathbb E|V_{cb}|^2$. Every site of positive mass then has height strictly above $2^{23}=8388608$. This finite exclusion uses a direct test of *candidate phase crossings* and applies independently of the scale. If the same law also makes the reference flavor determinant stationary, the following rounded-down necessary scale bounds follow.

| Additional exact arithmetic readings | Required common scale exceeds |
|---|---:|
| None | 2,272,147,214 |
| First two | 2,298,525,210 |
| First three | 3,996,326,409 |
| First four | 40,954,012,131 |

With the up probability alone, three exact readings and flavor stationarity have infimum $4031323.632552098\ldots$. The additional charm condition changes the allowed support itself. The present bounds concern exact equality of both mean probabilities. The scale of a law satisfying all these conditions remains open. [Three readings with the up probability](https://github.com/the-omega-institute/trureturing-books/issues/3967#issuecomment-7263653420)

**A single phase coordinate.** Let $U(c),V(c)$ be the two transition probabilities at the six-face cosine $c$, and $c_0$ its pinned reference value at zero 11661. Set $s=-U'(c_0)/V'(c_0)$. The pinned spectral-projector replay gives $1.16626614<s<1.16626615$ and $(U+sV)''/2>3.5297\times10^{-8}$ uniformly on $[-1,1]$. Its derivative vanishes at $c_0$. Every site contributes nonnegative excess above this strict minimum. Matching both reference means forces $c=c_0$ almost surely, including for countably supported laws. [Projector and uniform supporting-line certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-two-ckm-probabilities.py#L59)

Each of the six oriented triangles has edge lengths 32, 724 and 804. Only the last two factors oscillate, with opposite orientation signs. Let $\omega=a-b$ be the difference of their angular frequencies. Conjugating the geometric coefficient on triangles where the 724 edge runs backward gives a constant $C\ne0$ with $c(t)=\operatorname{Re}(C e^{i\omega t})$. The replay constructs $C$ from all six actual oriented edges. For $h_0=\gamma_{11661}$ and $P=2\pi/|\omega|$ the solutions to $c(t)=c(h_0)$ are the union of
$$
t=h_0+kP,\qquad t=-h_0-2\arg(C)/\omega+kP,\qquad k\in\mathbb Z .
$$
Here $P=112.8514414012130051\ldots$. This reduction uses the actual two angular frequencies, distinct from the flavor-coordinate angle defined by a subsequent third-angle substitution. [Six-triangle flavor coordinate](https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-chiral-neutral-flavor-phase.py#L17)

**Exclusion on a finite interval.** Directed ceiling and floor enclosures and strict endpoint checks give all integers with $0<t\le2^{23}$ on each branch. The reference branch uses $-99\le k\le74233$ and the reflected branch $100\le k\le74433$. Excluding the known reference zero on the first branch, the replay evaluates $|\zeta(1/2+it)|$ directly on all 148,666 remaining interval arguments. The certified lower endpoints exceed $4.5497\times10^{-5}$ on the first branch and $2.6520\times10^{-5}$ on the second. Under RH a positive ordinate of a nontrivial zero must give zero in this test. The exceptional reference zero satisfies the three-mode cut but gives a curvature ratio near $0.9794782018673$, below the lower selector edge $0.998$. Thus it also fails the physical dictionary. The argument gives no exclusion beyond the stated height.

**Scale consequence.** Write $H=2^{23}$. For every allowed site, $x=(A/\gamma)^2<(A/H)^2$. Without prescribed ticks, a stationary mean requires that this range reach the positive single-site derivative root. With two or three exact ticks the interpolation certificates give a necessary upper support endpoint $b_c$ on the continuous interval. At equality their positive endpoint mass is required. For four ticks the pinned quartic certificate already has a strictly negative upper mean at its explicit lower endpoint $b_4$. The corresponding necessary scale is at least $H\sqrt{b}$ in each case. Multiplying these dimensionless bounds by $H$ gives the displayed floors. This calculation uses one common law for stationarity, both quark probabilities and the listed arithmetic times. [Two-time interpolation](https://github.com/the-omega-institute/trureturing-books/issues/3967#issuecomment-7263272531) · [Three-time interpolation](https://github.com/the-omega-institute/trureturing-books/issues/3967#issuecomment-7263358097) · [Four-time continuous certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-physical-shared-scale.py#L20)


[Original derivation and replay](https://github.com/the-omega-institute/trureturing-books/issues/3967#issuecomment-7263717169). See [replay instructions](README.md).
