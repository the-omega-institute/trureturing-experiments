# Optimal failure completion at prescribed clock visibility

At fixed maximal herald probability, the failure instrument can preserve different amounts of balanced-probe visibility while making the failed clock more or less informative. For the same-line shear family, let $p$ be the maximal common herald, $\nu$ the largest achievable failure-conditional visibility, and $v_{\min}$ the required visibility floor. Put $r=v_{\min}/\nu$ for $0\le v_{\min}\le\nu$. An optimal completion outputs two accessible pure failure states with overlap $r$. The sharp deterministic joint threshold with $N$ attempts is $1-[p+(1-p)r^2]^N\ge k$, where $k=(1-\eta)/(2-\eta)$ for pinching strength $0<\eta<1$. For fixed side-first access, the collective unambiguous discrimination threshold likewise uses that pure pair. [Research issue #1170](https://github.com/the-omega-institute/trureturing-experiments/issues/1170) · [Square-root experiment](../walsh-retained-clock-failure/README.md) · [Collective thresholds](../walsh-collective-clock-failure/README.md)

## Residual Gram matrix and visibility

Use the prepared clock $\rho=h/\operatorname{Tr}h$, $h=\operatorname{diag}(1,3/4)$, and the prescribed transports $A_s=(N(z_s)^{-1})^\dagger$ for $z_s=(-1)^{1-s}/2+ix$. Let $G_s=A_s^\dagger A_s$ have common top and bottom eigenvalues $\lambda_+$ and $\lambda_-$ and put $\Delta=\lambda_+-\lambda_-$. The successful controlled Kraus blocks are the prescribed contractions $K_s=A_s/\sqrt{\lambda_+}$. Each has success probability $p$ on $\rho$. Write $e_s$ for a unit bottom eigenvector of $G_s$. The effect left for the failure on that spin is
$$
I-K_s^\dagger K_s=\frac{\Delta}{\lambda_+}|e_s\rangle\langle e_s|.
$$
The class of completions allows any coherent spin-controlled failure Kraus operators with these diagonal blocks on the original Walsh spin and identity on the spectator. The instrument reports success or failure. Only the flagged clock output is supplied to the whitener. Any additional failure environment is private.

For every such completion the fixed-spin failure Kraus blocks have the form $M_{s,j}=|\phi_{s,j}\rangle\langle e_s|$. Indeed, the sum of $M_{s,j}^\dagger M_{s,j}$ is the residual effect, so every $M_{s,j}$ annihilates its kernel. Package the vectors into the unit purification
$$
|F_s\rangle=\sqrt{\lambda_+/\Delta}\sum_j|\phi_{s,j}\rangle\otimes|j\rangle .
$$
On failure, the receiver sees $\xi_s=\operatorname{Tr}_{\rm env}|F_s\rangle\langle F_s|$. For the balanced input spin probe $(|0\rangle+|1\rangle)/\sqrt{2}$, trace the failed clock and the environment before reading the fringe. Each diagonal spin entry contributes $(1-p)/2$. The off-diagonal spin entry before failure normalization has magnitude $(\Delta/2\lambda_+)|\langle e_0|\rho|e_1\rangle|\,|\langle F_1|F_0\rangle|$. Because $(\Delta/\lambda_+)\langle e_s|\rho|e_s\rangle=1-p$ for either spin, the conditional visibility is
$$
v=\nu|\langle F_1|F_0\rangle|,\qquad
\nu=\frac{|\langle e_0|\rho|e_1\rangle|}
{\sqrt{\langle e_0|\rho|e_0\rangle\langle e_1|\rho|e_1\rangle}} .
$$
In particular $v\le\nu$, with equality if the normalized failure vectors coincide up to phase. The visibility constraint applies to this separate balanced-probe diagnostic on failure.

To compute $\nu$ in this family, set $u=x^2+1/4$, $\Delta=\sqrt{u(u+4)}$, and $w=\operatorname{Tr}(\rho G_s)=4(2+x^2)/7$. For $q_s=\langle e_s|\rho|e_s\rangle$, the Gram determinant of $\rho^{1/2}e_0,\rho^{1/2}e_1$ gives
$$
q_0q_1-|\langle e_0|\rho|e_1\rangle|^2
=\det\rho\,\bigl(1-|\langle e_0|e_1\rangle|^2\bigr).
$$
The square-root instrument gives $|\langle e_0|e_1\rangle|^2=1-\Delta^{-2}$. With $\det\rho=12/49$ and $\Delta q_s=\lambda_+-w$, this yields
$$
\nu^2=1-\frac{12}{49(\lambda_+-w)^2}.
$$
Here $\lambda_+-w=\Delta/2-u/14$ increases strictly with $u$, since $(u+2)/\Delta>1$. At $x=0$, $\nu^2=1-768/(7\sqrt{17}-1)^2>0$. Thus $0<\nu<1$ throughout the finite-offset family. The square-root completion itself outputs $e_s$ and has visibility $\nu|\langle e_0|e_1\rangle|$.

## Optimal accessible failure outputs

Choose any two clock unit vectors $b_s$ with overlap $r$ and one failure Kraus block per spin,
$$
M_s=\sqrt{\Delta/\lambda_+}\,|b_s\rangle\langle e_s|.
$$
The norm identity $K_s^\dagger K_s+M_s^\dagger M_s=I$ completes the same successful congruences at the maximal herald probability. The conditional failure visibility is exactly $\nu r$ and the accessible failed clock is $|b_s\rangle\langle b_s|$.

The pure pair with overlap $r$ can simulate every allowed accessible failure ensemble. For a competing completion, its unit purifications $F_s$ have overlap modulus $d\ge r$. Choose their phases with $\langle F_0|F_1\rangle=d$. For $d>0$, attach auxiliary unit vectors $\chi_s$ with real overlap $r/d$. For $r=d=0$, take identical auxiliary vectors. The Gram matrix of the two vectors $F_s\otimes\chi_s$ equals the Gram matrix of $b_s$. The map $b_s\mapsto F_s\otimes\chi_s$ extends linearly to an isometry on their span. Extend the isometry to the rest of the input space in an enlarged output space if needed, then discard both environments. This gives a single clock channel mapping $|b_s\rangle\langle b_s|$ to $\xi_s$ for either $s$. At $r=1$ both pairs span one ray, so the same argument maps identical accessible inputs to identical accessible outputs. [Gram-matrix conditions for physical state transformations](https://arxiv.org/abs/quant-ph/0307227)

Apply this channel in the failure flag sector and the identity in the success sector. The whitening model supplies one original classical Walsh eigenlabel, independent attempted clocks controlled by its spin before pinching, and one pinched specimen. Conditional on the original spin, applying the simulation to each flagged register gives the competing completion's product ensemble. The simulation reproduces those classical-label ensembles. It imposes no condition on the coherent cross branch of the instrument. A joint whitener can compose with the simulation, and a fixed side-first POVM can absorb it in its adjoint before the specimen is read. Hence the pure pair optimizes both access models for every finite $N$.

The direct support bound gives the sharp joint capacity as well. If $P_{1-s}$ projects onto the support of $\xi_{1-s}$, then $(P_{1-s}\otimes I)F_{1-s}=F_{1-s}$. Cauchy–Schwarz gives
$$
d^2\le \|(P_{1-s}\otimes I)F_s\|^2=\operatorname{Tr}(P_{1-s}\xi_s).
$$
A conclusive flip effect for measured spin $s$ must have zero expectation on the side state for $1-s$. Its weight for the correct spin on a failure is bounded by $1-d^2\le 1-r^2$. For $m$ independent failures the purifications have overlap $d^m$, and the successful positions have full support. The maximum conclusive weight after binomial averaging is at most $1-[p+(1-p)r^2]^N$. The pure completion attains it by the projection onto the complement of the opposite support in each flag sector. The all-success sector has zero conclusive weight. The calibrated flip rule gives every exact target whenever the capacity reaches $k$.

The fixed side-first optimum is the unambiguous identification probability of the same flagged pure pair with retained full-rank success outputs. For $0<r<1$, the Gram-matrix optimization uses $C=r^m$ in a sector with $m$ failures. At one attempt, the equal-prior failure sector has optimum identification $1-r$, so the unconditional capacity is $(1-p)(1-r)$. The square-root completion attains both optima when the floor equals its own visibility, since its accessible pair has the corresponding overlap. At $r=0$ a failure identifies the spin exactly for either access model, giving $1-p^N$. At $r=1$ the support is common on each flag sector and exact deterministic whitening is infeasible for every finite $N$ when $0<\eta<1$. A visibility floor above $\nu$ has no allowed completion.

## Exact midpoint replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-failure-visibility/walsh_failure_visibility.py
~~~

At $x=0$ the optimal herald is $(9-\sqrt{17})/7$. With $\eta=2/3$, the required correct-spin flip probability is $k=1/4$. The replay certifies each capacity with rational radical bounds and verifies all eight target rows when the calibrated flip is feasible.

| Completion or floor | Failure visibility | Sharp minimum joint attempts | Sharp minimum side-first attempts |
|---|---:|---:|---:|
| Square-root completion | $\nu/\sqrt{17}$ | 1 | 2 |
| Optimal at zero floor | $0$ | 1 | 1 |
| Optimal at positive floor | $\nu/6$ | 1 | 1 |
| Optimal at maximal floor | $\nu$ | No finite number | No finite number |

The replay checks $\nu$ independently using the spin-reflection relation for the residual rays of the midpoint. It checks a zero-visibility example whose joint purifications are orthogonal and whose mixed accessible failures coincide. It also checks two attempts at the intermediate floor with the grouped and independent word-by-word certificates from the commuting collective threshold.
