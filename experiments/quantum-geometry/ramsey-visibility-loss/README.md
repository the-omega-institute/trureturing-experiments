# Independent visibility loss in coherent Ramsey curvature probes

In the calibrated timelike clock fan, suppose each single-pass qubit clock has known visibility $v\in[1/2,1]$ and the losses on different passages are independent. At fixed scale $h$ and confidence, the statistical curvature resolution with $N$ passages is of order
$$
\frac{\max\{N^{-1},\sqrt{(1-v)/N}\}}{\omega h^3}.
$$
In the exact one-parameter constant-curvature family the minimax confidence radius is this expression clipped by the width of the supplied curvature interval, up to constants. The full fan estimator also has its geometric error of order $h^2$. This experiment adapts the established dephasing crossover in phase metrology to marked timelike intervals with finite-confidence upper and lower estimates. [Research issue #1226](https://github.com/the-omega-institute/trureturing-experiments/issues/1226) · [Coherent clock protocol](../ramsey-coherent-curvature/README.md) · [Dephasing-limited metrology](https://arxiv.org/abs/1201.3940)

## Query model

Use the twenty marked geodesic pairs at scales $s=h$ and $s=h/2$ with known flat reference times $\tau_0$. One passage at a classically selected setting acts on the clock qubit as the unitary phase $\theta=\omega(\tau-\tau_0)$ followed by dephasing, with off-diagonal multiplier $v e^{i\theta}$ in the calibrated phase basis. The diagonal entries are unchanged. The parameter enters through these stipulated channels only. Reference phases, setting labels, the gap and the visibility are supplied identically under the alternative hypotheses. Arbitrary ancillary systems, entanglement and parameter-independent interleaved operations are allowed. The classical selector may read earlier outcomes. Each use sends one clock once through its selected passage. The dephasing environment is inaccessible. [Marked timelike intervals](../timelike-riemann-fan/README.md)

Fix a confidence failure probability $\epsilon\in(0,3/8)$. The scale is sufficiently small that $|\theta|\le\pi/6$ on the finite fan uniformly over the geometric class considered for the upper bound.

## Contrast-limited GHZ estimator

A block of $m$ clocks on one setting is prepared in $(|0\rangle^{\otimes m}+|1\rangle^{\otimes m})/\sqrt2$. Each clock goes through that setting once. On the two-dimensional block subspace the signed quadrature means are $v^m\cos(m\theta)$ and $v^m\sin(m\theta)$. Write $a=1-v$. For $a>0$, restrict to $m\le1/(2a)$ so that $v^m\ge1-ma\ge1/2$. When $a=0$, all block sizes have unit contrast. [GHZ Ramsey clocks with dephasing](https://arxiv.org/abs/quant-ph/9707014) · [Robust phase unwrapping](https://arxiv.org/abs/1502.02677)

Set $n=\lfloor N/40\rfloor$ passages per setting. Choose a positive integer $B$ with
$$
\frac{160 e^{-B}}{1-e^{-1}}\le\frac{\epsilon}{2}.
$$
When $n\ge1024(B+1)$, take the largest power of two $M=2^J$ at most $n/[1024(B+1)]$ and at most $1/(2a)$ if $a>0$. Use block size $2^j$ with $128(B+J-j)$ independent blocks per quadrature at each $j=0,\ldots,J$. Each empirical quadrature stays within $1/8$ of its mean except with probability $2e^{-(B+J-j)}$. This follows from Hoeffding for a variable in $[-1,1]$. A union bound across quadratures, settings and stages gives failure probability at most $\epsilon/2$. Dividing by the calibrated contrast gives each coordinate error at most $1/4$, so the circular angle error is at most $\pi/6$. The entire localization stage uses at most $n/2$ passages, since its total cost is bounded by $512(B+1)M$. Starting from the principal first angle, lift each subsequent angle near twice the preceding lifted angle. The true lift is within $\pi/2$ of the prediction on the good event and is unique. The estimate of $M\theta$ is then within $\pi/6$.

For refinement, use $r=\lfloor n/(4M)\rfloor$ further blocks per quadrature at size $M$, using at most $n/2$ more passages. A second union bound gives empirical coordinate errors at most $b=\sqrt{2B/r}$ with additional failure probability at most $\epsilon/2$. Here $r\ge256(B+1)$, so $b\le1/8$. After contrast correction the Euclidean error is at most $2\sqrt2 b$, and the angle error is at most twice that. The lift relative to the already localized angle at size $M$ is unique. Dividing the refined angle by $M$ gives phase error
$$
O_\epsilon\!\left(\frac{1}{M\sqrt r}\right)
=O_\epsilon\!\left(\frac{1}{\sqrt{NM}}\right)
=O_\epsilon\!\left(\max\{N^{-1},\sqrt{a/N}\}\right).
$$
The error constants are uniform in $v$.

To estimate the full curvature tensor, divide each phase error by $\omega$, clip the proper time to the interval $[0,Cs]$ from the independent-clock estimate, then square. The section estimates divide the squared-time errors by quantities proportional to $s^4$, giving statistical errors of order the phase error divided by $\omega s^3$. The two-scale combination amplifies by a fixed constant and cancels the linear geometric bias. Applying the fixed inverse design gives the stated full fan upper bound with additive $O(h^2)$. [Independent-clock error propagation](../ramsey-timelike-curvature/README.md)

## Adaptive lower bound

Compare two curvatures in $[0,1]$ in the marked constant-curvature family. For sufficiently small $h$, the phase separation at every prescribed setting is bounded by $C_0\omega h^3|\kappa_1-\kappa_0|$. The unitary hybrid bound for one fixed classically labeled setting gives trace-distance cost at most half the absolute phase separation, also on clock and ancilla together. Dephasing is a common postprocessing. Replacing all $N$ queries gives a bound of $N$ times the largest single-use cost, including classical adaptive selection. Taking a separation of order $\min(1,1/(\omega h^3 N))$ with a sufficiently small multiplier gives the noiseless part of the lower bound.

For $a>0$ and $Na\ge1$, use a local classical simulation. In a setting measured relative to its phase at $\kappa_0$, write the relative phase as $\Delta$. Choose $\phi$ with $\cos\phi=2v-1$ and $\sin\phi=2\sqrt{va}$. The triangle of phases $1,e^{i\phi},e^{-i\phi}$ represents the channel with multiplier $v e^{i\Delta}$ by probabilities
$$
w_0=\frac12-\frac{v(1-\cos\Delta)}{2a},
\qquad
w_\pm=\frac{1-w_0\pm v\sin\Delta/(2\sqrt{va})}{2}.
$$
At $\Delta=0$ these weights are $(1/2,1/4,1/4)$. For $|\Delta|\le\sqrt a/4$ all weights are positive. Indeed $|w_0-1/2|\le1/64$ and $|v\sin\Delta/(2\sqrt{va})|\le1/8$. The convex combination is exact on both diagonal and off-diagonal entries, so it gives the channel on clock and ancilla together. With $x=w_0-1/2$ and $y=v\sin\Delta/(2\sqrt{va})$, classical relative entropy with natural logarithms satisfies
$$
D(w(\Delta)\|w(0))\le\chi^2(w(\Delta),w(0))
=4x^2+2y^2\le\Delta^2/a.
$$
The first inequality follows from $\log u\le u-1$. The last uses $1-\cos\Delta\le\Delta^2/2$, $|\sin\Delta|\le|\Delta|$, and $\Delta^2/a\le1/16$. [Classical simulation of a dephasing channel](https://arxiv.org/abs/1201.3940)

For adaptive queries, keep the simulator's sampled phase labels in an auxiliary classical transcript. Conditional on the full transcript so far, all quantum updates and the law of the next classical setting are the same under both hypotheses. Only the next simulator label has hypothesis-dependent probabilities, with the uniform single-setting relative entropy bound. The classical chain rule adds at most $N\max_{\mathrm{setting}}\Delta^2/a$ for the extended transcript, including the final outcome. Its observed marginal obeys the same bound by data processing. Pinsker then controls the total variation of that marginal. This simulation uses fixed phase vertices per setting in the two-point comparison.

Take the curvature separation to be a sufficiently small fixed multiple of $\min(1,\sqrt{a/N}/(\omega h^3))$. Since $Na\ge1$, the maximum phase separation lies in the prescribed local triangle neighborhood. The observed total variation is at most $1/4$. The two-point test forces a worst-hypothesis probability at least $3/8$ of error at least half the separation. For $Na<1$ the noiseless hybrid term dominates. For $v=1$ it is the only term.

## Fixed-scale minimax interpretation

The exact interval of pair $(0,7)$ at the larger scale $h$ has $\tau/h$ analytic in $\kappa h^2$ with expansion $1-8\kappa h^2+O((\kappa h^2)^2)$. This follows from the constant-curvature cosh identity and the analytic square-root argument. Thus $|\partial_\kappa \tau|$ is bounded above and below by positive constants times $h^3$ uniformly on $[0,1]$ for small $h$. Project the estimated phase onto the exact phase range of that pair and invert its monotone map to curvature. This turns the phase upper bound into a curvature bound without a geometric remainder in this one-parameter model. Using the prior midpoint when the bound exceeds the prior width enforces saturation. For budgets below the localization minimum at fixed confidence, the prior midpoint also suffices by reducing the allowed upper scale so that $\omega h^3N\le1$ throughout these finitely many budgets. The two-point lower bound is valid even when all forty settings are available adaptively. [Exact cosh benchmark](../ramsey-timelike-curvature/README.md)

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/ramsey-visibility-loss/ch39-ramsey-visibility-loss.py
~~~

The examples check the triangle mixture at a phase with rational sine and cosine, the strict positivity and relative-entropy majorant, and integer budgets and contrast certificates on either side of the crossover and at unit visibility.
