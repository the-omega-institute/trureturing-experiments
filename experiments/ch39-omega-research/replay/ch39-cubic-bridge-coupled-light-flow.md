# Coupled light SM running in the cubic bridge benchmark

In the fixed three-copy cubic bridge, solving the coupled light running gives an upward inverse-coupling displacement $0.66057874<\Delta J<0.66064915$ throughout $v\in[7.59,7.63]\times10^{14}\,\mathrm{GeV}$. With the published magnetic-shell mass prescription, the extra term in the low-side matching equation still needs a negative projection of magnitude greater than $3.61752158$. The projection is $J=(115A_1-333A_2+218A_3)/201$ with $A_i=4\pi/g_i^2$. [Pinned one-loop-trajectory insertion][insertion] · [Bridge and magnetic-shell trial][bridge]

## Coupled initial-value problem

Use the three-generation, one-Higgs-doublet $\overline{\mathrm{MS}}$ SM EFT, $g_1=\sqrt{5/3}\,g_Y$, and $t=\log(\mu/(1\,\mathrm{TeV}))$. The exact decimal benchmark inputs at $t=0$ are $g=(0.467453,0.63811,1.0583)$ and $(y_t,y_b,y_\tau)=(0.8616,0.01401,0.010101)$. Set the other Yukawas and flavor mixing to zero. Let $x_i=g_i^{-2}$, $q_i=1/x_i$, $h_f=y_f^2$, and use $b,B,D$ in the pinned source's GUT normalization. The replay solves

$$
\dot x_i=-\frac{b_i}{8\pi^2}+\frac{-(Bq)_i+(Dh)_i}{128\pi^4},
\qquad
\dot h_f=\frac{h_f}{8\pi^2}\big[(Ch)_f-(Gq)_f\big],
$$

with $C=\frac12\left(\begin{smallmatrix}9&3&2\\3&9&2\\6&6&5\end{smallmatrix}\right)$ and $G=\left(\begin{smallmatrix}17/20&9/4&8\\1/4&9/4&8\\9/4&9/4&0\end{smallmatrix}\right)$. Both right-hand sides use the same evolving state. For $L=(115,-333,218)$, the reference is $x^{(1)}(t)=x(0)-bt/(8\pi^2)$, and $\Delta J=4\pi L\cdot(x-x^{(1)})/201$. Because $L\cdot b=0$, the sign of its derivative is the sign of

$$
 -(1989/5)q_1+651q_2+8652q_3+132h_t-6h_b+6h_\tau.
$$

The coupled displacement is smaller than the pinned one-loop-trajectory insertion of the gauge and Yukawa terms by $0.0043902$ to $0.00455541$ across the window. The insertion and the coupled solution describe the same light beta-function terms. Use the coupled displacement once and replace the insertion in the low-side equation by $-\Delta J$. Adding both counts the light terms twice. [Fixed beta coefficients and inputs][insertion] · [SMDR beta functions][smdr] · [1 TeV inputs, Table 2][inputs]

## Matching residual

Keep the original high-side coupling, one-loop scalar and vector thresholds (including the vector finite terms), and three-copy bridge indices at each pinned benchmark. Keep the original matching window and use its scales as evaluation points. For a cubic phase $u\in[0,1]$, let $R_\star=1/E_3(u)$ be the original one-loop bridge mass ratio. The replay checks monotonicity of the rational response $E_3$ exactly and encloses $R_\star$ in $(21698.4758,21698.4838)$. The shell trial uses square roots of isometric rank-three compressions of $H_{-4}$ and $H_2$ and one common mass unit. The two spectral bounds for each charge give

$$
 \sqrt{\frac{0.13529656}{23.25}} < R_{\mathrm{trial}} <
 \sqrt{\frac{23.32}{0.03403338}}
$$

for every phase and compression. The use of $H_2$ supplies trial masses for the unsplit $Y$ fields while the threshold retains their physical gauge indices. [Fixed one-loop cubic fit and six zero indices][cubic] · [Mass trial and one-loop matching projection][bridge] · [Exact rational spectral certificate][shell]

In inverse-coupling units the fermion threshold projects to $-2\log R/\pi$. Thus the remaining term on the right of the matching equation, written at $1\,\mathrm{TeV}$, must project to $-D_{\rm rem}$, where

$$
 D_{\rm rem}=\frac2\pi\log(R_\star/R_{\mathrm{trial}})-\Delta J.
$$

The whole window is covered even if the phase and trial mass ratio vary within their certified bounds. Substituting the upper spectral cap for $R_{\mathrm{trial}}$ gives the most favorable bound allowed by that cap.

| Quantity | Strict enclosure |
| --- | ---: |
| $\Delta J$ at $7.59\times10^{14}\,\mathrm{GeV}$ | $(0.66057874040,0.66057874042)$ |
| $\Delta J$ at $7.63\times10^{14}\,\mathrm{GeV}$ | $(0.66064914739,0.66064914741)$ |
| $\Delta J$ at the six pinned zero scales $n=11485,\ldots,11490$ | $(0.66060657452,0.66060657454)$ |
| $D_{\rm rem}$ for the full magnetic-shell trial | $(3.61752158,7.33427910)$ |
| $D_{\rm rem}$ evaluated at the favorable spectral cap | $(3.61752158,3.61759224)$ |

The same light EFT equation gives $0\le\Delta J<0.773187$ from $1\,\mathrm{TeV}$ through $10^{19}\,\mathrm{GeV}$. If the cubic high-side projection is held fixed beyond its window, this broader calculation gives $D_{\rm rem}>3.50498$. This is a bound on the stipulated EFT extrapolation.

## Certificate and scope

The replay pads each enclosed starting state $X$ to a positive box $P=X+[-p,p]$. For step length $s$, it verifies $s|F_i(P)|<p_i$ for every coordinate of the vector field $F$. A first-exit argument and local existence in the positive box put the whole solution segment in $P$. Integrating $F(P)$ tightens this to $U=X+[0,s]F(P)$. At any state, formal substitution in the ODE yields the normalized time derivatives, with the reciprocal gauge series obtained from $x_iq_i=1$. The replay propagates the Taylor polynomial through degree five using derivatives at $X$, plus the sixth-order Lagrange remainder enclosed over $U$. Its Arb balls include rounding and the logarithmic endpoint conversions. It checks the strict derivative sign for $\Delta J$ in every $U$, so the endpoint bounds cover the continuous windows. The six-zero projection reuses the certified interval for the original scale, $760578745020976<v/\mathrm{GeV}<760578745020977$. [Original zero-scale enclosure and replay][insertion] · [Coupled replay](ch39-cubic-bridge-coupled-light-flow.py)

The written first-exit and Taylor arguments justify the finite interval checks for this initial-value problem. Solving the truncated system resums some higher-order effects from iteration. The numerical claims use the specified $\overline{\mathrm{MS}}$ coupling definitions and boundary inputs. A two-loop GUT matching calculation also requires heavy vector, scalar and fermion decoupling, including mixed heavy–light diagrams and the finite terms in the same scheme. If heavy fields are resolved at separate masses, the running and decoupling must use the associated EFTs and attribute the already included light running once.

This addresses one gauge-threshold test in Chapter 39, Question 1. A common microscopic action still has to supply the dimensionful heavy spectrum, the relative hierarchy, and the gauge and Higgs matching. Questions 2–4 still require the interacting chiral index and family multiplicity, the flavor and baryon-operator dynamics, and the gravitational continuum and vacuum energy. [Original four questions][questions]

## Replay

From this directory, run with Python 3, python-flint and SymPy. The replay was checked with Python 3.12.13, python-flint 0.9.0 and SymPy 1.14.0. It checks the hashes of the pinned insertion, cubic response and shell-bound sources. It recomputes the interval and rational inequalities using the earlier shell and scale certificates as inputs.

~~~sh
python3 -B ch39-cubic-bridge-coupled-light-flow.py
~~~

[insertion]: https://github.com/the-omega-institute/trureturing-experiments/blob/be3e52bd7ccffc071db0665a81daca8f4519fee5/experiments/ch39-omega-research/replay/ch39-cubic-bridge-light-two-loop.md
[bridge]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py#L59-L83
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/8d55834530d485526cdda963bcd9c26ab7b2b307/experiments/ch39-omega-research/replay/ch39-unit-shell-rational-bandwidth.py
[smdr]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-smdr/betas.c#L105-L168
[inputs]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
