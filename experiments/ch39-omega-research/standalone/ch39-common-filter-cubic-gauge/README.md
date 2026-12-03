# Common-cutoff obstruction for the two cubic heavy spectra

At three specified positive Riemann zeros, neither the reflection-odd monomial cubic nor the universal 49-angle selected cubic supplies the gauge threshold of the fixed three-copy locking branch. With the actual massive vectors and scalars filtered as well, the predicted-minus-target inverse-coupling projection is greater than **3.53992** in the finite proper-time scheme. It remains greater than **2.87768** if the old finite vector conversion and the fixed coupled light-running displacement are inserted as specified below. The proof uses a finite sorted list of thresholds. The mass enclosures and inequalities can be replayed with directed Arb arithmetic. [Original questions][questions] · [Certificate](certificate.json) · [Replay](replay.py)

## Spectra and normalization

The ordinals are $1$, $2{,}852{,}211{,}511$, and $766{,}838{,}725{,}799$, counting analytic multiplicity. Use the full six-dimensional $\omega$ character of the nineteen-site Behrend shell, with the signed Berry transport and the two clock angles at each true zero. The two pinned calculations certify the same zero in nested dyadic height boxes and agree on the monomial's mass enclosures. Each charged block has three positive modes. Assign each a Dirac mass $s\lambda^+$ with a common unit $s>0$. The blocks $X,C,E$, of charges $6Y_{\rm SM}=-4,1,6$, are $(\bar3,1)_{-2/3}$, $(3,2)_{1/6}$, and $(1,1)_1$. The 49-angle rule changes only the cubic polynomial and supplies its coefficients before using the gauge targets. The locking background is the published central benchmark with $g_5=g_{10}=2g_{\rm low}$, $0.618<g_{\rm low}<0.621$ and $7.60578\times10^{14}<v/\mathrm{GeV}<7.60580\times10^{14}$. Its heavy spectrum was calibrated in the published logarithmic matching. Here the gauge inputs, tree coupling, $v$, and bosonic masses are inherited from that benchmark, with only its two Dirac mass groups replaced by the cubic spectra. [Monomial masses][monomial] · [Selected masses and determinant identity][selected] · [Fixed locking background][finite]

Write $T_i=8\pi^2/g_i^2=2\pi\alpha_i^{-1}$ in the $g_1=\sqrt{5/3}\,g_Y$ convention, $b=(41/10,-19/6,-7)$, and set
$$
p=(115,-333,218),\qquad k=(5,3,-8),\qquad
J(T)=\frac{p\cdot T}{402\pi}.
$$
Both vectors annihilate the universal tree term, and $p\cdot b=0$, $k\cdot b=67$. Each Dirac copy has $\beta=(4/3)I$, with $I=(4/5,0,1/2),(1/10,3/2,1),(3/5,0,0)$ respectively. The contractions $p\cdot\beta$ are $(268,-360,92)$, and $k\cdot\beta=(0,-4,4)$. Each contraction sums to zero across the three representations. [Gauge and beta conventions][finite]

## Exact finite bound for a common mass filter

For a measurable filter $0\le W(t)\le1$, write $F(m)=\int_m^\infty W(t)\,d\log t$ when finite. For signed weights $a_j$ with zero sum, the projected threshold $\sum_j a_j F(m_j)$ is well defined by differences even if the individual integrals diverge. In fact, for any common anchor $v>0$,
$$
\sum_j a_j\int_{m_j}^{v} W(t)\,d\log t
 = \sum_{j=1}^{n-1} S_j\int_{m_j}^{m_{j+1}}W(t)\,d\log t,\qquad
 S_j=\sum_{i\le j}a_i .
$$
Here the masses are ordered increasingly and weights at equal masses can be combined. This follows by integrating the step function $\sum_{m_i\le t}a_i$, whose support is bounded by the first and last threshold. The exact extrema over the filters are
$$
\sum_{j=1}^{n-1}\min(0,S_j)\log(m_{j+1}/m_j),
\qquad
\sum_{j=1}^{n-1}\max(0,S_j)\log(m_{j+1}/m_j).
$$
The indicators of the negative and positive steps attain the corresponding extrema. The prescription includes proper-time filters $W(t)=\exp(-t^2/Q^2)$ and their probability mixtures. For this hard proper-time lower limit, $F_Q(m)=E_1(m^2/Q^2)/2$. The identity also bounds mixture projections before averaging, since the projected integrals have finite bounds at any fixed spectrum. The sharpness claim refers to all measurable filters in $[0,1]$.

The $p$-projected Dirac contribution to $T$ is $-804L$, with
$$
 L=\frac13\sum_{i=1}^3\left[
 \int_{m_{Ci}}^{m_{Xi}} W(t)\,d\log t
 +\frac{23}{67}\int_{m_{Ci}}^{m_{Ei}} W(t)\,d\log t
 \right].
$$
Thus the integer step jumps for $201L$ are $-67,90,-23$ at $X,C,E$ respectively. For example, the reference monomial orders the thresholds as $C_1,E_1,X_1,C_2,E_2,X_2,E_3,X_3,C_3$, with cumulative integers $90,67,0,90,67,0,-23,-90,0$. Dropping the last two negative intervals gives the sharp maximum. Changing $s$ translates the whole list in $\log t$ and leaves the extrema invariant. At the first zero both $L$ step sequences are nonnegative, so the maximum is the full-log result. The two full-log results agree by the published determinant identity. Every mass enclosure, order, and signed partial sum for both projections is in the certificate. [Determinant identity][selected] · [Sorted steps](certificate.json)

| Zero ordinal | Monomial $\sup e^L$ less than | 49-angle cubic $\sup e^L$ less than |
| ---: | ---: | ---: |
| 1 | 42.72318 | 42.72318 |
| 2,852,211,511 | 2.68243 | 2.20920 |
| 766,838,725,799 | 2.66544 | 2.19519 |

The original full-log residual calls for $R_\star>21698.4758$ at these heights. This comparison uses the geometric mean within each multiplet. It is independent of which $C$ mode is paired with a particular $X$ or $E$ mode in the displayed expression for $L$. [Fixed full-log target][monomial]

## Full one-loop finite gauge matching

The finite prescription at $\mu_0=1\,\mathrm{TeV}$ is
$$
 T_i^{\rm pred}=\frac{8\pi^2}{g_{\rm low}^2}
       +b_iF_Q(\mu_0)+\sum_{j\ {\rm heavy}}\beta_{ij}F_Q(m_j).
$$
It uses zero-momentum heavy coefficients, the light subtraction $e^{-\mu_0^2 t}$, and the fixed measured inputs as the matching targets $T_i^{\rm data}$. Each locking vector coefficient includes Goldstone and ghost terms with the vector mass. The axial, two mixed, and pure-target vector masses in units of $v$ are $2g,\sqrt{2-\sqrt2}\,g,\sqrt{2+\sqrt2}\,g,g$, where $g=g_5=g_{10}$. Their $p$-weights are $42,-42,-42,0$. The scalar coefficients use $1/6$ times the real representation index. The Higgs triplet at $v$ is included and the heavy locking scalar at $\sqrt{48}v$ has zero gauge weight. The following table gives the signed bosonic jumps used in the certificate. The squared masses of the locking scalar rows run over the positive Hessian eigenvalues, including both distinct quadratic roots. [Finite prescription][finite] · [Vector indices][vectors] · [Scalar Hessian][scalars]

| Boson threshold | $p\cdot\beta_j$ | $k\cdot\beta_j$ |
| --- | ---: | ---: |
| Mixed $-$ | $-42$ | $-63$ |
| Higgs triplet | $44$ | $-1$ |
| Scalar $m^2/v^2=5-\sqrt{13}$ | $222$ | $-2$ |
| Pure target | $0$ | $0$ |
| Scalar $2$ | $898$ | $7$ |
| Scalar $4$ | $-561$ | $-4$ |
| Mixed $+$ | $-42$ | $-63$ |
| Scalar $6$ | $-1122$ | $-8$ |
| Axial | $42$ | $63$ |
| Scalar $5+\sqrt{13}$ | $222$ | $-2$ |
| Scalar $10$ | $2$ | $3$ |
| Scalar $12$ | $337$ | $3$ |
| Scalar $48$ | $0$ | $0$ |

The total beta vector including the light fields is $(-589/6,-589/6,-589/6)$. The bosonic $p$-weights sum to zero separately. Applying the same signed-step identity to these bosons gives $B_p(W)>-160.054089$ in $T$ units. The bosonic full-log projection instead lies near $+380.42976$. Using the lower bound for the bosons and the sharp lower bound $-804\sup L$ for the fermions is valid even if those extrema occur for different filters. It bounds the same-filter sum from below for every $s>0$ and every $W$ in the stated class. The central target $p\cdot T^{\rm data}$ lies between $-7649.508067$ and $-7649.508066$.

For a fixed-coupled-light comparison, let $x=g_i^{-2}$, $t_v=\log(v/\mu_0)$, $x^{(1)}(t_v)=x(0)-b\,t_v/(8\pi^2)$, and $\Delta T=8\pi^2(x(t_v)-x^{(1)}(t_v))$ componentwise. This integrates the pinned two-loop SM gauge and one-loop Yukawa system. In a **low-side** prediction it enters as $-\Delta T$. The replay extends the pinned interval integration to the other independent projection. Across the original scale window, $834.25663<p\cdot\Delta T<834.34883$ and $-27.34867<k\cdot\Delta T<-27.34559$. The old additive vector matching term is $\nu=-(35,33,32)/6$ in $T$, with $p\cdot\nu=-2$ and $k\cdot\nu=-3$. In the literal finite scheme above there is no additive conversion and the light term is exactly $bF_Q(\mu_0)$. The separate finite comparison with $+\nu-\Delta T$ treats both corrections as fixed at the inherited matching background. It stipulates that insertion and has no $Q$-dependent coupled light calculation. [Coupled SM running][light] · [Finite scheme and MS-bar conversion][finite]

| Zero ordinal | Cubic | Frozen bosons and fixed coupled light | Literal finite, all bosons filtered | All bosons filtered with $\nu-\Delta T$ |
| ---: | --- | ---: | ---: | ---: |
| 1 | Both | $3.30565$ | $3.53992$ | $2.87768$ |
| 2,852,211,511 | Monomial | $5.06782$ | $5.30210$ | $4.63986$ |
| 2,852,211,511 | 49-angle | $5.19139$ | $5.42566$ | $4.76343$ |
| 766,838,725,799 | Monomial | $5.07187$ | $5.30614$ | $4.64391$ |
| 766,838,725,799 | 49-angle | $5.19544$ | $5.42971$ | $4.76747$ |

The cells are strict lower bounds on $J(T^{\rm pred}-T^{\rm data})$. In the frozen column, the bosons retain their full logarithms and $\nu$, and the light term uses $b\,t_v-\Delta T$. Only the Dirac terms use $W$, with oriented integrals from their masses to $v$. In the other columns the same $W$ applies to all massive thresholds and the finite light integral. The bound therefore covers common proper-time mixtures with a finite matching equation and also their projected differences taken before averaging.

## The second coupling difference

In the literal finite scheme let $I_v(W)=\int_{\mu_0}^v W(t)\,d\log t$ and $B_k^v(W)=\sum_{j\ {\rm bosons}}(k\cdot\beta_j)\int_{m_j}^v W(t)\,d\log t$. The second gauge difference is
$$
 67 I_v(W)+B_k^v(W)-4\sum_i\int_{m_{Ci}}^{m_{Ei}}W(t)\,d\log t
 = k\cdot T^{\rm data}.
$$
The heavy $k$-weights sum to $-67$, so the $+67$ anchor at $v$ cancels the common $F_Q(v)$. The $X$ block drops out. For $W=1$ over the fermion thresholds the last term is $12\log(m_C/m_E)$ in geometric means. The second equation in a model with $\nu-\Delta T$ instead has target $k\cdot(T^{\rm data}-\nu+\Delta T)$. For the literal scheme, the certified necessary bands on $I_v$ are about $[27.17085,27.98916]$ at the first ordinal, $[27.11787,27.48385]$ at reference, and $[27.11787,27.48368]$ at holdout, covering both cubics. These bands are obtained by allowing the boson and fermion extrema independently and then applying $I_v\le\log(v/\mu_0)$ if desired. The bands alone describe a necessary condition. With frozen bosons and fixed coupled light, the $k$ residual in the two high-ordinal cases is already greater than $19.86$ in $T$ units for every fermion filter. At the first ordinal its enclosure crosses zero.

The $p$, $k$, and weak-component rows are independent. In the literal finite scheme the remaining weak equation has the common term $8\pi^2/g_{\rm low}^2-(589/6)F_Q(v)$, the light term $(-19/6)I_v(W)$, and the weak projected heavy integrals from each $m_j$ to $v$. Since the first difference has a strictly positive residual even after relaxing the other two equations, the complete gauge system has no solution at the stated spectra, including any putative joint gauge and vacuum solution with that same regulator. This conclusion uses the finite matching rule above, with no extra nonuniversal kinetic operators.

## Relation to the four questions

1. The calculation excludes common filtering as a gauge-threshold repair at the three fixed heights and fixed locking background. A derivation of the gauge and Higgs terms, including heavy and mixed higher loops, lattice matching and the Higgs mass and scale, remains open.
2. The three positive directions per tested charged block belong to the specified internal operator. Selecting three interacting four-dimensional chiral families requires the microscopic index and fermion measure.
3. The heavy threshold matrices provide no determination of the light Yukawa singular values, mixing matrices, neutrino operator, or baryon selection rule. Those require explicit sourced operators and their physical matrix elements.
4. The gauge obstruction suffices for the joint fixed-spectrum test for any common cutoff law. Gravity alone at the substituted spectra requires its own matched Newton and vacuum coefficients, Lorentzian helicity-two dynamics, and a controlled curved stationary vacuum.

A change of ultraviolet theory, a refit of the spectrum, or a different gauge subtraction requires a new calculation. The four questions still require one microscopic action that produces all four outcomes without posterior calibration. [Original four questions][questions] · [Original finite model and its refit][finite]

## Replay

From the experiments repository root with the pinned objects in Git, use Python 3.12, python-flint 0.9.0, FLINT 3.6.0, NumPy 2.5.4, and SymPy 1.14.0.

~~~sh
proof=experiments/ch39-omega-research/standalone/ch39-common-filter-cubic-gauge
python3 -B "$proof/replay.py" --repo . | diff - "$proof/certificate.json"
~~~

The replay hash-checks its pinned inputs and recomputes the ordered threshold sums, the boson coefficient census, and the coupled light projection. It uses the pinned directed mass enclosures, which can be reproduced by the two upstream replays. The default 220-bit and a 280-bit run agree on the output. In each fermion certificate row the fields are the mode name, the raw mass enclosure in the common unit, the jump and partial sum for $L$, and the jump and partial sum for $k$. The boson rows carry the threshold name, mass enclosure in units of $v$, jump, and partial sum in $T$ units. The $k$ boson rows include the $+67$ anchor at the Higgs triplet mass. A lower-bound enclosure records an interval for the computed bound, while the physical residual can be larger. [Executable replay](replay.py) · [Directed certificate](certificate.json)

[monomial]: https://github.com/the-omega-institute/trureturing-experiments/blob/07f79c499e39fe6f24f9620046168f11c74738a0/experiments/ch39-omega-research/standalone/ch39-reflection-odd-cubic-gauge/README.md
[selected]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[finite]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898/experiments/ch39-omega-research/standalone/ch39-common-heavy-regulator-window/README.md
[light]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[vectors]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/replay/ch39-locking-vector-spectrum.py
[scalars]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/replay/ch39-locking-scalar-spectrum.py
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
