# The exact positive Dirac heat action has no compact scale saddle

**Evidence.** Conditional written proof for the bare Euclidean product action. A standard-library rational certificate and a separate Arb enclosure on the round four-sphere with the actual-zero shell illustrate the identity. The calculation uses no observational targets. The previous result at `e0a5b986dc75` kept the internal masses exact and expanded the spacetime heat trace through linear curvature. Here the whole spacetime spectrum enters. [Curvature-linear calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/e0a5b986dc7583ca10252f26be89f4bcef865da2/experiments/ch39-omega-research/replay/ch39-common-shift-higgs-frames.md)

## Hypotheses and identity

Let $g$ be a metric on a closed Riemannian spin manifold of positive dimension $d$. Set $g_a=a^2g$ for $0<a<\infty$. Hold the gauge connection fixed as a connection and hold the finite internal Dirac matrix and homogeneous Higgs background fixed. Assume the exact squared spectrum, with multiplicities, is $\lambda_i^2/a^2+q_j$, where $\lambda_i$ are the outer Dirac eigenvalues at $a=1$ and $q_j\ge0$ are the squared internal masses. For the even product this follows by identifying spinor spaces under constant rescaling and using $D_a=a^{-1}D_A+\Gamma M$. In this expression $M$ is a self-adjoint internal endomorphism parallel for the fixed connection, $D_A$ commutes with $M$, and the outer chirality $\Gamma$ anticommutes with $D_A$. The anticommutator in the square vanishes. The eigenspaces of $M$ can also carry different outer twists. In that case the proof uses the corresponding direct sum with $\lambda_{i,j}$ in each block. A spatially constant matrix in a gauge can still have a nonzero covariant derivative.

Take a fixed, nonzero positive proper-time measure $\nu$ on $(0,\infty)$. For a finite measure in the compact Dirac example, a sufficient and necessary small-time condition for finiteness is $\int_0^1t^{-d/2}\,d\nu(t)<\infty$. The leading heat trace coefficient is positive and $\operatorname{tr}e^{-tM^2}$ tends to the positive internal dimension as $t\downarrow0$. Large times are bounded by the heat trace at unit time for each fixed $a$. More generally the argument applies whenever the following action is finite on an open scale interval. Write
$$
S(a)=\int_0^\infty \sum_{i,j} e^{-t(\lambda_i^2/a^2+q_j)}\,d\nu(t),
\qquad
u_i=t\lambda_i^2/a^2.
$$
The exact scale Ward identity is
$$
W(a):=\frac{d S}{d\log a}
=2\int_0^\infty\sum_{i,j}u_i e^{-u_i-tq_j}\,d\nu(t).
$$
For differentiation, take a compact scale subinterval $[l,r]$ and choose a finite $b>r$ in the domain. Put $\theta=(r/b)^2<1$, so that $u_i(b)\le\theta u_i(a)$ for $a\in[l,r]$. Each differentiated summand is bounded by $2[e(1-\theta)]^{-1}e^{-u_i(b)-tq_j}$, by $v e^{-v}\le e^{-1}$ for $v\ge0$. The majorant sums and integrates to a finite multiple of $S(b)$. The same domination controls continuity of the derivative. This proof keeps a gap between $r$ and $b$ and needs no positive proper-time lower bound.

Every summand in $W$ is nonnegative. A single retained $\lambda_i^2>0$ and any corresponding finite $q_j$ give a positive integrand at every $t>0$. There is also an exact finite comparison. For $0<a_1<a_2$ with both actions finite,
$$
S(a_2)-S(a_1)
=\int_0^\infty\sum_{i,j}
e^{-t(q_j+\lambda_i^2/a_2^2)}
\bigl(1-e^{-t\lambda_i^2(a_1^{-2}-a_2^{-2})}\bigr)\,d\nu(t).
$$
The expression is strictly positive under the same condition, even when finiteness is known only at the two endpoints. On an interval of differentiability it equals $\int_{\log a_1}^{\log a_2}W(e^x)\,dx$. With any fixed finite selection of aligned eigenmodes, fixed positive multiplicities or weights give the same criterion. A selection confined to outer zero modes has constant action even when some $q_j>0$. Adding finitely many positively weighted modes of the same form preserves the strict sign of the full action.

A gravitational stationary point with unrestricted overall scale must have $W(1)=0$, because $a=e^\varepsilon$ generates the admissible direction $\delta g=2g$ while the other fields are held fixed. The full Dirac operator on a closed positive-dimensional manifold has nonzero outer modes, so this condition fails at every finite scale covered by the hypotheses. This excludes compact Euclidean stationary points of the bare product heat action, including stationary points in a joint variation with independently variable fields. It also supplies a strict downhill direction to any smaller positive scale along the orbit. With finiteness on $(0,\infty)$, the infimum along the orbit is the outer-kernel contribution, by domination at one fixed positive scale as $a\downarrow0$.

## Changes of action and variational domain

- The earlier curvature-linear action in four dimensions is $a^4V\,\mathrm{Vol}(g)-a^2K\int R_g\,d\mathrm{vol}_g$ at fixed fields. Its scale derivative vanishes at mean scalar curvature $2V/K$, including the Einstein branch of that local model. For a single time atom this is $t\overline R=24$, using $V/K=12/t$. Higher heat coefficients and the rest of the exact trace matter for the scale equation. The strict identity above resolves that equation for the full trace.
- A fixed finite set of aligned modes or a fixed truncation of the positive proper-time measure obeys the same termwise proof. A fixed sharp energy cutoff in the spectral profile can introduce plateaus and jumps. A smooth nonincreasing cutoff has a nonnegative scale derivative wherever its trace can be differentiated, with strictness when a positive outer mode samples a strictly negative profile derivative. A prescription that co-scales the proper times or the retained weights with the metric has extra derivative terms.
- Write $V_g=\mathrm{Vol}(g)$. The volume-normalized trace has derivative $(W-dS)/(a^d V_g)$. Even a single positive outer eigenvalue at one time has a stationary normalized trace at $a^2=2t\lambda^2/d$. A fixed-volume variation excludes the scale direction. A heat-coefficient subtraction changes the derivative by the derivative of the subtracted terms. For example, for the massless outer operator with zero modes omitted from the spectral zeta function, $\zeta_{D_{a}^{2}}(s)=a^{2s}\zeta_{D_1^2}(s)$. In dimension four a simple residue at $s=1$ therefore scales as $a^2$, or $a^{-2}$ after volume normalization. Such a curvature readout has its own scaling law and can carry either sign.
- For a fixed four-dimensional Regge shape let $C_g=2\sum_h A_h\delta_h$ and $V_g$ be its volume at scale one. The deficit angles are invariant under length rescaling, areas scale as $a^2$, and four-volumes as $a^4$. Adding the bare terms $-K_R C_g a^2+\rho_R V_g a^4$ in the Euclidean convention gives the necessary scale equation $W(a)-2K_R C_g a^2+4\rho_R V_g a^4=0$. For $K_R>0$, $\rho_R\ge0$ and $C_g\le0$, the same strict sign excludes a scale saddle. Positive $C_g$ permits a competing sign. A zero of the combined scale derivative solves one necessary equation. Shape variation and microscopic derivation of the bare coefficients are separate conditions.

## Reproducible bounds

The finite certificate takes $\lambda^2=0,1,4$ with multiplicities $2,3,1$, $q=0,1$, and weights $1/3,2/3$ at $t=1/2,1$. For a nonnegative rational argument $x$, first reduce $x$ to $[0,1]$ by halving. The alternating Taylor sums through degrees 15 and 16 enclose $e^{-x}$ on that interval. Repeated squaring restores the original argument using exact rational arithmetic. For $S(1),S(2),W(1),W(2),S(2)-S(1)$ the certified intervals, in hundredths, are $[496,497],[710,711],[341,342],[241,242],[213,214]$. The replay also checks the kernel-only and a single nonzero aligned case.

For the round $S^4$ of unit reference radius with trivial outer twist, square the Dirac eigenvalues $\pm n$ with $n\ge2$. The multiplicity of $n^2$ is $8\binom{n+1}{3}$, including both signs. Use the radius-squared 867 Behrend shell, its 135 edges and its actual $\zeta$-zero no. 35. Reuse the previous construction of the grounded 18-mode matrix $B$ on the 19-site shell, keeping the incidence degrees at the removed pole and omitting the onsite potential. Phases use the fixed 724 and 804 squared chord lengths and the sign at length squared 200. The two internal choices are $Q=B,B^2$, each nonnegative since $B$ is a grounded unit magnetic Laplacian. Take equal weights at $1/64,1/32$ in the same dimensionless units as the curvature-linear model. [Round-sphere Dirac spectrum](https://arxiv.org/abs/gr-qc/9505009) · [Pinned actual-zero shell source](https://github.com/the-omega-institute/trureturing-experiments/blob/989eee8362a8466e8d0af2e6808fb2427f43fc30/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py)

The 192-bit Arb computation sums outer levels through $n=192$. For $1\le a\le2$, put $c=t/a^2\in[1/256,1/32]$. The ratio of successive omitted terms, for either trace or derivative, is bounded above by
$$
\frac{n+2}{n-1}\left(\frac{n+1}{n}\right)^2
\frac{1}{1+(2n+1)/256}<\frac12 \qquad(n\ge193).
$$
Each factor decreases there. Use $e^{-cn^2}\le 2^{-\lfloor n^2/256\rfloor}$ at the first omitted index, $2cn^2\le n^2/16$ for its derivative term, and double each bound for the tail. With internal trace at most 18, each omitted contribution is below $2^{-100}$. The following integer lower endpoints, paired with the next integer as upper endpoint and divided by $10^6$, therefore enclose the full infinite trace and its scale derivative.

| $Q$ | $a$ | $S$ lower numerator | $W$ lower numerator |
| --- | ---: | ---: | ---: |
| $B$ | 1 | 23379726946 | 94381959792 |
| $B$ | 2 | 379268483130 | 1520545504758 |
| $B^2$ | 1 | 3611570034 | 14571996317 |
| $B^2$ | 2 | 58541364299 | 234670914759 |

From the replay directory or with the single replay file, use Python 3.9 or newer.

```sh
python3 ch39-exact-heat-metric-dilation.py
```

For the sphere certificate, install `python-flint==0.9.0` and use the two source files packaged beside the replay or download them individually into the same directory. The replay checks their SHA-256 hashes before use. [Pinned grounded-shell script](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/e0a5b986dc7583ca10252f26be89f4bcef865da2/experiments/ch39-omega-research/replay/ch39-common-shift-higgs-frames.py) · [Pinned shell source](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/989eee8362a8466e8d0af2e6808fb2427f43fc30/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py)

```sh
python3 ch39-exact-heat-metric-dilation.py --sphere-shell
```

## Scope for the four questions

The obstruction concerns the compact Euclidean bare action at fixed proper times and fixed internal spectrum under the scale variation. For question 1 the same class lacks a jointly stationary compact gravity–Higgs background on which to obtain the requested electroweak scale. Gauge threshold closure and Higgs parameters still require derivations. For question 2, the selection of three chiral generations is open. For question 3, the Yukawa, mixing, neutrino and proton-decay readouts are open. For question 4, a dynamical mechanism that changes or removes this scale equation is required for a compact saddle. Recovering Lorentzian helicity-two propagation, absolute $G_N$ and the sign and size of the physical cosmological constant remains open. The four common-action problems remain open. [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
