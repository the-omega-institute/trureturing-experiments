# The signed Higgsed locking determinant on a round four-sphere

**Conditional written proof with exact algebra and directed interval replay.** At the six actual zeta zeros with indices 11485–11490, the minimally coupled Higgsed locking spectrum with the matched fundamental Higgs has a strictly negative derivative of its primed one-loop Euclidean action with respect to the log radius of a round four-sphere. The statement holds at every positive radius with the cutoff and locked background held fixed. It includes the weak-curvature radius corresponding to the book's observed positive $\Lambda G\sim10^{-122}$ target. The model uses measured $G$ to pick the cutoff, the absolute proper-time action, zero bare coefficients and zero tree vacuum energy. [Pinned signed spectrum and normalization][locking] · [Cosmological target][target]

## Einstein truncation and its scale

Use $M_P=G_{\rm meas}^{-1/2}$ and the convention that a round sphere of radius $a$ has $R=12/a^2$. At the measured-$G$ cutoff, the terms of orders zero and one in curvature are

$$
\Gamma_{0+1}=\int \sqrt g\left(\rho_{\rm loop}-\frac{M_P^2}{16\pi}R\right),
\qquad \Lambda=8\pi G_{\rm meas}\rho_{\rm loop}.
$$

This action formally gives $R_{\mu\nu}=\Lambda g_{\mu\nu}$ and $R=4\Lambda$. Its coefficient satisfies $-47.67633<\Lambda G_{\rm meas}<-47.67631$. With $1.280270<Q/M_P<1.280272$, the formal result has $116.3477<|R|/Q^2<116.3483$. The corresponding maximally symmetric sectional-curvature magnitude satisfies $9.6956<|R|/(12Q^2)<9.6957$. Thus a weak-curvature expansion at this cutoff cannot establish the formal negative-curvature Einstein vacuum. The curvature scale also exceeds every positive mass scale in the spectrum, since $m_i^2/M_P^2<2\times10^{-7}$. Curvature-squared local terms with constant coefficients are invariant under global metric rescaling in four dimensions and have zero radius derivative on this family. On the positive-curvature side the book's target would have $R/Q^2<2.45\times10^{-122}$ at the benchmark $\Lambda G=10^{-122}$. Its location merits a separate test using the curved operators. [Cutoffs, masses and local coefficients][locking]

## Determinant on the sphere

Work on a round external Euclidean four-sphere with the untwisted gauge and spin operators, the constant locked scalar background and the masses specified at the matching solution. Use background Feynman gauge and the parity-even fermion determinant. For a unit-sphere positive eigenvalue $\lambda$ the dimensionful eigenvalue is $m^2+\lambda/a^2$. The following three traces use the indicated multiplicities with $n\ge1$. The Dirac-square multiplicities include both signs of the Dirac operator.

| Trace | $\lambda$ | Multiplicity |
|---|---:|---:|
| Scalar, constant deleted $S$ | $n(n+3)$ | $(n+1)(n+2)(2n+3)/6$ |
| Coexact one-form $T$ | $(n+1)(n+2)$ | $n(n+3)(2n+3)/2$ |
| Dirac square $D$ | $(n+1)^2$ | $4n(n+1)(n+2)/3$ |

The bosonic entries can be obtained from the multiplicity-free $\mathrm{SO}(5)\downarrow\mathrm{SO}(4)$ interlacing rule. Write $\mathrm{SO}(5)$ highest weights as $(n,j)$ with integers $n\ge j\ge0$. The rank-one scalar bundle sees just $j=0$. The cotangent representation $(1,0)$ of $\mathrm{SO}(4)$ interlaces precisely with $(n,j)$ for $n\ge1$, $j=0,1$. Each $(n,0)$ summand lies in the range of the nonzero-mode scalar differential. The round Hodge Laplacian equals the rotation Casimir on this homogeneous bundle, with eigenvalue $n(n+3)+j(j+1)$. The dimension formula is $(2n+3)(2j+1)(n+j+2)(n-j+1)/6$. There are no harmonic one-forms. The Dirac entry uses the round spin structure and follows from the eigenvalues $\pm(k+2)$, $k\ge0$, of multiplicity $4\binom{k+3}{3}$ per sign. See Ikeda and Taniguchi, *On the spectrum of the Laplacian on forms on spherical manifolds*, Osaka J. Math. 15 (1978), 515–546. [Dirac spectra, Camporesi and Higuchi, Eq. (3.44)][dirac]

Write $S(y),T(y),D(y)$ for the corresponding heat traces at dimensionless time $y$. The full scalar trace is $S+1$ and the full one-form trace is $T+S$. The unbroken blocks give $T-S$ after priming the massless scalar Faddeev–Popov operators. Each broken block retains its full massive scalar Goldstone and ghost terms and gives $e^{-sm^2}(T-1)$, since its signed trace is the massive one-form plus one Goldstone minus two real scalar equivalents. Massive scalar constants likewise remain in the action. Their eigenvalues are fixed by the masses and their radius derivatives vanish.

There are five massless real scalar constants and two subtracted ghost constants per unbroken generator. Their signed sum before priming is $5-24=-19$, which would give an infrared divergence of the unprimed massless integral. Prime each of those operators separately and omit finite residual-gauge and scalar collective-coordinate volume factors. Equivalently, use a fixed large-proper-time bound on the original integral, subtract the radius-independent signed kernel contributions, and then remove the bound. These conventions specify the metric dependence of the Gaussian determinant used here. With a metric-dependent zero-mode normalization supplied separately, its derivative must be added. [Pinned gauge, Goldstone, ghost and scalar census][locking]

Let $s$ be physical proper time, $w=(aQ)^{-2}$, and $r=m^2/Q^2$. Hold $Q$ and the physical masses constant in the radius derivative. For one signed block the action is $-\frac12\int_{Q^{-2}}^\infty (ds/s)e^{-sm^2}K(s/a^2)$, with the sign and multiplicity included in $K$. Define $F=-\partial_{\log a}\Gamma$. For a unit positive-mode term of multiplicity one its contribution is

$$
W(\lambda,r,w)=
\int_w^\infty \lambda e^{-(\lambda+r/w)y}\,dy
=e^{-w\lambda} f(\lambda,r,w),
\qquad f=\frac{e^{-r}}{1+r/(w\lambda)}.
$$

The cutoff is kept fixed in physical proper time. The ratio in $f$ arises from integrating the radius derivative over that measure. On a compact radius interval the differentiated summands are bounded by an exponential in $\lambda$ times their polynomial multiplicities. The original primed action also converges in the infrared since the remaining operators have a positive gap at each finite radius. These bounds justify the sum, integral and derivative. In particular $0<f\le1$ and $1-f\le r+r/(w\lambda)$.

The coefficients of the positive-mode derivative are 12 massless and 111 massive coexact fields, $-7=5-12$ massless scalar equivalents and 294 massive real scalars, and $-45/2$ massless and $-30$ massive Dirac squares. These last weights use the signed half-Dirac convention for a Weyl component. The certified cap $r<r_*=1/8{,}000{,}000$ applies to all positive masses at all six zeros. The sign proof below allows each such mass to vary anywhere in the cap, while retaining its field type and multiplicity.

## Spectral comparison for all radii

Here the arguments of $S,T,D$ are $w$. The fermionic subtraction in $F$ has magnitude at most $H=(105/2)D$, since each mass factor is at most one. We first show

$$
120T+280S\ \ge\ \tfrac65 H=63D
\qquad(w>0).
$$

Index the Dirac term by $k=n+1\ge2$. For $k=2$ allocate 101 scalar copies of level 1, whose eigenvalue is 4 and whose total multiplicity is $505>63\cdot8$. For $k=3$ use the remaining 179 scalar copies of level 1 and all 120 coexact copies of level 1. The eigenvalues 4 and 6 are at most 9 and the total multiplicity is $2{,}095>63\cdot32$. For each $k\ge4$, assign level $n=k-2$ of both bosonic families. Both eigenvalues are smaller than $k^2$. Three times the difference between the assigned bosonic multiplicity and 63 times the Dirac-square multiplicity is

$$
388(k-4)^3+3696(k-4)^2+10796(k-4)+9240>0.
$$

Every assigned bosonic contribution is used once, and the exponential at each assigned eigenvalue is at least that of its matched Dirac term.

For $w\ge1/16$, all positive eigenvalues are at least 4 and $f\ge1-5r_*$. The net coexact part of $F$ is bounded below by $120T$ because $12+111(1-5r_*)>120$. The net scalar part is bounded below by $280S$ because $294(1-5r_*)-7>280$. Consequently $F\ge H/5>0$ on this range.

For $0<w\le1/16$, let $B=123T+287S$ be the bosonic trace with all its positive masses set to zero. The massive positive boson trace at zero mass is $111T+294S\le2B$. The loss in $F$ from these masses is at most

$$
2r_*B+\frac{r_*}{w} L,
\qquad L=\sum_{n\ge1}\left(111\frac{d_{T,n}}{\lambda_{T,n}}e^{-w\lambda_{T,n}}
                  +294\frac{d_{S,n}}{\lambda_{S,n}}e^{-w\lambda_{S,n}}\right).
$$

The table gives $d_{T,n}/\lambda_{T,n}\le5n/2$, $d_{S,n}/\lambda_{S,n}\le2n$, and both eigenvalues are at least $n^2$. Therefore $L\le866\sum_{n\ge1}n e^{-wn^2}\le866/w$. For the last bound, integrate $(u+1)e^{-wu^2}$ on $[n-1,n]$, then use $1/(2w)+\sqrt\pi/(2\sqrt w)\le1/w$.

To bound $B$ below, $d_{S,n}\ge n^3/3$ and $\lambda_{S,n}\le4n^2$. For $u\in[n-1,n]$, $n\ge u$ and $n^2\le2u^2+2$. Integrating gives $S\ge e^{-8w}/(384w^2)\ge1/(768w^2)$. Since $B\ge(6/5)H$, we obtain a uniform force bound,

$$
F\ \ge\ (\tfrac16-2r_*)B-\frac{866r_*}{w^2}
\ >\ \frac{1}{20w^2}
\qquad(0<w\le1/16).
$$

A stationary metric must have zero derivative under a change of its radius. The strict sign therefore excludes all round positive-curvature stationary metrics for the specified determinant and bare action, even if the locked matter would also be varied in the full stationary-point test. If a separately prescribed zero-mode factor contributes a finite log-radius force, the weak-curvature conclusion persists wherever its magnitude is at most $1/(20w^2)$.

## Weak-curvature expansion of the force

The exact sphere force also recovers the first two local coefficients. For each signed field block with flat coefficients $(g_i,\alpha_i)$, its unit-sphere heat trace is $g_i/(6y^2)+2\alpha_i/y+b_i(y)$. The scalar, one-form and Dirac coefficients are the standard minimal scalar, Hodge and Lichnerowicz coefficients, with the sign counted only once. The factor $1/6$ is the unit-sphere volume divided by $(4\pi)^2$. The remainder $b_i$ is bounded near zero by the heat expansion on a closed four-manifold and at large time by the bounded heat traces. Priming changes it by a constant. For the force, integrating by parts against $e^{-p y}$, with $p=m_i^2a^2$, bounds the contribution from $b_i$ by $2\sup|b_i|$ when $p>0$. When $p=0$, the primed trace and hence $b_i$ tend to zero, and the bound is $\sup|b_i|$. Thus the force has a bounded remainder uniformly in the masses and radius,

$$
F=\frac{S_0}{3w^2}+\frac{2S_R}{w}+O(1),
\qquad S_0=\sum_i g_i E_3(r_i),\quad S_R=\sum_i\alpha_i E_2(r_i).
$$

The replay gives $74.333331<S_0/3<74.333332$ and $7.66665<2S_R<7.66666$ at all six cutoffs. The force bound in the preceding section is explicit and independent of the unspecified constant in the asymptotic remainder. For a constant action density offset $\delta\rho$, stationarity at a prescribed radius requires $\delta\rho=F/(4\operatorname{Vol}(S^4_a))$, which tends to $-\rho_{\rm loop}$ at weak curvature. The model supplies zero for the offset under the stated absolute convention. [Heat-kernel conventions][heat]

## Scope for the four questions

The result concerns the fixed-background, untwisted, minimally coupled, parity-even Gaussian action regulated with a single sharp proper-time cutoff. The all-radius theorem is mathematical for these operators and this measure. Physical interpretation at radii comparable to or below $Q^{-1}$ requires independent ultraviolet control of the sextic model. Metric-dependent masses, nonminimal curvature couplings, nontrivial gauge backgrounds, a different vacuum subtraction, an independent bare volume term or higher-loop terms can change the force. The theorem has no negative-curvature operator input. The earlier additive bare Regge identification already fails the measured-$G$ normalization at every positive cutoff for the six samples. [Pinned bare Regge check][locking]

This supplies a curved-background obstruction for question 4 of the original four. Its microscopic spin-two limit, absolute Newton normalization and total vacuum coefficients still require derivation. The model uses matched one-loop thresholds and a symmetric Higgs block for question 1, and takes the three chiral copies as input for question 2. Those inputs do not settle the microscopic gauge thresholds, two-loop crossing, Higgs observables or derivation of the chiral census. The fixed determinant does not test the flavor or proton selection dynamics of question 3. The joint count of complete, no-fit derivations from the same microscopic action remains 0/4. [Original four questions][questions]

## Replay

Run `python3 -B replay.py` with Python, NumPy, SymPy and python-flint. The verified versions are Python 3.12.13, NumPy 2.5.4, SymPy 1.14.0 and python-flint 0.9.0. The program fetches the immutable upstream locking replay and its eight inputs, checks their SHA-256 values and runs the source certificates. An offline run uses `--pins DIRECTORY` with the upstream replay named `locking-replay.py` and its eight inputs under their original names. It checks the spectral comparison polynomials, the curvature/cutoff intervals, the census and the mass cap independently of radius. It also encloses actual positive-mode sums at four representative dimensionless times. [Replay source](replay.py)

| $w$ | $w^2 F$, rounded from the six-sample intervals |
|---:|---:|
| $1/256$ | 74.36140478064475 |
| $1/16$ | 74.34331314631404 |
| 1 | 21.64045642249717 |
| 10 | $4.312079503582024\times10^{-13}$ |

The replay sums 120 levels per family. The total absolute multiplicity of all terms at level $n$ is at most $3205 n^3$, and each eigenvalue is at least $n^2$. The successive-term ratio of $n^3e^{-w n^2}$ for $n\ge121$ is bounded by its value at 121, certified below $1/2$ at all four replay times. The numerical intervals use this tail bound and Arb arithmetic. The all-radius conclusion follows from the analytical inequalities.

[locking]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[target]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/ch11-induced-gravity-and-dark-energy.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/README.md#L13-L19
[dirac]: https://arxiv.org/abs/gr-qc/9505009
[heat]: https://arxiv.org/abs/hep-th/0306138
