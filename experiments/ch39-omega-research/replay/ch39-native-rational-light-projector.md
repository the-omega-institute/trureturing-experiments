# Rational certificate for the true light projectors at zeta zero #2,852,211,511

For the original nineteen-site Hermitian shell at this actual zero, both charge matrices have exactly three eigenvalues below 9 and none in the closed interval `[8.9,9.1]`. The probability bounds apply to every Hermitian matrix in the respective entry box, including the unrounded physical operator. The largest diagonal of the orthogonal light projector equals the largest site probability achievable by a unit light vector. For each charge its enclosure is the same as the enclosure at the named site `(1,29,5)`.

| Charge | Named site and all-site maximum probability | Upper bound on any light site amplitude | Minimum heavy probability with the other two legs free, over the reference band |
| --- | --- | ---: | --- |
| +1 | [0.340834703191620943306908, 0.340834703191620943306909] | 0.583810502810304829571493 | [0.163298900657329922374198, 0.163298900663165613654383] |
| −4 | [0.334700020505367322424316, 0.334700020505367322424317] | 0.578532644286705158112147 | [0.168121763266012440996865, 0.168121763271916590661136] |

The maximizers belong to the three sites `(1,29,5)`, `(5,1,29)`, and `(29,5,1)`. Each of the other sixteen sites is strictly separated below them throughout either box. The probability enclosures refine the earlier Arb bounds for the same operator. The rational verification of the true spectral projectors in an independent-entry box supplements the earlier OmegaMath proof of the complex Gram inequality and its rounded site-coordinate fixture. The earlier joint product overlap bound of 0.494832 when both fermions are light remains the sharper bound in that setting. [Original operator and vertex][original] · [Previous heavy-probability certificate][heavy] · [OmegaMath Gram result and fixture][gram]

## Analytic inputs

The fixed original shell source constructs all nineteen nonnegative lattice sites of squared radius 867 in its published order, retains 135 edges with squared chord at most 804, and uses the original determinant phase, sign on chord 200, clock phases on chords 724 and 804 relative to chord 244, and three softened spokes incident to the pole `(17,17,17)`. The matrix is the original charge-`q` weighted magnetic Laplacian with upper off-diagonal entries `−w φ^q` and conjugate lower entries. The original spoke deficit is `(23/25)2^-20 / (γ² + 1/4 + 30 + 2/15)` at height γ. The replay checks the original source and the two input JSON digests. [Pinned model][model] · [Pinned zero input][zero] · [Pinned reference target][target]

With python-flint 0.9.0 and FLINT 3.6.0 at 512 bits, the input generator replays the complete-strip counts 2,852,211,510 and 2,852,211,511 at heights 1001884150.15625 and 1001884150.1875. Hardy Z has strict negative and positive signs at the inner dyadics in the input. Continuity and the one-count difference isolate the unique zero by multiplicity and locate it on the critical line inside the inner interval, whose width is `2^-91`. The code evaluates the original phases, weights and entries over that entire interval. Each real or imaginary component is rounded outward onto the grid `2^-112 ℤ` from Arb's directed ball endpoints. The entry file stores the upper triangle as four integers per entry, in lower-real, upper-real, lower-imaginary, upper-imaginary order. The lower triangle is its Hermitian conjugate. This step relies on FLINT's rigorous zero count and ball evaluations. The `[0.862106278470,0.862106278474]` target interval is inherited from the separately published five-tower reference flow. [Input generator](enclose-ch39-native-rational-light-projector.py) · [Entry boxes](ch39-native-rational-light-projector-entries.json) · [FLINT source][flint] · [Python binding source][binding]

## Finite matrix proof

Let $A$ be the rational Hermitian entry-box midpoint and $H=A+E$ any Hermitian matrix in the box. The checker sums the squared component half-widths, doubling the off-diagonal contributions. A rational square-root ceiling $\rho$ bounds $\|E\|_2\le\|E\|_F$. These ceilings are below $4.613\times10^{-28}$ for +1 and $5.322\times10^{-27}$ for −4.

1. At each $c\in\{8.9,9.1\}$ compute $A-cI=LDL^*$ over Gaussian rationals, with $L$ unit lower triangular and $D$ real diagonal. Congruence changes $H-cI$ to $D+L^{-1}EL^{-*}$. The checker proves $\rho\|L^{-1}\|_F^2<\min_j|D_{jj}|$. Along the line from $D$ to the perturbed matrix the norm of the change stays strictly below the distance from zero to the diagonal spectrum, so the inertia is constant. There are three negative pivots at both shifts. Thus $P=\mathbf1_{(-\infty,9)}(H)$ has rank three, with the remaining spectrum above 9.1.

2. Generate a Gaussian-rational $19\times3$ trial matrix $X$ from the three listed columns of a fixed-point polynomial iterate at $A$. The iteration starts at $M=(A-9I)/32$ and replaces $M$ by $(3M-M^3)/2$ with component rounding to multiples of $10^{-40}$, then proposes columns of $(I-M)/2$. All claims about its span follow from the subsequent exact checks. With $G=X^*X$, positivity of $G-I/16$ certifies column rank and $\|G^{-1/2}\|_2<4$. Form $Q=XG^{-1}X^*$ exactly. It is the orthogonal trial projection. Set $U=XG^{-1/2}$ in the proof. The positive definiteness of $(8.9-\rho)G-X^*AX$ gives $U^*HU<8.9I$ as a quadratic form.

3. Set $R=(I-Q)HU$. Using $\|U\|_F=\sqrt3<2$ gives
   $$
   \|R\|_F\le 4\|(I-Q)AX\|_F+2\rho.
   $$
   For an orthonormal matrix $W$ spanning the true heavy space, put $C=W^*HW$, $B=U^*HU$ and $S=W^*U$. Then $CS-SB=W^*R$. In orthonormal eigenbases of $C$ and $B$, every scalar difference multiplying an entry of $S$ is at least $9.1-8.9=0.2$. It follows that $\|(I-P)U\|_F=\|S\|_F\le\|R\|_F/0.2$. For equal-rank projections, $\|P-Q\|_2=\|(I-P)Q\|_2\le\|(I-P)U\|_F$. To see the equality, $(P-Q)^2$ splits on $\operatorname{ran}P\oplus\ker P$ into $P(I-Q)P$ and $(I-P)Q(I-P)$. If $V$ is an orthonormal basis matrix for the true light space, their norms are the norms of $I-(V^*U)(V^*U)^*$ and $I-(V^*U)^*(V^*U)$. These agree by the singular value decomposition of the square matrix $V^*U$. The resulting bounds $\epsilon$ on $\|P-Q\|_2$ are below $4.613\times10^{-27}$ and $5.322\times10^{-26}$. In particular $|P_{ii}-Q_{ii}|\le\epsilon$ at each site. [Exact checker](ch39-native-rational-light-projector.py) · [All nineteen site intervals](ch39-native-rational-light-projector.json)

## Gram slack on the physical split

Take $a=e_i$, any unit light $u$, and $p_i=P_{ii}$. In the OmegaMath two-block Gram identity, the cross-band term is $1-p_i$, since $u$ has no heavy component. The within-light term is $p_i-|u_i|^2$, which vanishes for $u=Pe_i/\sqrt{p_i}$ if $p_i>0$. Thus the optimal light amplitude at site $i$ is $\sqrt{p_i}$, and the minimum cross-band term over all sites is $1-\max_i p_i$. This is a spectral split of the unrounded operator. [Complex Gram identity and arithmetical scope][gram]

For three unit legs in the counting norm and the original onsite coefficient one, Cauchy–Schwarz gives $|\sum_i u_i v_i h_i|\le\|u\|_\infty$. Equality for fixed $u$ is achieved by two site vectors at a maximum coordinate. The amplitude bounds therefore exclude 0.862106 with either fermion strictly light, even allowing the other fermion and the Higgs to vary freely. For a target $y>\sqrt{\max_i p_i}$, the minimum heavy probability when the other two legs are free is
$$
t=\left(y\sqrt{1-p}-\sqrt{(1-y^2)p}\right)^2,\qquad p=\max_i p_i.
$$
Indeed the highest site amplitude at heavy probability $t$ is given by the sum of the aligned light and heavy site contributions $\sqrt{p(1-t)}+\sqrt{(1-p)t}$ on its increasing branch. Solving the first attainment gives the formula. Equivalently it is the square of $\sin(\arccos\sqrt p-\arccos y)$, so it decreases with $p$ and increases with $y$ on this branch. At the maximizing site the aligned unit mixture of $Pe_i$ and $(I-P)e_i$ has within-band Gram terms zero, with all slack $1-y^2$ in the physical cross-band term. The checker encloses this slack for the full reference band and brackets the endpoint heavy probabilities using integer square roots. The two heavy-probability intervals in the table refer to separate one-leg optimizations. [Original sharp one-leg formula and joint constraints][heavy]

## Replay and scope

Run the following with the named files beside their programs. The matrix checker uses Python 3.12 and only standard-library integer and Fraction arithmetic. Its output intervals for probabilities and amplitudes are scaled by $10^{24}$ and the norm error ceilings by $10^{40}$. The analytic step uses the pinned python-flint build. Both scripts use active assertions.

~~~sh
python3 -B enclose-ch39-native-rational-light-projector.py > entries.replayed.json
cmp ch39-native-rational-light-projector-entries.json entries.replayed.json
python3 -B ch39-native-rational-light-projector.py > result.replayed.json
cmp ch39-native-rational-light-projector.json result.replayed.json
~~~

The result concerns the finite model and the fixed tree-level matching convention at 1 TeV. For question 1 the reference flow supplies the target and the action still needs to determine normalization, thresholds and the Higgs potential. For question 2 the finite spectral cut has rank three for each listed charge, with a four-dimensional chiral construction, doubling control and dynamical family selection still needed. For question 3 the result constrains the unit onsite top interaction, with the full Yukawa, neutrino and baryon operators still to derive. For question 4 the continuum Lorentzian graviton, Newton normalization and vacuum energy remain open. The common-action score is 0/4. [Original questions][four]

[original]: https://github.com/the-omega-institute/trureturing-experiments/blob/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research/replay/ch39-native-local-top-overlap.md
[model]: https://github.com/the-omega-institute/trureturing-experiments/blob/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research/replay/ch39-native-local-top-overlap.py
[zero]: https://github.com/the-omega-institute/trureturing-experiments/blob/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.json
[target]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-prime-two-top-uniqueness.md
[heavy]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee71494d2519ba25a5d556633d86c2fc6d3a045c/experiments/ch39-omega-research/replay/ch39-native-top-heavy-probability.md
[gram]: https://github.com/the-omega-institute/trureturing-experiments/blob/56267a6cfc30d583398329e3e0e51466668602b1/experiments/ch39-omega-research/replay/ch39-top-higgs-complex-gram.md
[flint]: https://github.com/flintlib/flint/tree/8d5454b96761fafe4d5a9da76a369a602f500f49
[binding]: https://github.com/flintlib/python-flint/tree/572c8a213a88c0f92feb1bdb938ce4622f4517fa
[four]: https://github.com/the-omega-institute/trureturing-books/blob/6d786e27c663a92af0dddfb1cdd271e193efbe7f/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#L585
