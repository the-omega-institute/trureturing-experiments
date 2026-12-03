# The individually gauge-matched cubic bridge gives too little common-source Newton exchange

Fix the equal-high-coupling cubic benchmark on the pole-grounded nineteen-point Behrend shell. At every actual positive zeta ordinate whose nine bridge masses satisfy $1\,\mathrm{TeV}<m<\sqrt{4\pi}\,v$ and whose individual gauge residuals pass the tolerance below, the Regge plus induced inverse Newton coefficient obeys $K>1.2699$ for every finite $Q>0$. With a common conserved external source and a normalized TT Gaussian in each draw, every probability law supported on passing draws gives $G_{\rm exchange}/G_{\rm meas}<0.7875$. The proof uses the minimally coupled signed heat coefficients and the prescribed flat pole. It places no condition on the volume coefficient. The evidence is a conditional written proof with directed interval verification of the finite prefix and uniform numerical constants. [Physical gauge benchmark][absolute] · [Bare Regge and signed heat prescription][regge] · [Conserved-source normalization][exchange] · [Directed certificate](certificate.json)

## Excluding the first 8,049 actual heights

At a positive ordinate $\gamma$, use $u=1-2/(4\gamma^2+1)$ and $\epsilon=E_{\rm cub}(u)$, where $E_{\rm cub}$ denotes the source's rational cubic shell response, written $E_3$ in the gauge benchmark. Use $v=1000\,\mathrm{GeV}\exp(t_\star(\epsilon))$, $g_5=g_{10}=2g_{\rm low}$, the original low gauge central values and the fixed coupled light flow. In the full $R=\omega$ character, take $A_q=A_q(a,b)$, $B_q=A_q(-a,-b)=TA_qT^{-1}$ with the pinned antiunitary $T$ and the destination-row oriented transport. The phases are $a=(\theta_{724}-\theta_{244})\gamma$, $b=(\theta_{804}-\theta_{244})\gamma$, where $\theta_d=\arccos(1-d/1734)$. The three sectors are $X,E,C$ with charges $(-4,6,1)$, respectively. [Oriented determinant and phase convention][shell] · [High-side fit and light flow][joint]

For the fixed monic cubic $p$, the mass spectrum uses the three positive eigenvalues of $p(A_q)-p(B_q)$ in each charge, times one common positive mass unit $s$. Write $U=[e,(A_q-B_q)e]$ with $e$ the unit vector at the common clock orbit. The clock support gives $A_q-B_q=USU^\dagger$ with $S$ the two-column swap. Telescoping the cubic writes the difference as
$$
[U,A_qU,A_q^2U]\begin{pmatrix}c_1S&c_2S&S\\c_2S&S&0\\S&0&0\end{pmatrix}
[U,B_qU,B_q^2U]^\dagger
$$
for $p(t)=t^3+c_2t^2+c_1t+c_0$. The block determinant is $-1$, and the two outside matrices differ by a unit block triangular column transformation because $\operatorname{im}(A_q-B_q)\subseteq\operatorname{im}U$. The determinant of the difference is therefore $-|F_q|^2$, where $F_q=(\sqrt3-i)\det[U,A_qU,A_q^2U]/2$. The antiunitary changes the sign of the Hermitian difference, so when $F_q\ne0$ the eigenvalues pair with opposite signs. The product of its three positive eigenvalues is $|F_q|$. The common mass unit and the lower cubic coefficients consequently cancel from the projected gauge ratio. For the sector geometric means $m_j=s|F_j|^{1/3}$,
$$
 \log R_{\rm eff}
 =\log(m_X m_E^{23/67}/m_C^{90/67})
 =\frac{67\log|F_X|+23\log|F_E|-90\log|F_C|}{201}.
$$
This part of the argument holds for any common real monic cubic with these transport and mass conventions. [Product invariant and physical mass windows][absolute] · [Block factorization][all-cubic]

Let $H_i$ be the high side plus thresholds minus the upward-evolved low side in $Y_i=2\pi\alpha_i^{-1}$ units. With $k_j=\log(v/m_j)$, the fixed reference has $k_E^{(0)}=k_C^{(0)}$ and $k_X^{(0)}=k_C^{(0)}+\log\epsilon$. Hence $H=4I(k-k^{(0)})-\delta$, where $I$ is the physical index matrix in $(X,E,C)$ order and $\delta$ is the upward coupled-light displacement in $Y_i$ units. The integer row $L=(115,-333,218)$ gives $LI=(201,69,-270)$, so
$$
 L\cdot H=804(r-\log R_{\rm eff}),\qquad r=-\log\epsilon-L\cdot\delta/804.
$$
Define $D=|L\cdot H|/804$. The benchmark's componentwise tolerance $\max_i|H_i|\le10^{-6}$ implies $D\le(666/804)10^{-6}$, comfortably within the weaker sufficient condition $D<0.783$. [Matching convention and threshold indices][absolute] · [Independent signed projection][joint]

The replay isolates the first 8,050 critical-line zeros, checks that the 8,049 archived dyadic true-height boxes are disjoint and contain the corresponding isolated zeros, checks the next zero is above 8192, and verifies the total strip count $N(8192)=8049$. The count and disjoint boxes account for multiplicity. It evaluates every $F_q$ on the **first** height column in the archive, with endpoints $[k,k+1]2^{-48}$. The maximum occurs at ordinal 4847 in $[8.1638946302,8.1638995316]\subset(8.16389,8.16391)$. The replay also verifies $r>8.94731$ uniformly over the prefix by enclosing the cubic response and the coupled light trajectory. Thus every prefix draw has $D>0.78340>0.783$. The two bounds use different computations, one from the clock determinants and one from the matching target. Each draw passing the gauge and mass conditions therefore has $\gamma>8192$. The source benchmark separately proves the existence of high true-height tolerance hits with the selected cubic and a fixed mass unit. [Height archive and its origin][heights] · [High-height tolerance result][absolute] · [Certificate](certificate.json)

## A cutoff-independent lower bound on the total stiffness

Set $M_P=G_{\rm meas}^{-1/2}=1.22089\times10^{19}\,\mathrm{GeV}$. The prescribed bare term, with lattice spacing $1/v$ and tree color stiffness $1/g_{\rm low}^2$, is
$$
 b(\gamma)=\frac{2\pi}{3\sqrt5/2}
       \left(\frac{v}{M_Pg_{\rm low}}\right)^2
       \left(\gamma^2+\frac{1823}{60}\right).
$$
The source response has positive derivative and nonzero denominator for $0\le u\le1$. On $\gamma>8192$, the replay encloses $v$ and $g_{\rm low}$ by applying the high-side formula to the response range from $u(8192)$ to $1$. Replacing the explicit height factor by its value at 8192 gives a certified lower bound $b>1.27$. The earlier prime-window moment calculation keeps the unconditioned height priors $W$ and $WP_{19}$. Here the draw-wise gate restricts the support, and the lower bound requires only that support restriction. [Bare Regge prescription][regge] · [Fixed prior moments][moments]

The heat census uses the electroweak-symmetric sextic locking vacuum and minimally coupled matter. The total multiplicities below count components, with real components for scalars and gauge fields. The $111$ Goldstones are included in the massive vector and ghost blocks.

| Modes | Multiplicity | $m^2/v^2$ or mass assignment | $6\alpha_i$ per component |
| --- | ---: | --- | ---: |
| Physical matrix scalars | 288 | $2$ (66), $4$ (49), $5-\sqrt{13}$ (24), $5+\sqrt{13}$ (24), $6$ (96), $10$ (14), $12$ (14), $48$ (1) | $+1$ |
| Matrix singlet phase | 1 | $0$ | $+1$ |
| Matched Higgs color partner | 6 | $1$ | $+1$ |
| Light Higgs doublet | 4 | $0$ at the symmetric background | $+1$ |
| Light Weyl matter | 45 | $0$ at this background with the specified zero extra light–heavy mixing | $+1$ |
| Split bridge Dirac matter | 30 | The three masses in each of $X,E,C$ occur with multiplicities $3,1,6$, respectively | $+2$ |
| Massless gauge and ghost blocks | 12 | $0$ | $-4$ |
| Massive vector and ghost blocks | 111 | $s_V,(s_V-r_V)/2,(s_V+r_V)/2,g_{10}^2$, with multiplicities $12,12,12,75$ | $-3$ |

Here $s_V=3g_5^2+g_{10}^2$, $r_V=\sqrt{(3g_5^2-g_{10}^2)^2+4g_5^2g_{10}^2}$. The light gauge and Yukawa flow sets the gauge target. Its Yukawa couplings give no light fermion masses at the symmetric background. The stated mass cap on each of the nine multiplet masses gives $m_{j,a}^2<4\pi v^2$ for every Dirac component in the heat census. In particular, the unsplit reference fermion masses used to compute the gauge target serve no role in this heat mass bound. With $v<7.63\times10^{14}\,\mathrm{GeV}$, every positive-curvature row has $z_i=m_i^2/M_P^2\le z_{\max}=2\times10^{-7}$, since $4\pi<48$ and $48(v/M_P)^2<z_{\max}$. The negative vector weights need only nonnegative masses for the inequality. The source mass formulas also give $z_i<2.5\times10^{-8}$ for those rows. [Scalar, vector and fermion census][heat] · [Matched nine-mass cap][absolute]

Write $x=Q^2/M_P^2>0$, $E_2(y)=\int_1^\infty e^{-yt}t^{-2}\,dt$,
$$
 \alpha_{\rm pos}=\sum_{\alpha_i>0}\alpha_i=\frac{299+45+2(30)}6=\frac{404}{6},
 \qquad
 \alpha_{\rm net}=\sum_i\alpha_i=\frac{404-4(12)-3(111)}6=\frac{23}{6}.
$$
For $y\ge0$, $0\le E_2(y)\le1$. Also $1-e^{-w}\le\min(w,1)\le\sqrt w$ for $w\ge0$, so $1-E_2(y)\le\sqrt y\int_1^\infty t^{-3/2}\,dt=2\sqrt y$. Use $E_2(y)\le1$ with negative weights and the lower bound with positive weights. Then
$$
\begin{aligned}
 2\pi K_{\rm ind}
   &=x\sum_i\alpha_i E_2(z_i/x)\\
   &\ge \alpha_{\rm net} x-2\alpha_{\rm pos}\sqrt{z_{\max}x}\\
   &=\alpha_{\rm net}\left(\sqrt{x}-\frac{\alpha_{\rm pos}\sqrt{z_{\max}}}{\alpha_{\rm net}}\right)^2
       -\frac{\alpha_{\rm pos}^2 z_{\max}}{\alpha_{\rm net}}.
\end{aligned}
$$
It follows that $K_{\rm ind}\ge-\alpha_{\rm pos}^2z_{\max}/(2\pi\alpha_{\rm net})$. The certified loss is below $3.765\times10^{-5}<10^{-4}$. Thus $K=b+K_{\rm ind}>1.2699$ in every passing draw, without a restriction on the joint law of the ordinate, common cutoff and spectrum beyond the draw-wise conditions above. [Original square completion][regge] · [Certificate](certificate.json)

## Common external source and averaging order

Use the pinned flat Regge conserved-source pole and standard stipulated continuation. In common physical metric units the TT Hessian at the quadratic pole is $M_P^2 Kp^2/(32\pi)$ on a unit-normalized TT polarization. The common linear coupling is $\tfrac12\int h:T$ in every draw. For nonzero Euclidean momentum, completing the square gives a TT cross response $8\pi G_{\rm meas}\,T:S/(Kp^2)$. Using the same source pairing at $K=1$ defines the measured reference. The coefficient ratio is $1/K$. Under any probability law on the passing draws, conditional normalization at zero source followed by averaging therefore gives
$$
 0<\frac{G_{\rm exchange}}{G_{\rm meas}}=\mathbb E[1/K]
   < \frac{1}{1.2699}<0.7875.
$$
Every draw contributes a finite inverse. This average of pole coefficients needs no uniform estimate of the momentum-dependent lattice remainder. Interchanging an ensemble limit with the extraction of a pole from the full lattice response requires such an estimate. The stipulations fix the same matter census, minimally coupled curvature terms, bare normalization and source pairing in the model and reference. [Conserved-source pole and normalization][exchange]

A single field with the averaged quadratic action has coefficient $\mathbb E K$. For finite mean it gives $1/\mathbb E K\le\mathbb E[1/K]$ by Jensen, and misses $1$ in the same direction. Infinite mean supplies no finite stiffness for that averaged action. An unnormalized path-integral average can change the prior through zero-source determinants. Every probability reweighting still supported on passing draws obeys the bound for the average normalized inverse, provided it retains the common source and the same sectorwise pole. Mean-only gauge matching permits draws outside this support condition. [Averaging conventions][exchange]

Source and kinetic extensions have separate hypotheses. A source with relative overlap $f$ in a diagonal sector contributes $|f|^2/K$ in the common reference units, so an uncontrolled $f$ can change the comparison. For instance $f=\sqrt K$ gives unit residue pointwise in those units. If a diagonal source is normalized in the same law by $\mathbb E|f|^2=1$, the uniform bound still applies. A spatially extended source with unit long-wave overlap retains the pole bound whenever the stipulated diagonal pole description and normalization hold. For coherent sectors with kinetic mixing, the normalized response is a matrix element of the inverse of the full kinetic operator. Its diagonal alone gives no lower bound on its eigenvalues. For example
$$
 \begin{pmatrix}k&1-k\\1-k&k\end{pmatrix},\qquad k>1.2699,
$$
is positive, with eigenvalues $1$ and $2k-1$. The normalized equal superposition has inverse response $1$. This matrix only demonstrates the role of off-diagonal entries. A coherent microscopic model needs its own kinetic and source derivation. A form lower bound $K_{\rm full}\ge1.2699 I$ would suffice for the corresponding unit-vector inverse bound.

## Scope for Chapter 39

1. **Gauge and Higgs.** The exclusion uses individually matched gauges, the physical nine-mass cap and the specified loop truncation. The same action still needs to select the phase, mass unit, operator and thresholds, account for heavy and mixed higher orders, and derive the electroweak Higgs scale.
2. **Chirality and families.** The heat census uses 45 light Weyl components. The single-orbit locking argument constrains the family count under its complete-heavy-mass and anomaly hypotheses. The shell rotation gives a separate oriented free construction. An interacting four-dimensional Weyl measure and the selection of the required chiral sector remain to be derived in the same action. [Single-orbit heavy locking][families] · [Oriented rotation][triality]
3. **Flavor and proton stability.** The gauge gate uses heavy mass products. The oriented triality assignment and its direct Yukawa rank constraint leave a derivation of light masses, mixing, neutrinos and the interacting proton-selection amplitude. [Oriented triality and flavor limits][triality]
4. **Gravity and vacuum.** This result excludes measured Newton exchange for the specified diagonal, common-source free pole even if the vacuum coefficient is unrestricted. Deriving the source coupling and physical normalization, controlling the interacting continuum and the kinetic kernel for coherent sectors, and predicting the positive vacuum value remain separate requirements. [Conserved-source derivation][exchange] · [Original four questions][questions]

## Replay

Use Python 3.12 with python-flint 0.9.0 (FLINT 3.6.0), NumPy 2.5.4 and SymPy 1.14.0. Run with assertions enabled from this directory. The checker verifies each input SHA-256 from an immutable public commit. For offline use, supply the identical inputs as `--pins DIRECTORY`, under their commit ID and path relative to the research directory. Certificate arrays are closed outward intervals in the tick units named by their keys.

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[absolute]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/README.md
[joint]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a755b4f6286576ebefb19c9dafa68983c4b4001/experiments/ch39-omega-research/standalone/ch39-cubic-joint-gauge-root/README.md
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/92e141aff5941111555f8fe5cd93dcdc6185bedf/experiments/ch39-omega-research/standalone/ch39-cubic-gauge-torus-range/README.md
[all-cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/6d1620ebea3fa646b486781b92a97b67c12a58e4/experiments/ch39-omega-research/standalone/ch39-all-monic-cubic-absolute-cap/README.md
[heights]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/README.md#replay
[moments]: https://github.com/the-omega-institute/trureturing-experiments/blob/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge/README.md
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[exchange]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff802eecc60de5e0bbc1c586b83fc79235eb1ab5/experiments/ch39-omega-research/standalone/ch39-prime-window-tt-exchange/README.md
[families]: https://github.com/the-omega-institute/trureturing-experiments/blob/9823a9ce22188a8b8e6553253f76a42c2e070110/experiments/ch39-omega-research/standalone/ch39-heavy-gap-forces-three/README.md
[triality]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
