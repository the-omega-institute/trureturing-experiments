# Angular stationarity of the mass-window-passing gauge root

The root near $(a,b)=(2.45184315645915346,-0.25942912575946915)$ at $u=1$ has a nonzero angular gradient for every positive hard cutoff in the flat one-loop heavy action with fixed $s$. The gradient vectors at two finite cutoffs point in exactly opposite directions. A positive mixture of those two cutoffs has zero angular gradient, and every fixed angular direction loses strict sign when tested against that pair. This is a conditional written proof with directed Arb enclosures. [Absolute gauge root][root] · [Certificate](certificate.json) · [Replay](replay.py)

## Fixed background and determinant weights

Use the grounded nineteen-point Behrend shell, its full six-dimensional $R=\omega$ character and the published destination-row orientation $H[\mathrm{end},\mathrm{start}]=-g^q e^{iq(n_{724}a+n_{804}b)}$. Keep $u=1$, the locking scale $v$, the high-side couplings and the matched mass unit $s\in[74360441291581.58,74360441291581.59]$ GeV fixed during the variation. The exact root is the one enclosed by the pinned gauge proof. The replay rebuilds the edge table, the independent 49-point selector $p(t)=t^3+c_2t^2+c_1t$ and the root enclosure using the pinned gauge equations. This calculation concerns the limiting torus point. Selection of a finite actual zero is a separate question. [Orientation and gauge equations][root] · [49-point selector][selector]

For each multiplet $q$, take $D_q=p(A_q(a,b))-p(A_q(-a,-b))$. Its three positive eigenvalues are $\lambda_{q,j}$ in increasing order, and the Dirac masses are $m_{q,j}=s\lambda_{q,j}$. Each row contributes once with its complex representation dimension $d_q$. The three $X$ masses have $q=-4$ and $d_X=3$, the three $E$ masses have $q=6$ and $d_E=1$, and the three $C$ masses have $q=1$ and $d_C=6$. These account for all 30 heavy Dirac components, with signed flat-volume weight $-4d_q$ per row. The 111 massive vector blocks including Goldstones and ghosts, 288 massive matrix scalars, one singlet, six real Higgs color partners, four light Higgs directions, 12 massless vectors and 45 light Weyl components all have angularly constant masses in this benchmark. The background has vanishing gauge curvature, and the result concerns the flat volume density at one loop. [Locked scalar, vector and Higgs spectrum and determinant conventions][census] · [Common proper-time cutoff convention][regulator]

## Angular mass derivatives

The six eigenvalues of $D_q$ are $\pm\lambda_j$ by the pinned antiunitary symmetry. With $z_j=\lambda_j^2$, set
$$
 h_1=\tfrac12\operatorname{tr} D_q^2,\qquad
 h_2=\tfrac12(h_1^2-\tfrac12\operatorname{tr}D_q^4),\qquad
 h_3=F_q^2 .
$$
The pinned signed Krylov determinant $F_q$ gives the product relation $h_3=\prod_j z_j$. The $z_j$ are the roots of $z^3-h_1z^2+h_2z-h_3=0$. The replay brackets each simple root with interval signs on the cubic. Differentiate the clock factor by multiplication with $iqn_{724}$ or $iqn_{804}$, reversing that factor for the reflected clocks, then use the matrix product rule in $p$. For either angular derivative $\partial$,
$$
 \partial h_1=\operatorname{tr}(D_q\partial D_q),\qquad
 \partial h_2=h_1\partial h_1-\operatorname{tr}(D_q^3\partial D_q),\qquad
 \partial h_3=2F_q\partial F_q.
$$
Implicit differentiation gives
$$
 \partial z_j=
 \frac{z_j^2\partial h_1-z_j\partial h_2+\partial h_3}
 {3z_j^2-2h_1z_j+h_2},\qquad
 \partial m_j=\frac{s}{2\lambda_j}\partial z_j .
$$
The table rounds the certified masses in GeV and derivatives in GeV per radian. The certificate gives outward endpoints and verifies the mass window. [Determinant identity][root] · [Nine mass enclosures](certificate.json)

| Multiplet | $d_q$ | $m$ | $\partial_a m$ | $\partial_b m$ |
| --- | ---: | ---: | ---: | ---: |
| $X_1$ | 3 | $5.25754\times10^{12}$ | $1.37157\times10^{13}$ | $-1.05296\times10^{13}$ |
| $X_2$ | 3 | $9.44303\times10^{14}$ | $-1.68751\times10^{15}$ | $-1.85391\times10^{15}$ |
| $X_3$ | 3 | $1.81601\times10^{15}$ | $1.45471\times10^{15}$ | $-2.79048\times10^{15}$ |
| $E_1$ | 1 | $7.47077\times10^5$ | $3.42290\times10^{14}$ | $-9.83409\times10^{12}$ |
| $E_2$ | 1 | $9.96599\times10^{13}$ | $-2.22810\times10^{13}$ | $-5.06445\times10^{13}$ |
| $E_3$ | 1 | $2.59546\times10^{15}$ | $1.23494\times10^{15}$ | $-5.35605\times10^{15}$ |
| $C_1$ | 6 | $1.54622\times10^3$ | $-8.34997\times10^{11}$ | $2.33018\times10^{12}$ |
| $C_2$ | 6 | $1.04466\times10^{14}$ | $-4.89949\times10^{13}$ | $-7.03753\times10^{13}$ |
| $C_3$ | 6 | $1.28442\times10^{15}$ | $-1.25857\times10^{15}$ | $-1.53486\times10^{15}$ |

## All positive hard cutoffs

For a physical cutoff $Q>0$, define $x=s^2/Q^2$, $c_i=m_i^2/s^2$, and $E_j(z)=\int_1^\infty e^{-zt}t^{-j}\,dt$. The one-loop flat density in the benchmark convention is $-Q^4\sum_i g_i E_3(m_i^2/Q^2)/(32\pi^2)$, with signed flat weights $g_i$. Since $E_3'=-E_2$, its angular gradient is
$$
 \nabla V_1(Q)=-\frac{s^4}{8\pi^2x}\,G(x),
 \qquad G(x)=\sum_{\rm nine}d_i\,\nabla c_i\,E_2(c_i x).
$$
The lightest row $C_1$ has $\partial_b c_{C_1}>0$, and the other eight have $\partial_b c_i<0$. Let $c_0=c_{C_1}$. For $c_i>c_0$,
$$
 \frac{E_2(c_i x)}{E_2(c_0 x)}
 =\frac{\int_x^\infty y^{-2}e^{-c_0y}e^{-(c_i-c_0)y}\,dy}
 {\int_x^\infty y^{-2}e^{-c_0y}\,dy}.
$$
The ratio is a strictly decreasing tail average of $e^{-(c_i-c_0)y}$ with positive weight $y^{-2}e^{-c_0y}$. Thus $G_b(x)/E_2(c_0x)$ strictly increases on $x>0$. Directed values at $x=4\times10^{16}$ and $5\times10^{16}$ bracket its unique zero. On that entire bracket, monotonic endpoint bounds for the individual $E_2$ factors give $G_a\ge 8.45272\times10^{-11}>0$. This proves a nonzero gradient for each hard cutoff. For large arguments $z\ge200$ the replay uses the outward bound $0<E_2(z)\le e^{-200}$, which follows directly from the integral. [Directed cutoff inequalities](certificate.json)

## Two opposite cutoffs and a stationary positive mixture

At $x=1$, $G(1)$ has two negative components, approximately $(-0.394893747,-0.767710857)$. The determinant $\det[G(1),G(x)]$ is positive at $x=7.2\times10^{16}$ and negative at $7.3\times10^{16}$, with respective magnitudes greater than $3.0035\times10^{-13}$ and $2.8724\times10^{-13}$. On the entire bracket $G_b(x)>0$. By continuity there is an $x_*$ in that bracket with $G(x_*)=-kG(1)$ for $k>0$. This gives opposite physical gradients at $Q_{\rm ref}=s$ and $Q_*=s/\sqrt{x_*}\in[275220.33,277125.01]$ GeV. Every fixed direction therefore has opposite directional derivatives at the pair or vanishes at both cutoffs. [Directed determinant and cutoff bounds](certificate.json)

For a common cutoff law use the same angle-independent weights for every field. Positive probability laws with finite fourth moment yield finite flat densities, and the absolute angular derivatives are bounded locally by a constant times $Q^2$ because $E_2\le1$. Differentiation therefore commutes with the average. Place probability $w=k/(x_*+k)$ at $Q_{\rm ref}$ and $1-w$ at $Q_*$. The extra $1/x$ in the physical gradient gives exact cancellation of both angular components. The certificate encloses $w$ in $[1.35829,1.38109]\times10^{-28}$. The cutoffs and weight here are existential choices made using the target root. Their cancellation certifies angular stationarity for this mixture, with stability and a mechanism selecting the law still open. [Positive mixture convention][regulator] · [Mixture weight enclosure](certificate.json)

## Original unification questions

- **Q1. Gauge thresholds and Higgs scale.** The passing absolute gauge root cannot be selected as a stationary point by a single positive hard cutoff in this fixed-background flat determinant. Positive mixtures can cancel the angular gradient. Deriving the cutoff law, background, operator, scale and Higgs sector from the same microscopic action remains open.
- **Q2. Interacting chiral operator and generations.** The heavy Dirac spectrum is inherited from gauge matching. The interacting Weyl measure, mirror exclusion and three light generations still require derivations.
- **Q3. Light Yukawas and proton decay.** The angular derivatives are for heavy bridge masses. The light flavor and neutrino observables and baryon-violation coefficient or selection rule remain open.
- **Q4. Gravity and vacuum term.** The angular gradient is evaluated on flat space at fixed scales. The joint scalar and metric saddle, Lorentzian spin-two propagation, Newton normalization and positive vacuum term remain open. [Original questions][questions]

## Replay

Use Python 3.12, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. The replay checks the digests of its immutable public inputs before loading them. For an offline run, supply `--pins DIRECTORY` with each source at `<commit>/<path relative to experiments/ch39-omega-research>`.

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[root]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/README.md
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[census]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[regulator]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898/experiments/ch39-omega-research/standalone/ch39-common-heavy-regulator-window/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
