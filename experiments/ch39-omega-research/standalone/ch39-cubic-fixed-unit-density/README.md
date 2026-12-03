# Local joint gauge acceptance at a fixed mass unit

The passing 49-point cubic root near \((2.45184315645915346,-0.25942912575946915)\) has local joint natural density in
\[
[1.3831022598,\ 1.3831080122]\times10^{-34}
\]
among actual positive zeta-zero ordinates, counted with analytic multiplicity. This uses the anchor's fixed test mass unit \(s=74360441291582\,\mathrm{GeV}\) and tolerance \(\tau=10^{-6}\) in \(Y_i=2\pi\alpha_i^{-1}\) units. A single interval-certified parallelogram works for every \(\gamma\ge100000\) and gives strict lower density \(>1.38299\times10^{-34}\), more than 8,600 times the previous \(1.6\times10^{-38}\) bound. The evidence is a written proof with a directed 256-bit Arb certificate in the anchor's one-loop heavy and coupled light SM truncation. [Anchor][anchor] · [Certificate](certificate.json) · [Replay](replay.py)

## Angular and residual coordinates

Use the grounded 19-site Behrend shell, the full \(R=\omega\) character and charges \(q_X,q_E,q_C=-4,6,1\). The directed hop is \(H[\mathrm{end},\mathrm{start}]=-g^q e^{iq(n_{724}a+n_{804}b)}\). The program compares the pinned edge tables and recomputes the independent 49-point selector \(p(t)=t^3+c_2t^2+c_1t\). The anchor's contraction argument encloses the specified simultaneous relative root at \(u=1\). On its negative signed-product branch, \(F_j\) is the signed Krylov determinant and \(\ell_j=\log(-F_j)/3\) is the log geometric mean of the three positive eigenvalues of \(p(A_j(a,b))-p(A_j(-a,-b))\). [Anchor][anchor] · [Cubic product proof][selector]

At fixed \(s\), the gauge vector and the three scalar readouts are
\[
H=4I\big((\log(v/s))\mathbf{1}-\ell-k^{(0)}\big)-\delta,\qquad
G=(L\cdot H,\ w\cdot H,\ C),\qquad C=\tfrac13\mathbf{1}^{\mathsf T}H.
\]
Here \(I\) is the Dirac index matrix with rows \((4/5,3/5,1/10),(0,0,3/2),(1/2,0,1)\), \(L=(115,-333,218)\) and \(w=(5,3,-8)\). The local joint event requires all three scalar cuts \(|G_i|<\tau\), all three component cuts \(|H_i|<\tau\) and all nine strict mass cuts \(1000\,\mathrm{GeV}<m<\sqrt{4\pi}v\). At fixed height the true angular derivative is
\[
D_xH=-\tfrac43 I\,\mathrm{diag}(F_X^{-1},F_E^{-1},F_C^{-1})D_xF,\qquad x=(a,b).
\]
The replay differentiates the signed determinants by column multilinearity. At the root the rows of \(D_xG\), in order \(L,w,C\), are approximately
\[
\begin{pmatrix}
-2.36560183332\times10^{11} & 5.43734610921\times10^{11}\\
-3.99278075459\times10^9 & 6.08069343469\times10^9\\
5.0184765312\times10^8 & -1.73792344187\times10^9
\end{pmatrix}.
\]
If \(J=D_x(G_1,G_2)\), then \(\det J\in[7.3256313639,7.3256313640]\times10^{20}\) there. The derivative of \(C\) in the \((G_1,G_2)\) coordinates is \(D_xC\,J^{-1}\), approximately \((-0.00530680,0.18872305)\). The common cut acts on the same two residuals. The projected area uses \(\det J\), with both angular coordinates present in both relative residuals. For the limiting model \(u=1\) with the exact matched unit held fixed, the small-tolerance density is \(\tau^2/(\pi^2\det J(x_*))+o(\tau^2)\), since the common and component slopes have row sums below one in absolute value. The coefficient is \(1.383105136038\ldots\times10^{-22}\). The finite-tolerance result uses the rounded test unit and carries its common offset. [Certificate](certificate.json)

## Uniform parallelogram and nine-mass stability

Let \(M\) be the exact dyadic approximation to \(J(x_0)^{-1}\) in the certificate, with \(x_0\) the exact dyadic approximation to the anchor center. Set \(x=x_0+My\). The outer chart is \(\|y\|_\infty\le2\tau\), inside a single torus coordinate chart. To enclose the products \(F\), the replay multiplies the interval \(D_xF\) by \(M\) before applying the mean-value bound to \(y\). It uses the same directional rates to bound \(D_yG\), dividing each by its signed product before applying the index matrix. This retains cancellation between the two angular displacements. On the entire outer chart the determinant of \(D_y(G_1,G_2)\) lies in \([0.9999979253,1.0000020762]\).

For \(\gamma\ge100000\), the monotonic rational response \(E_3\) bounds \(\epsilon=E_3(1-2/(4\gamma^2+1))\) between its cutoff and limiting values. The pinned Taylor interval flow bounds the displacement \(\delta\) and scale \(v\) on that interval. Only angle-independent terms in \(H\) vary with height. With \(r=-\log\epsilon-L\cdot\delta/804\) and \(\sigma=w\cdot\delta/12\), the two relative shifts are exactly \(804(r-r_\infty)\) and \(-12(\sigma-\sigma_\infty)\). The certificate bounds absolute shifts in \((G_1,G_2,C)\) by \((1.80\times10^{-13},4\times10^{-15},2.51\times10^{-13})\). On the entire outer chart and height range \(|C|\le3.88061\times10^{-7}\) and the largest \(|H_i|\) is at most \(5.67165\times10^{-7}\). [Coupled light flow][flow] · [Certificate](certificate.json)

Shifted Hermitian Schur congruence encloses the middle and largest positive eigenvalues in each sector over the angular hull. Mirror oddness pairs signs and \(F_j\ne0\) gives three positive eigenvalues. The product identity gives the lightest one from the two enclosed larger ones. Multiplying by \(s\) gives a minimum mass in \([1546,1547]\,\mathrm{GeV}\). Dividing by the interval for the actual-height \(v\) gives a maximum \(m/v\) in \([3.412474,3.412475]\), strictly below \(\sqrt{4\pi}\). The bounds apply throughout the outer chart. [Certificate](certificate.json)

For the inner parallelogram take \(|y_1|\le9.9993\times10^{-7}\) and \(|y_2|\le9.9999\times10^{-7}\). Write \(R(y)=(G_1,G_2)(x_0+My)\) at a fixed height. For half-widths \(\rho_j\) the replay bounds \(|R_i(y)|\) by
\[
 |R_i(0)|+\rho_i+\sum_j\rho_j\sup |(D_yR-I_2)_{ij}|.
\]
The resulting upper bounds are \(9.9996835\times10^{-7}\) and \(9.9999125\times10^{-7}\). All cuts are strict. The normalized angular area is \(\rho_1\rho_2\det M/\pi^2\in[1.3829944885,1.3829944886]\times10^{-34}\). [Certificate](certificate.json)

## Full local event and actual zero heights

In the outer chart the row-sum bound for \(D_yR-I_2\) is below one and \(\sup\|R(y)-y\|_\infty<\tau\). For each \(z\in[-\tau,\tau]^2\), \(y\mapsto z-(R(y)-y)\) is a contraction of the closed outer square into its interior. Its unique fixed point gives the unique preimage of \(z\). The enclosed positive determinant and the inverse function theorem give the change of variables on the interior, with boundary of area zero. At \(u=1\), the full local event has Haar measure
\[
 \frac{\det M}{(2\pi)^2}\int_{[-\tau,\tau]^2}
       \frac{d^2z}{\det D_yR(R^{-1}(z))}.
\]
The determinant enclosure gives the stated density interval. The common, component and mass inequalities have uniform slack on the whole chart. The same measure enclosure applies to each fixed height in the certified tail. [Certificate](certificate.json)

The two clock frequencies are \(\theta_{724}-\theta_{244}\) and \(\theta_{804}-\theta_{244}\) with \(\theta_d=\arccos(1-d/1734)\). The three exponentials \(e^{i\theta_d}\) have distinct quadratic sign characters and infinite order. Signed products over the automorphisms of their compositum isolate each factor in any integer product relation. Every nonconstant torus character thus has nonzero clock frequency. Fixed-frequency Landau averages with the unconditional ordinate transfer and Weyl's criterion give normalized Haar measure on the two-clock torus for the positive ordinates, counted with multiplicity. The parallelogram has natural hit density equal to its normalized angular area. Its boundary has Haar measure zero, and removing heights below \(100000\) preserves that density. [Frequency proof][frequency] · [Ordinate equidistribution][ordinate]

For the full local event, the finite-height relative offset converges to its limiting value uniformly in the angles. For \(\eta>0\) sufficiently small, the preimages under the limiting relative map of the squares of radii \(\tau-\eta\) and \(\tau+\eta\) sandwich the finite-height acceptance within the outer chart for all sufficiently large heights. The strict contraction margin gives both preimages in the interior. Their boundaries have Haar measure zero and their measures converge to the measure at radius \(\tau\) by change of variables. Applying equidistribution to the two fixed sets and sending \(\eta\) to zero proves existence of the local natural density. The parallelogram and the local event each bound the lower natural density of the unrestricted tolerance event from below. [Anchor][anchor] · [Ordinate equidistribution][ordinate]

## Scope of the four questions

| Original question | Contribution and remaining derivation |
| --- | --- |
| Q1. Gauge thresholds and Higgs calibration | The calculation quantifies joint gauge and heavy-mass acceptance for the stipulated matching. A common microscopic action still needs to select the background and mass unit, derive the heavy and mixed thresholds, and predict \(\lambda\) and the electroweak scale. |
| Q2. Interacting chiral Weyl operator and three generations | The certificate uses paired heavy block inertia \((3,3,0)\). The interacting four-dimensional chiral operator, mirror exclusion and a unique three-generation index remain open. |
| Q3. Light flavor and proton stability | The certified eigenvalues set heavy bridge masses. Light Yukawa and neutrino data, mixing and the Planck-suppressed baryon-violation coefficient or exact selection rule still require derivation. |
| Q4. Lorentzian gravity and vacuum term | The calculation bounds a gauge matching scale. The helicity-two limit, Newton normalization and a non-circular positive vacuum term still require derivation. |

Complete joint first-principles solutions remain **0/4**. The density is asymptotic, with a uniform finite-height inclusion from the stated cutoff. No new zero ordinal enters the proof. [Original questions and matching scope][anchor]

## Replay

Use Python 3.12, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. The replay checks SHA-256 digests for the anchor replay and the eight inherited sources fetched individually at fixed commits. The optional offline argument is --pins DIRECTORY, where each input lives under its commit ID and research-relative path. The certificate encodes intervals as outward integer endpoints in the indicated units. A dyadic pair \([m,e]\) means \(m\,2^e\).

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[anchor]: https://github.com/the-omega-institute/trureturing-experiments/tree/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[frequency]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md
[ordinate]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-cubic-signature-density.md
