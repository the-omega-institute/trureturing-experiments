# Signed prime-19 flux, zero flux, and the minimizing torus shape

The real cubic probe on the marked torus assigns the same score to $N=3$ and $N=-3$. Adding the zero-flux sector puts the transition to $|N|=3$ above the crossing inferred by comparing nonzero fluxes alone. At the transition, allowing all unit-volume shapes gives two minimizing signs and a sequence of degenerating $N=0$ shapes at the same limiting energy. Locking a product shape gives three attained minimizers, including $N=0$. These conclusions are written derivations for the specified continuum model. The prime-19 numbers are finite Arb interval certificates. [Positive-flux experiment][prime] · [Common-angle thermal experiment][thermal] · [Classical action][classical]

## Signed trace and the zero-flux prescription

Use an oriented $T^4$ with unit-period coordinates $(x,y,X,Y)$, fixed product complex structure, periodic spin, unit positive charge, and $D=d-iA$. Keep the first flux equal to one and take the second flux $N\in\mathbb Z$. In the constant-curvature reference let $A_{N,\theta}=2\pi x\,dy+(2\pi NX+\theta)\,dY$ with second-factor deck rule $s(X+1,Y)=e^{2\pi iNY}s(X,Y)$. The positive $Y$-loop at $X=0$ has Wilson character $e^{i\theta}$. Write $M=e^{2\pi iX}$ and $P_{N,\theta}$ for the reference Dirac kernel projector.

For $m=|N|>0$, the magnetic oscillator identity in each plane is $D_{\mathrm{plane}}^2=Q^\dagger Q+|f|(1-\operatorname{sgn}(f)i c_1c_2)$, with $Q=\nabla_1+i\operatorname{sgn}(f)\nabla_2$, $[\nabla_1,\nabla_2]=-if$, and skew Clifford generators squaring to $-1$. In the fixed orientation $\Gamma=(ic_xc_y)(ic_Xc_Y)$, the ground chirality is $\operatorname{sgn}N$. On a square-factor product the second-factor $Y$-Fourier modes have Gaussian centers $(\ell-\theta/(2\pi))/N$ and amplitudes periodic in $\ell\bmod m$. This follows by solving $Q s=0$ and imposing the deck rule. Thus each residue supplies one ground vector, and the first factor supplies one. Integrating $M$ against the squared Gaussian, with the $Y$ integral imposing equal modes and the translated $X$ intervals tiling $\mathbb R$, gives eigenvalues
$$
d_{N,j}=\exp[-\pi/(2m)]\,e^{i(2\pi j-\theta)/N},\qquad 0\le j<m.
$$
Consequently $C_N(\theta)=\operatorname{tr}[(P_{N,\theta}MP_{N,\theta})^3]/m$ is
$$
C_N(\theta)=e^{-3\pi/(2m)}\,\mathbf 1_{m\mid 3}\,e^{-3i\theta/N}.
$$
Rescaling the area of either square factor leaves the first-order zero-mode equation and this form factor unchanged. Pullback by $X\mapsto-X$ sends $N\mapsto-N$ at fixed $\theta$ and $M\mapsto M^\dagger$. Pullback by $Y\mapsto-Y$ sends $(N,\theta)\mapsto(-N,-\theta)$ and fixes $M$. Both preserve the spin boundary conditions and reverse chirality on the diagonal metric. Dualizing the whole four-dimensional internal flavor line instead sends both fluxes to their negatives and preserves its index.

The heat prescription on the reference uses $C_{N,t}=\operatorname{Tr}[(M e^{-tD_{N,\theta}^2})^3]/\operatorname{Tr}(e^{-3tD_{N,\theta}^2})$, $t>0$. For example $c_X r_X^*$ lifts the $X$-reflection and intertwines the Dirac squares. Taking adjoints and cycling factors yields $C_{-m,t}(\theta)=\overline{C_{m,t}(\theta)}$ on a product. The magnetic translation $s(X,Y)\mapsto e^{-2\pi i Y}s(X+1/N,Y)$ commutes with the reference Dirac square and rotates $M$ by $e^{2\pi i/N}$. This proves exact vanishing for $m\nmid3$ at every $t>0$, even with unequal times in the numerator if at least one is positive. The trace norm limit of the heat kernel as $t\to\infty$ is the ground projection on these compact references. For $N\ne0$ this ratio tends to $C_N$. The quantitative comparisons below use the nonzero-flux ground projection. The finite-time amplitudes for $|N|=1,3$ require a separate calculation.

At $N=0$ the second factor is flat and the reference is invariant under a half-period $X$-translation, which sends $M\mapsto-M$. The heat numerator is trace class for positive total time and equals its own negative. Every such normalized heat trace is zero, including at angles with no zero modes. At trivial unit-charge holonomy the periodic product kernel has rank two with one vector of each chirality and $PMP=0$, since $M$ shifts the flat momentum. At nontrivial flat holonomy there is no kernel and the ratio divided by kernel rank is undefined. The same kernel counts for constant Hermitian metrics follow from the product Dolbeault cohomology of the line. Triviality of the charge-three holonomy in the classical minimization is a separate condition and does not require trivial unit-charge holonomy. The prescription in this experiment uses the identically zero heat extension for $R_0$, and it optimizes the classical energy over the zero-sector flat holonomy.

## Classical energies and conditional shape selection

Take the normalized critical Abelian Maxwell and charge-three scalar energy $E=e^2E_{\mathrm{phys}}/(4\pi^2)$ with $\kappa=e^2\tau/(2\pi)$. Fix unit four-volume and $0<\kappa\le6$. Write the allowed constant Hermitian metrics as $G=\begin{pmatrix}A&b\\\bar b&D\end{pmatrix}>0$, $AD-|b|^2=1$. The charge-three curvature reference has class $3(e_{12}+Ne_{34})$. For $m>0$ choose the parallel orthogonal complex structure in which the two curvature blocks have positive normalized magnitudes $p_1,p_2$. In the negative sector this complex structure has the opposite orientation to the chirality convention. The critical Kähler square completion applies in this structure with topological term $\kappa(p_1+p_2)-9m$. Since $p_1p_2=9m$ and $p_1+p_2\ge6\sqrt m\ge\kappa$, Jensen's inequality on the last square adds at least $(p_1+p_2-\kappa)^2/2$. Constant curvature and zero scalar attain the resulting classical minimum $(p_1^2+p_2^2+\kappa^2)/2$. Attainment forces the scalar norm to vanish, including at equality $p_1+p_2=\kappa$. [Square completion and condensate threshold][vortex]

Let $u=D-mA$. The classical excess over $F_m=9m+\kappa^2/2$ is
$$
\begin{cases}
\frac92(u^2+4m|b|^2), & N=+m,\\
\frac92 u^2, & N=-m .
\end{cases}
$$
Indeed $p_i/3$ are the absolute eigenvalues of $G^{-1}\operatorname{diag}(1,N)$, whose trace is $D+NA$ and determinant is $N$. Thus positive flux has exactly the minimizing matrix $b=0,\ A=m^{-1/2},\ D=m^{1/2}$. Negative flux has a classical family $D=mA,\ A=\sqrt{(1+|b|^2)/m}$.

The magnetic translation also gives the exact form factor at general $G$. Set $w=\partial_Y/N$ and $U=M e^{\nabla_w}=e^{-i\theta/N}T_{1/N}$, where $T_{1/N}$ translates $Y$ by $1/N$. The curvature commutator cancels the commutator with $M$, so $U$ commutes with the covariant derivatives. In a constant orthonormal magnetic frame let $f_i>0$ be the two unit-charge curvature magnitudes and $w_i$ the projections of $w$. Each zero-mode vector is annihilated by the two annihilation operators $Q_i$. Normal ordering $e^{-\nabla_w}$ with $[Q_i,Q_j^\dagger]=2 f_i\delta_{ij}$ gives $P e^{-\nabla_w}P=\exp[-\sum_i f_i\|w_i\|^2/4]P$. The creation series converges on each ground vector because $\|(Q_i^\dagger)^k v\|=(2f_i)^{k/2}\sqrt{k!}\|v\|$. The signed index is invariant under constant metric deformation, so the chirality polarization gives rank $m$ at all these metrics. The magnetic translation in $X$ cycles the $m$ eigenvalues of $U$, which gives one copy of each. The complex phase and divisibility in $C_N$ therefore persist. [Magnetic translation on the reference][translation]

For $N=+m$, the compression factor remains $e^{-\pi/(2m)}$. For $N=-m$, it is $e^{-\pi q_G/(2m)}$, where
$$
q_G=\frac{D+mA}{\sqrt{u^2+4m}}
=\sqrt{1+\frac{4m|b|^2}{u^2+4m}} .
$$
To verify the expression, let $K=G^{-1}\operatorname{diag}(1,-m)$. Its signed eigenvalues have product $-m$, so $|K|=(uK+2mI)/\sqrt{u^2+4m}$. Then $\sum_i f_i\|w_i\|^2=2\pi G(|K|w,w)=2\pi q_G/m$. Equality $q_G=1$ holds exactly at $b=0$. For an active sector $m=1,3$ and strictly positive coupling, the negative marked or offset-minimized reading rises strictly as the cubic compression loses amplitude, reducing the energy discount. The same conclusion holds for the uniform thermal integral because its discount strictly increases with amplitude. In any of these three comparisons, the negative sector therefore also has exactly the product minimizing shape. A sequence approaching that sector's minimum must have $u\to0$ and $q_G\to1$, hence $b\to0$. For an inactive magnitude, zero coupling, or a uniform arithmetic phase average, the negative classical family remains. For $|N|=3$ the selected ratio of square-factor areas is $1:3$. The shape result uses constant metrics at fixed volume and fixed complex structure and gives no bound for the volume mode or local metric variations.

For $N=0$ the curvature contraction of the charge-three reference divided by $2\pi$ is $P_0=3D$ and its square pairing is zero. The exact classical minimum when the second-factor charge-three holonomy can be trivial is
$$
E_0(G)=\kappa P_0+\tfrac12(P_0-\kappa)_+^2,\qquad x_+=\max(x,0).
$$
Jensen gives the lower bound. At $P_0\ge\kappa$, constant curvature and zero scalar attain it. Below that value, pull back a basepoint-free pair of sections from the degree-three line on the first square elliptic curve and use a zero third section. If the squared reference norm of this pair is $h>0$, the remaining equation is $-\Delta v+e^2h e^{2v}=2\pi(\kappa-P_0)$. The constants from the maximum and minimum of $h$ bound a smooth solution by the same subsolution and supersolution argument as the vortices in the fixed source. The degree-three line can absorb a flat first-factor twist by translation. A fixed nontrivial second-factor flat holomorphic charge-three class instead removes this condensed saturation argument. Along diagonal shapes $A=1/D,\ D\downarrow0$ with the allowed trivial charge-three holonomy, $E_0=3\kappa D\to0$. This is an unattained infimum because $D>0$ at every allowed metric. Exactly zero energy is attained if one extends the topological family to the entirely trivial line and permits flat connection and constant vacuum scalar. Such a line is outside the stated $e_{12}+Ne_{34}$ family. [Vortex construction][vortex]

## All integer fluxes

Put $\theta_\gamma=\gamma\log 19$ for the $1561$ positive Riemann zero ordinates up to $T=2048$, and $Z_m=(2/T)\sum_\gamma C_m(\theta_\gamma)$. The shape-minimized energies within the nonzero sectors and the zero-sector infimum can be written
$$
J_0=B_0,\qquad J_{\pm m}=B_m-f_m(g).
$$
The same formula applies at a common locked square-factor product shape. The baselines are

| Shape prescription | $B_0$ | $B_m$ for $m\ge1$ |
| --- | --- | --- |
| Optimize each sector over constant unit-volume Hermitian metrics | $0$, unattained | $9m+\kappa^2/2$ |
| Lock the common metric $\operatorname{diag}(a,a^{-1})$, $a>0$ | $\frac92 a^{-2}+\frac12\kappa^2-\frac12(\kappa-3/a)_+^2$, attained | $\frac92(a^{-2}+m^2a^2)+\frac12\kappa^2$ |

Use $g\ge0$ for the cubic coupling in the additive marked and relaxed scores. The discounts for $m=1,3$ are $f_m(g)=g(-\operatorname{Re}Z_m)$ at the common mark and $f_m(g)=g|Z_m|$ when one common angle offset is minimized within each sector. If the common offset has uniform measure and is thermally integrated at inverse temperature $\beta>0$, take $g$ to be the absolute coupling and $f_m(g)=\beta^{-1}\log I_0(\beta g|Z_m|)$. This uses equal additional sector weights, with the offset shared by all zero ordinates before the Boltzmann integral. Here $I_0$ is the modified Bessel function. Both signed branches have identical real scores for every shared offset on the product. Every $m\notin\{1,3\}$ has $f_m=0$. Uniform arithmetic averaging of the score also gives $f_1=f_3=0$.

For the three nonconstant prescriptions the intervals certify $0<-\operatorname{Re}Z_1<(-\operatorname{Re}Z_3)/100$ and $0<|Z_1|<|Z_3|/100$. Hence $0<f_1(g)<f_3(g)/100$ for $g>0$. For the thermal case this follows from convexity and $L(0)=0$, where $L(t)=\log I_0(t)$. In fact $L''(t)$ is the positive variance of the cosine under the tilted circle measure, and $L'(t)\uparrow1$ by concentration near its maximum. Therefore $f_3,f_1,f_3-f_1$ each increase continuously from zero to infinity in all three prescriptions, and every crossing below is unique. In the locked case $(\kappa-3/a)_+\le3a$ follows from $\kappa\le6$ and $6-3/a\le 3a$. These baselines in both cases give $B_3-B_0<100(B_1-B_0)$.

The full ranking of sector infima starts at $0$ and then increases by absolute flux at $g=0$, with the two signs tied at each nonzero magnitude. Its only changes as $g$ increases occur in the following order. The equalities give the tied infima at each crossing.

| Crossing | Equation |
| --- | --- |
| $\pm3$ passes $\pm2$ | $f_3=B_3-B_2$ |
| $\pm3$ passes $\pm1$ | $f_3-f_1=B_3-B_1$ |
| $\pm3$ passes $0$ | $f_3=B_3-B_0$ |
| $\pm1$ passes $0$ | $f_1=B_1-B_0$ |

To verify the order, the first crossing reaches $f_3-f_1\le B_3-B_2<B_3-B_1$. At the third crossing $f_1<(B_3-B_0)/100<B_1-B_0$, so $f_3-f_1>B_3-B_1$ there and $\pm1$ is still above $0$. Inactive sectors start above $\pm1$ and stay there. The inactive sectors of magnitude at least four also start above $\pm3$ and stay there.

Write $g_0$ for the third crossing. With free shapes, $g<g_0$ gives infimum zero and no global minimizer, $g=g_0$ gives only the two attained minimizers $N=\pm3$ with no positive gap to $N=0$, and $g>g_0$ gives $N=\pm3$ with a positive gap to every other flux sector. With the locked product, the minimizing sets in these same coupling regimes are $\{0\}$, $\{0,-3,3\}$, and $\{-3,3\}$. The arithmetic mean gives the classical order and its corresponding zero-sector attainment. If the entirely trivial line is also admitted with a zero probe, it attains the zero free-shape infimum, including at the critical coupling. For the free-shape marked or relaxed comparison, $g_0=(27+\kappa^2/2)/d_3$, where $d_3=f_3(1)$. For the locked comparison, replace the numerator by $(81/2)a^2+\tfrac12(\kappa-3/a)_+^2$. In the thermal comparison $g_0$ solves $\log I_0(\beta g_0|Z_3|)=\beta(B_3-B_0)$. It is strictly decreasing in $\beta$ and tends to the relaxed threshold as $\beta\to\infty$, since $f_3(g)=g\int_0^{|Z_3|}L'(\beta g v)\,dv$.

The actual-zero enclosures for the free-shape switching coupling $g_0$ include the following examples. The $\kappa=6$ column also holds for the locked unit square because its $B_3-B_0=45$, with zero-flux condensation included.

| Prescription | $\kappa=1$ | $\kappa=6$ |
| --- | --- | --- |
| Marked | $(616.540694,616.540695)$ | $(1008.884772,1008.884773)$ |
| Relaxed | $(616.540602,616.540603)$ | $(1008.884621,1008.884622)$ |
| Thermal, $\beta=1$ | $(675.218810,675.218811)$ | $(1072.788211,1072.788212)$ |

If the second-factor charge-three holomorphic twist is constrained, let $B_0$ denote the infimum in that constrained class. For free shapes, the square bound and zero-scalar trial shapes give $0\le B_0\le\kappa^2/2$. For a locked product, the tabulated $B_0$ is a lower bound and the zero-scalar value $\frac92a^{-2}+\frac12\kappa^2$ is an upper bound. In either interval the same crossing order holds, using the actual constrained $B_0$. At $g=g_0$, a zero-flux minimum joins the two signs exactly when that constrained infimum is attained. An exact value when the twist is constrained is outside the calculation.

## Chirality and external anomaly conventions

On the seven-weight reference set $z_s=e_{12}+3s e_{34}$, $s=\pm1$, and $\lambda=e_{13}$. For each electric weight, $c=qz_s+k\lambda$, with $k=3Q_{\mathrm{em}}$, $q=X=\pm1$, and the fixed orientation $e_{1234}$. Only the first and second flavor blocks contribute to $c^2/2$, so each index is $3s$. The square constant-curvature ground spaces have one chirality. The fixed reference pairs the reflection $x_4\mapsto-x_4$, which preserves $\lambda$ and reverses internal chirality, with the opposite branch at the reversed fourth Wilson angle. The isometric reflection $(x_1,x_2,x_3,x_4)\mapsto(-x_1,-x_2,-x_3,x_4)$ instead keeps the marked fourth angle, sends $M=e^{2\pi i x_3}$ to $M^\dagger$, and preserves $\lambda$. For reflection-paired real backgrounds it exchanges the two compressions up to adjoint and unitary equivalence. Thus real parts and determinant magnitudes agree even when the background is a reflection-paired vortex. The constant-curvature seven-weight cube has phase $e^{-is\theta}$ on each weight and factor $e^{-2\pi/\sqrt{16+k^2}}$, found by normal ordering with $|K|=(-K^2+3I)/\sqrt{16+k^2}$ for the square metric and the integer magnetic matrix $K$. Its color-weighted normalized value is reported separately from the bare flavor probe. The absolute energies and crossing certificates above use the bare flavor line. [Seven weights][seven] · [Magnetic translation][translation]

On the internal flat-twist torus with Poincaré class $p=-\sum_i e_i h_i$, the family Chern character is
$$
\int_{T^4}e^{c+qp}=3s-q(3s h_{12}+h_{34})+kh_{24}+h_{1234}.
$$
The expansion uses $p^2/2=-\sum_{i<j}e_{ij}h_{ij}$ with internal factors ordered first. Summing with color multiplicities gives first Chern class $-3s h_{12}-h_{34}$ for the graded determinant and $-3h_{12}-s h_{34}$ for the actual kernel determinant. These are classes on the internal flat-twist torus. [Family-index convention][family]

For external Spin four-manifolds, assign positive internal chirality to a left-handed Weyl field in the stated representation, and assign negative chirality the opposite anomaly. Use $y=6Y$, $2T(\mathbf3)=2T(\mathbf2)=1$, and cubic color index $+1$ on $\mathbf3$. The left-handed multiplets have $(y,X)=(1,1),(-3,1),(-4,-1),(2,-1),(6,-1)$ for $Q,L,u^c,d^c,e^c$. The traces $C^3,C^2y,W^2y,y^3,\operatorname{grav}y$ vanish. $SU(2)$ has zero symmetric cubic invariant and the weak doublet number is twelve for three families. The quotient group $S(U(3)\times U(2))$ is covered by restriction of the anomaly-free $\Lambda^2\mathbf5\oplus\bar{\mathbf5}$ representation of $SU(5)$, including bundles that do not lift to the direct product. Indeed, with $\sum_i a_i=0$ one has $\sum_{i<j}(a_i+a_j)^3=\sum_i a_i^3$. In the Spin bordism spectral sequence for $BSU(5)$ in degree five, the sole candidate $H_4(BSU(5);\mathbb Z_2)$ is hit by $d_2$ from $H_6(BSU(5);\mathbb Z)$ since $\mathrm{Sq}^2\bar c_2=\bar c_3$. Thus each sign passes the continuum pure Standard Model gauge anomaly tests under the fixed Spin and representation assumptions.

For the independent continuous flavor generator $X$, the signed three-family coefficients in the order $C^2X,W^2X,y^2X,yX^2,X^3,\operatorname{grav}X$ are $s(0,12,-216,0,3,3)$. After color and electromagnetic reduction the $E$-mixed coefficients vanish for $E=3Q_{\mathrm{em}}$, with the pure flavor and flavor-gravitational traces remaining $3s$. If an independent $\mathbb Z_3$ flavor symmetry is gauged, the ordinary weak instanton phase is one, but on the standard Spin lens space $S^5/\mathbb Z_3$ with other gauge backgrounds trivial the single-charge reduced invariants are $\eta_{\pm1}=\mp1/9$ at the stated orientation. For a nontrivial cube root $z$, $(1-z)^3=3(z^2-z)$. Pairing the two roots in $\frac13\sum_{z\ne1} z^{\pm1}/(1-z)^3$ gives the invariants and the full light-spectrum value $-s/3\bmod 1$. The two phases are inverse and both nontrivial. Gauging this independent discrete remnant requires a matching contribution beyond the fixed light spectrum. Three extra left-handed singlets with $X=-1$ in the positive convention would cancel the pure flavor and mixed gravitational coefficients and the stated lens obstruction. Flipping their chirality along with the other fields gives the corresponding result for the opposite branch. The continuous weak-flavor coefficient is unaffected by these singlets. [Discrete anomaly and Spin conventions][lens]

## Reproduction and scope

Run the following from the replay directory, or from the root of the extracted experiment ZIP, with Python, python-flint 0.9.0, and FLINT 3.6.0.

~~~sh
python3 -B ch39-signed-flux-ranking.py | cmp - ch39-signed-flux-ranking.json
~~~

The replay hashes the pinned model inputs, uses the Arb zero count at $2048$, and encloses every indexed positive ordinate through the first excluded zero with strictly separated intervals. It records the first nineteen individual ordinate intervals for inspection. The probe uses all 1561 ordinates below the cutoff at the prime $19$. At the sampled phases it certifies that both $\theta_\gamma/(2\pi)$ and $3\theta_\gamma/(2\pi)$ have positive distance from the integers. The first excluded ordinate lies in $(2048.454094066161,2048.454094066162)$. For the marked bare $+3$ probe, the real interval is $(-0.044603706224,-0.044603706223)$ and the imaginary interval is $(-0.000024390414,-0.000024390413)$. Adding an external orientation-odd marked observable could distinguish the conjugates mathematically. Its coefficient, its gauge variation, and its origin in the microscopic action are unresolved. Optimizing a freely movable common angle in a single fixed complex multiple of this harmonic retains the sign tie. The script checks finite scores and anomaly arithmetic. The operator, variational, and bordism arguments are written proofs under the stated assumptions. [Replay code](ch39-signed-flux-ranking.py) · [Interval certificate](ch39-signed-flux-ranking.json)

Question 2 gains a full signed ranking for this continuum reference prescription and a necessary anomaly-matching condition if the independent flavor remnant is gauged. The range $0<\kappa\le6$ has no charge-three condensate in any nonzero flux sector. The diagonal $|N|=3$ condensate requires $\kappa>6\sqrt3$, and the square-torus perturbed seven-weight vortex results use a separate range near $\kappa=12$. The constant reference probe, its coupling and cutoff, the classical holonomy optimization, and the phase prescription and relative sector weights are model inputs. The action must still derive the identification with the nineteen-point Berend shell and the Omega construction, the effective weight and phase measure, the actual joint background and volume stability, an orientation choice if one chirality is to prevail, and the discrete Weyl operator including its nonperturbative four-dimensional gauge measure. The four-dimensional representation and chirality map are assumptions of the anomaly comparison. The ranking excludes sectors outside $e_{12}+Ne_{34}$ except for the explicitly stated optional trivial line.

Question 1 still requires thresholds and Higgs calibration from the same action. Question 3 gains the flavor anomaly constraint and still requires Yukawa singular values, mixing, neutrino masses, and the baryon-violating amplitude or all-order selection rule. Question 4 still requires the Lorentzian helicity-two continuum limit, Newton normalization, and a positive cosmological scale without a preset horizon radius. The comparison leaves the overall four-question target open. [Chapter 39 problem statement][book]

[prime]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md
[thermal]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-flux-origin-integral.md
[classical]: https://github.com/the-omega-institute/trureturing-experiments/blob/ffa4a2aab81d71d17d355e5d2d655f93fe3d2a86/experiments/ch39-omega-research/replay/ch39-vortex-flux-selection.md
[vortex]: https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md
[seven]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md
[translation]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-holonomy-vortex-zero-mode-splitting.md
[family]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-vortex-families-index.md
[lens]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-rank-five-baryon-flavor-anomaly.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
