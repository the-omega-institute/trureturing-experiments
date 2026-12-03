# Determinant-line curvature of the periodic five-step Weyl multiplet

On the fixed 35th-zero, period-16 weak background, two flat hypercharge Wilson lines have nonzero Weyl determinant-line curvature. At holonomy turns \((1,2,0,0)/1024\), the full-lattice curvature in the first two uniform unit-charge link angles lies in \([2.03752,2.03754]\). Every contractible hypercharge loop has zero phase throughout the plane. A gauge-invariant measure current with coefficients depending only on links in contractible neighborhoods cannot supply the required curl. [Pinned Weyl domain][overlap] · [Fixed sources, weak links and representations][wilson]

## Closed source rectangle and conventions

Write \(\alpha_i=2\pi\phi_i/16\) for uniform unit-charge link angles in the first four directions and take
\[
 (\phi_1,\phi_2)\in[-1,9]/8192\times[-1,17]/8192,\qquad \phi_3=\phi_4=0.
\]
The ordered closure gives \(\alpha_5=-\alpha_1-\alpha_2\). The weak links, including the inverse commutator on step 5, and the identity colour links are held fixed. Let \(H=\Gamma_5X\) at \(m=139/40\), \(Q=(I+\operatorname{sgn}H)/2\) and \(P=(I+\Gamma_5)/2\). In charge \(q=6Y\) the perturbation of \(H\) in operator norm is at most \(4|q|(|\alpha_1|+|\alpha_2|)\). Each hopping coefficient has norm at most \((1+\sqrt{4/5})/2<1\). The factor of two from the forward and backward terms and the term from the fifth link give the bound. The pinned gaps \(0.065\) and \(0.075\) and \(|q|\le6\) then give a strict gap greater than \(1/32\) throughout this rectangle. Periodic hypercharge gauge translates have the same gap by unitary conjugation. The Weyl map can have zero modes here. The ranks of \(Q\) and \(P\) that define the determinant line remain fixed. [Pinned gap certificate][gaps] · [Original transport][transport]

For a local orthonormal frame \(V\) of \(Q\), use \(\mathcal L=i\operatorname{Tr}(V^\dagger dV)\). The fixed target frame contributes zero. Differentiating \(V^\dagger V=I\) and \(VV^\dagger=Q\) gives
\[
 d\mathcal L(a,b)=\mathcal F(a,b)=i\operatorname{Tr}Q[d_aQ,d_bQ].
\]
This convention uses the line of domain frames that defines the fermion measure. The dual line has the opposite curvature and holonomy signs. The trace is invariant under simultaneous conjugation of \(Q\) and its tangents by a fixed site gauge transformation.

For a real periodic site field \(\lambda\), let \(C=iq\,\operatorname{diag}\lambda\). The ordered closure preserves the gradient in direction 5, so \(d_{d\lambda}Q=[Q,C]\). In \(Q\) and \(1-Q\) blocks the tangent \(d_bQ\) is off diagonal. Multiplying the off-diagonal blocks gives
\[
 \operatorname{Tr}Q[[Q,C],d_bQ]=\operatorname{Tr} C\,d_bQ,\qquad
 \mathcal F(d\lambda,b)=-d_b\mu_\lambda,\quad
 \mu_\lambda=\operatorname{Tr}[q\,\operatorname{diag}\lambda\,(Q-P)].
\]
Here and below the multiplet formulas sum the corresponding species formulas with colour multiplicities. Commuting site generators give zero curvature on any pair of pure hypercharge gauge directions. On the flat rectangle \(\mu_\lambda=0\) for each species. Translation invariance makes the site-diagonal spin and weak trace of \(Q\) constant, and its rank matches \(P\) by the Wilson inertia at the origin. The site trace is unaltered by periodic gauge transformations. Thus the curvature on the flat family and its gauge orbits descends to the two holonomies, including under parameter-dependent periodic gauge transformations.

## Finite Fourier evaluation

Use \(B_j=\Gamma_5(\gamma_j-I)W_j/2\), \(p_i=2\pi n_i/16\), \(p_5=-\sum_{i=1}^4p_i\) and \(E_j=B_je^{i(p_j+q\alpha_j)}\). The block and first derivatives are
\[
 H_p=(5-m)\Gamma_5+\sum_j(E_j+E_j^\dagger),\qquad
 H_{p,i}=iq(E_i-E_i^\dagger-E_5+E_5^\dagger),\quad i=1,2.
\]
In each eigenbasis, \(d_iQ\) is off diagonal between the sign sectors. Differentiating \([Q,H]=0\) gives its entries there as the entries of \(H_{p,i}\) divided by the positive eigenvalue minus the negative eigenvalue for the pair. Hence the exact formula on the full rectangle is
\[
 \mathcal F_{12}
 = i\sum_{f,p}d_3(f)\sum_{r\in+,\,s\in-}
 \frac{(H_{p,1})_{rs}(H_{p,2})_{sr}-(H_{p,2})_{rs}(H_{p,1})_{sr}}
 {(\lambda_r-\lambda_s)^2}.
\]
This uses the trace over the whole lattice. The curvature in holonomy turns has an extra factor \((2\pi/16)^2\). The curvature per site has an extra factor \(16^{-4}\).

For each singlet \(H_p\) is a real linear combination of five pairwise anticommuting Clifford generators with unit square. These are \(\Gamma_5\) and \(i\Gamma_5\gamma\) for an orthonormal frame of the four-dimensional Clifford space. Taking the sign normalizes the coefficient vector. The identity part of \(Q\) drops out upon tracing the commutator. The rest involves traces of triples of generators. A triple with repeats reduces to a single generator. A triple of distinct generators changes sign on conjugation by any generator outside the triple. Both traces vanish. The singlet curvature therefore vanishes at each momentum and each flat holonomy.

At fixed links \(Q_{w,q}(A)=Q_{w,1}(qA)\), with \(w\) denoting weak type. In the archived spin basis, complex conjugation followed by \(i\sigma_2\) on each two-component block preserves the Clifford directions and \(\Gamma_5\). For a doublet the conjugation is accompanied by \(i\sigma_2\) on the weak indices, using the pseudoreality of each \(SU(2)\) link. The site shifts are real. These antiunitaries take \(Q_{w,q}(A)\) to \(Q_{w,q}(-A)\), so the real curvature coefficients are odd in \(A\) and vanish at the reference source. Their first background derivative carries \(q^3\). The colour-weighted linear charge sums vanish separately for the singlets and doublets. Their cubic sums are \(48\) and \(-24\) before the weak trace. The full representation sum \(48+2(-24)=0\) cancels a common response per weak component. The fixed weak transport gives different responses on the plane.

| Representation contribution | Full-lattice angle curvature interval at the witness |
| --- | --- |
| \(Q\), including three colours at charge \(1\) | \([-0.25432,-0.25431]\) |
| \(L\), charge \(-3\) | \([2.29184,2.29185]\) |
| Three singlet species with their seven colour copies | \([0,0]\) |
| Sum | \([2.03752,2.03754]\) |

The replay computes \(16^4\) blocks per doublet and encloses both sums in 128-bit Arb arithmetic. Approximate eigenvalues and eigenvectors seed an exact dyadic similarity basis. In that basis write \(H=\Lambda+E\), \(\epsilon\ge\|E\|_\infty\), \(g=\min|\Lambda_{ii}|\) and \(\rho=1-\epsilon/g>0\). The imaginary-axis resolvent bound is \((g^2+s^2)^{-1/2}/\rho\). It preserves the inertia along the homotopy to \(\Lambda\). The symmetric integral of \((H-isI)^{-1}/\pi\) gives the sign. Telescoping the resolvents gives the projector error \(\epsilon/(2g\rho)\) and each projector-derivative error \(\epsilon\|H_i\|_\infty/(g^2\rho^2)\) in this basis. The diagonal and perturbed derivative norms are bounded by \(\|H_i\|_\infty/(2g)\) and \(\|H_i\|_\infty/(2g\rho^2)\), respectively. Telescoping the three factors in each trace of the commutator gives the final block error. A separate floating-point check uses products of determinants of successive positive-frame overlaps around two centred squares. Their phase divided by the oriented area agrees with the trace sign and magnitude. [Replay script](ch39-five-step-weyl-phase.py) · [Outward intervals](ch39-five-step-weyl-phase.json)

## Integrability and the current

Kato transport on \(Q\) satisfies \(\dot U=[\dot Q,Q]U\). If a loop bounds a patch, the determinant on the initial subspace equals \(\exp(i\oint\mathcal L)=\exp(i\int\mathcal F)\). Writing a parallel frame as \(V(t)g(t)\) gives \(\dot g=-V^\dagger\dot Vg\) and fixes the sign. The derivative norms \(\|Q_i\|\le384\), \(\|Q_{ij}\|\le592128\) follow from the gap \(1/32\), \(\|H_i\|\le24\), \(\|H_{ij}\|\le144\) and the differentiated resolvent integral. Differentiating the commutator trace bounds each \(|\partial_i\mathcal F_{12}|\) by the total matrix dimension times \(2\cdot384^3+4\cdot384\cdot592128\). On the square with lower corner at the witness and link-angle side \(2^{-60}\), the replay bounds the curvature between \(2.02\) and \(2.05\). Orient the square first along positive \(\alpha_1\), then positive \(\alpha_2\). Its flux is positive and smaller than \(2\pi\), giving determinant transport different from one.

Where the Weyl map \(M=V_P^\dagger DV\) is invertible, with \(V_P\) a fixed target frame, let \(J^{\rm op}=\operatorname{Tr}(M^{-1}V_P^\dagger(dD)V)\). Differentiating \(\log\det M\) gives \(J^{\rm op}-i\mathcal L\). The component of \(dV\) in \(1-Q\) drops out by the overlap intertwining identity. Thus \(d\,\operatorname{Im}J^{\rm op}=\mathcal F\) and \(J^{\rm op}(d\lambda)=i\mu_\lambda\). A gauge-invariant chiral source derivative requires a measure one-form with \(d\mathcal L=\mathcal F\) and \(\mathcal L(d\lambda)=\mu_\lambda\). Its Wilson lines must agree with determinant transport on loops in the chosen domain. The calculated phase supplies an antisymmetric current constraint for Q1 from the Q2 measure. The pinned vectorlike current and real Weyl response have symmetric second variations. [Pinned current conventions][wilson] · [Original four questions][four]

A smooth primitive on the rectangle is \(\mathcal L_1=0\), \(\mathcal L_2=\int_0^{\alpha_1}\mathcal F_{12}(u,\alpha_2)\,du\). It extends with zero component along the periodic gauge directions of the flat family. A change of frame or scalar counterterm adds an exact one-form and leaves the curl unchanged. For an Abelian gauge-invariant link current, each coefficient supported on a neighborhood whose cycles have zero torus winding is constant on the flat family. The flat hypercharge links restricted to that neighborhood are related by a site gauge transformation which extends to the finite lattice with the weak links fixed. The plane tangents in link angles are constant, so such a current has zero pullback curl. Gauge-invariant integrable currents on this plane therefore require sensitivity to winding holonomies. The calculation leaves open exponentially local currents with finite-volume winding terms, global integrability on the admissible configuration space, non-Abelian variations, uniqueness of the physical measure and the three-family question. Yukawa couplings, baryon-number-changing operators and gravitational dynamics remain open.

## Replay

Run the following command in the replay directory with python-flint 0.9.0 and NumPy 2.5.4. The program checks the pinned overlap files, the Wilson wrapper and its three underlying dependencies by SHA-256. The archived zero evaluator uses \(\gamma_{35}\).

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ch39-five-step-weyl-phase.py
~~~

[overlap]: https://github.com/the-omega-institute/trureturing-experiments/blob/57ee1c8c2d1b0a2aab9967d98a2519621d890120/experiments/ch39-omega-research/replay/ch39-five-step-overlap-weyl.md
[gaps]: https://github.com/the-omega-institute/trureturing-experiments/blob/57ee1c8c2d1b0a2aab9967d98a2519621d890120/experiments/ch39-omega-research/replay/ch39-five-step-overlap-weyl.json
[wilson]: https://github.com/the-omega-institute/trureturing-experiments/blob/db57d859295da66e267e0b32afa5c9bf29a801ad/experiments/ch39-omega-research/replay/ch39-five-step-wilson-current.md
[transport]: https://github.com/the-omega-institute/trureturing-experiments/blob/32bbb864ce6a2450e5c55b40bca3b2435d338b58/experiments/ch39-omega-research/replay/ch39-weyl-full-clock-endpoint.py
[four]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
