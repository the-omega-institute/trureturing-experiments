# A quasifree state for the reduced gravitating acoustic field

The aligned LRS torus with a homogeneous positive-pressure reference has nine canonical pairs at each nonzero Fourier mode in the zero-material-charge sector. Fixing total particle number leaves eleven homogeneous pairs. At \(w=1/3\), a pure regular quasifree state has four positive-frequency wavefront relations on the reduced configuration tuple. A compact invariant local test can detect the acoustic relation, and the fixed-number quotient preserves the metric-causal Peierls bracket on the compact tests it admits. [Research issue #1853](https://github.com/the-omega-institute/trureturing-experiments/issues/1853)

## Exact aligned background

Use the zero-material-charge description by a real periodic velocity potential \(\phi\), with \(d\phi=HU^\flat\), \(H>0\), and future unit fluid velocity \(U\). The pressure action is \(\int P(H)\,d{\rm vol}_g\), where \(P'(H)=n\), \(H=(1+w)C n^w\), and \(\rho_{\rm f}=C n^{1+w}\) for \(C>0\). Choose \(w=1/3\). Keep one acceleration-coupled mediator and the marked LRS torus parameters of the vacuum construction,
\[
c_{13}=0,\qquad c_2=7/2,\qquad c_{14}=\alpha=1,\qquad
c_1/\alpha=c_X^2=1/4,\qquad M>0 .
\]
Here \(m=M_P^2\). The single-valued potential uses the zero-period condition of the material reduction. At each background the comparison with the label action fixes the background total number and identifies constant potential shifts. [Zero-charge reduction](https://github.com/the-omega-institute/trureturing-experiments/tree/038f70d23b3fecb802e598dbcd40e5028853c691/experiments/quantum-geometry/zero-material-charge) · [Curved vacuum state and ADM conventions](https://github.com/the-omega-institute/trureturing-experiments/tree/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state)

Use proper time, zero shift, homogeneous diagonal spatial metric \(\gamma\), and geometric æther and fluid both equal to the unit slice normal. Let \(v=\sqrt{\det\gamma}\), \(K=\dot v/v\), and \(\Sigma\) be the trace-free extrinsic curvature in the orthonormal frame. The mediator vanishes. In this ansatz the exterior and acceleration terms vanish and the ADM bracket is \(|\Sigma|^2-\Gamma_0 K^2\) with \(\Gamma_0=2/3+c_2\). The tilt and shift equations hold by spatial reflections and the mediator equation holds because the background acceleration vanishes.

The potential obeys \(\dot{\bar\phi}=-H\) and conservation gives \(n=n_0 v_0/v\). At general homogeneous lapse \(N\), the scalar canonical density is \(p_\phi=-vn\). Subtracting \(p_\phi\dot{\bar\phi}\) from \(NvP(H)\) gives the fixed-number Routhian \(-Nv\rho_{\rm f}\). The trace-free metric equations give \(v\Sigma=S\), a constant diagonal matrix. The lapse equation reads
\[
\Gamma_0\dot v^{\,2}=|S|^2+\frac{2}{m}v^2\rho_{\rm f},
\qquad
\rho_{\rm f}=\rho_{{\rm f},0}(v_0/v)^{1+w}.
\]
Take the positive root and integrate the shape velocities \(S/v\). Time reparametrization invariance gives the volume equation from the lapse and other Euler equations since \(\dot v>0\). Choosing the vacuum values of \(v_0,S\) gives a smooth homogeneous metric family in the initial energy density \(\rho_{{\rm f},0}\) on a common compact slab near the vacuum. Each positive member has its own fixed total number \(n_0 v_0\operatorname{Vol}(\mathbb T^3_{\rm coord})\). The background lapse equation has \(Q(\bar K)=-2\rho_{\rm f}/m\), where \(Q(A)=|A|^2-(1+c_2)|\operatorname{tr} A|^2\) and \(\bar K\) here denotes the full extrinsic curvature matrix.

## The nonzero Fourier constraints

For a nonzero comoving wave vector use its physical covector \(\kappa\) in the orthonormal frame, with \(\rho_k=|\kappa|\), \(e=\kappa/\rho_k\), and \(P_\perp=I-ee^{\mathsf T}\). In the covariant tilt chart \(u_i=w_i\), fix \(w_\parallel=0\) by the time gauge and \(h(e,\cdot)=0\) by the spatial gauge, where \(h\) is the spatial metric variation. The time gauge has symbol \(-i\rho_k\), and the remaining spatial symbols on two transverse and one longitudinal component are \(i\rho_k,i\rho_k,2i\rho_k\). The time gauge also moves the fluid potential by \(-H\xi^0\) and the spatial metric by \(2\bar K\xi^0\). The triangular map on the four gauge conditions is invertible, respects opposite-mode conjugacy, and recovers the omitted Euler equations by the linear diffeomorphism identity after the retained and auxiliary equations hold. [Nonzero Fourier gauge in the vacuum calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state/README.md)

Write \(\ell=\delta N\), \(b=\delta B\) for the contravariant shift variation, and \(\varphi=\delta\phi\). The exact potential norm in the matter action is
\[
H_\phi^2=N^{-2}(\dot\phi-B^i\partial_i\phi)^2-\gamma^{ij}\partial_i\phi\partial_j\phi.
\]
Let \(t_h=\operatorname{tr}(h)/2\) and \(v_2=(\operatorname{tr}h)^2/8-\operatorname{tr}(h^2)/4\) in linear metric coordinates at the selected time. Expanding \(NvP(H_\phi)\), its quadratic term divided by \(v\) is
\[
\frac{n}{2wH}|\dot\varphi+H\ell|^2
-\frac{n}{2H}|{\nabla}\varphi|^2
+n b^i\partial_i\varphi
-n t_h\dot\varphi-\rho_{\rm f}t_h\ell+P v_2 .
\]
For complex modes these expressions use the paired Hermitian form and real mixed terms. The shift has no pure matter quadratic term. Normalize \(q=\sqrt{n_0/H_0}\,\varphi\), and define
\[
d=\frac{1}{mw}\frac{n/H}{n_0/H_0}
   =\frac{1}{mw}(v_0/v)^{1-w},\qquad
\widetilde H=H\sqrt{n_0/H_0}=\sqrt{n_0H_0}(v_0/v)^w .
\]
The normalized mixed coefficients are of order \(\sqrt{\rho_{{\rm f},0}}\) and the pure metric matter terms are of order \(\rho_{{\rm f},0}\), using \(n_0H_0=(1+w)\rho_{{\rm f},0}\). The normalized diagonal acoustic coefficient extends smoothly to the vacuum metric through the displayed ratio.

In units of \(mv/2\), the quadratic terms determining the auxiliary block and the velocity Hessian are
\[
Q(F-D-\ell\bar K)+\alpha\rho_k^2|\ell|^2
+d|\dot q+\widetilde H\ell|^2 ,
\qquad F=\dot h/2,\qquad D=\rho_k\operatorname{sym}(e\otimes b_{\rm F}).
\]
Here \(b_{\rm F}\) incorporates the Fourier factor \(i\) and \(F\) is restricted to \(e^\perp\), with the fields set to zero when taking the velocity Hessian. The metric square follows by expanding \(Q(\bar K+F-D)/(1+\ell)\). It already includes the nonvacuum term \(Q(\bar K)|\ell|^2\). The two transverse tilt and three mediator velocity squares add positive independent summands. Terms involving moving frames multiply a configuration field and drop out of this Hessian.

Eliminate the shift by stationarity. Its transverse and longitudinal entries are \(\rho_k^2/2,\rho_k^2/2,-c_2\rho_k^2\). The resulting expression is
\[
G_0(F-\ell\bar K_\perp)+\alpha\rho_k^2|\ell|^2
   +d|\dot q+\widetilde H\ell|^2,\qquad
G_0(A)=|A|^2+\frac{1+c_2}{c_2}|\operatorname{tr}A|^2,\qquad
\bar K_\perp=P_\perp\bar K P_\perp .
\]
Indeed the transverse entries of the shift can absorb the transverse off-plane entries, and eliminating the longitudinal entry in \(Q\) adds \((1+c_2)^2|\operatorname{tr}A|^2/c_2\) to the coefficient of the plane trace. The remaining lapse entry is
\[
S_k=\alpha\rho_k^2+G_0(\bar K_\perp)+d|\widetilde H|^2>0.
\]
This proves auxiliary invertibility at every nonzero mode, uniformly after rescaling the auxiliary coordinates by \(\rho_k\). For the reduced kinetic form, the rank-one Cauchy bound in \(G_0\oplus d\) gives
\[
G_{\rm red}(F,\dot q)
=G_0(F)+d|\dot q|^2
-\frac{|\langle\bar K_\perp,F\rangle_{G_0}-d\widetilde H\dot q|^2}{S_k}
\ \ge\ \frac{\alpha\rho_k^2}{S_k}\big(G_0(F)+d|\dot q|^2\big).
\]
On the compact slab every nonzero torus mode has \(\rho_k\) bounded below and \(S_k/\rho_k^2\) bounded above. Hence the exact Legendre map is regular and uniform in the nonzero modes. Pullback of the canonical one-form after solving the lapse and shift agrees with the one from the reduced action because neither auxiliary has a velocity. The retained configurations are the three planar metric components, two transverse tilt components, three mediator components, and one acoustic potential. Real solutions identify opposite complex modes by conjugation.

## Homogeneous canonical pairs

Homogeneous shifts are time-dependent torus translations and the linear homogeneous momentum rows vanish. The homogeneous Legendre map before imposing constraints retains the nonzero negative gravitational trace coefficient and the positive shape, tilt, mediator and potential velocity coefficients. Let \(a=(\log v)/3\). For the homogeneous lapse constraint \(\mathcal C\) one has \(\partial\mathcal C/\partial p_a=\dot a>0\) on this proper-time branch. The gauge \(\delta a=0\) and the linear constraint therefore eliminate the volume pair. The homogeneous scalar momentum equals minus total particle number. It commutes with the volume gauge and the constraint because the scalar is cyclic. Restricting its variation to zero and quotienting by the constant \(\varphi\) leaves five shape, three tilt, and three mediator pairs. This count concerns the linearized equations and their linear gauge quotient on the marked torus.

## Positive-frequency state

At the leading homogeneous degree in temporal and spatial frequency, the geometric reduced principal form is the vacuum one in the moving orthonormal frame. Background extrinsic curvature and its derivatives appear in lower orders. The normalized matter cross terms have at most one perturbation derivative before elimination. The auxiliary inverse has leading order \(\rho_k^{-2}\), whereas the geometric auxiliary couplings have degree at most two. Consequently eliminating the auxiliaries creates no new degree-two matter coupling. The principal scalar action is the positive wave form with squared speed \(w\). The four positive principal bands have squared speed and rank
\[
(1,2),\qquad (7/25,1),\qquad (1/4,5),\qquad (1/3,1).
\]
The rank-five band consists of two transverse æther and three mediator polarizations. The bands and their negatives have uniform gaps on the compact slab after division by \(|k|\).

In a smooth time trivialization of the real physical polarization bundle use the symplectic high-frequency scaling \((q_{\rm can},p_{\rm can})\mapsto (|k|^{1/2}q_{\rm can},|k|^{-1/2}p_{\rm can})\) for all nine pairs. Exact auxiliary and kinetic inversion gives a smooth classical expansion of the resulting Hamilton matrix in inverse powers of \(|k|\). The order-one-in-frequency Hamiltonian Hessian is positive. Conjugation by the square root of its normalized leading coefficient puts the leading generator in skew-Hermitian form. Its spectral projections are smooth in direction and can be identified in time by projector transport, which adds only order-zero terms. All arguments use these projections or local frames of their ranges and respect the real Fourier pairing.

Extend the Hamiltonian smoothly to an auxiliary past where it is constant, in a fixed canonical trivialization, and keep it identical to the exact one around the slab. Its constant-past high-mode Hessians are positive. Choose their pure oscillator ground covariances and arbitrary pure Gaussian covariances in the finitely many remaining modes, including the homogeneous pairs. The exact symplectic flow transports the CCR and purity. As in the vacuum construction, off-block symbols are eliminated to every order by dividing the Sylvester equation by distinct signed principal frequencies. The rank-five repeated-speed group stays in one block. An asymptotic sum yields a smoothing off-block remainder. In the constant past the exact high-mode vacuum projection agrees with the positive blocks modulo smoothing by the resolvent identity across the uniform normalized gap. Evolution preserves these errors as smoothing by Duhamel and the uniformly bounded high-mode evolution in the symplectic scaling. This yields a distributional pure regular quasifree state on the reduced linear canonical algebra. [Constant-past construction on the aligned vacuum](https://github.com/the-omega-institute/trureturing-experiments/blob/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state/README.md) · [Time-dependent microlocal diagonalization](https://arxiv.org/abs/1602.00930)

For each branch of speed \(c\), the periodized two-time configuration kernel has phase \(k\cdot(x-x')-c\int_{t'}^t |\kappa(u,k)|\,du\). These phases give the future null propagation relations of \(g_c=-dt^2+c^{-2}\gamma_{ij}(t)dx^i dx^j\), with first temporal covector \(-c|\kappa(t,k)|\). Within each band the order-zero transport amplitude is invertible. Its projection to configuration variables is injective at principal order because the velocity relation determines momentum from configuration on a fixed signed-frequency eigenspace. The ground covariance has full rank in each positive principal block, so the order-\(-1\) two-time configuration amplitude has full band rank between its endpoint subspaces. Distinct first temporal covectors separate the bands. This proves equality with the union of the four relations on the configuration tuple. Finite-mode choices give smooth terms. The wavefront claim is the multi-speed positive-frequency condition for this coupled reduced system.

## Compact Peierls tests at fixed number

Let \(P\) be the symmetric scalar–geometric Hessian on the exact background, \(R\) the infinitesimal spacetime diffeomorphism action, and \(Z=(0,1)\) the constant potential shift, with zero geometric component. The identities are \(PR=0\), \(R^\dagger P=0\), and \(PZ=0\). A compact density test \(f\) descends if \(R^\dagger f=0\) and \(f(Z)=0\). The separated harmonic gauge of the geometric sector gives the same gauge subsidiary operator after adding the scalar. The off-diagonal second-order Hessian entries contain at most one derivative, and a derivative prolongation puts them among the bounded lower-order entries. The additional principal block is the scalar acoustic wave with speed \(\sqrt w<1\). The metric domain estimate and retarded and advanced construction thus extend on a sufficiently short slab with the same submetric auxiliary speeds. Applying \(R^\dagger\) to the forced gauge-fixed equations gives the homogeneous subsidiary wave for the gauge residual, so it vanishes for each oriented zero-data response. [Submetric harmonic gauge](https://github.com/the-omega-institute/trureturing-experiments/tree/9b0c0fd30f3e6e66557fac62a190051a4b16e516/experiments/quantum-geometry/aether-modified-mediator-metric-domain) · [Geometric Peierls construction](https://github.com/the-omega-institute/trureturing-experiments/tree/a68bb1701e99e896dbd88749e69c27e962b4a627/experiments/quantum-geometry/mediator-peierls-bracket)

For \(E=G_{\rm ret}-G_{\rm adv}\) between oriented responses, the Cauchy Green identity pairs \(Ef\) with \(Z\) by \(f(Z)\), up to the common symplectic sign. The constant shift generates the conserved potential momentum. Thus \(Ef\) has zero linearized number when \(f(Z)=0\). Its class is the Hamilton vector of the descended test because the canonical symplectic form agrees with the Cauchy form and its restriction descends along \(Z\). The reduced pairing is \(f(Eg)\) in the same convention. It is independent of the allowed harmonic gauge by the gauge compensation argument and vanishes for metric-spacelike-separated compact tests. This uses the causal representatives of \(Ef,Eg\) before imposing the nonlocal Fourier gauge. The fixed-number requirement applies to the homogeneous causal difference. Oriented forced solutions may carry a transient number variation during the forcing.

A local example is \(\delta[(\delta_\mu{}^\nu+u_\mu u^\nu)\partial_\nu\phi]\), which is gauge invariant at first order because the background projected gradient vanishes. It depends on \(\phi\) only through its derivative. Its spatial components are \(\partial_i\varphi-H w_i\). In the Fourier gauge \(w_\parallel=0\) the longitudinal component is \(i\rho_k\varphi\). Its principal symbol is nonzero on the acoustic band, so the two-point distribution of this local invariant field contains the acoustic wavefront relation. Compact smearings of the projected gradient are admitted tests for the Peierls bracket. The construction concerns the zero-material-charge linear physical algebra and its compact invariant observables.

## Replay

Run the standard-library replay with Python 3.

~~~sh
python3 -B ch39-reduced-gravitating-state.py
~~~

The replay expands the rational pressure action \(P(H)=H^4/4\) at one cell and checks the nonvacuum lapse sign. It compares direct stationary elimination of the shift and lapse with the plane Schur formulas at three directions and two wave numbers. It checks saturation of the kinetic bound, the four squared speeds and the mode counts. It also checks the time gauge cancellation for the projected-gradient observable. The state, support, and wavefront conclusions use the analytic argument above.
