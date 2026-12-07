# A coupled axial state with two acoustic speeds on a curved vacuum

The coupled axial vector sector on the exact aligned LRS background has a pure quasifree state whose two-point singularities follow its two submetric acoustic cones. The construction allows distinct speeds and nonzero acceleration mixing. It concerns the cylinder of transversely averaged readouts. [Exact curved LRS background and axial tensor sector](https://github.com/the-omega-institute/trureturing-experiments/pull/1749) · [Curved axial vector reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/1782) · [Research issue #1781](https://github.com/the-omega-institute/trureturing-experiments/issues/1781)

## Quadratic cylinder action

Take the LRS background of the axial tensor calculation with spatial scale factors \(s^{-1/2},s^{-1/2},s^2\), \(s=1+\epsilon t\), \(c_{13}=0\), \(c_2=7/2\), \(c_{14}=1\), and vanishing background mediators. On the quarter-turn vector sector, fix nonzero axial Fourier modes by eliminating the vector metric component and its shift. One real transverse polarization is described by the æther tilt \(A\) and covector \(Y\), with a duplicate copy for the other transverse polarization. In conformal axial time \(\eta=-1/(\epsilon s)\), set \(b=s^2\). The quadratic action per copy, up to the common normalizing constant, is
\[
\frac12\int \left(|q'|^2-|\mathcal C\partial_z q|^2-q^{\mathsf T}Vq\right)d\eta\,dz
     +\int \beta b\,Y A'\,d\eta\,dz,
\quad q=(A,Y)^{\mathsf T},
\quad \mathcal C=\operatorname{diag}(c_A,c_X),
\quad V=\operatorname{diag}\!\left(\frac{c_2}{c_{14}\eta^2},M^2b^2\right).
\]
Here \(0<c_A,c_X<1\) and \(c_A\ne c_X\). For instance \(c_A=1/2\), \(c_X=2/3\) and \(\beta=1/3\) give distinct submetric cones and actual derivative mixing. The physical symplectic variables are \(q\) and \(p=q'+Lq\), with \(L_{12}=\beta b\) and the other entries zero. The translationally invariant action and canonical symplectic form define the signed cylinder commutator. Any finite collection of low modes, including the homogeneous covectors, can be assigned a compatible pure Gaussian and propagated exactly. Their bisolutions are smooth.

## An exact positive state from a decoupled past

Given a compact cylinder slab inside the curved interval, extend the bounded smooth functions \(L,V\) to an auxiliary cylinder past, agreeing with the physical coefficients throughout an open neighborhood of the slab. Set \(L=V=0\) before a fixed earlier time by a smooth cutoff. The diagonal spatial principal part is constant throughout. The comparison only needs this extension of the reduced linear cylinder system.

For each nonzero Fourier label \(k\) choose the ordinary positive-frequency oscillator vacuum in the constant past. Evolve the full coupled linear equations to the physical interval. The Fourier flow preserves the real canonical symplectic form and conjugate Fourier pairs. The finite-mode covariance is the exact transported Gaussian. The high-mode estimate below shows that the resulting two-point Fourier series is a distribution. Positivity and the canonical commutator then hold on smooth cylinder test functions, since both hold at every Fourier truncation and pass to the distributional limit. The exact Fourier change of Cauchy data and its inverse have polynomial bounds in \(|k|\), so this is transport of the pure quasifree state on the full smooth Cauchy-data space. The auxiliary constant past is a choice of state.

## Diagonalization to arbitrarily high order

For \(K=|k|>0\), put
\[
u^\pm=\tfrac12\big(K^{1/2}\mathcal C q\pm iK^{-1/2}p\big),\qquad
D=\operatorname{diag}(c_A,c_X,-c_A,-c_X).
\]
Hamilton's equations \(q'=p-Lq\) and \(p'=L^{\mathsf T}(p-Lq)-(K^2\mathcal C^2+V)q\) give
\[
u'=(-iKD+B_0+K^{-1}B_1)u
\]
with smooth matrix coefficients. For row and column signs \(\sigma,\vartheta=\pm1\), the corresponding two-by-two blocks are
\[
(B_0)_{\sigma\vartheta}=\tfrac12(\sigma\vartheta L^{\mathsf T}
           -\mathcal C L\mathcal C^{-1}),
\qquad
(B_1)_{\sigma\vartheta}=-\tfrac{i\sigma}{2}(V+L^{\mathsf T}L)\mathcal C^{-1}.
\]
In particular \(B_0\) has zero diagonal for the displayed \(L\). At constant-past times \(B_0=B_1=0\). The four entries of \(D\) are separated by a positive fixed gap. For each off-diagonal entry the map \([D,\cdot]\) multiplies by \(D_i-D_j\).

Seek a symbol \(T=I+\sum_{j\ge1}K^{-j}T_j\) and diagonal corrections \(\sum_{j\ge0}K^{-j}G_j\) to the time generator. At order \(K^{-j}\), the previously determined products and time derivatives contribute a known matrix. Take its diagonal as \(G_j\) and divide its off-diagonal entry by \(i(D_i-D_\ell)\) to determine \((T_{j+1})_{i\ell}\). Fix the diagonal of \(T_{j+1}\) to zero. All coefficients and derivatives vanish in the early constant past. A smooth asymptotic sum in \(K\), formed by inserting increasing large-\(K\) cutoffs on successive terms, gives an invertible \(T=I+O(K^{-1})\) with smoothing conjugation error. For either a fixed truncation of the induction or the asymptotic sum, the orders are uniform on compact time intervals with any fixed number of time derivatives.

The diagonal evolution has leading phases \(\exp[-iK D_{jj}(\eta-\eta_0)]\) and scalar amplitudes of order zero. The exact evolution of the original normalized data is uniformly bounded on the compact interval with polynomial bounds for differentiated data, since \(-iKD\) is skew Hermitian and its remaining coefficient is uniformly bounded. Duhamel applied to the rapidly decreasing error gives a rapidly decreasing difference after conjugation, also after taking any fixed number of time derivatives. The transported vacuum therefore selects just the two bands with positive entries of \(D\). This use of time-dependent symbol diagonalization is on a translation-invariant cylinder with explicit gaps. [Time-dependent pseudodifferential Cauchy evolution](https://arxiv.org/abs/1602.00930)

## The wavefront relation

In the \(q\) components the two-point distribution is, modulo a smooth matrix kernel, a sum of the two oscillatory Fourier kernels
\[
\sum_{k\ne0} a_j(\eta,\eta',k)
   \exp\!\left[ik(z-z')-ic_j|k|(\eta-\eta')\right],
\qquad j=A,X .
\]
Each matrix amplitude is classical of order \(-1\). On both signs of \(k\), its principal term on the corresponding field component is \((2c_j|k|)^{-1}\). The order-zero diagonal transport is the identity since \(\operatorname{diag}B_0=0\). This follows from the constant-past vacuum normalization, \(T=I+O(K^{-1})\), and the nonzero exponential amplitudes of the diagonal evolution. The mode-independent reality condition gives the usual order of the two-point arguments. The two acoustic characteristic relations are disjoint in nonzero spacetime cotangent variables because \(c_A\ne c_X\).

The Fourier series on the circle for each sign of \(k\) is conormal to \(z-z'=\operatorname{sgn}(k)c_j(\eta-\eta')\) modulo the period. Symbol estimates allow summation by parts away from that relation. Ellipticity on the corresponding field component gives the converse inclusion. In the first variable the temporal covector is \(-c_j|k|\), which is future directed after raising its index in the acoustic metric with signature \((-+)\). In the second variable the covector has the opposite sign. Thus the two-point wavefront set is exactly the union of the two future acoustic relations, using the ordinary two-point kernel convention. Both causal tangent cones lie in the physical cylinder cone. This proves the free state on the coupled axial sector with distinct speeds. The corresponding construction for all spatial Fourier directions and an interacting relational algebra remain open.

## Replay

The exact fractional replay uses \(c_A=1/2\), \(c_X=2/3\), \(\epsilon=1\), \(\beta=1/3\), \(M^2=2\), and Taylor jets about \(\eta=-1\). It checks the Hamiltonian generator's signed bands, the Sylvester denominators and its first several diagonalized coefficients. The asymptotic construction and exact Gaussian propagation are justified in the proof.

~~~sh
python3 -B ch39-curved-axial-multicone.py
~~~
