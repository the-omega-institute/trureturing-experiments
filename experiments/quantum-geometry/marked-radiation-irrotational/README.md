# Canonical circulation and vector momentum in marked ADM radiation

Use the pure ADM model on the coordinate \(2\pi\)-periodic three-torus with a marked barotropic fluid of rest energy density \(\rho(n)=C_{\mathrm{mat}}n^{4/3}\). Let \(Z\) be the material label map on the smooth, future timelike branch with invertible spatial Jacobian. The material volume form is \(\omega=D_0\,d^3 Z\), where \(D_0>0\) is constant in the Fourier construction below. In material spatial gauge \(Z=x\), the spatial constraint gives a circulation condition on the metric momentum. A two-direction scalar example makes the transverse part of that condition nontrivial already at second order. [Research issue #2246](https://github.com/the-omega-institute/trureturing-experiments/issues/2246) · [Marked fluid action](https://github.com/the-omega-institute/trureturing-experiments/pull/1844) · [Material spatial gauge](https://github.com/the-omega-institute/trureturing-experiments/pull/2003)

## The material one-form and its periods

Write \(F^A{}_i=\partial_i Z^A\), and let
\[
 D_x=D_0(Z)\det F=\sqrt{-g}\,n U^t,\qquad
 \mu=\rho'(n)=\tfrac43 C_{\mathrm{mat}}n^{1/3}.
\]
Here \(U\) is the future unit fluid velocity. The first identity follows from \(\iota_{nU}\mathrm{vol}_g=Z^*\omega\), with the orientation chosen so \(D_x>0\). In an ADM chart with lapse \(N\) and shift \(N^i\), set \(b^i=U^i/U^t=-(F^{-1})^i{}_A\dot Z^A\) and \(v^i=(b^i+N^i)/N\). The Lorentz factor relative to the slice normal is \(\Gamma=(1-\gamma_{ij}v^iv^j)^{-1/2}\), so \(U_i=\Gamma\gamma_{ij}v^j\) and \(n=(D_x/\sqrt{\det\gamma})/\Gamma\). At fixed metric and spatial labels the density \(-N\sqrt{\det\gamma}\,\rho(n)\) has \(b\) derivative \(D_x\mu U_i\). The canonical label momentum is therefore
\[
 \Pi_A=-D_x\,\mu U_i(F^{-1})^i{}_A .
\]
This relation uses the spatial covector formed by lowering the spacetime index of \(U\). Its sign comes from \(b=-F^{-1}\dot Z\). [Exact canonical current in the marked action](https://github.com/the-omega-institute/trureturing-experiments/pull/1844)

Let \(X_t\) be the inverse of \(Z\) on the slice at time \(t\), regarded as an embedding of the material torus into spacetime. The material one-form is
\[
 \alpha(t)=X_t^*(\mu U^\flat)
   =-\left(\frac{\Pi_A}{D_x}\circ X_t\right)dZ^A
   =-\frac{\Pi_A^{\rm mat}}{D_0}\,dZ^A,\qquad
 \Pi_A^{\rm mat}=(\Pi_A\circ X_t)\det D X_t .
\]
The determinant here is the spatial one. On \(Z=x\) the exact spatial constraint is \(C_{{\rm grav},i}+\Pi_i=0\), giving \(\alpha=C_{\rm grav}/D_0\) in material coordinates. In particular, vanishing periods constrain the covector density divided by the material density. [Material Euler action](https://github.com/the-omega-institute/trureturing-experiments/pull/1844) · [Reduced momentum row](https://github.com/the-omega-institute/trureturing-experiments/pull/2003)

The Euler equation of the barotropic action is \(\iota_U d(\mu U^\flat)=0\). Since \(U(Z)=0\), the material embeddings move with \(U/U^t\). Cartan's identity then gives
\[
 \partial_t\alpha
  = X_t^*{\cal L}_{U/U^t}(\mu U^\flat)
  =-d_{\!Z}\!\left((\mu/U^t)\circ X_t\right).
\]
Hence \(d_{\!Z}\alpha\) and circulation around every closed material curve are conserved for smooth coupled solutions. In particular, \(d_{\!Z}\alpha=0\) and the three zero periods characterize the invariant exact-circulation sector. A closed one-form with nonzero periods stays in its initial cohomology class. For a closed one-form on the coordinate torus, the harmonic representative is the mean covector and its three periods are \(2\pi\) times its components. With constant \(D_0\), exact circulation is equivalent to \(C_{\rm grav}\) being an exact one-form in the marked chart. Equivalently the pairing with every periodic divergence-free material vector, including constants, vanishes. Indeed the material relabeling charge for \(\zeta^A\) preserving \(\omega\) is \(-\int D_0\,\alpha_A\zeta^A\,d^3Z\). [Relativistic Kelvin theorem](https://arxiv.org/abs/gr-qc/0603009) · [Canonical relabeling charge](https://github.com/the-omega-institute/trureturing-experiments/pull/1844) · [Zero-charge matter and velocity-potential quotient](https://github.com/the-omega-institute/trureturing-experiments/pull/1854)

## Solving the transverse momentum row

Prescribe a homogeneous log-volume clock with \(\gamma=a^2e^S\), \(S\) symmetric and trace-free. Let \(T=\gamma_{ij}\pi^{ij}\) and \(P\) be the exact momentum of \(S\). Write \(\mathsf J=\pi\gamma-TI/3\). At the comoving flat reference the background has \(S=P=0\). In this split the exact gravitational momentum row is
\[
 (C_{\rm grav})_i=-2\partial_j\mathsf J^j{}_i
                 +2\Gamma^k_{ji}\mathsf J^j{}_k
                 -\tfrac23\partial_iT .
\]
Its trace term is a gradient because the volume is spatially constant. At first order \(\mathsf J_1=P_1\). For second-order canonical momentum \(P_2\), the mixed momentum coefficient is \(\mathsf J_2=P_2+[P_1,S_1]/2\). The Euclidean symmetry of \(P_1\) gives \(2(\Gamma_1)^k_{ji}P_1^j{}_k=P_1:\partial_i S_1\). Thus
\[
 (C_2)_i=-2\partial_j(P_2)^j{}_i+(\mathcal J_2)_i-\tfrac23\partial_i T_2,\qquad
 (\mathcal J_2)_i=-\partial_j[P_1,S_1]^j{}_i+P_1:\partial_iS_1 .
\]
The scalar trace coefficients affect the longitudinal row. On the exact-circulation sector, the nonzero Fourier transverse row at \(q\ne0\) instead fixes the vector part of \(P_2\). Denote the Euclidean transverse projection by \(\mathbb P_q=I-qq^\mathsf{T}/|q|^2\), and write its vector tensor as \(\widehat P_{2,V}=q\otimes w_q+w_q\otimes q\) with \(q\cdot w_q=0\). With Fourier derivative \(i q\),
\[
 w_q=\frac{\mathbb P_q\widehat{\mathcal J}_2(q)}{2i|q|^2}.
\]
This sign follows directly by substituting in \(-2\partial_j(P_{2,V})^j{}_i\). The same linear multiplier applies at each higher finite order to the transverse source from preceding jets. The mean condition comes separately from the conserved periods. A vector tensor supported at \(q=0\) has zero derivative and supplies no correction to that condition. [Exact logarithmic metric momentum and its quadratic coefficient](https://github.com/the-omega-institute/trureturing-experiments/pull/2199) · [Exact trace graph and canonical split](https://github.com/the-omega-institute/trureturing-experiments/pull/2137)

There is an exact initial-data solve in the inversion-symmetric class. Take small even configurations and prescribed even non-vector momenta under \(x\mapsto-x\), with metric vector configuration fixed to zero on this initial section. Add \(P_V=\partial_i W_j+\partial_j W_i\) for an odd divergence-free mean-zero vector \(W\). The gravitational momentum covector is odd on this class, so its mean vanishes. The Euclidean projection onto nonzero divergence-free modes kills the trace term exactly. For fixed \(S\), the remaining row is linear in \(W\), since \(\mathsf J(S,P)\) is linear in \(P\). At \(S=0\) the projected operator is \(-2\Delta\) on divergence-free vectors. For an integer \(m\ge3\), its inverse maps the odd divergence-free \(H^m\) space to \(H^{m+2}\). The coefficient and product estimates for smooth functions of \(S\) and their first derivatives make the full operator a bounded small perturbation between those spaces when \(S\) is small in \(H^{m+1}\). Neumann inversion therefore gives the exact vector momentum on this section. The trace graph then solves the scalar constraint for sufficiently small smooth data. This construction allows prescribed even tensor as well as scalar data. On any smooth coupled development in the regular marked chart, Kelvin conservation preserves exact circulation. The initial section is a choice of canonical configuration data, and the circulation law constrains the velocity of the fluid throughout the development. [Local trace solve](https://github.com/the-omega-institute/trureturing-experiments/pull/2131) · [Prescribed-volume Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/pull/2143)

## A two-direction scalar source and its feedback

Take initial logarithmic shape and momentum
\[
 S_1=\cos x\, Q_x,\qquad
 P_1=\frac{\cos y}{6}Q_y,\qquad
 Q_x=\operatorname{diag}(2,-1,-1),\quad Q_y=\operatorname{diag}(-1,2,-1).
\]
These are scalar modes in the two indicated Fourier directions. The shape and momentum commute and \(\operatorname{tr}(Q_xQ_y)=-3\). Hence
\[
 \mathcal J_2=\tfrac12\sin x\cos y\,e_x,\qquad
 d\mathcal J_2=\tfrac12\sin x\sin y\,dx\wedge dy .
\]
The trace gradient cannot cancel this curl. The transverse part is \(\mathcal J_{2,V}=(\sin x\cos y,-\cos x\sin y,0)/4\), which at \(q=(1,1,0)\) is \(-i(e_x-e_y)/16\). The required second-order vector momentum is
\[
 K=P_{2,V}=\frac{\cos x\cos y}{8}\operatorname{diag}(-1,1,0),\qquad
 -2\,\operatorname{div}K=-\mathcal J_{2,V}.
\]
The tensor \(K\) is longitudinal in one index and transverse in the other at each nonzero Fourier mode. For instance, it is the symmetrized derivative of the divergence-free vector \((-\sin x\cos y,\cos x\sin y,0)/16\). Thus setting both canonical metric vector components to zero violates the exact-circulation condition for this scalar seed in the given chart. The longitudinal fluid momentum generally remains nonzero on the sector because the material circulation one-form can be \(d_{\!Z}\Phi\) with nonconstant \(\Phi\). [Scalar canonical modes](https://github.com/the-omega-institute/trureturing-experiments/pull/2149) · [Cubic momentum row](https://github.com/the-omega-institute/trureturing-experiments/pull/2199)

The correction has a nonzero effect on the conformal quartic Hamiltonian when the scalar input and zero vector configuration are held fixed. Use units \(a=M=V=h=1\) so the radiation enthalpy density \(s=4\). Write \(H_{\eta,j}\) for the homogeneous Taylor polynomial in the canonical shape and momentum, and let \(\langle\cdot\rangle\) be the coordinate torus mean. The path \(P=\varepsilon P_1+\varepsilon^2 K+O(\varepsilon^3)\) changes the quartic per coordinate volume by the quadratic term evaluated on \(K\) and the derivative of \(H_{\eta,3}\) at \((S_1,P_1)\) in the \(K\) direction. The linear Hamiltonian is independent of \(P\). At second order a vector momentum is orthogonal to the scalar momentum in the kinetic term, and its divergence is transverse and hence orthogonal to the scalar \(C_1\). Thus the higher vector momentum corrections do not enter this quartic difference. [Quartic trace graph](https://github.com/the-omega-institute/trureturing-experiments/pull/2241)

For a check of the coefficient put \(u=\cos x\), \(p=\cos y\), \(\sigma_x=\sin x\), and \(\sigma_y=\sin y\). The linear data are \(T_1=-u/2\) and \(C_1=(-\sigma_x/3,2\sigma_y/3,0)\). The \(K\) variations are
\[
 \delta C_1=-\mathcal J_{2,V},\qquad
 \delta T_2=-2\operatorname{tr}(P_1K)-\frac{C_1\cdot\delta C_1}{8}
          =-\frac{u p^2}{8}-\frac{\sigma_x^2p}{96}
                       -\frac{u\sigma_y^2}{48},\qquad
 \delta\mathcal J_2=\tfrac38 u p\sigma_x\,e_x .
\]
Here \(K\) also commutes with \(S_1\). The quadratic contribution per volume is
\[
 \left\langle 2\operatorname{tr}(K^2)+\tfrac18|\delta C_1|^2\right\rangle
 =\frac5{256}.
\]
For the cubic derivative, the five averaged contributions from the trace product, variation of the first momentum factor, connection term, differentiated trace term, and inverse metric are respectively
\[
 -\frac7{576},\quad -\frac1{128},\quad 0,\quad
 \frac1{576},\quad \frac1{96}.
\]
These follow from the respective mean terms
\[
 \Big\langle
 -\tfrac23T_1\delta T_2,\ 
 \tfrac14\delta C_1\cdot C_2,\ 
 \tfrac14C_1\cdot\delta\mathcal J_2,\ 
 \tfrac16(\operatorname{div}C_1)\delta T_2,\ 
 -\tfrac14(\delta C_1)^\mathsf{T}S_1 C_1
 \Big\rangle.
\]
In the second term the trace gradient pairs to zero by periodicity. Their sum is \(-1/128\), so the total change of quartic per coordinate volume is \(+3/256\) on this fixed initial section. The example gives the correction required before using a scalar and tensor Hamiltonian restricted to exact fluid circulation. The pullback of \(\int P:\delta S\) to this fixed section has only the prescribed scalar and tensor contributions because the flat Fourier vector momenta pair to zero with those shape variations. Dynamics of the full marked fields can also vary the metric vector configuration. The identification of this section with a local dynamical slice for the relabeling quotient is a separate claim from the initial solve. [Cubic density](https://github.com/the-omega-institute/trureturing-experiments/pull/2199) · [Quartic density](https://github.com/the-omega-institute/trureturing-experiments/pull/2241)

## Exact replay

    python3 -B ch39-marked-radiation-irrotational.py

The standard-library replay computes the four signed Fourier sources using the canonical and Christoffel expressions. It checks the exact transverse momentum correction and reconstructs a periodic potential for the corrected row. Adding a constant one-form keeps the curl zero and changes its periods. The script independently differentiates the cubic with the second-order trace recomputed at rational arguments. It also solves the fourth-order trace directly along the path with the required vector momentum and recovers the Hamiltonian shift of (3/256) per coordinate volume.
