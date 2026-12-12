# Source regularity and curvature in the radiation tensor equation

Work in the linear tensor sector of the spatially flat radiation metric with scale factor \(a(t)=At\) in conformal time. Allow a prescribed transverse trace-free anisotropic stress \(\Pi\) and zero incoming tensor data. Record the complex first-order vacuum pair and capped one-particle scattering amplitudes of the same scalar probe as in the crossed-curvature experiment. There are smooth metric directions and conserved stresses in a single compact spacetime region for which both scattering norms tend to zero and the source tends to zero in \(L^2_tH^s_x\) for every \(s<1\). The laboratory-frame Weyl \(L^2\) norm has a positive lower bound. At \(s=1\), an energy estimate already bounds the curvature by the source norm. [Crossed curvature measurement](https://github.com/the-omega-institute/trureturing-experiments/blob/67b4694197a610078c144732c80c49f224904ade/experiments/quantum-geometry/radiation-crossed-curvature/README.md) · [Tensor equation and stress convention, equations (2)–(5)](https://arxiv.org/pdf/astro-ph/0306304#page=2)

## Compact transverse trace-free wave packets

Put \(D_{ij}=\delta_{ij}\Delta-\partial_i\partial_j\) and \(J=\operatorname{diag}(1,-1,0)\). Fix a nonzero real smooth envelope \(\psi\) supported in a compact subset of the time band and a bounded spatial region. For \(F_{ab}=N^{-6}J_{ab}\psi\cos N(t-x_3)\) define

\[
 h_{ij}=D_{ia}D_{jb}F_{ab}-\tfrac12D_{ij}D_{ab}F_{ab},\qquad h_{0\mu}=0 .
\]

The constant-coefficient identities \(\partial_i D_{ij}=0\), \(\operatorname{tr}D=2\Delta\), and \(D^2=\Delta D\) give zero spatial divergence and trace. The differential operators preserve the fixed support. The spatial carrier sees \(D=-N^2P\) at leading order, with \(P\) the orthogonal projection onto the plane perpendicular to \(e_3\). Since \(PJP=J\) and \(\operatorname{tr}(PJ)=0\),

\[
 h_{ij}=N^{-2}J_{ij}\psi\cos N(t-x_3)+r_{N,ij} .
\]

Here \(r_N\) is a finite sum of the same carriers with fixed smooth compact envelopes and factors \(O(N^{-3})\). In particular its spacetime \(H^2\) norm is \(O(N^{-1})\). The leading packet gives \(C'_{0101}=\tfrac12\psi\cos N(t-x_3)+O_{L^2}(N^{-1})\) for the linearized Weyl tensor of \(\eta+\lambda h\). The remainder has curvature of order \(N^{-1}\), so the component norm tends to \(\|\psi\|_2/(2\sqrt2)\).

The leading packet has joint scattering norm \(O(N^{-1})\) by the near-null estimate. For the remainder use the laboratory-frame formula for the numerator of the amplitudes. With \(K=(\tau,q)\) and \(E=v^0\), the Euclidean squared length of \(v\) is \(2E^2-K^2\). The pair and capped scattering fibers have bounded mass and obey \(|v|_{\rm E}^2\le C_\Lambda(\tau^2+|q|^2)\). The metric contribution is therefore bounded by the spacetime \(H^2\) norm of \(r_N\). The scalar term has the same bound because its coefficients are bounded on the compact time band. For the completed exactly transverse trace-free tensor it is zero directly. This proves that the joint amplitude norm of \(h\) is \(O(N^{-1})\).

## Sourced Einstein equation

Define the mixed spatial stress by

\[
 16\pi G\,a^2\Pi_{ij}=\partial_t^2h_{ij}+2t^{-1}\partial_t h_{ij}-\Delta h_{ij} .
\]

It is real, smooth, spatially divergence-free and trace-free. Its support lies in the same compact region. The only nonzero components of the variation of the stress in mixed indexing are spatial. The background covariant divergence then vanishes by zero spatial divergence and trace. In the linearized conservation equation the terms from varying the connection against the background perfect fluid also vanish. The connection variation obeys \(\delta\Gamma^\mu_{\mu\nu}=\tfrac12\partial_\nu \operatorname{tr}_{g_0}\delta g=0\) and \(\delta\Gamma^0_{0\nu}=0\), and the background mixed stress is diagonal with equal spatial entries. The metric and stress solve the tensor equation with zero incoming data, including the late return to the common background.

The principal wave symbol vanishes on the carrier. The friction term differentiates only once, while the second derivatives of \(r_N\) remain of order \(N^{-1}\). Thus the stress is a finite sum of compact smooth envelopes times the two carriers with factors \(O(N^{-1})\). For \(s\ge0\) its \(L^2_tH^s_x\) norm is \(O(N^{s-1})\). For \(s<0\) the \(L^2\) bound also bounds the weaker norm. Therefore adding source measurements in any spatial Sobolev order below one to the joint quantum amplitude norm still gives no uniform unweighted laboratory Weyl estimate.

## One spatial derivative of source suffices

Let \(u=ah\). Because \(a''=0\), the sourced equation becomes \((\partial_t^2-\Delta)u=16\pi G a^3\Pi\). On the fixed time band, the wave energy of \(u\) and of each first spatial derivative bounds \(u_t\) and \(\nabla u\) in \(L^\infty_tH^1_x\) by a constant times \(\|\Pi\|_{L^2_tH^1_x}\). The initial data are zero, so integrating \(u_t\) in time controls \(u\) at low spatial frequency. The wave equation controls \(u_{tt}\) in \(L^2\). Multiplying by \(a^{-1}\) and using the bounded derivatives of \(a^{-1}\) on this band gives a bound on every second derivative of \(h\) in \(L^2\). Each Weyl component is a linear combination of these derivatives. The resulting estimate \(\|C'_{\rm lab}\|_{L^2}\le C\|\Pi\|_{L^2_tH^1_x}\) proves the stated source threshold. The construction prescribes the stress in the classical linear tensor equation. A constitutive or semiclassical equation for the stress would impose additional constraints on this prescribed source family.

## Replay

The companion checks the transverse trace-free projector for several rational frequencies, its exact carrier polarization and the scaling orders in the null modulation.

    python3 ch39-radiation-tt-source.py
