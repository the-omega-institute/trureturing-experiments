# Fixed and transported transverse vacua on expanding radiation slices

The instantaneous homogeneous vacuum of the coupled transverse æther and mediator depends on the slice. Identifying the canonical fields and momenta at two times by the identity need not give equivalent Fock representations. Identifying them by their linear evolution gives an implementable map between the instantaneous representations on every compact expanding time interval. The two comparisons have different high-frequency orders. [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2084) · [Curved axial dynamics](https://github.com/the-omega-institute/trureturing-experiments/pull/1782) · [Fixed-slice coupled block](https://github.com/the-omega-institute/trureturing-experiments/pull/2078)

## The conformal Hamiltonian in fixed covector coordinates

Use the flat marked radiation background on the coordinate \(2\pi\)-torus, with proper-time scale factor \(\ell(\tau)>0\), expansion \(h=\dot\ell/\ell\), and \(c_{13}=0\). Denote conformal time by \(\eta\), with \(d\tau=\ell\,d\eta\). Retain the transverse covectors \(A=M_P\sqrt{c_{14}}\,a\) and \(Y=X\), using constant species normalizations, and use their original action momenta. The spatial coordinate speeds in conformal time are the positive constants \(\widetilde c_A=\sqrt{c_1/c_{14}}\) and \(\widetilde c_Y=c_X\). The metric fields and material perturbations are set at their background values in this block. At quadratic order they do not source these transverse covectors. The exterior and acceleration variations in this block have no linear metric-shift derivative at fixed spatial covectors. The divergence has at first order only the scalar metric expansion and the divergence of the tilt. The mediator and its momentum vanish in the background. Thus the transverse block gives its own homogeneous-mode flow. [Regular ADM chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Transverse acceleration action](https://github.com/the-omega-institute/trureturing-experiments/pull/1677)

Let \(q=(A,Y)^{\mathsf T}\), and put \(d=3c_2/c_{14}\). With the first derivatives in the original action, the affine term in the conformal-time momentum is \(C(\eta)q\), where
\[
 C(\eta)=\begin{pmatrix}-d\ell h&\beta\ell\\0&0\end{pmatrix},\qquad
 U(\eta)=\operatorname{diag}\bigl(d\ell^2h^2,M^2\ell^2\bigr).
\]
In detail, \(\theta=\nabla_\mu u^\mu=3h+\ell^{-2}(a\cdot\dot a+h|a|^2/2)+O(a^4)\) for the fixed-metric transverse perturbation. The expansion term \(-M_P^2c_2\ell^3\theta^2/2\) gives \(-d\ell h A\cdot A'\) and \(-d\ell^2h^2|A|^2/2\) in conformal time. The acceleration interaction gives \(+\beta\ell\,Y\cdot A'\), and the kinetic normalization is the conformal square \(|q'|^2/2\). A prime denotes \(d/d\eta\). The conformal Hamiltonian at \(r=|k|\), for either polarization, is therefore
\[
 H_r(\eta)=\tfrac12\left[
   |P-Cq|^2+q^{\mathsf T}
       \bigl(r^2\operatorname{diag}(\widetilde c_A^2,\widetilde c_Y^2)+U\bigr)q
   \right].
\]
For the homogeneous test the fixed-slice marked quadratic row on this block differs by a positive scalar. Its instantaneous Gaussian has the same covariance. The time evolution below uses the conformal action Hamiltonian \(H_r\) and fixed covector momenta \(P\). A time-dependent momentum translation would change the fixed-coordinate identification.

## The fixed-coordinate comparison

Choose fixed reference frequencies \(w_i(r)=\sqrt{\widetilde c_i^2r^2+\mu_i^2}\) with \(\mu_i>0\) and \(i=A,Y\). In its doubled creation and annihilation coordinates the number block is \(r\operatorname{diag}(\widetilde c_i)+O(1)\). The pair block has leading entries
\[
 B^{(0)}_{im}=-\frac{i(\widetilde c_i C_{im}+\widetilde c_m C_{mi})}
                       {2\sqrt{\widetilde c_i\widetilde c_m}} .
\]
This is the ordered pair from \(-P^{\mathsf T}Cq\), after adding the two placements of the momentum factor. Terms from \(U\), \(C^{\mathsf T}C\), and the reference masses enter the pair at order \(r^{-1}\).

The negative spectral graph in the reference modes has a symmetric parameter \(Z(\eta,r)\). The divided doubled evolution matrix at \(1/r=0\) has two separated spectral signs. A fixed contour around its negative cluster gives a smooth spectral projection in \(\eta\) and an analytic expansion in \(1/r\), on any compact interval with smooth positive \(\ell\). Projection onto the lower graph coordinates stays invertible for all sufficiently large \(r\). The Riccati equation for that graph gives
\[
 Z(\eta,r)=\frac{\zeta(\eta)}{r}+O(r^{-2}),\qquad
 \zeta_{im}(\eta)=
   \frac{i(\widetilde c_i C_{im}+\widetilde c_m C_{mi})}
        {2(\widetilde c_i+\widetilde c_m)\sqrt{\widetilde c_i\widetilde c_m}} .
\]
All remainders here and their first two time derivatives are uniform on the compact interval. These estimates use the gap between the positive and negative clusters even when the two speeds coincide. The Bogoliubov frame \(S_\eta(r)\) mapping instantaneous modes to the reference modes has linear block \(I+O(r^{-2})\) and upper-right block \(Z+O(r^{-3})\).

For fixed identification the comparison is \(S_{\eta_1}(r)^{-1}S_{\eta_0}(r)\). Its upper-right block is \((\zeta(\eta_0)-\zeta(\eta_1))/r+O(r^{-2})\). The \(|k|^{-2}\) lattice sum on the three-torus diverges linearly, whereas \(|k|^{-4}\) is summable. The squared Hilbert–Schmidt norm divided by radial cutoff tends to \(8\pi\|\zeta(\eta_0)-\zeta(\eta_1)\|_{\rm HS}^2\), with the factor of two from transverse polarizations. By the Shale criterion, fixed identification is implementable exactly when the two displayed \(\zeta\) matrices agree. In the marked model this asks for equality of \(\beta\ell\) and \(d\ell h\) at the two endpoints. In an expanding radiation solution \(\ell\) changes and \(\ell h\) is proportional to \(1/\ell\), so for distinct times this condition requires both \(\beta=0\) and \(d=0\). [Shale criterion](https://arxiv.org/pdf/1608.03289#page=22)

## The flow between instantaneous Fock spaces

In the time-dependent frame \(S_\eta(r)\) the linear equation has generator \(G_r+E_r\), where \(G_r\) is block diagonal and skew-adjoint in the doubled Hilbert norm and \(E_r\) is the off-diagonal part of \(-S_\eta^{-1}S_\eta'\). The diagonal part of that connection is included in \(G_r\), since a symplectic connection has skew-adjoint diagonal blocks. Write \(G_r=\operatorname{diag}(-iD_+,iD_-)\). Both Hermitian blocks have positive spectra bounded below by a constant times \(r\), and \(D_\pm'=O(1)\) since the leading conformal speeds are constant. The off-diagonal \(E_r\) and \(E_r'\) are \(O(r^{-1})\).

Solve \([G_r,K_r]=E_r\) on the off-diagonal blocks. Each is a Sylvester equation with positive spectral sum \(D_+\,\cdot+\cdot\,D_-\), times a scalar of modulus one. Its inverse has norm \(O(r^{-1})\) on these finite-dimensional matrices, uniformly in \(r\). Differentiating that equation gives \(K_r=O(r^{-2})\) and \(K_r'=O(r^{-2})\). Let \(V\) be the propagator of \(G_r+E_r\), and \(V_0\) the block-diagonal propagator of \(G_r\). Both are bounded uniformly on the interval, by unitarity for \(V_0\) and by the bounded-perturbation integral equation for \(V\). Differentiate
\(V_0(\eta_1,s)K_r(s)V(s,\eta_0)\) in \(s\). Its derivative contains \(-V_0 E_r V\) and the terms \(V_0(K'_r+K_rE_r)V\). Integrating in Duhamel's formula bounds \(V-V_0\) by the two \(O(r^{-2})\) endpoint terms and the integral of \(O(r^{-2})\). In particular the antilinear block of \(S_{\eta_1}^{-1}U(\eta_1,\eta_0)S_{\eta_0}\), where \(U\) is the actual original flow, is \(O(r^{-2})\). Its Hilbert–Schmidt square is summable on the three-torus. Finitely many low modes can be omitted throughout or handled by finite-dimensional representations on a positive slice.

Thus the linear transverse symplectic flow admits unitary transport between the endpoint instantaneous Fock representations under these hypotheses. This establishes an ultraviolet compatibility result for the quadratic evolution. A positive joint continuum realization of the full marked nonlinear constraints remains open. The scalar time-dependent mass problem has a related implementability criterion. [Compact-space scalar dynamics](https://arxiv.org/abs/1106.5000)

## Replay

The NumPy replay uses a radiation interval with \(\ell=\eta\) and \(h=\eta^{-2}\). It computes the exact endpoint normal frames, compares the fixed and transported off-diagonal blocks, and checks convergence of the numerical time step. Both distinct and coincident speeds are tested.

    python3 -B ch39-transverse-time-transport.py
