# Five chiral Dirac kernels in the broken weak Higgs model

On the fixed unit-volume \(1:3\) shape, take the prescribed weak determinant connection, the selected three-section theta vortex and the additive classical action specified below. Put
\[
b=3\pi,\qquad \delta=2\lambda_Hv^2-b,\qquad \beta=\lambda_H-g^2/4,\qquad g>0 .
\]
For every weak global minimum with \(\beta\ge0\) and \(0\le\delta\le1/102400000\), the five minimally coupled complex Dirac kernel pairs \((\dim\ker D^+,\dim\ker D^-)\) are
\[
(Q,L,u^c,d^c,e^c):\qquad (18,0),\ (6,0),\ (9,0),\ (9,0),\ (3,0).
\]
The actual opposite-chirality singular values are strictly above \(1\) in the internal units. The interval is uniform in the weak couplings, all weak global minima at this fixed metric, all spin structures and all flat probe twists of the stated type. It includes the coexisting minima at \(\delta=\beta=0\). For \(\beta=0\), the same conclusion holds on the entire ray \(\delta\ge0\). Every weak minimum has \(H\ne0\) for \(\delta>0\). These are written continuum results with a finite rational arithmetic replay. [Fixed weak action](https://github.com/the-omega-institute/trureturing-experiments/blob/9a41f86532639d920249cb02f7defc802e7d4d64/experiments/ch39-omega-research/replay/ch39-central-weak-vortex.md) · [Three-section theta construction](https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-theta-triple-all-couplings.md)

## Fixed data and global minimization

Use the unit-period four-torus oriented by \(1234\), \(e_{ij}=dx_i\wedge dx_j\), \(z=e_{12}+3e_{34}=c_1(B)\), and \(\ell=e_{13}=c_1(A)\). Let \(W=A^3\oplus\mathbf1\) as a smooth bundle with fixed \(\det W=A^3\), and \(V=A^{-1}\otimes\mathbb C^3\) with its specified central curvature. The determinant has the source's standard connection and trivial holonomy in directions \(2,4\). The physical coordinate lengths are \(3^{-1/4},3^{-1/4},3^{1/4},3^{1/4}\). In the oriented orthonormal coframe \(\theta^i\), \(z=\sqrt3(\theta^{12}+\theta^{34})\) and \(\ell=\theta^{13}\). The flavor action fixes this shape when minimized separately over unit-volume Hermitian shapes. At the fixed shape the action is additive, so a weak absolute minimum and the selected theta vortex give a joint minimum in the field variables. [Flavor action and shape minimum](https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md)

The weak bundle and its fixed determinant connection pull back from \(X=T^2_{13}\). The product \(X\times T^2_{24}\) has unit area in both factors. Restricting any smooth weak configuration to \(X\) at each spectator point writes its energy as the average of the two-dimensional energies plus nonnegative curvature and Higgs derivative terms. A two-dimensional minimum attains the four-dimensional minimum by pullback. Conversely, any smooth four-dimensional minimum has zero mixed and spectator curvature, \(D_2H=D_4H=0\), and minimizing \(X\)-slices. The curvature estimates below apply directly to each such minimum.

For existence on \(X\), the weak energy controls curvature in \(L^2\), \(H\) in \(L^4\), and \(DH\) in \(L^2\). Uhlenbeck compactness on a surface with curvature exponent \(2>\dim(X)/2\) gives, after unitary gauges and identification of the bundles, weak \(W^{1,2}\) and strong finite-\(p\) \(L^p\) convergence of the connection forms. The small-disk Coulomb gauge bound applies uniformly since the rescaled \(L^2\) curvature is bounded by the radius times the global norm. The bundle has fixed degree. The gauged trace connection differs from the prescribed trace connection by the logarithmic derivative of the determinant gauge. The connection bound thus gives a \(W^{1,2}\) bound on this derivative. The circle-valued determinant gauges are bounded in \(W^{2,2}\) by the product rule and \(W^{1,2}\hookrightarrow L^4\). Compensate each determinant gauge by its inverse acting on the smooth trivial summand. The corrections are bounded in \(W^{2,2}\) and compact in \(W^{1,p}\) for finite \(p\), so the determinant-preserving representatives retain the required compactness. The \(L^4\) bounds for \(H\) and the gauge potential give a \(W^{1,2}\) bound for \(H\) from the covariant derivative bound. Strong \(L^4\) convergence of the fields identifies the weak limits of their covariant derivatives and curvature. Lower semicontinuity gives a minimizer. In local Coulomb gauges the Euler–Lagrange equations give an elliptic system. From \(W^{1,2}\) the lower-order sources belong to \(L^p\) for \(1<p<2\). Local \(W^{2,p}\) estimates then give Hölder fields and derivatives in an exponent above two. Bootstrapping gives smooth representatives. [Curvature gauges and compactness](https://doi.org/10.1007/BF01947069)

Write \(D=d-ia\) with Hermitian curvature. Set \(n=|H|^2\), \(T=HH^\dagger-(n/2)I\), \(F^W=b\theta^{13}I+K\), \(R=K+g^2T\theta^{13}\), and \(r^2=\sum_{i<j}\operatorname{tr}(R_{ij}^2)\). Let
\[
N=\int n,\qquad C_H=\|(D_1+iD_3)H\|_2^2,\qquad
S_H=\|D_2H\|_2^2+\|D_4H\|_2^2,\qquad P_H=\|D_1H\|_2^2+\|D_3H\|_2^2 .
\]
With \([D_1,D_3]=-iF^W_{13}\) and \(\operatorname{tr}T^2=n^2/2\), integration by parts gives
\[
P_H=C_H+bN-\frac{g^2}{2}\int n^2+\int\operatorname{tr}(R_{13}T).
\]
The reference energy \(E_0=b^2/g^2+\lambda_H(v^2)^2\) comes from the central connection and \(H=0\). The exact completion is
\[
E_W-E_0=\frac{\|r\|_2^2}{2g^2}+C_H+S_H-\delta N+\beta\int n^2 .
\]
The central connection minimizes the \(H=0\) energy and admits a nonzero \(X\)-holomorphic section by Riemann–Roch in degree three. The reference connection has trivial spectator holonomy, so the section pulls back with \(S_H=0\). At amplitude \(s\) its energy shift for the fixed central connection is \(-\delta s^2\|\phi\|_2^2+\lambda_H s^4\|\phi\|_4^4\). Small positive \(s\) beats \(E_0\) if \(\delta>0\).

The scalar Euler–Lagrange equation at a smooth minimum is
\[
\Delta n/2=|DH|^2+2\lambda_H(n-v^2)n,\qquad \Delta=\sum_i\partial_i^2
\]
in the parallel physical frame. The maximum principle gives \(n\le v^2\). The square and \(E_W\le E_0\) give
\[
g^2n/2\le b+\delta,\qquad \|r\|_2^2\le2g^2\delta N\le4\delta(b+\delta)
\]
for \(\beta,\delta\ge0\). The main \(13\)-curvature \(bI-g^2T\) has eigenvalues in \([-\delta,2b+\delta]\).

## Coexistence and the critical quartic

At \(\delta=\beta=0\), the completed square vanishes for the central connection with \(H=0\) and for the split connection with \(F^W_{13}=\operatorname{diag}(2b,0)\) and \(H=\sqrt{2b/g^2}\,(0,1)\) parallel. Both attain \(E_W=2b^2/g^2\). Their curvature eigenvalues differ, so a weak gauge transformation cannot identify them. This equality witness rules out uniform convergence of all weak minima at threshold to the central curvature. The split branch gives the same obstruction when approaching the threshold from \(\delta>0\) at \(\beta=0\).

For \(\beta=0,\delta>0\), define \(t=\delta/(b+\delta)\) and \(a=g^2t(2-t)/4\). Then \(0<t<1\), \(v^2=2(b+\delta)/g^2\), and \(2av^2=\delta+tb\). For the two-form Hilbert–Schmidt norm, the integration identity gives a second exact completion
\[
E_W-E_0+a(v^2)^2
=\frac{\|R-tg^2T\theta^{13}\|_2^2}{2g^2}
 +(1-t)C_H+tP_H+S_H+a\int(n-v^2)^2.
\]
Expanding the curvature square contributes \(-t\int\operatorname{tr}(R_{13}T)+t^2g^2\int n^2/4\). The \(tP_H\) term cancels the linear curvature term. The remaining coefficients of \(\int n^2\) and \(N\) reduce to zero and \(-\delta\), respectively, after adding the last square. The split connection with \(H=\sqrt{v^2}\,(0,1)\) annihilates every term, since \((1-t)g^2v^2/2=b\). Conversely, each minimum has \(n=v^2\) and \(DH=0\). The parallel normalized Higgs trivializes one summand, and the fixed determinant specifies the connection on its orthogonal line. The vacuum is split up to determinant-preserving gauge and satisfies
\[
E_{\min}=2b^2/g^2,\qquad E_{\min}-E_0=-(2b\delta+\delta^2)/g^2 .
\]

For fixed \(\beta>0\), the first square and \(N\le\|n\|_2\) instead give \(\|n\|_2\le\delta/\beta\) and \(\|K\|_2\to0\) as \(\delta\downarrow0\) at fixed \(g,\beta\). The published six-direction asymptotic concerns this strictly positive quartic regime. Its energy shift is quadratic in \(\delta\) at fixed \(\beta\), whereas the exact shift at \(\beta=0\) is linear to first order. The proof of the spectral interval uses the bound on \(R\), avoiding any convergence assertion uniform in \(\beta\). [Fixed positive-quartic asymptotic and six directions](https://github.com/the-omega-institute/trureturing-experiments/blob/4f26411ee64dd6cc647955e9f1d18a0c9eabb567/experiments/ch39-omega-research/replay/ch39-weak-quartic-selection.md)

## Spectral estimate with the minimizing weak connection

Keep the actual weak connection and replace only the flavor vortex by its constant-curvature reference with matching flat part. Call the probe Dirac operator with this reference \(D_0\). Use the full bundles
\[
V\otimes W\otimes B,\quad W^*\otimes B,\quad
V^*\otimes(\det W)^{-1}\otimes B^{-1},\quad V^*\otimes B^{-1},\quad \det W\otimes B^{-1}.
\]
The reference curvature has form
\[
F_0^E=2\pi\big[q\sqrt3(\theta^{12}+\theta^{34})I+M\theta^{13}\big]+R^E .
\]
For \(Q,L\), \(q=1\), and \(M=(bI-g^2T)/(2\pi)-I\) on the weak factor of \(Q\) and \(M=-(bI-g^2T)^{\mathsf T}/(2\pi)\) on \(L\). For \(u^c,d^c,e^c\), \(q=-1\) and \(M=-2,1,3\), respectively. Hence \(\|M\|_{\mathrm{op}}\le3+\delta/(2\pi)\). The error is \(R\) tensored by the color identity, minus its transpose, or zero, respectively. For each plane its operator norm is at most the original weak Hilbert–Schmidt norm, even when the color factor increases the full Hilbert–Schmidt norm.

On \(S^-\) the self-dual term in \(\theta^{12}+\theta^{34}\) vanishes in the Weitzenböck formula. With Clifford convention \(c(\theta^i)^2=-I\), the spin term of \(\theta^{13}\) is the parallel Hermitian involution \(J=-i c(\theta^1)c(\theta^3)\). Decompose \(\psi\) into its \(J\)-eigencomponents \(\psi_s\), \(s=\pm1\). The twisted covariant derivative preserves this decomposition. For each component use the parallel self-dual form
\[
\Omega_{-s}=\frac{2q\sqrt3(\theta^{12}+\theta^{34})-3s(\theta^{13}-\theta^{24})}{\sqrt{21}}.
\]
Its norm is \(\sqrt2\). A constant oriented orthonormal frame makes it the sum of two perpendicular unit area forms. In each plane with frame \(u,v\), expanding the nonnegative square of \((\nabla_u+i\nabla_v)\psi_s\) and integrating gives the kinetic lower bound by curvature contraction. The frame need not have closed trajectories. The main contraction is \(2\pi(12I-3sM)/\sqrt{21}\). Adding the main spin term \(2\pi sM\) gives the pointwise eigenvalue bound
\[
L_\delta=2\pi(\sqrt{21}-3)-\delta(1-3/\sqrt{21}).
\]
Curvature contraction contributes an error of operator norm at most \(\sqrt2\,r\) on each component. The full Clifford curvature error is at most \(\sqrt6\,r\), including its off-diagonal spin terms. This follows from Cauchy–Schwarz over the six coordinate planes. Write \(X=\|D_0^-\psi\|_2^2\), \(Y=\|\psi\|_2^2\), and \(I_\psi=\int r|\psi|^2\). The flat Weitzenböck identity gives
\[
X\ge L_\delta Y-(\sqrt2+\sqrt6)I_\psi,\qquad
\|\nabla\psi\|_2^2\le X+(6\pi+\delta)Y+\sqrt6 I_\psi .
\]

For a scalar \(u\ge0\) on the coordinate unit torus, the fundamental theorem of calculus bounds \(f=u^3\) by \(\int_0^1(f+|\partial_i f|)\,dx_i\) in each coordinate. Multiply the four bounds to the \(1/3\) power and integrate. Hölder applied to the four factors, each independent of its own coordinate, gives
\[
\|f\|_{4/3}\le\prod_i(\|f\|_1+\|\partial_i f\|_1)^{1/4}.
\]
For this product inequality, integrate over the last coordinate using Hölder on the three factors that depend on it, then apply Hölder to separate the fourth factor. The remaining bound is the same product inequality in three coordinates. Iterating reaches two factors on separate coordinates. Arithmetic–geometric mean and Cauchy–Schwarz give \(\|u\|_4\le\|u\|_2+(3/4)\sum_i\|\partial_i u\|_2\). The squared physical lengths sum to \(8/\sqrt3\), and the coordinate measure equals physical volume. Squaring by Cauchy–Schwarz and applying Kato to \(u=|\psi|\) yields
\[
\|\psi\|_4^2\le(1+3\sqrt3/2)(Y+\|\nabla\psi\|_2^2)\le4(Y+\|\nabla\psi\|_2^2).
\]
The scalar inequality extends to \(|\psi|\) by Sobolev approximation.

Set \(k=4\|r\|_2\). Then \(I_\psi\le k(Y+\|\nabla\psi\|_2^2)\). If \(k\le1/400\), absorption gives \(I_\psi\le2k[X+(6\pi+\delta+1)Y]\). For \(0\le\delta\le1/102400000\), the rational comparisons in the replay show \(b+\delta<10\), \(k\le8\sqrt{10\delta}\le1/400\), \(6\pi+\delta+1<21\), \(L_\delta>193/20\), and \(\sqrt2+\sqrt6<4\). Therefore
\[
(1+8k)X\ge [L_\delta-8k(6\pi+\delta+1)]Y.
\]
For \(Y>0\), the excess of the bracket over \(9(1+8k)\) is strictly greater than \(193/20-9-8(21+9)/400=1/20\). Since \(1+8k\le51/50\), \(X>(923/102)Y\). At \(\delta=0\), \(R=0\) for all minima, including any noncentral solutions of the zero squares.

On the full positive critical ray the exact split solution gives the \(13\)-weights \((-1,2)\) for \(Q\) and \((-3,0)\) for \(L\) after dividing by \(2\pi\) and adding the color term. The three singlet weights are unchanged. Use the same curvature contraction with these fixed weight matrices and zero error, which yields \(X\ge2\pi(\sqrt{21}-3)Y>9Y\) throughout that ray. No smallness restriction on \(\delta\) enters this split calculation.

## The actual flavor connection and the norm certificate

Take \(e^2\tau/(2\pi)>6\sqrt3\) on the flavor side. A degree-\(d\) Landau theta basis on a coordinate two-torus has \(d\) orthonormal sections, each a sum of Gaussians centered at the Fourier labels \(n/d\) with fixed \(n\bmod d\). The two factors of \(B^3\) have degrees \(3,9\). Compression of multiplication by the Fourier character of \(k\in\mathbb Z^4\) to these sections gives a unitary Weyl matrix \(W(k)\) times
\[
a_k=\exp[-\pi(3(k_1^2+k_2^2)+k_3^2+k_4^2)/18] .
\]
The Gaussian integral follows by completing the square about the midpoint of the two shifted centers. The Weyl trace vanishes unless \(k\) vanishes in \((\mathbb Z/3)^2\times(\mathbb Z/9)^2\). Take the three sections spanning a single eigenspace of \(W(g)\) for \(g=(1,1,1,2)\) in this residue group. Its first eight powers have zero trace, and its ninth power is scalar. After phase normalization, character orthogonality gives all nine eigenspaces dimension \(27/9=3\). Their projectors are polynomials in \(W(g)\). For the density \(h=\sum_j|s_j^0|^2\), the normalized Fourier coefficients have modulus at most \(a_k\) and vanish outside the residue subgroup generated by \(g\). These properties follow by taking the trace of the compressed character against the projector of rank three. [Theta basis, compressed characters and section selection](https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-theta-triple-all-couplings.md)

For the allowed nonzero modes let \(S=\sum a_k\) and \(W_{\mathrm{cov}}=\sum a_k b_k b_k^{\mathsf T}\), where \(b_k\) is the physical covector with components \((3^{1/4}k_1,3^{1/4}k_2,3^{-1/4}k_3,3^{-1/4}k_4)\). The replay independently bounds \(S<33/50\) and \(\|W_{\mathrm{cov}}\|_{\rm op}<27/10\) by the absolute matrix row sums. It sums 35,112 allowed nonzero modes in the radius-20 coordinate box. Machin's identity and alternating series enclose \(\pi\) and \(e^{-\pi/18}\). Integer powers use outward-rounded products. For \(r_k=|k|^2\ge441\) outside the box, \(a_k\le e^{-r_k/6}\) and
\[
(1+r_k)e^{-r_k/6}\le30e^{-r_k/10}e^{-r_k/30}.
\]
Indeed \((1+r)e^{-r/30}\) decreases for \(r\ge441\) and there is below \(30\) by \(e^x\ge1+x^2/2\). The replay verifies \(e^{12/5}>10\) by a finite positive Taylor sum, so \(e^{-r_k/10}<10^{-18}\). The remaining sum over the lattice is bounded by \(61^4\), using \(j^2\ge|j|\) on \(\mathbb Z\) and \(e^{1/30}-1\ge1/30\). Thus the tail for the scalar sum and each coordinate covariance entry is bounded by \(30\cdot61^4/10^{18}\). The physical scaling factors for the entries are \(\sqrt3,1/\sqrt3,1\) according to their coordinate blocks.

The bound \(S<1\) gives \(h>0\). For each constant physical unit vector \(w\) the sum of the absolute nonconstant Fourier coefficients of \((1\pm\partial_w/12)h/\bar h\) is at most
\[
\sqrt{S^2+S(2\pi/12)^2\|W_{\mathrm{cov}}\|_{\rm op}}<\sqrt{91/100}<1.
\]
This follows by Cauchy–Schwarz on the Fourier weights. Hence \(|d\log h|<12\) at every point, with the bound uniform in directions and strict on the compact torus.

The scalar vortex equation is \(-\Delta u+e^2he^{2u}=C\) with \(C=e^2\tau-12\pi\sqrt3>0\). The constant subsolution and supersolution from \(\max h,\min h\) give a smooth solution by monotone iteration and elliptic regularity. With \(s=e^u s^0\) and the charge-three connection \(a_{B^3}=a_{B^3,0}-d^c u\), the first-order vortex squares vanish, so this is an absolute flavor minimum. Differentiating in a parallel unit direction \(w\) gives \((-\Delta+2f)\partial_wu=-f\partial_w\log h\) for \(f=e^2he^{2u}>0\). The maximum principle yields \(\|du\|_\infty\le\|d\log h\|_\infty/2\). The unit-charge difference is the global real one-form \(-d^c u/3\). The flat Kähler metric gives \(|d^c u|=|du|\), so its supremum norm is strictly below \(2\). Clifford multiplication by a real one-form has operator norm equal to its length. All probe flavor charges have absolute value one. The norm of the actual Dirac perturbation on the full representation is therefore below \(2\) as well, and \(\|D^-\psi\|_2>\|\psi\|_2\) follows from the reference bounds. Translation of the selected triple covers any flat flavor reference, because the positive degrees induce a surjective multiplication map on both dual tori. Choices of spin structure and independent flat probe line twists contribute no curvature and preserve the parallel spin splitting used in the estimate. Other degenerate flavor minima require their own estimates. [Scalar vortex equation and variational argument](https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md)

## Chern forms, index and range of the result

The harmonic forms satisfy \(|z|^2=6,\ |\ell|^2=1,\ \langle z,\ell\rangle=0\). The actual \(B\) curvature is \(F_B=2\pi z-dd^c u/3\). The correction is \(L^2\)-orthogonal to harmonic forms. For each Fourier mode with covector \(\xi\), the norm of \(\xi\wedge J\xi\) is \(|\xi|^2\) for the complex structure \(J\) on covectors. Thus
\[
\|F_B\|_2^2=24\pi^2+\tfrac19\|C-e^2he^{2u}\|_2^2.
\]
Here the curvature contribution uses the solution of the vortex equation, while the uniform perturbation estimate uses the connection one-form. The full normalized curvature norm for a probe of rank \(r_E\) is
\[
\left\|F^E/(2\pi)\right\|_2^2
=r_E(6+m^2)+\frac{r_E}{36\pi^2}\|dd^c u\|_2^2
+\frac{\sigma_E}{4\pi^2}\|K\|_{L^2(\mathrm{HS})}^2,\qquad
\sigma_E=(3,1,0,0,0).
\]
Here the constant central curvature coefficients are \((q,m)=(1,1/2),(1,-3/2),(-1,-2),(-1,1),(-1,3)\) in the stated order. The formula uses trace orthogonality of the weak traceless term and \(L^2\) orthogonality of the flavor exact term. For \(W\) itself \(\|F^W\|_{L^2(\mathrm{HS})}^2=2b^2+\|K\|_{L^2(\mathrm{HS})}^2\). The normalized squared weak norms at the central and split equality witnesses are \(9/2\) and \(9\). At a general minimum in the short interval, \(\|K\|_{L^2(\mathrm{HS})}\le\sqrt2(b+\delta)+2\sqrt{\delta(b+\delta)}\) from \(K=R-g^2T\theta^{13}\). The replay lists the constant central and split reference probe norms separately from the actual vortex correction above.

The same smooth bundles admit the central reference curvatures \(2\pi(qz+m\ell)I\). In cohomology \(\int z^2=6\), \(z\ell=0\), and \(\ell^2=0\). The Chern–Weil forms of the reference give \(c_1(E)=r_E(qz+m\ell)\), \(\int c_2(E)=3r_E(r_E-1)\) and \(\int\operatorname{ch}_2(E)=3r_E\), which are unchanged by either connection deformation. The tangent bundle of the spin torus is flat, hence \(\hat A=1\). The chiral Dirac index is \(3r_E\) by the spin index theorem. The \(D^\pm\) operators on the full associated bundles are formal adjoints with closed \(H^1\) domains on the closed torus. Smooth gauge transformations preserve these domains, and the estimate extends by density. The actual opposite-chirality kernels vanish, giving exactly the stated positive dimensions. The rank multiplicities are those of the full probes on the specified background.

For question 1, the variational result establishes breaking at the prescribed magnetic threshold and gives the exact weak minimum along the critical quartic ray. Deriving the flux, couplings, Higgs pole and scale, and gauge threshold matching from the microscopic action remains open. For question 2, the result gives the continuum probe kernels at fixed flux. Dynamical selection of flux and of the theta family, a four-dimensional chiral lattice realization and quantum measure, and matching to the light physical spectrum remain open. For question 3, a Yukawa operator requires specified zero-order couplings and its own grading and spectral analysis. For example a full Dirac mass \(D+m\Gamma\) with \(\Gamma^2=1\) and \(D\Gamma+\Gamma D=0\) has square \(D^2+m^2\) and lifts ordinary zero modes for \(m\ne0\). Yukawa matrices, mixings and proton amplitudes remain open. For question 4, the imposed volume, the fixed flavor-selected metric in the field minimization, and the absence of a dynamical gravity sector leave the gravitational normalization and cosmological constant open. The proofs use these torus model inputs independently of a selected actual Riemann zero or the nineteen-point Behrend shell. [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

Run `python3 -B ch39-broken-weak-higgs-five-kernels.py` with assertions enabled and compare stdout with the adjacent JSON. The script checks the finite Fourier bounds, the rational spectral inequalities, the characteristic numbers and an exact specialization of the split energy identity. Torus minimization and the chiral spectral estimate follow from the continuum argument above. [Arithmetic replay](ch39-broken-weak-higgs-five-kernels.py) · [Exact output](ch39-broken-weak-higgs-five-kernels.json)
