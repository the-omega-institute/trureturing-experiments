# Periodic overlap-Weyl matter in the five-step Wilson background

For the original period-16 background at the 35th positive zeta ordinate, the five massless hypercharge Weyl representations have 14 zero columns and 14 zero rows in total, counted with colour. Their unsaturated Grassmann integral is zero at the reference source. The original transverse cosine has a symmetry-protected sector in which the saturated integral has a canonical positive modulus. At the same momentum a different transverse source lifts the whole kernel at second order. These are finite matrix results with interval replay. [Fixed Wilson current and source][wilson] · [Archived Wilson kernel and sign][endpoint] · [Five-step free cones][simplex]

## The Weyl map

Use exactly the Hermitian Wilson kernel \(H(A)=\Gamma_5 X(A)\) of the published Wilson current, with \(m=139/40\), periodic spin structure, the archived doublet links, identity colour links and zero background hypercharge link angles. The hypercharge variations are four independent \(A_i\) with the same ordered closure for \(A_5\) and the same charge \(q=6Y\). The weak holonomies are retained through the weak links, including their fifth-step commutator. The periodic spin structure determines the Fourier lattice. At zero source the five representations use two sets of blocks, weak singlets of size 4 and weak doublets of size 8. [Fixed representations, two-loop readout and bare action][wilson]

Write \(\Gamma=\Gamma_5\), \(S=\operatorname{sgn}H\), and \(D=I+\Gamma S\). The involution \(\widehat\Gamma=\Gamma(I-D)=-S\) gives the left Weyl domain \(Q\mathcal H\) for \(Q=(I+S)/2\); the target is \(P\mathcal H\) with \(P=(I+\Gamma)/2\). The Weyl map in orthonormal frames is \(M=D|_{Q\mathcal H}=2P|_{Q\mathcal H}\), with Gram matrix
\[
 G=MM^\dagger=2(I_P+PSP|_{P\mathcal H}).
\]
The other chirality uses the complementary two subspaces. For equal half-dimensions, write the unitary change of orthonormal frames in a two-by-two array of blocks \(U_{ij}\). Its diagonal blocks have identical singular values, since \(U_{11}U_{11}^\dagger=I-U_{12}U_{12}^\dagger\) and \(U_{22}^\dagger U_{22}=I-U_{12}^\dagger U_{12}\) have the same square size. Thus the two chiralities have equal moduli and equal nonzero singular-value products in this sector. In the invertible case this gives \(\log|\det M|=\tfrac12\log|\det D|\). The identity also holds for logs of nonzero singular-value products on a fixed-rank stratum. It uses the overlap Dirac operator in the **same representation and spin structure**. The Wilson matrix \(X\) has a gap at the subtraction point where \(D\) has a kernel.

## Zero modes, spin structure, and flat holonomy

Each of the \(16^4\) doublet and \(16^4\) singlet blocks has half positive and half negative Wilson spectrum. The replay gives strict Wilson gap bounds \(0.075\) and \(0.065\), respectively, and a lower bound \(1/400\) for every positive Weyl Gram eigenvalue at the reference source. In every doublet block the Gram matrix is invertible. The only exceptional singlet block is \(p=0\), where \(H=-m\Gamma\), \(D=0\), and \(M\) is a two-by-two zero matrix. The seven singlet colour copies give the stated counts. All these index-zero Weyl maps are square. Consequently \(Z(0)=0\) for any choice of phases of the orthonormal Weyl frames. The normalized zero-source generating function \(Z(A)/Z(0)\) and its connected logarithmic Hessian are undefined.

For a singlet, consider flat unit-charge hypercharge holonomy \(\phi_i\in\mathbb R/\mathbb Z\) in turns around each coordinate period, and spin shift \(\sigma_i\in\{0,1/2\}\). The shifted angles are \(p_i=2\pi(n_i+\sigma_i+q\phi_i)/16\) in the constant-link gauge and \(p_5=-\sum_{i=1}^4p_i\). A massless overlap zero on the domain of \(\operatorname{sgn}H\) requires equal five sines and \(\sum_j(1-\cos p_j)<m\). This follows from the free symbol \(X=\sum_j(1-\cos p_j)-m+i\sum_j\gamma_j\sin p_j\) and the sole linear relation among the five simplex Clifford directions.

For equal sines, choose \(\theta\) so that at most \(t=2\) of the angles are \(\pi-\theta\) and the others are \(\theta\), modulo \(2\pi\). Closure gives \((5-2t)\theta+t\pi=0\) modulo \(2\pi\). For \(t=1\) the Wilson scalar is at least \(7/2\). For \(t=2\) it is \(4\). For \(t=0\) it is below \(m\) only at \(\theta=0,\pm 2\pi/5\). None of the equal-sine values is exactly \(m\), so the free Wilson sign exists for every flat singlet twist. Hence a singlet cone is sampled exactly when
\[
  (\sigma_i+q\phi_i)_{i=1}^4
  \equiv (\eta,\eta,\eta,\eta)\pmod{\mathbb Z^4},
  \qquad \eta\in\{0,\,1/5,\,-1/5\}.
\]
At \(\phi=0\) only the periodic spin structure samples a cone, and that cone is \(p=0\). For the actual periodic spin structure and a sufficiently small nonzero flat holonomy all singlet kernels disappear. The doublet gap persists locally by continuity. Along any nonzero flat tangent the four singular values of each free \(D\) block issuing from \(p=0\) are of order \(|t|\), by the injective linearized Clifford symbol in the four marked coordinates. The full unsaturated Weyl modulus is therefore of order \(|t|^{14}\) on that path. Flat holonomy changes the physical boundary readout while leaving contractible Abelian plaquettes invariant. This test keeps the original spin and holonomy at the reference point and uses the original nonzero Fourier source below. [Free Wilson mass window and exact cones][simplex]

## Source domain at the prescribed momentum

Use \(k=(2\pi/16)(0,0,1,-1)\), in the archived normalization \(A_j(t,x)=t\sqrt 2\,\operatorname{Re}(b_j e^{ik\cdot x})\). Both \(b=(1,0,0,0)\) and \(b=(1,i,0,0)\) are transverse to \(d(k)=(e^{ik\cdot e_i}-1)_{i=1}^4\). Their fifth amplitudes are \(-b_1-b_2\) and the components on directions 3 and 4 vanish. The two retained plaquette rows \(12,15\) vanish on both sources.

For \(b=(1,0,0,0)\), let \(R\) act on periodic spinors by \(x\mapsto 8e_3-x\). On active singlet links, the angle changes sign under this reflection and is constant in the step direction. Hence \(RF_jR=F_j^\dagger\) in the singlet, including the fifth link. On inactive links the same identity follows directly from reflection of the shift. Then \(\Gamma R\) commutes with \(H,S,P,Q,D\). At \(t=0\), \(Q\mathcal H\) has two excess states in the negative eigenspace of \(\Gamma R\) and \(P\mathcal H\) has two excess states in its positive eigenspace. Indeed every nonzero-momentum contribution has zero net dimension difference because \(M\) is invertible on the complement of the zero block and intertwines the involution. On the constant block \(R=I\) and \(Q=I-P\). The eigenspace dimensions of the two projections persist for small \(t\). The symmetry then forces at least two Weyl zero columns and rows, and the gap at zero source ensures at most two. This proves constant rank for this entire local real line and its periodic gauge transforms. The representation charges do not change the argument.

The \(b=(1,i,0,0)\) source has a different result. Expand \(S(t)=S_0+tS_1+t^2 S_2+\cdots\). At charge one the coefficient of \(t^2\) in the Schur complement of the \(p=0\) full overlap block is
\[
 L=\Gamma(S_2)_{00}
   -\sum_{u=\pm k}\Gamma(S_1)_{0u}D_u^{-1}\Gamma(S_1)_{u0},
 \qquad D_u=I+\Gamma(S_0)_{uu}.
\]
The linear term vanishes by momentum conservation. Only \(0,k,-k\) enter \(L\), with the Wilson exponential contact included in \(S_2\). The replay gives \(\operatorname{Re}\det L\in[11.488523,11.488524]\). Thus the full Schur complement is invertible for sufficiently small \(t\ne0\). For any charge in the singlet list its leading coefficient is \(q^2 L\). Each of these seven overlap Dirac determinants vanishes to order eight and the corresponding Weyl modulus to order four. The multiplet modulus is of order \(|t|^{28}\) on this transverse path. Hence the ordinary logarithm has a \(-28\log |t|\) term in the effective action through the very same external Fourier sector. The cosine constant-rank sector does not extend to the whole transverse plane.

## Saturation, contacts and Ward identity

In the cosine sector, choose orthonormal bases of \(\ker M\) and \(\ker M^\dagger\) and insert the product of the Grassmann coordinates for their top wedges. For one colour copy of a singlet, this takes two \(\psi\)'s and two \(\bar\psi\)'s. The Gaussian integral on the remaining pairs gives the determinant on the two orthogonal complements. Changing any of the orthonormal frames has unit modulus. The modulus of the saturated coefficient is therefore canonically \((\operatorname{pdet}G)^{1/2}\), where the product is over the positive eigenvalues. One inserts nothing in the doublet sectors. This defines a normalized connected logarithmic derivative for the **saturated** correlator with unit-norm insertions. The insertions move with the kernels and transform covariantly. The complex coefficient is determinant-line valued unless a phase convention for the frames and measure is supplied.

Write \(J=G^+\), \(N=I-GJ\) and let subscripts denote derivatives. For \(\Gamma_{\rm sat}=-\tfrac12\log[\operatorname{pdet}G(A)/\operatorname{pdet}G(0)]\) in one Weyl copy, the constant-rank mixed derivative is
\[
 -\tfrac12\operatorname{Tr}\!\left[
 JG_{ab}-JG_bJG_a+(J^2G_bN+NG_bJ^2)G_a
 \right].
\]
In particular the kernel-motion term survives even though \(NG_aN=0\). The formula follows by differentiating \(\operatorname{Tr}(JG_a)\) and the orthogonal pseudoinverse. It also computes the derivative of the log product of the separated upper Gram eigenvalue cluster at the reference point. The latter is a smooth gauge-invariant spectral function near zero, and equals the saturated modulus on the constant-rank sector. Off that sector it drops the small eigenvalues and has a different Gaussian interpretation. The contact \(G_{ab}=2P(\partial_{ab}\operatorname{sgn}H)P|_{P\mathcal H}\) includes the derivative through \(H_{ab}\) and the second derivative of the sign with two first-link vertices.

For any periodic \(\lambda\), closure sends \(d\lambda\) on directions \(1,\dots,4\) to the gradient on direction 5. Let \(C=iq\,\operatorname{diag}\lambda\). The finite transformation \(A\mapsto A+s d\lambda\) conjugates \(H,S,G,J,N\) by \(e^{-sC}\), with the last three operators restricted to the target space. In any allowed mixed direction \(b\), one has \(G_{ab}=[G_b,C]\), \(J_a=[J,C]\) for \(a=d\lambda\). The trace of \([J,C]G_b+J[G_b,C]=[JG_b,C]\) vanishes. This gives the parity-even Ward identity with the contact and kernel motion included. The same argument holds on the separated spectral cluster. The replay checks the longitudinal second variation also on the orbit containing the singlet zero at this \(k\).

## Replay bounds and scope

The saturated Hessian below is per site, in the original unit-charge source coordinates and with no added local counterterm. Singlet and doublet responses are weighted by \(96\) and \(12\), respectively, with the two weak components already included in the doublet traces. These factors follow from the original charges and colour multiplicities. Each row gives an independent outward enclosure for the multiplet in the real \(b=(1,0,0,0)\) polarization.

| Contribution to the saturated action | Second variation per site |
| --- | --- |
| Contact from the derivative of the Wilson link exponential | \([-22.653275,-22.653274]\) |
| Contact from the second derivative of the matrix sign | \([-0.256703,-0.256702]\) |
| Two first Gram derivatives | \([21.861918,21.861919]\) |
| Motion of the Gram kernel | \([-0.019125,-0.019124]\) |
| Complete saturated Hessian | \([-1.067184,-1.067183]\) |

The two plaquette fields \(12,15\) vanish along the entire source line, so their smooth local or nonlocal functionals have zero Hessian on this line. The absolute value of the Weyl integrand with saturation has the nonzero response above. The corresponding Wilson Gaussian Hessian in the same normalization is in \([18.235227107,18.235227108]\). The negative sign here concerns a selected saturated correlator and supplies no stability test for an interacting gauge theory. [Wilson Gaussian enclosures][wilson]

The script checks the fixed Wilson-current wrapper and the wrapper's three input digests before reuse. Python-flint 0.9.0 at 128 bits encloses the 35th zeta ordinate, transport and all block checks. NumPy 2.5.4 supplies only approximate eigenbases and values. Each floating-point seed is lifted as exact dyadic data. In that basis the interval calculation bounds \(\|\widetilde H-\Lambda\|_\infty\le\epsilon<g=\min|\Lambda_{ii}|\). The same norm bound shows that \(\Lambda+u(\widetilde H-\Lambda)-isI\) is invertible for all real \(s\) and \(u\in[0,1]\). The counts in the two half-planes stay fixed along this homotopy, and at \(u=1\) they give the inertia of the Hermitian block. The Gram inverse bound uses the sign enclosure in the original basis. \(\|G^{-1}\|_\infty<400\) implies every positive Gram eigenvalue in such a block is \(>1/400\).

For the derivatives use \(\operatorname{sgn}H=\pi^{-1}\int_{\mathbb R}(H-isI)^{-1}\,ds\), with symmetric endpoints. The resolvent difference and derivative coefficients are absolutely integrable. For the block-diagonal reference with eigenvalues \(\Lambda\), \(\|(\Lambda-isI)^{-1}\|_\infty\le(g^2+s^2)^{-1/2}\). The exact shifted resolvent is bounded by the same right side divided by \(\rho=1-\epsilon/g\). Telescoping the two resolvents of the linear coefficient bounds its error by \(2\epsilon\|V\|/(g^2\rho^2)\) for the directional vertex \(V\). The quadratic coefficient has a contact error \(2\epsilon\|W\|/(g^2\rho^2)\) for the second Taylor coefficient \(W\) of \(H\). Each two-vertex path has error at most \(3\epsilon\|V_1\|\|V_2\|/(g^3\rho^3)\) by telescoping the three resolvents. These conservative bounds use \(\pi^{-1}\int(g^2+s^2)^{-r/2}\,ds\le g^{1-r}\) for \(r\ge2\). In the diagonal model \(S_1\) uses first divided differences of sign. For the quadratic coefficient, the like-sign entries follow from \(S^2=I\), while opposite-sign entries follow from \([H,S]=0\). The script transforms the enclosures back and uses the projected Gram formula. Fourier orbits of size 16 are processed separately. The largest matrix operation is \(8\times8\).

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ch39-five-step-overlap-weyl.py
~~~

Use the archive replay directory or fetch the four pinned dependencies there alongside the script. The optional switch --zero-orbit-only checks the lifting determinant, longitudinal direction, and unnormalized cosine Hessian on the orbit of \(p=0\). The full run is required to certify the stated torus-wide bounds. [Replay script](ch39-five-step-overlap-weyl.py) · [Outward intervals](ch39-five-step-overlap-weyl.json)

- **Q1.** The finite saturated real hypercharge response gives a well-defined lattice observable on the indicated sector. Converting it to the chapter's common running gauge couplings would require the non-Abelian vertices, interaction and scalar sectors, and a physical matching and scale prescription.
- **Q2.** The exact periodic overlap spectrum identifies the zero-source obstruction and the needed insertions. The operator and its real modulus still leave the phase and measure to be constructed on an admissible gauge-field domain, including anomaly and integrability checks for non-Abelian transformations. The index-zero finite comparison leaves the three-family question open.
- **Q3 and Q4.** This fixed-background Gaussian variation addresses the hypercharge source. The Yukawa and baryon-number-changing operators and the gravitational dynamics of the proposed common action are open. [Original four questions][four]

[wilson]: https://github.com/the-omega-institute/trureturing-experiments/blob/db57d859295da66e267e0b32afa5c9bf29a801ad/experiments/ch39-omega-research/replay/ch39-five-step-wilson-current.md
[endpoint]: https://github.com/the-omega-institute/trureturing-experiments/blob/32bbb864ce6a2450e5c55b40bca3b2435d338b58/experiments/ch39-omega-research/replay/ch39-weyl-full-clock-endpoint.py
[simplex]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-simplex-overlap.py
[four]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
