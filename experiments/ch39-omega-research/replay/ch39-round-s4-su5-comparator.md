# Round \(S^4\) with net index three and an unstable \(SU(5)\) connection

On the round spin four-sphere with the canonical homogeneous connection, the unique rank-five associated unitary representation with Dirac index \(+3\) has four positive and one negative complex zero mode. In ordinary eight-dimensional Einstein–Yang–Mills, this same connection gives a de Sitter product with positive radial mass squared for an open interval of the bare cosmological constant. The full \(SU(5)\) connection has an off-diagonal multiplet of eight real modes with mass squared \(-3/r^2\) throughout that interval. These statements are a written derivation for an alternative topology. The adjoining Python replay checks the finite representation census and exact algebra.

## Rank-five bundles and chiral kernels

Use \(S_r^4=\mathrm{Spin}(5)/\mathrm{Spin}(4)\). The principal isotropy bundle is the spin lift of the tangent frame bundle. Give it the canonical symmetric-space connection, which is the round Levi–Civita spin connection. Write \(V_{a,b}\) for the product of the complex \(a\)-dimensional irreducible of \(SU(2)_+\) and the \(b\)-dimensional irreducible of \(SU(2)_-\), with \(S^+=V_{2,1}\) and \(S^-=V_{1,2}\) denoting the associated half-spin bundles. Choose orientation and chirality so that \(\Lambda^+\) acts on \(S^+\) and \(\Lambda^-\) acts on \(S^-\). We write \(D_E^+\) for the Dirac operator from \(S^+\otimes E\) to \(S^-\otimes E\), and \(D_E^-=(D_E^+)^*\).

For an anti-Hermitian curvature \(F\), the trace form is \(\langle X,Y\rangle=-\operatorname{Tr}(XY)\) in the specified complex representation. Use \(|F|^2=\sum_{i<j}\langle F_{ij},F_{ij}\rangle\) in an orthonormal frame. The canonical curvature in the \(ij\) plane is \(r^{-2}\rho(M_{ij})\), where \(M_{ij}e_j=e_i,\ M_{ij}e_i=-e_j\), and \(\rho\) here is the derived representation. Each \(M_{ij}\) on a half-spin bundle has square \(-I/4\), so the fundamental norm on either half-spin bundle is \(3/r^4\). The Hodge signs are opposite, and \(\operatorname{Vol}(S_r^4)=8\pi^2r^4/3\). Thus the two fundamental integrals of \(-\operatorname{Tr}(F\wedge F)/(8\pi^2)\) are \(+1\) and \(-1\) respectively. This signed integral is \(\int\operatorname{ch}_2(E)\), equal to \(-\int c_2(E)\) for \(SU(n)\). In particular the sign convention specifies which of the two chiralities contributes the positive index.

In dimension \(d=2j+1\) the trace multiplier relative to the fundamental is \(k_d=2\sum_{m=-j}^{j}m^2=d(d^2-1)/6\). The values for \(d=1,\ldots,5\) are \(0,1,4,10,20\). The two Lie algebra factors are orthogonal in the product trace since each generator has trace zero. The two contributions on \(V_{a,b}\) therefore have multipliers \(b k_a\) and \(a k_b\). The sphere is stably parallelizable, so \(p_1(TS^4)=0\). The twisted spin index formula gives
\[
  \operatorname{ind} D^+_{V_{a,b}}
     =\int_{S^4}\widehat A(TS^4)\operatorname{ch}(V_{a,b})
     = b k_a-a k_b.
\]
Products and sums refer to complex vector bundles with their induced connections. The index formula uses the usual \(\widehat A\) genus and Chern character. [Atiyah and Singer, The Index of Elliptic Operators III](https://doi.org/10.2307/1970717)

For a purely self-dual twisting block, the curvature term in the twisted Lichnerowicz formula vanishes on \(S^-\otimes E\). Thus \((D_E)^2=\nabla^*\nabla+3/r^2\) there and the negative kernel is zero. With an anti-self-dual block the positive kernel vanishes by the same argument. Untwisted singlets have no kernel. For \(V_{2,2}\), the only contribution on \(S^+\otimes V_{2,2}\) is from the plus doublet. The constant endomorphism \(3/r^2+c(F)\) on that tensor product is nonnegative. To see its two eigenvalues, the singlet in \(S^+\otimes S^+\) is parallel and killed by the twisted Dirac operator, so the eigenvalue on it is zero. The curvature endomorphism \(c(F)\) has zero trace on \(S^+\otimes S^+\), since each curvature generator on the twisting factor is traceless. It follows that the triplet eigenvalue of \(3/r^2+c(F)\) is \(4/r^2\). The spectator \(S^-\) factor leaves these eigenvalues unchanged. The only candidate kernel therefore consists of parallel sections, and \((V_{1,2}\oplus V_{3,2})^{\mathrm{Spin}(4)}=0\). Indeed the round curvature spans the isotropy algebra, which forces a parallel value to be invariant. The same reasoning for \(S^-\) gives the vanishing of the other kernel of \(V_{2,2}\).

All unitary representations decompose into these irreducibles. Their determinants are trivial because \(\mathrm{Spin}(4)\) is connected and semisimple. Unitary equivalence is also \(SU(5)\) conjugacy since a scalar unitary can correct the conjugating determinant. The only nontrivial irreducible with both factors acting at rank at most five is \(V_{2,2}\). The table gives the census up to conjugacy with a fixed orientation.

| Block dimensions | Representation count | Possible index |
| --- | ---: | --- |
| \(5\) | 2 | \(\pm20\) |
| \(4+1\) | 3 | \(\pm10,0\) |
| \(3+2\) | 4 | \(\pm5,\pm3\) |
| \(3+1+1\) | 2 | \(\pm4\) |
| \(2+2+1\) | 3 | \(\pm2,0\) |
| \(2+1+1+1\) | 2 | \(\pm1\) |
| \(1+1+1+1+1\) | 1 | \(0\) |

Only \(E=\operatorname{Sym}^2 S^+\oplus S^-\) has index \(+3\). Its zero modes are \((\dim_\mathbb C\ker D_E^+,\dim_\mathbb C\ker D_E^-)=(4,1)\). Exchanging the two factors gives the unique index \(-3\) case and mode counts \((1,4)\). Geometry and rank admit 16 other associated types, and the microscopic selection of this particular type is an additional requirement. Compactification of a corresponding eight-dimensional Weyl field gives the two external chiralities, with the assignment of external left and right depending on the chosen eight-dimensional chirality. The connected flavor centralizer in \(SU(5)\) acts on the two blocks through \(\operatorname{diag}(e^{2i\theta}I_3,e^{-3i\theta}I_2)\). There is one opposite-chirality mode relative to the net count. A bare Dirac mass pairing it with a mode from the other block would violate this residual \(U(1)\).

## Coupled product solution and radial mass

Take the eight-dimensional action
\[
S=\int\sqrt{-G}\left(\frac{R-2\Lambda_8}{2\kappa_8}
                  -\frac{\langle F_{MN},F^{MN}\rangle}{2g_8^2}\right),
\qquad \kappa_8=8\pi G_8>0,\quad g_8^2>0 .
\]
The gauge group here is the full \(SU(5)\), and the bosonic background has no external gauge curvature or fermion density. In \(E\) the two actions per unit internal volume are \(12/(g_8^2r^4)\) and \(3/(g_8^2r^4)\). Their sum is the external energy density \(\rho=15/(g_8^2r^4)\). Their signed topological contributions are \(4\) and \(-1\). The sign of a Hodge-dual block changes the latter and leaves its energy positive. The two curvatures are orthogonal in the trace, and for a real self-dual or anti-self-dual two-form \(f\) one has \(f_{ip} f_j{}^p=\tfrac12|f|^2g_{ij}\). Hence \(T_{ij}=T_{\mu i}=0,\ T_{\mu\nu}=-\rho G_{\mu\nu}\) pointwise. Each block satisfies the Yang–Mills equation by its Hodge sign and the Bianchi identity. The block connection then solves the full Yang–Mills equation because its covariant derivative preserves the blocks.

Use \(x=r^2\), \(K\) for the external sectional curvature, and \(\alpha=15\kappa_8/g_8^2\). The two trace-reversed Einstein equations are
\[
  9K=\Lambda_8-\alpha/x^2,\qquad 9/x=\Lambda_8+2\alpha/x^2.
\]
Consequently \(\Lambda_8 x^2-9x+2\alpha=0\) and \(K=1/x-\alpha/(3x^2)\). For \(\Lambda_8\ne0\) the candidate roots are \(x_\pm=(9\pm\sqrt{81-8\Lambda_8\alpha})/(2\Lambda_8)\), retaining real positive roots. At \(\Lambda_8=0\), \(x=2\alpha/9\) gives \(K<0\).

For the breathing mode use \(ds^2=e^{-4\sigma}ds_{4,E}^2+r^2 e^{2\sigma}d\Omega_4^2\), with \(\sigma=0\) at the background and the same canonical connection. After reduction, the Einstein-frame action density divided by \(M_4^2\sqrt{-g_E}\) is \(R_E/2-6(\partial\sigma)^2-U\) with \(M_4^2=\operatorname{Vol}(S_r^4)/\kappa_8\) and
\[
  U=e^{-4\sigma}\left(\Lambda_8-6e^{-2\sigma}/x
                                 +\alpha e^{-4\sigma}/x^2\right).
\]
It obeys \(U'(0)=0,\ U(0)=3K\) on the product. The physical curvature of the radial potential is
\[
  m_{\rm rad}^2=\frac{U''(0)}{12}
               =\frac{2(4\alpha-9x)}{3x^2}.
\]
The simultaneous strict conditions \(K>0\) and \(m_{\rm rad}^2>0\) hold precisely for \(\alpha/3<x<4\alpha/9\). This is the smaller-root branch with \(9<\Lambda_8\alpha<81/8\). The lower endpoint is Minkowski. At the upper endpoint the two radii coalesce and the radial mass vanishes. The rational example \(\Lambda_8\alpha=10,\ x=2\alpha/5\) has \(K\alpha=5/12,\ m_{\rm rad}^2\alpha=5/3\). This is a freely chosen interior example. The stable radial inequality and the external sign hold on an open band of supplied couplings.

## Off-diagonal negative mass

At the same background, let \(W=\operatorname{Hom}(S^-,\operatorname{Sym}^2 S^+)=V_{3,2}\). A \(W\)-valued one-form \(a\) specifies the off-diagonal anti-Hermitian gauge fluctuation with blocks \(a,-a^\dagger\). In background gauge the Hessian on internal one-forms is
\[
 (La)_i=(\nabla^*\nabla a)_i+\frac{3}{r^2}a_i-2(Ba)_i,
 \qquad (Ba)_i=\sum_j [F_{ij},a_j].
\]
For the \(W\) block the bracket is the induced curvature action. The sign and factor follow by varying \((d_A^*F)_i=-\nabla^jF_{ji}\), so \(L=d_A^*d_A+d_A d_A^*-B\). In commuting the two covariant derivatives of the Hodge Laplacian, the cotangent curvature gives \(3/r^2\) and the twisting curvature gives \(-B\).

Give \(\mathfrak{spin}(5)\) the metric with its ten rotation generators \(M_{ij}\) orthonormal. Write \(C=-\sum M_{ij}^2\) in the representation under consideration. For the fiber \(T^*_{\mathbb C}S^4\otimes W\), \(r^2B=\sum_{i<j}\mu(M_{ij})\rho_W(M_{ij})\), since on the tangent or cotangent factor \((M_{ij}a)_i=a_j,\ (M_{ij}a)_j=-a_i\). Expanding the tensor Casimir gives
\[
  C_H(T^*_{\mathbb C}\otimes W)=3+C_H(W)-2r^2B .
\]
Here \(H=\mathrm{Spin}(4)\) and \(C_H(V_{a,b})=2[j_a(j_a+1)+j_b(j_b+1)]\), where \(j_d=(d-1)/2\). The factor 2 follows because a unit generator in each Hodge triplet is a sum or difference of two plane rotations divided by \(\sqrt{2}\). In the doublet its square is \(-I/2\). For the canonical connection \(r^2\nabla^*\nabla=C_{\mathrm{Spin}(5)}-C_H(T^*_{\mathbb C}\otimes W)\). Indeed, represent a section as an equivariant function on \(\mathrm{Spin}(5)\), differentiate along the four horizontal rotation generators, and subtract the square sum of the six vertical generators from the full group Casimir. The latter six derivatives act by the isotropy representation. This proves
\[
  r^2 L=C_{\mathrm{Spin}(5)}-C_H(W).
\]

The one-form fiber decomposes as
\[
  V_{2,2}\otimes V_{3,2}=V_{2,1}\oplus V_{2,3}\oplus V_{4,1}\oplus V_{4,3}.
\]
The complex spin representation of \(\mathrm{Spin}(5)\) restricts to \(V_{2,1}\oplus V_{1,2}\), giving one copy in the off-diagonal one-forms and zero in the \(W\)-valued scalars. Equivalently an isotropy projection \(P\) onto \(V_{2,1}\) in the one-form fiber defines the sections \(g\mapsto P(g^{-1}v)\) for \(v\) in the \(\mathrm{Spin}(5)\) spinor. By equivariance \(d_A^*a=0\) on these sections, and their projection onto pure gauge directions is zero. The spinor Casimir is \(10/4=5/2\), since each plane rotation squares to \(-I/4\). The \(W\) Casimir is \(2(2+3/4)=11/2\). Thus \(La=-3a/r^2\). The local contraction independently gives \(r^2 B=2+3/2\) in the \(V_{2,1}\) fiber component and \(r^2\nabla^*\nabla=5/2-3/2=1\), which yields the same eigenvalue.

These four complex modes give eight real modes in the full connection. \(a^\dagger\) is fixed by the anti-Hermitian condition. The mixed metric and gauge variations vanish at linear order because the background curvature is block diagonal and \(\delta F\) for this perturbation is off-diagonal, so their trace pairing vanishes pointwise. The corresponding gauge constraint along the exterior directions is satisfied by \(d_A^*a=0\). The four-dimensional kinetic norm comes from the positive trace form and the scalar wave operator has \(m_{\rm off}^2=-3/r^2\). Its negative mass squared gives a growing solution in de Sitter, even as \(m_{\rm rad}^2>0\). Across the band \(0<Kx<1/4\), hence \(m_{\rm off}^2/K<-12\). Restricting the gauge algebra to the block-preserving subalgebra removes these fluctuations by changing the model.

## Earlier results and scope

Randjbar-Daemi, Salam and Strathdee gave the one-instanton \(S^4\) chiral index formula in eight-dimensional compactification in 1983. Their 1984 physical spectrum study analyzes the Poincaré-invariant \(SU(2)\) one-instanton compactification. Frampton, Moxhay and Yamamoto also report stability for single-instanton Poincaré-invariant \(SU(N)\) or \(SO(N)\) embeddings. The case-specific result here combines the exhaustive rank-five census with the opposite-duality blocks, their radial de Sitter interval, and their explicit off-diagonal instability in the same \(SU(5)\) action. [1983 chirality paper](https://doi.org/10.1016/0370-2693(83)90221-6) · [1984 stability paper](https://doi.org/10.1016/0550-3213(84)90404-8) · [1984 higher-rank stability paper](https://doi.org/10.1016/0370-2693(84)91277-2)

Ho, Kim, Koh and Yang use the spin connection to obtain (anti-)self-dual fields on four-dimensional Einstein spaces, including \(S^4\), and show the associated cancellation of internal stress. Their paper treats homogeneous internal densities, dynamical compactification and the need for a bare positive cosmological term in the static de Sitter argument of `3.1. [JHEP 11 (2023) 050, ``2, 3.1 and Appendix B](https://doi.org/10.1007/JHEP11(2023)050)

For the original Q2 this gives a continuum index and both kernel dimensions on the sphere. Generation selection from the original discrete chiral operator and an actual three-family spectrum remain open. For Q4 the internal term \(3/x\) in the Ricci tensor is what allows the radial de Sitter band. With zero internal Ricci curvature, the same two Einstein blocks for positive internal gauge energy instead give \(K=-\kappa_8\rho/3\), as in the static torus obstruction. This calculation starts with the Einstein–Hilbert term and gives \(G_4=G_8/\operatorname{Vol}(S_r^4)\) at the chosen radius. It leaves spin-2 emergence and normalization from the original discrete action, and the observed dimensionless cosmological scale, open. The bare \(\Lambda_8,\kappa_8,g_8^2\) enter independently of the original microscopic data. Q1 threshold and Higgs calibration and Q3 flavor and baryon-selection observables receive no derivation from this comparator. [Original four questions, fixed manuscript commit](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [Published torus Einstein–Yang–Mills obstruction, fixed research commit](https://github.com/the-omega-institute/trureturing-experiments/blob/70d28379823d3711fb4e04d3f50fc6e2e7d45d4a/experiments/ch39-omega-research/replay/ch39-self-dual-torus-warp-einstein-obstruction.md)

Since \(\pi_1(S^4)=0\), every flat unitary twist is trivial by parallel transport. The marked four-torus and its holonomy sectors, phases from actual Riemann zeros, the nineteen-point Behrend shell and its labels, and the original filtered action have no construction in this sphere calculation. A bridge retaining those inputs would need a microscopic map of the labeled comparison operators, modes and action to a positive-curvature completion with a stable connection, or an actual-torus extension with stress or gravitational terms outside the static obstruction. In either case the equations must fix the matter embedding, couplings and their scale using that same microscopic action. [Published weighted torus obstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/70d28379823d3711fb4e04d3f50fc6e2e7d45d4a/experiments/ch39-omega-research/replay/ch39-weighted-hodge-torus-nec.md) · [Published Behrend-shell and actual-zero harmonic certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/70d28379823d3711fb4e04d3f50fc6e2e7d45d4a/experiments/ch39-omega-research/replay/ch39-higgs-sixth-harmonic.py)

## Replay

Run `python3 -B ch39-round-s4-su5-comparator.py` from the replay directory to regenerate the adjoining JSON. The program uses the Python standard library. It enumerates representation multisets, evaluates trace weights, applies an explicit two-term highest-weight vector to the off-diagonal curvature operator, and differentiates the reduced potential at the two band limits and one interior point with exact rational arithmetic. The continuum kernel, Hessian identification, and band proof are the arguments above.
