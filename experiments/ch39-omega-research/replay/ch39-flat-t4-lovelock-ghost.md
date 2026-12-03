# Ghosts on the positive-curvature Lovelock branch of the marked four-torus

The published stationary rank-five flux on the marked flat \(T^4\) admits a positive-curvature product solution in eight-dimensional Einstein–Gauss–Bonnet gravity at a specific relation among the couplings and flux density. Every such solution has negative kinetic energy for the torus-independent traceless metric shear and for the transverse Kaluza–Klein metric vectors. The external graviton retains the positive Einstein kinetic term. Allowing the remaining eight-dimensional Lovelock densities preserves these conclusions.

## Action and pinned flux

Use mostly-plus signature, \(\operatorname{Ric}_4=3K g_4\), and \(R_{\mu\nu\rho\sigma}=K(g_{\mu\rho}g_{\nu\sigma}-g_{\mu\sigma}g_{\nu\rho})\). Greek indices refer to \(M_4\) and \(i,j\) to the spacelike \(T^4\). The internal metric is \(G_{\rm int}=L^2G_0\), \(G_0=I_4-J_4/5\), with period-one coordinates. Work at tree level with the fixed flux, original internal Wilson paths and fixed background RH flat twists. The gravitational action is
\[
S_{\rm g}=\frac1{2\kappa_8}\int\sqrt{-g}\,\bigl(R-2\Lambda_8+\alpha\mathcal L_2+\beta\mathcal L_3+\gamma\mathcal L_4\bigr),\qquad
\mathcal L_m=\frac1{2^m}\delta^{A_1 B_1\cdots A_m B_m}_{C_1 D_1\cdots C_m D_m}
       \prod_{r=1}^m R^{C_r D_r}{}_{A_r B_r}.
\]
Here \(\kappa_8>0\), the delta is the determinant of ordinary Kronecker deltas, and \(\mathcal L_2=R_{ABCD}R^{ABCD}-4R_{AB}R^{AB}+R^2\). The flux action is \(-\operatorname{tr}(BF_{AB}F^{AB})/(2g_8^2)\) with Hermitian \(F=i\,\operatorname{curv}(\nabla)\) and \(g_8^2>0\). The original fixed-path coupling \(B=17I+C^2\) has eigenvalues \((66,26,17,66,66)\) on the fluxes \(F/(2\pi)=(u,v,w,u,-u)\), where \(u=e^{12}\), \(v=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34}\) and \(w=-u-v\). The form norm includes \(1/2!\), so the squared norms in \(G_0\) are \((3,15,18,3,3)\), of weighted sum \(1290\). The original stress balance follows from the individual Maxwell tensors \(T(-u)=T(u)\), \(T(v)=-5T(u)\), \(T(w)=-4T(u)\) and \(3\cdot66-5\cdot26-4\cdot17=0\). Thus
\[
T_{\mu\nu}=-\rho g_{\mu\nu},\quad T_{ij}=T_{\mu i}=0,\qquad
\rho=\frac{(2\pi)^2\cdot1290}{g_8^2 L^4}=\frac{5160\pi^2}{g_8^2 L^4}>0.
\]
The constant split flux is parallel. The first variation of \(B\) in a gauge direction has zero diagonal in the split frame at the original Wilson roots, and the curvature variation pairs with the covariantly closed \(B\star F\). The product volume factor is constant along the internal coordinates, so the original stationarity argument extends to this external metric. The central flat gauge background contributes zero curvature stress. The published first-zero twists, charge \(q_2=3\) and \((3,0)\) internal kernel for each of the seven weights are retained. Rescaling \(L\) multiplies the internal Dirac operator by \(L^{-1}\), preserving the kernel. The original construction picked its integer winding with a light-mass target. [Pinned Einstein obstruction, flux normalization and stress](https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/ch39-weighted-hodge-torus-nec.md) · [Pinned first-zero construction and stationary action](https://github.com/the-omega-institute/trureturing-experiments/blob/4a06a5461c643fb0557e5f4aa141149394644e1c/experiments/ch39-omega-research/replay/ch39-first-zero-traceless-flat-completion.md) · [Fixed Wilson paths and first variation](https://github.com/the-omega-institute/trureturing-experiments/blob/4a06a5461c643fb0557e5f4aa141149394644e1c/experiments/ch39-omega-research/replay/ch39-native-plaquette-finite-wilson-flavor-kinetic.md)

## All positive-curvature backgrounds

The mixed-index order-\(m\) Euler tensor uses the same curvature product as \(\mathcal L_m\), with \(-2^{-(m+1)}\) and one additional free index in each delta list. The Einstein blocks are \(-3K\,I_4\) and \(-6K\,I_4\). All background curvature indices are external. In order two, the four curvature slots exhaust the external indices, so the external Euler tensor is zero. The internal Euler tensor is \(-\tfrac12\mathcal L_2(g_4) I_4=-12K^2I_4\). Orders three and four have zero background Euler tensor. The only nontrivial block equations, with \(q=\kappa_8\rho\), are
\[
\Lambda_8=3K-q,\qquad \Lambda_8=6K+12\alpha K^2,\qquad
3K(1+4\alpha K)=-q.
\]
These are sufficient for the metric on this ansatz, and the pinned matter is already stationary. When \(\alpha\ge 0\) there is no \(K>0\) solution. For \(a=-\alpha>0\) and fixed \(q>0\), the unique positive candidate and required bare term are
\[
K=\frac{1+\sqrt{1+16a q/3}}{8a}>\frac1{4a},\qquad \Lambda_8=3K-q.
\]
If \(L\) can be determined by the equations and \((a,\Lambda_8)\) are fixed, \(6K-12aK^2\) decreases from \(3/(4a)\) to \(-\infty\) on \(K>1/(4a)\). Thus the condition is \(\Lambda_8<3/(4a)\), with one solution
\[
K=\frac{1+\sqrt{1-4a\Lambda_8/3}}{4a},\qquad
q=3K(4aK-1),\qquad L^4=\frac{5160\pi^2\kappa_8}{g_8^2 q}.
\]
For a prescribed \(L\), its density must agree with this \(q\). The pure Einstein limit of the block equations at fixed \(q\) is \(K=-q/3,\ \Lambda_8=-2q\).

## Two-derivative perturbations and constraints

Hold the torus marking fixed and use metric perturbations independent of \(y\). In the principal part all curvature variations come from two external derivatives. Terms from varying metric contractions of background curvature are of order zero in derivatives. The order-two Euler tensor is
\[
H_{AB}=2\left(R R_{AB}-2R_{AC}R^C{}_B-2R^{CD}R_{ACBD}+R_A{}^{CDE}R_{BCDE}\right)-\tfrac12 g_{AB}\mathcal L_2.
\]
For \(h_{ij}=s_{ij}(x)\) trace-free relative to \(G_{\rm int}\), the only principal curvature components are the mixed ones \(\delta R_{i\mu j\nu}=-\tfrac12\nabla_\mu\nabla_\nu s_{ij}\) and their symmetries. In particular \(\delta R_{ij}=-\tfrac12\Box_4 s_{ij}\), and the trace and external Ricci variations vanish. The principal \(\delta\mathcal L_2\) vanishes. The first and third terms in \(H_{ij}/2\) give \(12K\delta R_{ij}\) and \(-6K\delta R_{ij}\), and the others vanish. This gives
\[
(\delta G_{ij}+\alpha \delta H_{ij})_{\rm principal}
=-\tfrac12(1+12\alpha K)\Box_4 s_{ij}.
\]
The other blocks have zero principal response. One can extend a trace-free tangent \(s\) to an exactly volume-preserving path of metrics \(G_{\rm int}\exp(G_{\rm int}^{-1}s)\). The marked cycle Gram matrix varies under this perturbation. A periodic infinitesimal internal diffeomorphism has zero mean symmetric gradient, and external diffeomorphisms give zero \(\delta g_{ij}\) on the product. Consequently a nonzero constant-in-\(y\) shear is a physical deformation, with nine independent trace-free components. Gravity has zero two-derivative mixing between this shear and the lapse, shift, external metric, internal trace or metric vectors. The internal \(T^4\) integral multiplies its kinetic term by the positive volume. In fact the energy density has zero first variation under traceless shear at the balanced point. Holding the original connection fixed for a metric \(G_{\rm int}(x)\) preserves its gauge stationarity since the flux and Wilson matrix remain parallel in the internal directions and \(F^{\mu i}=0\) for the block-diagonal metric. There is then no gauge equation imposing the shear to vanish.

For a metric vector \(A_\mu^i\) use \(h_{\mu i}=G_{{\rm int},ij}A_\mu^j\) and write \(f_{\mu\nu}^i=2\nabla_{[\mu}A_{\nu]}^i\). With \(A_{\mu i}=G_{{\rm int},ij}A_\mu^j\),
\[
\delta R_{\mu i}=-\tfrac12\nabla^\nu f_{\nu\mu i}
\]
at principal order. In \(H_{\mu i}/2\) the first three terms give \(12K\), \(-6K\), and \(-6K\) times \(\delta R_{\mu i}\). The last curvature product gives \(2K\delta R_{\mu i}\). Contracting \(R_\mu{}^{\nu\rho\sigma}\) into \(\delta R_{i\nu\rho\sigma}\) gives the two equal Ricci contractions, with the background internal curvature zero. The vector correction is therefore \(4K\delta R_{\mu i}\), and the scalar and external metric blocks receive zero principal variation from the metric vector.

The displayed operators are action Hessians at the stationary background. Restoring the normalization and keeping the two external derivatives, their terms are
\[
S^{(2)}_{\rm shear}\supset -\frac{V}{8\kappa_8}(1+12\alpha K)
 \int\sqrt{-g_4}\,\nabla_\mu s_{ij}\nabla^\mu s^{ij},
\qquad
S^{(2)}_{\rm vector}\supset -\frac{V}{8\kappa_8}(1+4\alpha K)
 \int\sqrt{-g_4}\,G_{{\rm int},ij} f_{\mu\nu}^i f^{j\,\mu\nu},
\quad V=\frac{L^4}{\sqrt5}.
\]
These signs can also be calibrated directly at \(\alpha=\beta=0\) with the Einstein action \(\int N\sqrt{h}(\mathcal K_{ab}\mathcal K^{ab}-\mathcal K^2+{}^{(7)}R)\) in mostly-plus signature. Its trace-free spatial metric velocities have a positive square. In four dimensions the same normalization gives the standard Maxwell term above for the metric vectors at \(\alpha=0\). Thus the ratios measure the signs of the time-derivative squares.

The Wilson paths lie at fixed external coordinate and the metric enters the gauge action algebraically. No gauge term supplies a metric velocity or a mixed metric–gauge velocity. In the metric-vector sector the internal change of coordinates \(y^i\mapsto y^i+\xi^i(x)\) produces only an external gradient in \(A_\mu^i\) and translates the marked paths at each \(x\). Its action on the flux connection can couple the vector to gauge scalars. If the background twists are held as global data, the conclusion uses the transverse spatial polarizations alone. At nonzero external spatial momentum, \(A_0^i\) enters the Maxwell velocity through a longitudinal gradient. The other gravitational lapse and shift directions carry no transverse metric-vector velocity. In a spatial frame at a point, the time-containing gauge-curvature variations are the perturbations of (F_{0j}) minus (A_0^iar F_{ij}) in the internal block, and the perturbations of (F_{0a}) in the external block. Here (a) is an external spatial index and the variations of the coordinate curvatures contain the usual gauge-field velocities. The spatial transverse metric vectors and their velocities are absent from the quadratic gauge electric kinetic term. The Gauss constraints thus leave their time-derivative squares intact. Eliminating the nondynamical variables therefore preserves the displayed transverse kinetic coefficient. For the shear there is no gauge or constraint direction carrying the homogeneous traceless velocity. Potential terms from the flux, including possible vector mass terms, leave these kinetic conclusions intact.

On the positive-curvature solution,
\[
Z_{\rm vector}=1+4\alpha K=-\frac{q}{3K}<0,\qquad
Z_{\rm shear}=1+12\alpha K=3 Z_{\rm vector}-2=-2-\frac{q}{K}<-2.
\]
The two wrong signs occur even in the torus zero-mode sector.

## Higher Lovelock orders and four-dimensional Newton normalization

A cubic principal term has two background Riemann factors. A nonzero term must assign all four distinct external indices to the background factors in each delta list. For a derivative covector supported on \(M_4\), each term in \(\delta R^{CD}{}_{AB}\) places an external derivative index in each list and therefore gives a repeated index. The cubic Euler tensor thus contributes zero for every torus-independent principal variation. With internal derivatives the conclusion changes. For instance with off-diagonal shear and derivative along a distinct internal direction, the two external background factors can exhaust the four external indices. The coefficient on the remaining internal Einstein symbol from \(\mathcal L_3\) is \(3\mathcal L_2(g_4)=72K^2\), since one may vary any of its three factors and the delta then factorizes across the disjoint external and internal sets. The order-four density is the Euler density in dimension eight and its bulk Euler tensor vanishes identically. Higher order densities vanish by antisymmetry. [Lovelock Euler tensors and principal symbol, Reall, Tanahashi and Way, §2.1 and §3](https://doi.org/10.1088/0264-9381/31/20/205005)

For a torus-independent external TT graviton the principal coefficient is the Einstein one. At fixed internal metric the reduction on any block product with flat \(T^4\) gives \(V R(g_4)/(2\kappa_8)\), the four-dimensional Euler term from \(\alpha\), and constant terms. Hence \(M_4^2=1/\kappa_4=V/\kappa_8>0\) in this frame, with \(\kappa_4=8\pi G_4\). The linear internal scalar equation is consistent with the external TT perturbation because \(\delta\mathcal L_2(g_4)=4K\delta R(g_4)\) around constant curvature and \(\delta R(g_4)=0\) for that perturbation. At nonlinear order the internal equation for a frozen unwarped torus still requires \(R(g_4)+\alpha\mathcal L_2(g_4)=2\Lambda_8\). A general four-dimensional Einstein metric with the same \(K\) gives \(\mathcal L_2(g_4)=24K^2+C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma}\), so the frozen ansatz also imposes a Weyl-squared condition there. The positive linear Newton normalization and the existence of the linear graviton coexist with a ghostly compactification.

## Comparison and exact replay

De Felice and Larrouturou use the same mostly-plus normalization \(R-2\Lambda+\alpha\mathcal L_2\). Their equations (2.1), (2.2), (2.7), (3.14a) and (3.14d) give, at zero internal curvature, the vacuum matching \(\Lambda=3H_0^2,\ \alpha H_0^2=-1/4\) and the external and internal tensor coefficients \(1\) and \(1+12\alpha H_0^2\). Here \(H_0^2=K\). The charged branch above adds the pinned flux stress, gives strict sign inequalities including the transverse metric vector, and identifies why the cubic Lovelock term cannot repair either zero-mode kinetic term. [De Felice and Larrouturou, *Gauss-Bonnet dynamical compactification scenarios and their ghosts in the tensor sectors*](https://doi.org/10.1088/1475-7516/2025/04/001)

Run `python3 -B ch39-flat-t4-lovelock-ghost.py`. The standard-library script builds the linearized Riemann tensor directly in a signed orthonormal frame, then contracts the determinant delta with every eligible curvature-slot combination, independently of the Ricci contractions above. It checks all output components for diagonal and off-diagonal shear, external TT polarization and transverse metric vector, using time, spatial and external null jets, and checks one temporal pure-gauge jet. It also checks a nonzero cubic contraction with an internal jet and three rational background solutions spanning the three signs of \(\Lambda_8\). The finite checks accompany the analytic curvature and constraint arguments. [Replay script](ch39-flat-t4-lovelock-ghost.py) · [Exact output](ch39-flat-t4-lovelock-ghost.json)

This is a written continuum result for the specified stationary gauge sector, fixed marking, unwarped maximally symmetric \(M_4\), flat \(T^4\), and Lovelock gravitational action. It extends the Chapter 39 Q2–Q4 test from the Einstein obstruction to the positive-curvature Lovelock branch and excludes that branch on kinetic grounds. Q2 still needs a three-family selection and an interacting chiral measure. Q4 still needs a spin-two continuum limit from the shared microscopic dynamics, absolute Newton normalization and radiatively stable positive curvature. Q1 and Q3 receive no new derivation here. The common no-fit count remains \(0/4\). [Original Chapter 39 ledger](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [Q2](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice) · [Q4](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)
