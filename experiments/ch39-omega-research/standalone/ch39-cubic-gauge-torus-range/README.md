# The split gauge ratio near a transverse zero of the magnetic cubic

The fixed nineteen-site shell with the full rotation character \(R=\omega\) and physical charges \((-4,6,1)\) has an unbounded split-threshold ratio \(R_{\rm eff}\) on its simultaneous full-rank locus. Every value above \(1728.83435\) occurs on the compact clock torus with three strictly positive and three strictly negative raw cubic eigenvalues in each charge sector. Every open ratio window about such a value has positive natural density among actual positive zeta ordinates, counted with analytic multiplicity. This covers the projected one-loop demand \(21698.4758\)–\(21698.4838\) and the demand in \([7686.73996,7687.59297]\) after coupled light running. On the certified rectangle, both the second gauge difference and the bridge mass window exclude joint matching at either target. Evidence consists of a written finite-model proof, 256-bit directed Arb checks and an ordinate equidistribution argument using the cited literature. [Cubic rank identity][cubic] · [Physical projection and coupled light input][bridge] · [Replay](replay.py) · [Certificate](certificate.json)

## Shell, clock convention and signed determinant

Give the nineteen nonnegative integer triples \(x^2+y^2+z^2=867\) the site order of the pinned graph. Include every undirected edge of squared chord \(s\le804\). In its pole-geodesic frame the graph gives the directed integer data \((a_{ij},b_{ij},u_{ij},v_{ij})\) for \(i\to j\). The forward clock labels on the 724 and 804 edges are \((1,0)\) and \((0,1)\). Let
\[
 g_{ij}=\frac{u_{ij}+i\sqrt3\,v_{ij}}{\sqrt{u_{ij}^2+3v_{ij}^2}},\qquad
 (H_q)_{ji}=-\big(g_{ij}e^{i(a_{ij}a+b_{ij}b)}\big)^q,
 \qquad (H_q)_{ii}=\deg(i).
\]
Here \(g_{ij}\) includes the designated sign at squared chord 200. The minus sign outside the power defines the Laplacian. The degree includes the link to the pole and the pole row and column are grounded. Compression to \(R=\omega\) agrees with using all nineteen sites because the pole is fixed by \(R\). At height \(\gamma\) the two angles in radians with zero initial offsets are
\[
 a=(\theta_{724}-\theta_{244})\gamma,\qquad
 b=(\theta_{804}-\theta_{244})\gamma,\qquad
 \theta_s=\arccos(1-s/1734).
\]
Thus the first-clock coordinate of the two-clock prime-phase record is \(a/(2\pi)\), and its signed difference clock is \((a-b)/(2\pi)\), both taken modulo one. Integer \(q\) powers the entire directed unit link, including both clocks. [Pinned graph][graph] · [Physical row and column convention][signature] · [Prime-phase coordinates][prime]

Write \(R e_x=e_{(y,z,x)}\), \(J e_x=e_{(y,x,z)}\), and \(T=J\mathcal C\), where \(\mathcal C\) is coordinate conjugation. The edge table has rotation covariance and reflection conjugates the Berry factor while preserving the clock labels. Hence \(T H_q(a,b)T^{-1}=H_q(-a,-b)\) at fixed \(q\). The six ordered representatives in the pinned address order are \(0,1,6,9,10,11\). In each orbit the column \(f_j\) has coefficients \((1,\omega^{-1},\omega^{-2})/\sqrt3\) in \(R\) order, with \(\omega=e^{2\pi i/3}\). Use the basis matrix \(E=[f_0,\ldots,f_5]\). Let \(e\) be the coordinate unit column of \(f_2\), the orbit with representative address 6. In these coordinates \(T=W\mathcal C\), with \(W\) exchanging the pairs \((0,1)\), \((3,4)\) with entries \(\omega^2\) and fixing the singletons \(2,5\). In particular \(Te=e\), \(T^2=1\) and \(\det W=( -\omega^4)^2=\omega^2\). The calculation of \(W\) uses \(JRJ=R^{-1}\). For each exchanged representative, \(J\) sends it to the second rotation of the other representative. [Pinned graph][graph] · [Original mirror comparison][signature]

Set \(A=E^*H_q E\), \(B=TAT^{-1}\) in these coordinates and \(D_3=A^3-B^3\). The graph's clock edges join orbit 2 to orbit 0 or 1, with three edges for each of the four clock and orbit-pair combinations. Thus \(A-B\) is supported on the row and column of \(e\) with zero central diagonal. With \(d=(A-B)e\), \(U=[e,d]\) and \(S=\begin{psmallmatrix}0&1\\1&0\end{psmallmatrix}\), one has \(A-B=USU^*\). Write \(K_q=[U,AU,A^2U]\). Substituting \(B=A-USU^*\) shows \([U,BU,B^2U]=K_q M\), where \(M\) is upper block triangular with \(I_2\) on each diagonal. The telescoping products for \(A^3-B^3\) give \(K_q N[U,BU,B^2U]^*\) with \(S\) on the block antidiagonal of \(N\). It follows that \(\det D_3=-|\det K_q|^2\). As \(TD_3T^{-1}=-D_3\), the six eigenvalues pair as \(\pm\lambda_{j,q}\), so a nonzero \(K_q\) determinant gives inertia \((3,3,0)\), and \(\prod_{j=1}^3\lambda_{j,q}=|\det K_q|\). [Original cubic factorization][cubic]

Also \(Td=-d\). Applying \(T\) to the columns of \(K_q\) replaces \(A\) by \(B\) and \(U\) by \(U\operatorname{diag}(1,-1)\). Taking determinants yields \(\det W\,\overline{\det K_q}=-\det K_q\), including at singular points. Therefore
\[
 F_q=\frac{\sqrt3-i}{2}\det K_q
\]
is real on the entire torus and \(|F_q|=|\det K_q|\). For the Pfaffian orientation, in each exchanged pair use the \(T\)-real columns \((f_i+\omega^2 f_j)/\sqrt2,\ i(f_i-\omega^2 f_j)/\sqrt2\), leaving the singleton columns as they are. With \(V\) this change of coordinates, \(-iV^*D_3V\) is real skew. Its Pfaffian squared is \(F_q^2\). The two are analytic functions of the angles. The replay checks at the left endpoint that the Pfaffian equals \(-F_q\) in sign for each of the three charges. The identity of squares and the real-analytic identity principle extend \(\operatorname{Pf}(-iV^*D_3V)=-F_q\) to the connected torus in this frame. For \(q=0\) the link powers are all \(1\) and reflection preserves the real Laplacian. Then \(A=B\) and the entire cubic vanishes.

## Transverse zero, range and density

On the rectangle \(I\times J=[-2.676275,-2.6762747]\times[0.4999999999,0.5000000001]\), the outward intervals give
\[
 -1.127213\le \partial_a F_1\le-1.120211,\qquad
 -5.246788\le F_{-4}\le-5.245151,\qquad
 -1.519042\le F_6\le-1.518262.
\]
At \(b=1/2\), the left value of \(F_1\) is in \([224523779,224523780]\times10^{-15}\), and the right value is in \([-112589858,-112589857]\times10^{-15}\). This proves a unique simple root on the segment and local transversality on the torus. In the replay the scalar shift \(A\mapsto A-15I\) improves interval evaluation of the determinant without changing it. The derivative uses column multilinearity and the product rule. The intervals for the numerators cover the rectangle in 32 closed strips.

For the test mass prescription let every individual bridge mass be \(s_m\lambda_{j,q}\), with \(s_m>0\) a common mass unit. This uses the raw positive eigenvalues of \(D_3\). Thus \(m_X=s_m|F_{-4}|^{1/3}\), \(m_C=s_m|F_1|^{1/3}\), \(m_E=s_m|F_6|^{1/3}\) are geometric means per representation. Substituting gives
\[
 R_{\rm eff}=\frac{m_X m_E^{23/67}}{m_C^{90/67}}.
\]
At the left endpoint \(R_{\rm eff}\in[1728.83434,1728.83435]\). At the rational angle \(a=-2.6762748003\) with \(b=1/2\), \(F_1>0\) and \(R_{\rm eff}\in[50748.00526,50748.00527]\). As \(a\) increases to the root along \(b=1/2\) from the left, all three ranks stay six and \(R_{\rm eff}\) diverges. Continuity and the intermediate value theorem put every value above \(1728.83435\) in the range on that segment. For each positive tolerance around any such value, choose an interior witness on the segment and then a small open rectangle around it. All three gaps remain bounded away from zero on a sufficiently small closed rectangle inside this open set. There is no positive gap uniform as \(R_{\rm eff}\to\infty\).

For a concrete area bound, the closed rectangles of half-width \(10^{-19}\) radians in each coordinate, centered at the following \((a,1/2)\), have simultaneous rank six.

| Center \(a\) | Enclosure of \(R_{\rm eff}\) throughout the rectangle |
| --- | --- |
| \(-2.676274807329656\) | \([7686.99935,7686.99961]\) |
| \(-2.676274800897508\) | \([21698.47672,21698.48407]\) |

The clock pair in the prime-phase record is related to \((a,b)/(2\pi)\) by an invertible integer change of coordinates. In particular the two angular frequencies have no nontrivial integer relation. The fixed-frequency Landau ordinate average, with the unconditional transfer in the cubic signature record, gives Haar equidistribution on the full torus. Normalization is by the number of positive nontrivial zeros through height \(T\), with multiplicity, asymptotic to \(T\log T/(2\pi)\). Each explicit rectangle has natural hit density \(10^{-38}/\pi^2>10^{-39}\). [Frequency independence][frequency] · [Prime-phase coordinates][prime] · [Ordinate transfer and normalization][signature]

In fact the event of simultaneous rank six and \(R_{\rm eff}\) in any fixed open interval inside \((0,\infty)\) has a natural density. Its boundary is contained in the rank-deficient locus and the level sets at finite positive interval endpoints. Each rank-deficient set has measure zero since \(F_q\) is real analytic and is nonzero at the left witness. At a finite positive level \(r\), clearing powers gives
\[
 (F_{-4}^{2})^{67}(F_6^{2})^{23}-r^{402}(F_1^{2})^{90}=0.
\]
The left side is real analytic and nonzero at the denominator root, hence its zero set has measure zero. The interval event therefore has density equal to its Haar measure, which is positive when it contains a value of the proven range. The same argument gives zero density for exact equality to a fixed finite \(r\), irrespective of whether some ordinate hits it. If the benchmark demand varies with height through the published cubic phase \(u=1-[2(\gamma^2+1/4)]^{-1}\), it tends to a fixed value by continuity of the benchmark formulas and of the light flow. Every fixed tolerance of the varying demand then has positive lower density by using half that tolerance about the limit. These statements give arbitrarily high ordinal hits at fixed tolerance. A first hitting ordinal and a dynamical choice of zero remain undetermined. [Benchmark dependence][bridge] · [Fixed light equations][flow]

## Second difference and absolute masses

The fixed split matching uses \(L=(115,-333,218)\) with \(J_L=L\cdot\alpha^{-1}/201\). The cubic one-loop target is \(R_\star\), and the low-side projected excess after the stipulated coupled SM running is
\[
 D_L=\frac{2}{\pi}\log(R_\star/R_{\rm eff})-\Delta J_L .
\]
Thus its required ratio is \(R_\star e^{-\pi\Delta J_L/2}\), enclosed by \([7686.73996,7687.59297]\) using the tick bounds in the pinned certificate. This comparison uses the original boson terms and high-side coupling, one-loop heavy thresholds and the given coupled light flow. [Physical split benchmark][bridge] · [Coupled light beta functions][flow]

The independent difference \(w=(5,3,-8)\) has fermion term \(12\log(m_C/m_E)\) in units of \(2\pi\alpha^{-1}\), and vanishes on the unsplit benchmark fermion term. The common mass unit drops out of both differences. In the rectangle, \(R_{\rm eff}\ge7600\) implies
\[
 \frac{m_C}{m_E}
 =\left(\frac{m_X}{R_{\rm eff}m_E}\right)^{67/90}<0.001758909.
\]
The finite replay also propagates the pinned light ODE and encloses the upward-running contribution \(\Delta_w=w\cdot(2\pi\Delta\alpha^{-1})\) on the whole matching window in \([-27.80015,-26.89411]\). The low-side second residual relative to the old one-loop equality is consequently \(12\log(m_C/m_E)-\Delta_w<-48\) in those units. At one loop it is \(12\log(m_C/m_E)\), also strictly negative. If the scale is moved within the benchmark window while holding the high-side coupling and the boson mass-to-scale inputs fixed, the additional \(w\cdot b_{\rm SM}\log(v/v_\star)\) has absolute value below \(0.36\). This follows from \(w\cdot b_{\rm SM}=67\) and the window \(v\in[7.59,7.63]\times10^{14}\,\mathrm{GeV}\). [Second difference and boson inputs][split] · [Light ODE and integration method][flow]

The mass spread follows directly from the three positive \(q=1\) eigenvalues. Shifted Hermitian Schur pivots certify \(\lambda_{2,1}>0.13\) and \(\lambda_{3,1}>1300\) throughout the rectangle whenever the three eigenvalues are positive and ordered increasingly. The bound \(R_{\rm eff}\ge7600\) and the numerator intervals give
\[
 \lambda_{1,1}
 =\frac{|F_1|}{\lambda_{2,1}\lambda_{3,1}}
 <4.87027\times10^{-11},
 \qquad
 \frac{\lambda_{3,1}}{\lambda_{1,1}}>2.6692\times10^{13}.
\]
For Dirac masses from a perturbative locking Yukawa, the stipulated window \(1\,\mathrm{TeV}<m<\sqrt{4\pi}\,v\) permits a spread below \(2.705\times10^{12}\), so no common \(s_m\) works there. Even allowing unrestricted locking Yukawas, an absolute mass cap combined with the \(1\,\mathrm{TeV}\) floor must exceed \(2.6692\times10^{16}\,\mathrm{GeV}\) on this portion of the rectangle. These inequalities give a test for imposed cutoffs. The spread lower bound alone leaves a Planck-scale cap undecided. The discrepancy of the independent gauge difference holds independently of the cap. Both exclusion statements proven here use the displayed angular rectangle and the given matching inputs. Elsewhere on the torus or with different matching terms the joint equations require their own check. [Fixed locking normalization and spectrum][locking] · [Original high-side benchmark][bridge]

## Reach of the four-question test

For Q1 the shell cubic generates enough spread to reach either projected threshold demand with positive actual-zero density at any fixed tolerance. This uses an assigned mass operator and a common unspecified unit. It leaves a simultaneous solution to both coupling differences, heavy and mixed decoupling, Higgs matching and the electroweak scale to be derived. For Q2 the computation gives a three-dimensional positive carrier for each of three physical charges on the same configurations. The signed spectral count \(n_+-n_-\) remains zero. The four-dimensional interacting chiral operator, its measure, mirror exclusion and an index or cohomology forcing exactly three families still require derivation. [Original benchmark][questions] · [Free Wilson interpretation][cubic]

For Q3 the nine masses are those of fermion bridge representations. The projected thresholds fix log products of their masses. A direct \(QQQL\) contact coefficient or a gauge or scalar exchange amplitude needs separate couplings and flavor projections. The experimental \(p\to e^+\pi^0\) partial lifetime limit \(2.4\times10^{34}\) years at \(90\%\) confidence therefore has no evaluable left-hand side from these spectral inputs alone. The earlier baryon triality calculation assumes its own light projections, condensates and symmetry of the measure. Applying it here would require deriving those ingredients and the physical charged and neutral Yukawa operators from the same action. Q4 still requires the Lorentzian helicity-two limit, Newton normalization and positive vacuum scale. The four original questions remain open as a joint derivation. [Super-Kamiokande bound][proton] · [Geometric triality assumptions][triality] · [Original questions][questions]

## Replay

From the root of the experiments checkout, run with Python 3 and python-flint 0.9.0. The script checks SHA-256 for the graph and light inputs in the replay directory and for the published benchmark certificate. Options allow the same pinned files to be supplied from another directory. The certificate stores outward integer endpoints at the scales named in the keys. The matching-window tick bound uses the certified monotonicity of \(\Delta J_L\) from the pinned flow. The additional \(w\) bound uses the Taylor enclosure of the same ODE over the whole window. [Graph][graph] · [Benchmark certificate][bridge-json] · [Flow checker][flow-code] · [Flow coefficients][flow-inputs]

~~~sh
proof=experiments/ch39-omega-research/standalone/ch39-cubic-gauge-torus-range
python3 -B "$proof/replay.py" | diff -u "$proof/certificate.json" -
~~~

[graph]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-magnetic-cubic-family-index.md
[signature]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-cubic-signature-density.md
[prime]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[frequency]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md
[bridge]: https://github.com/the-omega-institute/trureturing-experiments/blob/147d16cf5cd8504b153b691644b08d0f0e5a0ef7/experiments/ch39-omega-research/standalone/ch39-prime19-annealed-gauge/README.md
[bridge-json]: https://github.com/the-omega-institute/trureturing-experiments/blob/147d16cf5cd8504b153b691644b08d0f0e5a0ef7/experiments/ch39-omega-research/standalone/ch39-prime19-annealed-gauge/certificate.json
[split]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[locking]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[flow-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.py
[flow-inputs]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-light-two-loop.py
[triality]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[proton]: https://doi.org/10.1103/PhysRevD.102.112011
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
