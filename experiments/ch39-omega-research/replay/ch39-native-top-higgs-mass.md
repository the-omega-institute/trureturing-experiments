# Can the original onsite Higgs mix the top into the heavy bands?

At positive zeta zero \(2{,}852{,}211{,}511\), the original unit onsite vertex requires a combined left and right heavy probability of at least \(0.54268165140716\). A Higgs perturbation large enough to obey this bound cannot coexist with an unbroken heavy mass floor above the top mass in the same-scale, tree-level model below. With \(v_{\rm EW}=246.22\) GeV, the scalar-only match requires the unbroken floor to be at most \(119.760\) GeV. Allowing a pseudoscalar component while fixing the positive scalar derivative allows at most \(138.394\) GeV. Both lie below the tree matrix mass of about \(150.096\) GeV. These are conditional matrix bounds with directed numerical enclosures. [Original certificate][leak] · [New certificate][certificate]

## Fixed shell and mass convention

Use the original 135 edges and three weakened spokes of the nineteen-point Behrend shell of squared radius \(867\), with the two clocks at the named zero. In the published all-left coordinates,
\[
 P=\mathbf 1_{(-\infty,9)}(L_1),\qquad Q=\mathbf 1_{(-\infty,9)}(L_{-4}),\qquad
 T(u_{\rm a},v_{\rm a},h)=\sum_i (u_{\rm a})_i(v_{\rm a})_i h_i .
\]
The two projections have rank three. The label \(9\), the spectral gaps and the leakage penalties are dimensionless. A map from those operators to Dirac masses in GeV requires an independently normalized action. In Dirac coordinates take \(u=u_{\rm a}\), \(v=\overline{v_{\rm a}}\), \(P_L=P\), \(P_R=\overline Q\), \(Y=\operatorname{diag}(\bar h)\). Then \(u^*Yv=\overline T\). Conjugating a coordinate system preserves its projector diagonals and leakage probabilities. All three legs use the counting norm. [Shell and normalization][native] · [Behrend shell in Omega Unification][shellbook]

The canonical target \(J=[0.862106278470,0.862106278474]\) is the positive dimensionless 1 TeV Yukawa input of the original five-tower reference trajectory at the named angle. That trajectory uses the cited gauge centers, fixed \(M_{\rm KK}=2\times10^{16}\) GeV, zero scalar VEV in its tower calculation, two-loop gauge evolution and one-loop top running. To test the Higgs mechanism here, assume a canonical neutral Higgs fluctuation in the same normalized profile \(h\) as the VEV and direct tree matching to that input at one scale. The test uses \(t=v_{\rm EW}/\sqrt2\) in the canonically normalized matrix and treats \(246.22\) GeV as an illustrative value at the matching step. A scheme-dependent \(v(\mu)\), mass and Yukawa must be used consistently in a running calculation. \(m\simeq t\,y_t(1\,{\rm TeV})\) is the assumed tree matrix relation to be tested. A pole or Monte Carlo top mass near \(173\) GeV needs its own running and threshold conversion. The \(173\) GeV column below is a sensitivity check for a matrix mass specified independently. \(M\) denotes the least singular value of the VEV-independent block in the same matrix scheme. A Lagrangian bare parameter, a renormalized VEV-independent mass and a physical pole threshold require their respective matching relations. [Reference flow and uniqueness][target] · [Electroweak inputs in Omega Unification][vevbook]

## Singular-vector bounds

Write \(H_L=I-P_L\), \(H_R=I-P_R\), \(M(t)=M_0+tY\), and suppose \(M_0\) is block diagonal from right to left with square heavy block \(D\) and \(\sigma_{\min}D=M\). Let \(u,v\) be unit paired singular vectors satisfying \(M(t)v=mu,\ M(t)^*u=mv\). Put \(x=\|H_Lu\|\), \(z=\|H_Rv\|\), \(c=\|Y\|\), \(a=\|H_LYv\|\), \(b=\|H_RY^*u\|\). Projecting the two equations gives
\[
 Mz\le mx+t a,\qquad Mx\le mz+t b .
\]
For \(M>m\), they imply \(x\le t(Mb+ma)/(M^2-m^2)\) and \(z\le t(Ma+mb)/(M^2-m^2)\). In particular each probability is at most \(\min\{1,(tc/(M-m))^2\}\). The order of the two chiralities in each equation follows from \(D\) mapping the heavy right space into the heavy left space.

The published lower bounds on \(x^2,z^2,x^2+z^2,\max(x^2,z^2)\) are \(0.16329890065732,0.16812176326601,0.54268165140716,0.27424823170877\), respectively. With only the norm bound \(c\le1\) and \(v_{\rm EW}=246.22\) GeV they give upper bounds on \(M-m\) of \(430.841,424.617,334.235,332.458\) GeV. The equal-budget condition gives the tightest bound from these probability constraints and the common ceiling on both probabilities. It gives \(M<482.554\) GeV for the same-scale tree mass. These are necessary bounds on the gap. Their use as sufficiency conditions would require independent control of the available Yukawa and masses. [Individual and joint leakage][leak] · [Numerical bounds][certificate]

The bound based only on the norm can be attained with a simple positive singular value in a general two-dimensional block model. For \(0<x=z<1\), take \(u=v=(\sqrt{1-x^2},x)^{\mathsf T}\), \(M_0=\operatorname{diag}(m,m+tc/x)\), and
\[
 Y=c\begin{pmatrix}x&-\sqrt{1-x^2}\\-\sqrt{1-x^2}&-x\end{pmatrix}.
\]
Then \(Yv=-c e_2\), \(M(t)v=mv\), and the other eigenvalue is \(m+tc/x\). Its Yukawa expectation is \(-cx\). This tests sharpness of the perturbation inequality in the norm class without imposing the top match.

## The derivative and the normalized onsite improvement

Fix \(m>0\) and phases by the paired singular equations above. The remaining common rephasing leaves \(\alpha=u^*Yv\) invariant. For an isolated simple positive singular value with constant canonical kinetic matrices and affine \(M(t)\), differentiation, or the Hermitian dilation with eigenvector \((u,v)/\sqrt2\), gives
\[
 \frac{dm}{dt}=\operatorname{Re}\alpha,\qquad
 \frac{dm}{dv_{\rm EW}}=\frac{\operatorname{Re}\alpha}{\sqrt2},\qquad
 \left|\frac{dm}{dt}\right|\le|\alpha|.
\]
The positive scalar match sets \(\operatorname{Re}\alpha\in J\). A scalar-only positive match also sets \(\operatorname{Im}\alpha=0\). The imaginary component in the positive-mass basis represents the pseudoscalar coupling. At a positive degeneracy the first-order branch slopes are the eigenvalues of \((U^*YV+V^*Y^*U)/2\) in paired orthonormal singular bases. One may apply the bounds to a paired branch that matches a slope, with its own vector leakages. At zero, singular values can have a cusp and the simple positive derivative formula does not apply.

Let \(f=Yv-\alpha u\) and \(g=Y^*u-\bar\alpha v\). They are orthogonal to \(u\) and \(v\), respectively. In orthonormal bases starting with \(u,v\), these residuals comprise the rest of the first column and first row of \(Y\). Consequently
\[
 \|f\|^2+\|g\|^2
 \le \min\{2c^2-2|\alpha|^2,\ \|Y\|_{\rm HS}^2-|\alpha|^2\}.
\]
For the onsite map \(c=\|h\|_\infty\) and \(\|Y\|_{\rm HS}=\|h\|_2=1\). In particular any matching \(h\) has \(\|h\|_\infty\ge|\alpha|\). The diffuse flat unit profile has \(c=1/\sqrt{19}\) and fails directly. Project the two mass equations after subtracting their \(\alpha\) terms and apply the triangle inequality to the direct sum of the two projected residuals. For \(S=x^2+z^2>0\) this gives
\[
 M\le |m-t\alpha|
   +t\sqrt{\frac{\min\{2(c^2-|\alpha|^2),\,1-|\alpha|^2\}}{S}} .
\]
For scalar-only matching at \(m=t\alpha\), using the original joint floor on \(S\) gives \(M\le119.759572962\) GeV. If the unbroken light singular masses are below \(M\), the corresponding first ordered heavy singular value in \(M(t)\) is at most \(M+tc\) by the singular-value min–max inequality. The same inputs give at most \(293.863404625\) GeV for that ordered threshold. This last number refers to the broken matrix spectrum.

For the complex match write \(A=|\alpha|\) and \(y=\operatorname{Re}\alpha\). With \(p_*=0.34083470319163\) an upper bound for both projector diagonals, extend the earlier joint argument from \(y\) to \(A\). Denote by \(F(k,p)=(k\sqrt{1-p}-\sqrt{1-k^2}\sqrt p)^2\) the one-leg inverse coordinate cap on its positive branch. The common-site condition and the concavity of the squared coordinate cap give
\[
 S\ge S_*(A)=2F\left(\sqrt{(1+\sqrt{2A^2-1})/2},p_*\right).
\]
The replay bounds \(M/t\) by \(\sqrt{(m/t-y)^2+A^2-y^2}+\sqrt{(1-A^2)/S_*(A)}\) on 2048 closed cells of \(A\in[\min J,1]\). The last term decreases with \(A\). The first term is bounded using the right endpoint of each cell, \(\min J\), and the full interval for \(m/t-y\). This gives the upper bound \(138.393594643\) GeV at \(m=t y\). The separate illustrative matrix choice \(m=173\) GeV gives at most \(142.664\) GeV for the scalar-only match and \(145.230\) GeV when the pseudoscalar amplitude is allowed. The top/Higgs relation with loops, momentum dependence or an additional scalar profile requires a new matching estimate. [Earlier geometric inequality][leak] · [Directed enclosure][certificate]

## Algebraic converse on the same shell

The projected-site witnesses for the earlier common budget do satisfy the trilinear equation. A singular pair also needs equality of the two expressions for \((H_Lu)^*D(H_Rv)\). At a maximizing site with \(p=P_{ii}\ne q=Q_{ii}\), projected-site witnesses with equal nonzero heavy norms \(x=z\) and \(h=e_i\) fail this condition. It would require \(\sqrt{1-p}(\sqrt q\sqrt{1-x^2}+\sqrt{1-q}x)=\sqrt{1-q}(\sqrt p\sqrt{1-x^2}+\sqrt{1-p}x)\).

One can select asymmetric mixtures to get an exact algebraic pair, using \(h=e_i\) and the original \(P_L,P_R\). Choose orthonormal light and heavy site directions \(P_L e_i/\sqrt p,H_L e_i/\sqrt{1-p}\) on the left, with the corresponding \(q\) directions on the right. The onsite operator in the resulting two-by-two sector is the rank-one outer product of \((\sqrt p,\sqrt{1-p})^{\mathsf T}\) and \((\sqrt q,\sqrt{1-q})^{\mathsf T}\). Set \(m=t y\), let the left site amplitude be \(a_0\) and the right one \(b_0=y/a_0\). Choose the ascending branches \(x=\sqrt{F(a_0,p)}\), \(z=\sqrt{F(b_0,q)}\). The two heavy equations demand the same signed entry
\[
 D/t=(y x-\sqrt{1-p}\,b_0)/z
     =(y z-\sqrt{1-q}\,a_0)/x.
\]
The difference is continuous and changes sign on \([0.927939000,0.927939010]\), uniformly across the pinned \(p,q,y\) intervals. The light entry is \(M_{0,L}/t=(y\sqrt{1-x^2}-\sqrt p\,b_0)/\sqrt{1-z^2}\). Equality of the two heavy equations and equality of the two total matrix elements then give the remaining light equation. The replay encloses \(x^2,z^2\) near \(0.287060,0.295684\), \(|M_{0,L}|\) near \(38.490\) GeV, and \(|D|\) near \(93.618\) GeV. The other broken active singular value is near \(31.118\) GeV, so the top singular value is simple in the active block. Complete the orthogonal spectator blocks, for example with zero light masses and heavy masses \(2t\), to give a simple top singular value in the full matrix. The construction prescribes a nonzero VEV-independent light mass and a heavy block below the top. It establishes exact algebraic realizability with those inputs. The optimum over all compatible onsite pairs and the action that would choose such pairs remain open. [Original geometric witness][leak] · [Sign and singular-value enclosures][certificate]

## Allowed electroweak representations

Hypercharge and charge conservation allow the onsite up-type Yukawa, with \(Q_L\sim(3,2,1/6)\), \(U_R\sim(3,1,2/3)\), and \(\tilde H\sim(1,2,-1/2)\) in the \(Q_{\rm em}=T_3+Y\) convention. A VEV-independent Dirac entry requires equivalent left and right gauge representations. A bare mass pairing the original doublet with the original singlet is forbidden even within their heavy site bands. To have both of those bands massive in the unbroken phase, a possible explicit completion adds right-handed doublet partners \(Q_R\sim(3,2,1/6)\) and left-handed singlet partners \(U_L\sim(3,1,2/3)\) for the heavy modes. Their vectorlike bare blocks are \(D_Q\) and \(D_U\). The doublet partners also carry a down-type component. The gauge-allowed mirror Higgs interaction involving \(U_L,Q_R\) is a separate block and is absent in the following one-Higgs-block case.

For this completion with only the original \(Q_L\)-to-\(U_R\) Yukawa entry in the Dirac pairing and no other VEV-dependent terms, the partner equations read
\[
 m u_{U_L}=D_U v_{U_R,H},\qquad m v_{Q_R}=D_Q^*u_{Q_L,H}.
\]
Consequently \(u^*M_0v=m(\|u_{U_L}\|^2+\|v_{Q_R}\|^2)\), and
\[
 m-t\alpha=m(\|u_{U_L}\|^2+\|v_{Q_R}\|^2).
\]
In this model \(\alpha\) is real. If \(m=t y\) and \(\alpha=y\), the partner weights vanish and invertibility of \(D_Q,D_U\) forces both native heavy components to vanish. The pure-light ceiling then precludes the target for every positive unbroken heavy floor. The original leakage bounds also apply to total heavy probabilities when the extra slots carry some of the norm, because the light and heavy projection diagonals of each native site coordinate are unchanged in the extended Hilbert space. A model with additional Higgs Yukawas would need to derive its actual Higgs row and column norms, gauge thresholds and matching. The algebraic two-by-two example does not supply these gauge representations or couplings from the shell action. [Original gauge and Higgs conventions][originalbook] · [Earlier vectorlike modeling in Omega Unification][flavorbook]

## Relation to the prior overlap bounds and the four questions

The earlier Schur-product relaxation for pure light fermions bounded the onsite overlap by \(0.524\) at the one-step cut and \(0.771\) at the two-step cut. The product-state refinement gave \(0.494832\) and \(0.670728\) respectively. The new estimate controls the physical cost of changing those eigenvectors using the Higgs term alone. It uses only the original rank-three one-step projections. The two-step projection has ranks \(5,2\) and the new numerical thresholds are specific to the one-step case. [Overlap proof and both cuts][native]

For Question 1 the result limits a proposed source of the absolute top input to the reference gauge flow. It leaves the electroweak potential, scale and physical heavy threshold normalization open. For Question 3 it constrains this one top vertex. The full flavor spectrum, CKM and proton selection remain separate parts of the original question. The rank assumption supplies no new interacting three-generation result for Question 2 and the matrix estimate provides no spin-two or vacuum result for Question 4. These checks leave the single-action, zero-fit target open. [Original four problems][originalbook] · [Companion scope and evidence levels][bookscope]

## Replay

Run with Python 3.12, python-flint 0.9.0 and assertions enabled. Place the pinned earlier JSON alongside the replay script. The script verifies the input SHA-256. Numeric enclosure endpoints use a denominator of \(10^9\).

~~~sh
python3 -B ch39-native-top-higgs-mass.py > computed.json
cmp ch39-native-top-higgs-mass.json computed.json
~~~

[leak]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee71494d2519ba25a5d556633d86c2fc6d3a045c/experiments/ch39-omega-research/replay/ch39-native-top-heavy-probability.md
[native]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay/ch39-native-local-top-overlap.md
[target]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-prime-two-top-uniqueness.md
[originalbook]: https://github.com/the-omega-institute/trureturing-books/blob/6d786e27c663a92af0dddfb1cdd271e193efbe7f/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#L585
[shellbook]: https://github.com/the-omega-institute/trureturing-books/blob/6d786e27c663a92af0dddfb1cdd271e193efbe7f/books/omega-unification/en/ch01-behrend-shell-and-frequencies.md
[vevbook]: https://github.com/the-omega-institute/trureturing-books/blob/6d786e27c663a92af0dddfb1cdd271e193efbe7f/books/omega-unification/en/ch06-higgs-portals-and-electroweak-scale.md#L16
[flavorbook]: https://github.com/the-omega-institute/trureturing-books/blob/6d786e27c663a92af0dddfb1cdd271e193efbe7f/books/omega-unification/en/ch08-flavor-boundaries-and-gates.md#L393
[bookscope]: https://github.com/the-omega-institute/trureturing-books/blob/6d786e27c663a92af0dddfb1cdd271e193efbe7f/books/omega-unification/en/README.md#L10
[certificate]: ch39-native-top-higgs-mass.json
