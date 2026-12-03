# Gauge selection excludes coefficient-averaged Newton and vacuum matching

At the pinned central inputs, no joint probability law of actual positive zeta ordinates and common proper-time cutoffs can give measured \(G\) and nonnegative local vacuum curvature if each sampled ordinate passes both gauge projections. The first 7,003 ordinates all fail the \(L\) projection at tolerance \(10^{-6}\) in \(2\pi\alpha^{-1}\) units, regardless of the positive common fermion mass unit. From ordinal 7,004 on, the inherited bare Regge coefficient is \(b>1.0001657\). Nonnegative averaged vacuum curvature restricts the absolute induced Newton coefficient to less than \(4.4\times10^{-7}\). The averaged inverse Newton coefficient \(K\) is therefore strictly greater than \(1.00016526\) whenever finite. The proof is conditional on the specified model and uses a directed interval certificate for the numerical bounds. [Gauge inputs][gauge] · [Regge inputs][regge] · [Heat bound][heat] · [Certificate](certificate.json)

## Common normalization and averaging

Use the pinned central \(1\,\mathrm{TeV}\) couplings \((0.467453,0.63811,1.0583)\) in GUT-normalized \(U(1),SU(2),SU(3)\) order, and set \(g_{10}/g_5=1\). The height-only prescription is \(u(\gamma)=1-2/(4\gamma^2+1)\) for every positive actual ordinate, counted with analytic multiplicity throughout the critical strip. Both sources use \(\epsilon=E_3(u)\), the response of the nineteen-site Behrend shell with chord weights \((12/d)^3\) for squared chord distance \(d\). This response is distinct from the heat integrals \(E_j\) below. Both sources inherit the same one-loop \(g_{\rm low}(\epsilon)\), locking scale \(v(\epsilon)\), and bosonic spectrum. The split gauge calculation adds the coupled light SM displacement at that scale in the gauge equations. The inherited \(v\) is used in the bare and bosonic coefficients.

For the exact comparison, write \(Y_i=8\pi^2/g_i^2\) at the boundary, \(S\) for the shared scalar thresholds, \(h=(0,2,3)\), and \(d_i=Y_i-S_i+(35-h_i)/6\). Set \(L=(115,-333,218)\) and \(w=(5,3,-8)\). The old fit uses \(t_0=w\cdot d/67\) and
\[
 z=\frac{134}{7}\left[\frac5{16}\left(d_1-d_2-\frac{109}{15}t_0\right)-\log\epsilon\right]
   =\frac{L\cdot(Y-S)+2-804\log\epsilon}{42}.
\]
Its weak vector term and the split fit agree at \(g_{10}=g_5=2g_{\rm low}\). In the split fit the other vector components differ from the weak component by \((h_i-2)(-7z/2+1/6)\). Their \(w\) projection is \(63z-3\), giving \(t=\log(v/1000\,\mathrm{GeV})=t_0-(63/67)z\) in both fits. Both take \(g_{\rm low}=e^z/\sqrt2\). [Hierarchy fit][hierarchy] · [Split fit and light flow][joint]

For gravity take \(M_P=G_{\rm meas}^{-1/2}=1.22089\times10^{19}\,\mathrm{GeV}\). The same drawn \(\gamma\) fixes the clocks and the bare Einstein term
\[
 b(\gamma)=\frac{2\pi}{3\sqrt5/2}
       \left(\frac{v(\gamma)}{M_Pg_{\rm low}(\gamma)}\right)^2
       \left(\gamma^2+\frac{1823}{60}\right).
\]
This identification uses spacing \(1/v\) and tree color stiffness \(1/g_{\rm low}^2\) from the Regge prescription. Given the draw \((\gamma,x)\), take \(x=Q^2/M_P^2\) with the same nonnegative cutoff in both heat coefficients. The joint law can correlate \(x\) and \(\gamma\) arbitrarily. Use the parity-even one-loop local determinant through first order in external curvature, zero bare volume, and zero absolute tree vacuum energy. The prescription averages action coefficients, so \(K=\mathbb E b+\mathbb E K_{\rm ind}\), \(G_{\rm eff}=1/(M_P^2K)\), and \(\Lambda G_{\rm eff}=-\mathbb E B/(4\pi K^2)\) when \(K\) is finite and positive. The two gravity targets are therefore \(K=1\) and \(\mathbb E B\le0\). [Regge prescription][regge] · [Local action and signed field census][heat]

## Gauge exclusion through ordinal 7,003

The physical integer charges \((q_X,q_E,q_C)=(-4,6,1)\) act on the full six-dimensional \(R=\omega\) character of the pole-grounded shell. With \(\theta_d=\arccos(1-d/1734)\), use clocks \(a=(\theta_{724}-\theta_{244})\gamma\) and \(c=(\theta_{804}-\theta_{244})\gamma\) modulo \(2\pi\). The charge power includes both clock phases and the Berry sign on chord 200. The Laplacian minus sign is outside the charge power. Write \(A_q\) for the compressed Hermitian matrix and \(B_q=A_q(-a,-c)=TA_qT^{-1}\) for its reflected partner under the pinned antiunitary \(T\). The bridge has three Dirac copies in each of \((\bar 3,1)_{-2/3},(1,1)_1,(3,2)_{1/6}\). Their masses are a common positive unit times the positive eigenvalues of \(D_q=p(A_q)-p(B_q)\) with the independent 49-point monic cubic \(p\). [Physical matrices, selector and masses][gauge]

Both clock arms meet at the third orbit basis vector \(e\). The difference has the form \(A_q-B_q=USU^\dagger\) with \(U=[e,(A_q-B_q)e]\) and \(S\) exchanging the two columns. For \(p(t)=t^3+c_2t^2+c_1t+c_0\), telescoping gives
\[
 D_q=K_A
 \begin{pmatrix}
 c_1S&c_2S&S\\ c_2S&S&0\\ S&0&0
 \end{pmatrix}K_B^\dagger,\qquad
 K_M=[U,MU,M^2U].
\]
Expanding \(B_q=A_q-USU^\dagger\) shows that the \(j\)-th block of \(K_B-K_A\) lies in the span of the preceding blocks of \(K_A\). The change of columns is unit triangular and the displayed middle matrix has determinant \(-1\). Thus \(\det D_q=-|\det K_A|^2\). The relation \(TD_qT^{-1}=-D_q\) pairs the positive and negative eigenvalues. When \(F_q=(\sqrt3-i)\det K_A/2\) is nonzero, the product of the three positive eigenvalues is \(|F_q|\). All real monic cubics of these same matrices therefore give the same geometric mean per sector and the same logarithmic threshold projections. The individual eigenvalues and the physical mass window depend on \(p\). The identity uses degree three, the given rank-two clock support, and the reflected matrices. [Krylov determinant and signed phase][selector] · [Mass-window comparison][gauge]

Let \(m_j\) denote the geometric mean mass in sector \(j\), and \(k_j=\log(v/m_j)\). With Dirac indices \(I\) and the unsplit reference \(m_E^{(0)}=m_C^{(0)}=\epsilon m_X^{(0)}\), the residual vector is \(H=4I(k-k^{(0)})-\delta\), where \(\delta=Y^{\rm coupled}(v)-Y^{\rm one\,loop}(v)\) is the upward light displacement. In this convention
\[
 I=\begin{pmatrix}4/5&3/5&1/10\\0&0&3/2\\1/2&0&1\end{pmatrix},
 \qquad
 L\cdot H=804(r-\log R_{\rm eff}),\qquad
 w\cdot H=12\log(m_C/m_E)-w\cdot\delta,
\]
\[
 r=-\log\epsilon-\frac{L\cdot\delta}{804},\qquad
 \log R_{\rm eff}
   =\frac{67\log|F_X|+23\log|F_E|-90\log|F_C|}{201}.
\]
The equal row sums of \(I\) and the zero sums of \(L,w\) cancel the common mass unit in both projections. Requiring \(|L\cdot H|,|w\cdot H|\le10^{-6}\) is weaker than also requiring the absolute gauge component and each mass-window check. Each height may choose its own unit in this exclusion. [Signed residual and tolerance][gauge]

The archived intervals are \([k,k+1]2^{-48}\). The checker verifies the full archive SHA-256 and isolates the first 7,004 roots afresh with FLINT. The ordered disjoint intervals each contain a critical-line root. Full-strip counts \(N(7267.02)=7002,\ N(7267.5)=7003,\ N(7267.86)=7004\) establish completeness and the adjacency across the split, including multiplicity. The height-only tail uses real ordinates, so the calculation requires no hypothesis about the real parts of later zeros. [Archived dyadics][archive] · [Archive verification][archive-proof]

The replay constructs \(K_A\) directly from the 49-point selector matrices and encloses all three determinants at each of the first 7,003 heights, using the tighter FLINT enclosures inside the archived cells. Every determinant is certified nonzero. The unique maximum of \(\log R_{\rm eff}\) occurs at ordinal 4,847 and lies in \([8.163897080835,8.163897080836]\). A single interval encloses all prefix responses using the monotone rational \(\epsilon(u)\); the coupled flow uses 2,048 Taylor steps and an interval final step covering the whole matching time range. The resulting uniform enclosure is \(r\in[8.947318908545,8.947318928633]\), so \(L\cdot H>629.871149\) at every height in the prefix. The \(L\) projection alone rejects exactly 7,003 heights, leaving zero undecided and zero passing both projections in that prefix. [Directed endpoints](certificate.json) · [Offline checker](replay.py)

## Gravity bound on the remaining support

At fixed inputs \(v/g_{\rm low}\) is a positive constant times \(\epsilon^{260/7}\). The exact rational response has a strictly positive derivative and a nonzero denominator on \([0,1]\). Hence \(b(\gamma)\) is strictly increasing on the positive heights considered. At ordinal 7,004 the bare coefficient is already \(b_{7004}>1.0001657\). A law concentrated on individually gauge-passing heights therefore has \(\mathbb E b>1.0001657\), with \(+\infty\) allowed. [Monotonicity and adjacent heights][regge] · [Recomputed endpoint](certificate.json)

In the signed census there are 299 real scalars, 12 unbroken gauge generators, 111 massive vectors, 45 Weyl components and 30 Dirac components. Write \(g_i,\alpha_i\) for the volume and Einstein weights of each component and \(z_i=m_i^2/M_P^2\). With the proper-time integrals \(E_j(y)=\int_1^\infty e^{-yt}t^{-j}\,dt\), the heat coefficients are
\[
 B=x^2\sum_i g_i E_3(z_i/x),\qquad
 K_{\rm ind}=\frac{x}{2\pi}\sum_i\alpha_i E_2(z_i/x).
\]
They extend by zero at \(x=0\). The positive and negative volume weight magnitudes are \(656,210\), and the positive and negative Einstein weight magnitudes are \(404/6,381/6\). Using \(0\le E_2(y)\le1\) and \(0\le1/2-E_3(y)\le y\) gives
\[
 B\ge223x^2-D_*x,\qquad |K_{\rm ind}|\le\frac{404}{12\pi}x,
\]
where \(D_*<8.973\times10^{-6}\) bounds the positive-volume mass trace. The trace before taking a uniform cap is \([1506+3(72g_5^2+99g_{10}^2)](v/M_P)^2\). These inequalities hold pointwise for any nonnegative fermion masses within the census. In particular, splitting the nine bridge masses preserves the 30 Dirac components and the heat bound. [Bosonic trace and fermion-independent bound][heat]

Since \(223x^2-D_*x\) has bounded negative part and is bounded below by \((223/2)x^2-D_*^2/446\), \(\mathbb E B\le0\) forces \(\mathbb E x^2<\infty\). Jensen's inequality gives \(223(\mathbb E x)^2\le D_*\mathbb E x\), hence \(|\mathbb E K_{\rm ind}|<4.4\times10^{-7}\). This argument uses pointwise bounds and holds under conditional cutoff laws of arbitrary shape. If \(\mathbb E b\) is infinite, the induced term is finite and \(K\) cannot equal \(1\). If \(\mathbb E b\) is finite, then \(K>1.00016526>1\). This proves the exclusion even at zero averaged vacuum curvature. The earlier Regge proof treats each ordinate separately with its original spectrum. The prime-window proof treats two fixed ordinate marginals. Here the ordinate marginal is arbitrary subject to almost-sure gauge passage, and the support restriction keeps every allowed bare coefficient above one. [Pointwise Regge result][regge] · [Prime-window result][heat]

## Scope for the four original questions

1. **Gauge thresholds and Higgs calibration.** This certifies failure of one necessary gauge projection throughout a finite prefix in the pinned scheme. Selection of the spectrum and thresholds from the microscopic action, scheme-consistent heavy and mixed higher-order matching, and the electroweak scale and Higgs quartic remain to be derived.
2. **Interacting chiral operator and three families.** The field census and the three heavy copies enter as inputs. A four-dimensional interacting Weyl operator and measure, mirror exclusion, and a unique three-family mechanism remain to be derived.
3. **Yukawas, flavor and proton decay.** The threshold test uses geometric means of bridge masses. The gravity bound permits arbitrary nonnegative fermion masses within the fixed census. Light Yukawas and mixing, the neutrino operator, and the dimension-six baryon-violating coefficient or an exact selection rule remain to be derived.
4. **Gravity and cosmological constant.** This excludes the joint coefficient calibration under individual gauge passage and the stated bare term, central inputs, common proper-time regulator and local truncation. A microscopic justification of the sampled backgrounds, coefficients and averaging prescription, curvature control at a saddle, and Lorentzian helicity-two propagation and vacuum normalization remain to be derived. [Original questions][questions]

The result is a conditional written proof with directed certificates. Its scope requires gauge passage at each sampled height, action-coefficient averaging, the fixed Regge term, zero bare and absolute tree volume terms, and the stated signed heat census. A prescription that averages gauge residuals or metric responses, varies the reference scale or central inputs, changes the bare terms or curvature couplings, or depends on the zero's real part would require its own derivation. The count of complete solutions from one microscopic action remains **0/4**.

## Replay

Use Python 3.12.13, python-flint 0.9.0 (FLINT 3.6.0), NumPy 2.5.4 and SymPy 1.14.0. From this directory in a Git checkout with the pinned commit objects and blobs available locally, run

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

The default input mode uses local Git with lazy fetching disabled, verifies each immutable input by SHA-256, and re-isolates the prefix and its successor. With a checkout missing historical objects, `python3 -B replay.py --download` retrieves the same pinned bytes from GitHub. Certificate intervals use outward integer endpoints at the powers of ten given in their keys. The three enclosure fields in the nested heat model use units of \(10^{-15}\). [Replay](replay.py) · [Expected certificate](certificate.json)

[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/README.md
[joint]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a755b4f6286576ebefb19c9dafa68983c4b4001/experiments/ch39-omega-research/standalone/ch39-cubic-joint-gauge-root/replay.py
[hierarchy]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/replay/ch39-shell-zero-mass-hierarchy.py
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[archive]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/heights.u64be
[archive-proof]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/verify_heights.py
[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge/README.md
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
