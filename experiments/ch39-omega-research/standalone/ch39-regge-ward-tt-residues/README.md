# Flat Regge displacement identities and the two soft TT residues

The pinned bare Regge curvature term has four exact displacement null directions on a flat, fixed-boundary vertex star. The periodic continuation of the same local Hessian gives a soft static density coefficient of \(10/b(\gamma)\) and a soft pole residue of \(20/b(\gamma)\) for each of the two unit transverse-traceless (TT) polarizations, with a common prescribed linear source pairing. These are model-conditional written derivations with an exact algebraic replay and a directed interval check at the first actual Riemann zero. [Native cell][cell] · [Midpoint symbol][symbol] · [Bare normalization][bare]

## Fixed-boundary Ward identities

Use \(g=I-\mathbf1\mathbf1^\mathsf T/5\) and the 24 monotone unit coordinate chains per lattice cell. Translate each chain so that each of its five vertices in turn is the central vertex \(o\). The resulting star has 120 simplices, 30 free squared lengths \(q_{oa}\), and 150 interior hinges. The hinge types are 90 with four angles \(\pi/2\) and 60 with six angles \(\pi/3\). Write \(R=\sum_h A_h\varepsilon_h\), with deficits \(2\pi-\sum_{\sigma\supset h}\theta_{\sigma h}\) in the interior and exterior angles \(\pi-\sum_{\sigma\supset h}\theta_{\sigma h}\) on the boundary.

Moving \(o\) to \(tX\) for small \(t\) keeps the triangulation flat with the same outer boundary. The Euclidean Schläfli identity cancels \(\sum_h A_h\,d\varepsilon_h\), and the boundary areas have zero variation in the independent free lengths. The interior gradient is therefore \(\sum_{h\ {\rm interior}}\varepsilon_h\nabla A_h=0\) throughout the displacement family. Differentiating this full gradient gives \(HD=0\), where \(H=R''\) in squared lengths and \((DX)_{oa}=-2a^\mathsf T gX\). Symmetry gives \(D^\mathsf T H=0\). Exact assembly gives \(\operatorname{rank}H=26\) and \(\operatorname{rank}D=4\), so these displacements span the kernel. [Native simplex geometry][cell]

Hinge-dependent weights change the cancellation. Fix \(w_v=1+(x_v)_1/2\) at the reference vertices, and multiply each interior or boundary hinge term by the arithmetic mean \(\mu_h\) of its three vertex weights. The weighted action \(R_w\) is stationary at the reference point in all 30 free lengths, but has the mixed derivative
\[
 (H_wD e_1)_{(o,e_1)}=-\sqrt5/5 .
\]
For the replay, let \(N=BG^{-1}B^\mathsf T\), with \(G\) the squared-length Gram matrix of one simplex and \(B\) the rows \((-1,-1,-1,-1)\) and \(I_4\). For hinge-opposite vertices \(i,j\) put \(p=N_{ii}N_{jj}\) and \(c=-N_{ij}\). Along the flat family, each simplex contributes \(\mu_h A_h(c_e-cp_e/(2p))/\sqrt{p-c^2}\) to the weighted gradient in edge direction \(e\). The replay differentiates this expression along the displacement using \(dG^{-1}=-G^{-1}(dG)G^{-1}\) and sums the exact terms. The result detects the failure of a null direction even though \(R_w\) is constant along the flat displacement family itself. [Exact replay](replay.py)

## Periodic symbol and conserved sources

Use the source convention \(K(k)=-H_{\rm Bloch}(k)/\sqrt5\) for \(R\). Multiply \(K\) by \(b(\gamma)>0\) for the normalized bare kinetic term. The replay assembles \(K\) using the same simplex Hessian as the star. It checks the exact midpoint Fourier Ward identity with generator proportional to \(m^\mathsf T gX\sin(k\cdot m/2)\) on an edge of step \(m\). At \(k=0\), the ten independent modes \(h\mapsto(m^\mathsf T h m)_m\) form the kernel. The complementary block is invertible. The midpoint symbol is even, so the mixed block starts at order \(k^2\) and its Schur complement changes the metric principal symbol at order \(k^4\). [Flat cell][cell] · [Midpoint gauge identity][symbol]

With \(k^\sharp=g^{-1}k\), \(p_E^2=k^\mathsf Tg^{-1}k\), and \(F(h)=hk^\sharp-k\,\operatorname{tr}_g(h)/2\), adding \(2 F(h)^\mathsf T g^{-1}F(h)/20\) to the quadratic Hessian form in this normalization gives
\[
 \frac{p_E^2}{20}\left(h:h-\tfrac12(\operatorname{tr}_g h)^2\right)
\]
at leading order. The replay verifies all homogeneous quadratic coefficients by evaluating at the four coordinate vectors and their six pairwise sums. Trace reversal \(h\mapsto h-g\,\operatorname{tr}_g(h)/2\) is an involution in four dimensions. The inverse for conserved sources at leading order is thus \(20[T:S-\operatorname{tr}T\,\operatorname{tr}S/2]/(b(\gamma)p_E^2)\) in the common unit pairing. For small real Euclidean \(k\), the exact gauge directions differ from their linear form by \(O(|k|^3)\), and projecting a bounded continuum conserved source onto the exact conserved space changes the normalized source by \(O(|k|^2)\). [Conserved-source calculation][conserved]

Under the standard Wick continuation of this leading symbol, take \(\eta=\operatorname{diag}(-1,1,1,1)\) and null direction \(n=(1,0,0,1)\). In two orthonormal transverse directions \(x,y\), the unit tensors \(E_+=(xx^\mathsf T-yy^\mathsf T)/\sqrt2\) and \(E_\times=(xy^\mathsf T+yx^\mathsf T)/\sqrt2\) give residue \((20/b)I_2\) in the TT basis. The numerator on a real null-conserved source is \((T^{11}-T^{22})^2/2+2(T^{12})^2\), so the residue is positive semidefinite of rank two. In particular the three probes \(E_++nn^\mathsf T,\ E_++nx^\mathsf T+xn^\mathsf T,\ E_\times\) give \((20/b)\left[\begin{smallmatrix}1&1&0\\1&1&0\\0&0&1\end{smallmatrix}\right]\). The static unit density contraction is \(1/2\), yielding \(q^2 C_{\rho\rho}(0,q)\to10/b\). These are source-normalized coefficients in lattice units. [Conserved-source calculation][conserved]

There is also an exact pole check for the cross polarization on the paired line \(k=(t+s,t+s,t-s,t-s)\). Set \(q=2s\), \(\omega_E=\sqrt{20}\,t\), \(T=2\cos t\), and \(V=2\cos s\). The cross edge mode is an exact eigenvector with eigenvalue
\[
 K_\times=(12-2T^2-TV)/20=(r_+-T)(T-r_-)/10,
 \qquad r_\pm=(-V\pm\sqrt{V^2+96})/4 .
\]
The unit stress source gives \(1/(2bK_\times)\). For \(r_+=2\cosh E\), the coefficient of \((\omega_E^2+20E^2)^{-1}\) is \(100E/[b(r_+-r_-)\sinh E]\), equal to \((20-q^2/15+O(q^4))/b\). The plus result above uses the Wick-continued principal tensor symbol. The finite cross branch is for this direction and this root. [Transfer roots][transfer]

## Actual ordinates and common-action scope

Let \(b(\gamma)=\frac{4\pi}{3\sqrt5}(v/(M_Pg_{\rm low}))^2(\gamma^2+1823/60)\) with the pinned cubic shell response and central matching. The geometry-independent laws have masses proportional to \(W=\operatorname{sinc}^4((\gamma-1024)/128)+\operatorname{sinc}^4((\gamma+1024)/128)\) and \(WP_{19}\), where \(P_{19}=(145+17\cos(\gamma\log 19))/162\) is the pinned return from the nineteen-point Behrend shell. The two sinc terms have no common zero, and \(P_{19}\ge64/81\). The pinned uniform bounds on the bare factor give \(b\) positive and of order \(\gamma^2\). The positive zero count \(O(T\log T)\) and \(W=O(\gamma^{-4})\) then give finite positive moments \(\mathbb E b\) and \(\mathbb E(1/b)\) under both laws. The offline replay verifies the first dyadic ordinate box by fresh FLINT isolation and full-strip counts at 13 and 15. It uses the published bare-factor enclosure for \(\gamma\ge14\) and gives \(b(\gamma_1)\in(4.3582,4.3584)\times10^{-6}\) and \(20/b(\gamma_1)\in(4{,}588{,}950,4{,}588{,}980)\). [Fixed laws and tail bounds][weights] · [Published factor enclosure][factor] · [Replay certificate](certificate.json)

Averaging the bare action multiplies its Hessian by \(\mathbb E b\), preserving its linear Ward identities and the weighted counterexample under their respective fixed geometry rules. Averaging the source responses pointwise multiplies the soft coefficients by \(\mathbb E(1/b)\). Either prescription preserves the factor of two if applied coherently to both channels. Combining a static coefficient \(10/\mathbb E b\) with TT residues \(20\mathbb E(1/b)\) breaks that relation by strict Jensen for nonconstant \(b\).

These are Q4 checks on the flat free bare model. Q4 still needs a derivation of the conserved matter stress vertices and their common absolute normalization from the microscopic action, a Ward-compatible treatment of local couplings and induced terms, the interacting Lorentzian limit and curved equations, and a non-circular Newton and vacuum prediction. Q1 still needs the microscopic gauge and Higgs thresholds and scales, Q2 the interacting chiral operator and three-family selection, and Q3 the light flavor and neutrino data and proton operator or exact selection rule. The count of complete answers from one action without fitting remains \(0/4\). [Original four questions][questions] · [Related signed gauge and gravity obstruction][signed]

## Replay

Run from this directory with Python 3.12, SymPy 1.14.0 and python-flint 0.9.0. The replay runs offline. It prints JSON after the exact checks and the directed interval assertions. The two integer intervals copied from the pinned ordinate and factor sources are recorded in the output.

~~~sh
python3 -B replay.py > reproduced.json && diff -u certificate.json reproduced.json
~~~

[cell]: https://github.com/the-omega-institute/trureturing-experiments/blob/27970dc57044b349b350fc509e24fb41fd0a951d/experiments/ch39-omega-research/replay/ch39-regge-flat-cell.py
[symbol]: https://github.com/the-omega-institute/trureturing-experiments/blob/27970dc57044b349b350fc509e24fb41fd0a951d/experiments/ch39-omega-research/replay/ch39-regge-fierz-pauli.py
[conserved]: https://github.com/the-omega-institute/trureturing-experiments/blob/27970dc57044b349b350fc509e24fb41fd0a951d/experiments/ch39-omega-research/replay/ch39-regge-conserved-source.py
[transfer]: https://github.com/the-omega-institute/trureturing-experiments/blob/27970dc57044b349b350fc509e24fb41fd0a951d/experiments/ch39-omega-research/replay/ch39-regge-cross-transfer.py
[bare]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[weights]: https://github.com/the-omega-institute/trureturing-experiments/blob/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge/README.md
[factor]: https://github.com/the-omega-institute/trureturing-experiments/blob/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates/certificate.json
[signed]: https://github.com/the-omega-institute/trureturing-experiments/blob/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
