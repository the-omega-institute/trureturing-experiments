# Physical Cartan masses and the Gaussian instability of the filtered rank-five reference

At the stationary \(+3\) reference of weighted energy \(1290\), the published product kinetic extension gives at least **36 real negative four-dimensional scalar modes** in the Cartan sector alone. At constant radius \(R=R_0 b\), their unresummed Gaussian determinant gives the lower bound
\[
 |\operatorname{Im}V_J|>1211.0486196\,R^{-4},
 \qquad
 |\operatorname{Im}V_E|>1211.0486196\, R_0^{-4} b^{-12}.
\]
The dimensionless coefficient exceeds \(194046.93\) times the rank-five fermion coefficient \(K R_0^4\) in the same fixed-shape radial model. The comparison is between coefficients of the same radial power \(y^3=b^{-12}\). The proof uses a written gauge and spectral argument and rational and Arb interval checks. [Filtered Hessian][hessian] · [Published kinetic extension][kinetic] · [Fermion radial analysis][radial]

## Kinetic extension and physical quotient

Use periodic internal coordinates, \(G_0=I_4-J_4/5\), steps \(d_1,\ldots,d_4\) the standard basis and \(d_5=-\sum_i d_i\). The five turn fluxes are \((u,v,-u-v,u,-u)\). Write \(\tau=2\pi\) and \(D=d-iA\) with Hermitian, radian-valued \(A\). The specified extension is local in the four external coordinates on the product. It weights **all** curvature components by \(B[A]=17I+C[A]^2\), where \(C\) is the sum of the ten \(N=169\) plaquette filters. It evaluates each path entirely inside \(X\) at the same external point, along the original marked sides \(d_i/13,d_j/13\). Thus the internal operator includes finite-path terms. The product dynamics is an input from the published extension of the internal Euclidean theory. For the radial comparison, retain these marked coordinate paths as the whole metric scales and freeze the coordinate connection, including harmonic twists. Keeping the lengths of the paths fixed in physical units while changing \(R\) would change the holonomies in \(B[A]\) and would require a new radial calculation. [Original Wilson paths and variation][paths] · [Product prescription and off-diagonal modes][kinetic]

Adopt the radial source's normalization with the ordinary fundamental trace, the displayed \(B[A]\) inserted inside it, and prefactor \(1/(4g_{8,F}^2)\) in the Euclidean action for the full contracted \(F_{MN}F^{MN}\). The internal volume is \(R^4/\sqrt5\), and \(F_{mn}=\tau f_{mn}\) with \(f\) measured in turns. Thus the classical Jordan potential is \(\tau^2 E_B/(2\sqrt5\,g_{8,F}^2)\), which at \(E_B=1290\) agrees with \(2580\pi^2/(\sqrt5\,g_{8,F}^2)\) in the source. The internal action of [the Hessian calculation][hessian] uses the common prefactor \(\tfrac12\) on the full contraction, and dividing its kinetic and potential by the same constant gives the convention here.

Let \(a\) be an internal turn-valued Hermitian adjoint one-form and \(q(x_{\rm ext})\) its real amplitude. Write \(H_B[a,a]=\partial_t^2 E_B[A_0+\tau t a]|_{0}\), where \(E_B\) is the unit-Haar energy in turns with the two-form norm a **single** sum of squared independent components. Use
\[
 W[a,a]=\int_X dx\,G_0^{mn}\operatorname{Re}\operatorname{tr}(B_0 a_m a_n),\qquad
 B_0=\operatorname{diag}(66,26,17,66,66).
\]
The corresponding bilinear color metric is induced by \(\mathcal B_0 a=(B_0a+aB_0)/2\). For a Hermitian off-diagonal pair its squared norm sums the two endpoint weights on the one complex amplitude. At the product background \(F_{\mu\nu}^0=F_{\mu m}^0=0\). The linear mixed curvature is \(\tau(\partial_\mu(qa_m)-D_m a_\mu)\) with \(a_\mu\) also in turns. Both orders \(\mu m\) and \(m\mu\) occur in the full contraction. \(B[A]\) therefore enters the quadratic four-dimensional kinetic term through \(B_0\) only. Its variations do enter \(H_B\). With \(a_\mu=0\) on the transverse scalar subspace the coefficient of \(\tfrac12(\partial q)^2\) is \(Z_J=\tau^2 R^2 W[a,a]/(\sqrt5\,g_{8,F}^2)\), and \(V_J''=\tau^2 H_B[a,a]/(2\sqrt5\,g_{8,F}^2)\). The canonically normalized amplitude is \(\sqrt{Z_J}\,q\) at fixed \(R\). Consequently
\[
 {\cal R}_J[a]=\frac{H_B[a,a]}{2R^2 W[a,a]} .
\]
The factor \(2\) in the denominator expresses the mixed-index contraction and the use of the Hessian as the second derivative of \(E_B\). The Haar-to-metric volume factor and the conversion from the turn-valued fluctuation to radians cancel in the quotient. [Hessian conventions][hessian] · [Flux and kinetic normalization][radial]

For the gauge constraint, use \(D_B^\dagger\), the adjoint of the internal background gauge derivative for the \(B_0\)-weighted inner products on zero- and one-forms. Since \(D B_0=0\), \(\mathcal B_0\) commutes with the background derivative and its ordinary adjoint. Thus the weighted slice is the ordinary background co-closed slice. After integration by parts the mixed term with \(a_\mu\) is proportional to \(D_B^\dagger a\). In Lorentzian signature the linear Gauss equation in the scalar sector with \(a_\mu=0\) reduces to \(D_B^\dagger \dot a=0\). A co-closed \(a=D\xi\) has \(W[a,a]=\langle \xi,D_B^\dagger D\xi\rangle_{B_0}=0\), hence \(a=0\). The gauge and Faddeev–Popov sectors have \(D_B^\dagger D\ge0\), with residual covariantly constant generators treated as zero modes of the gauge action. The co-closed nonzero Fourier modes used below have positive kinetic norm and survive the quotient. The background is stationary for diagonal variations by the root-angle calculation. Off-diagonal first variations vanish by invariance under the parallel diagonal gauge torus. Gauge invariance at this stationary point makes the Hessian annihilate pure gauge directions, and the same residual torus symmetry prevents mixing of the neutral Cartan block with charged roots. At quadratic order the Cartan blocks preserve each Fourier frequency because their Wilson variations are translation-invariant convolutions and the background coefficients are constant. All eigenvalue comparisons below can therefore be performed in finite transverse Fourier blocks. [Diagonal stationarity and filter response][hessian] · [Background gauge and root sectors][kinetic]

## Thirty-six modes in the filtered Cartan block

For the published test \(k=e^3\), \(a=(1,0,0,-1,0)(e^4-\tfrac12e^3)\sin(\tau k\cdot x)\), the unweighted squared Haar norm is \(3/2\) and \(W=99\). This gives the Rayleigh value \(R^2{\cal R}_J=H_B/198\) in \([-82.1011659057,-82.1011659056]\), or \({\cal R}_J/M_{{\rm KK},J}^2\in[-2.0796468270,-2.0796468269]\) for \(M_{{\rm KK},J}=\tau/R\). These are enclosures of the trial value giving an **upper** bound on an eigenvalue. The two-dimensional trace-free color plane supported on lines \(1,4,5\) gives the same quotient for every nonzero color in that plane. Indeed, these lines have the same weight and their equal or opposite flux produces identical Hessian operators since the second filter response is even. As a result this color plane is invariant under the transverse kinetic-normalized Cartan Hessian, including the trace-free constraint. The cosine and sine give separate real directions. [Original rational witness][hessian]

In five-step coordinates let \(K_i=k(d_i)\), \(s_i=v(d_i)\) for the polarization, and \(r=\operatorname{sinc}^2(\pi/13)\). The norms are Euclidean on the sum-zero subspace because \(\sum_i d_i d_i^{\mathsf T}=G_0^{-1}\). The nonzero \(u(d_i,d_j)\) are exactly the three faces supported in \(I=\{1,2,5\}\). The permutations of \(I\) and of its complement \(\{3,4\}\) preserve the equivalent test on the color plane. Explicitly choose \(K_p=1,K_n=-1\) for \(p\in\{3,4\},n\in I\), with all other \(K_i=0\). Take \(s_p=s_n=-1/2\), \(s_{p'}=1\) for the other \(p'\in\{3,4\}\), and zero elsewhere. Then \(K\cdot s=0\), \(\|s\|^2=3/2\), and the nonzero face variations occur on three zero-flux faces. The sum of their squared filtered amplitudes is \(2r+r^2\), the same as for the original witness. The six frequencies are distinct up to sign. The min–max principle gives at least four real eigenmodes per frequency with the trial upper bound, for a total of \(24\).

Now take \(k=e^3-e^4\), with \(K=(0,0,1,-1,0)\). Every co-closed \(s\) has \(s_3=s_4=t\) and \(\sum_{i\in I}s_i=-2t\). Each nonzero face variation belongs to a zero-flux face. The squared face response, weighted by the squared sinc factors, and the polarization norm are
\[
 S=2r\sum_{i\in I}s_i^2+4r^2t^2,\qquad
 \|s\|^2=\sum_{i\in I}s_i^2+2t^2 .
\]
The two-dimensional polarization subspace with \(t=0\) has \(S/\|s\|^2=2r\). Its orthogonal complement consists of \(s_i=-2t/3\) for \(i\in I\), and gives \(S/\|s\|^2=(4r+6r^2)/5\). Both forms are diagonal in this decomposition. The single-sum unfiltered curvature contraction is \(|K|^2\|s\|^2=2\|s\|^2\), and the filter response at the unit root is \(-4760\). Write
\[
 \mu(c)=\tau^2\!\left[2-\frac{21\cdot4760\,\tau^2}{66\cdot169^2}\,c\right].
\]
The mass values \(R^2 m_J^2=\mu(2r),\mu((4r+6r^2)/5)\) are exact on these two subspaces. Including the color and real Fourier factors, their respective real multiplicities from the displayed subspaces are 8 and 4. Their interval enclosures are \([-83.1448699154,-83.1448699153]\) and \([-81.2662026979,-81.2662026978]\). The first 24 modes have \(R^2 m_J^2\le\mu(c_w)\) with \(c_w=(2r+r^2)/(3/2)\). This Cartan calculation applies to the original twists and any constant flat twists of the same split reference. It gives a floor on the number of negative scalars and leaves the other filtered eigenvalues unspecified. The original trial changes a native plaquette trace on the graph, so the result concerns unrestricted smooth fluctuations at fixed action and topology, with no additional constraint fixing all graph reads. [Variation at fixed split topology][hessian] · [Interval replay](ch39-filtered-cartan-gaussian.json)

## Gaussian contribution and the fixed-rank-five fermion coefficient

For a physical real canonical scalar with \(m^2=-\mu_*^2<0\), the ordinary real Euclidean Gaussian integral diverges. Define its analytic continuation by \(\tfrac12\int d^4p/(2\pi)^4\log(p^2-\mu_*^2+i0)\). The negative argument occurs on the four-ball \(p^2<\mu_*^2\), and the common \(+i0\) branch gives \(\operatorname{Im}V=\mu_*^4/(64\pi)\). A common \(-i0\) prescription reverses the sign for all these modes. This discontinuity is determined by a finite momentum region and is independent of the ultraviolet subtraction with real local counterterms in the continuum determinant. All contributions from real negative scalars on the common branch have the same sign. A finite cutoff that removes some of the ball defines a different calculation. The physical scalar contribution established here is the instability of the unresummed quadratic expansion at the fixed reference. The nonlinear evolution, a resummed or backreacted potential, and a vacuum decay rate or lifetime require additional dynamics. [Published Gaussian prescription for the charged sector][kinetic]

At constant \(b\), \(g_E=b^4g_J\) gives \(Z_E=b^{-4}Z_J\) and \(V_E''=b^{-8}V_J''\). Hence \(m_E^2=b^{-4}m_J^2\), or geometric \(M_{{\rm KK},E}=\tau b^{-3}/R_0\), and the dimension-four imaginary part has the potential Weyl factor \(b^{-8}\). Thus the same coefficient
\[
 {\cal I}=\frac{24\mu(c_w)^2+8\mu(2r)^2+4\mu((4r+6r^2)/5)^2}{64\pi}
 \in [1211.0486196436,1211.0486196437]
\]
bounds \(R^4|\operatorname{Im}V_J|\) and \(R_0^4 b^{12}|\operatorname{Im}V_E|\) from below.

In the fixed-flux, fixed-shape radial source, the rank-five fermion with the 15 SM components and the specified periodic spin spectrum gives \(K=15\cdot29/(320\sqrt5\pi^4R_0^4)>0\). Its matched Einstein radial term is \(y^3(C+D\log y)\), \(D=K/2\). This coefficient uses matching at the fixed Jordan scale, with the matching term included when expressing the determinant at a fixed Einstein scale. In the same units the Gaussian bound is \(|\operatorname{Im}V_E|/(K y^3)>194046.93\), or \(|\operatorname{Im}V_E|/(D y^3)>388093.87\). The comparison uses the coefficient of the logarithm. The real value of the fermion term additionally depends on radius and finite matching. The conditional radial extrema depend on \(A,C\) and \(2Dy>B\) in the fermion-only radial model. Even positive curvature along that radial slice leaves the fixed-metric negative scalar block of the specified tree action. This comparison uses the tree scalar masses in the unresummed one-loop determinant. It does not compute the real bosonic potential, additional interaction or gravitational Hessians, or the absolute Newton normalization. [Fermion logarithm, matching and extrema][radial]

## Ordinary unfiltered Yang–Mills at actual zero 99,596

Take the separate ordinary-trace comparator with standard local product dynamics. Measure eigenvalues by \(m^2/M_{{\rm KK},J}^2\). The full-rank part of the fixed published negative spectrum has 66 real modes. Summing their squared dimensionless eigenvalues by root and weak-oscillator level gives \((1386-162\sqrt{45})/(2\pi^2)\). For the remaining 14 real modes use the three rank-two roots and the published rational height interval \([1252427438599,1252427438600]/2^{24}\) for zero 99,596. The replay propagates this whole interval through the two clocks and the three shifted momentum lattices, checks the complete negative momentum list, and sums the squares with twice the complex multiplicities. The dimensionless full sum and Gaussian magnitude are
\[
 \frac{\sum_{m^2<0}(m^2)^2}{M_{{\rm KK},J}^4}\in[17.5000906,17.5000908],\qquad
 \frac{|\operatorname{Im}V_J|}{M_{{\rm KK},J}^4}\in[0.087038310,0.087038312].
\]
The sum counts all 80 real negative scalars of the comparator at that zero. The filtered calculation uses the Cartan spectrum above and does not use this census as its own. [Ordinary-trace spectrum and zero certificate][ym] · [Interval replay](ch39-filtered-cartan-gaussian.json)

## Scope and replay

For Q2 the index-three reference has a continuous connection instability in a fixed topological sector with the original positive gauge kinetic metric. The index alone leaves the dynamical chiral generation and lattice measure questions open. For Q4 a fermion-only conditional radial minimum cannot give a stable Gaussian vacuum for this tree background once the specified gauge fluctuations are integrated. A real stabilized effective potential, absolute Newton scale and vacuum lifetime remain undetermined. Q1 and Q3 have no new derived observables here. The no-fit unified count remains \(0/4\). [Original four questions][questions]

The archived inputs are pinned by commit and SHA-256 in the certificate. Use Python 3 and python-flint. In a checkout, run the following from the replay directory.

~~~sh
python3 -B ch39-filtered-cartan-gaussian.py | diff -u ch39-filtered-cartan-gaussian.json -
~~~

The replay also runs directly from the public ZIP using Python's module loader. With the ZIP path on \(\texttt{PYTHONPATH}\), run \(\texttt{python3 -B -m ch39-filtered-cartan-gaussian}\). The script cross-checks the published rational witness by Arb, the transverse norms by two metric contractions, and the new exact-mode formulas by the explicit face and polarization forms. The original fixed Hessian, radial source, and ordinary Yang–Mills certificates were also replayed byte for byte. [Program](ch39-filtered-cartan-gaussian.py) · [Certificate](ch39-filtered-cartan-gaussian.json) · [Archive](../ch39-omega-math-replay.zip)

[hessian]: https://github.com/the-omega-institute/trureturing-experiments/blob/fbe472eed32833ec748b38b681cdede4dc8debe9/experiments/ch39-omega-research/replay/ch39-filtered-diagonal-hessian.md
[kinetic]: https://github.com/the-omega-institute/trureturing-experiments/blob/1b3e0270eb3f6a1be71e541f719614968c5e8491/experiments/ch39-omega-research/replay/ch39-rank-five-dynamical-wilson-boson.md
[paths]: https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/ch39-native-plaquette-finite-wilson-flavor-kinetic.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/62937875bde841108d52aab15ed10d4bc4c8763a/experiments/ch39-omega-research/replay/ch39-one-loop-radial-curvature.md
[ym]: https://github.com/the-omega-institute/trureturing-experiments/blob/d4a8ec186a6f0f0e3e9b7e241eae938fbfff8795/experiments/ch39-omega-research/replay/ch39-rank-five-local-ym-morse.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/d9cf471af3eeb2744bc432a4082ffd94cde235dc/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
