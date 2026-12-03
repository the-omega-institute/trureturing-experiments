# Equal one-loop gauge logarithms and different gravitational coefficients on the cubic shell

At the first actual Riemann zero, the same grounded nineteen-site shell and split locking tower admit the two mass choices \(f(s)=s^3\) and \(f(s)=s^3+s\). Each physical charge \((-4,1,6)\) has three positive mass directions under both choices. All three fermionic one-loop matching logarithms agree exactly. With the same scale and proper-time cutoff, the signed mass-squared moment, the absolute one-loop vacuum density, and the induced Einstein coefficient differ. The evidence consists of a finite-dimensional written proof and directed interval certificates. [Machine certificate](certificate.json) · [Independent replay](replay.py)

## Shell and mass operator

Take nonnegative integer sites \(x\) with \(\lVert x\rVert^2=867\), unit links for squared chord \(d\le804\), and ground the pole \((17,17,17)\) with full graph degrees. Use the Berry sign and oriented row convention of the fixed grounded-family calculation. Raise the whole unit edge transport, including the arc clock, to the charge \(q\). In particular the sign on chord \(200\) is inside that power. For the two clock edges the angles are \(\gamma(\theta_d-\theta_{244})\), with \(\theta_d=\arccos(1-d/1734)\) and \(\gamma\) the same actual ordinate in all charges. The row convention here puts the positive clock exponent in the ascending row-column entry. The earlier density calculation places the same link in the transposed entry. Transposing the full Hermitian matrix exchanges the two conjugate rotation characters. The replay reproduces both published \(q=1\) determinant intervals with their respective conventions. All three-charge numbers below use the grounded-family convention. [Grounded-family pin][family] · [Density pin][density] · [Charged transport prescription][charged]

Let \(R\) cyclically permute coordinates and \(T=JK\), where \(J\) swaps the first two coordinates and \(K\) is site conjugation. Rotations preserve every directed link. The swap preserves the clock traversal and conjugates the Berry factor. The same statements hold after taking any integer power of the link. The antiunitary \(T\) is an involution, \(TRT^{-1}=R^{-1}\), and it preserves the full six-dimensional \(R=\omega=e^{2\pi i/3}\) space. Write \(A=H_q|_\omega\), \(B=TAT^{-1}\), and \(D_k=A^k-B^k\). The common mass rule takes the three positive eigenvalues of \(D_f=D_3+uD_2+vD_1\), multiplied by one common mass unit \(M>0\). The negative partners certify the spectrum and are excluded from the physical Dirac count by this specified mass rule. [Grounded-family pin][family]

## Krylov determinant and gauge matching

All twelve clock edges meet the common three-site orbit of \((13,13,23)\) and connect it with other orbits. The remaining links cancel in \(A-B\). Hence with \(e\) the common orbit's unit character vector and \(w=(A-B)e\), one has
\[
A-B=USU^\dagger,\qquad U=[e,w],\qquad S=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
The Hermitian difference is supported on that orbit's row and column and its diagonal there vanishes, which proves the factorization. Define \(C_A=[U,AU,A^2U]\), \(C_B=[U,BU,B^2U]\). Since \(B=A-USU^\dagger\), replacing successive \(B\)-powers by \(A\)-powers gives \(C_B=C_AF\) with \(F\) block upper triangular and diagonal blocks \(I_2\). Telescoping \(A^k-B^k=\sum_{j=0}^{k-1} A^j(A-B)B^{k-1-j}\) yields
\[
D_f=C_A\begin{pmatrix}vS&uS&S\\uS&S&0\\S&0&0\end{pmatrix}C_B^\dagger,
\qquad
\det D_f=-|\det C_A|^2.
\]
Reversing the columns in blocks of size two has sign \(+1\) and gives three diagonal blocks \(S\), with \(\det S=-1\). The same image factorization bounds the rank of a degree-\(k\) difference by \(2k\). Thus three positive directions require degree at least three in this class. Every monic cubic meets that minimum when the determinant is nonzero. Since \(TD_fT^{-1}=-D_f\), the eigenvalues then occur in three nonzero pairs \(\pm\lambda_i\). In particular
\[
\prod_{i=1}^3 m_{qi}=M^3\sqrt{-\det D_f}=M^3|\det C_A|.
\]
The first-zero certificate gives the determinants for \(q=-4,1,6\) in \((-8.936830,-8.936829)\), \((-4.074227,-4.074226)\times10^{-6}\), and \((-128.985456,-128.985455)\), respectively. The identity itself holds at any height and its count and logarithmic consequences apply wherever all occupied blocks are nonsingular. [Machine certificate](certificate.json)

The source locking representations \((\bar 3,1)_{-2/3}\), \((3,2)_{1/6}\), and \((1,1)_1\) have dimensions \(d_q=3,6,1\) and indices \(I_q=(4/5,0,1/2),(1/10,3/2,1),(3/5,0,0)\) in \(U(1),SU(2),SU(3)\) order. Each of the three positive directions carries the same representation in its block. This gives \(9+18+3=30\) Dirac components. In the pinned low-side convention for \(2\pi\alpha^{-1}\), the complete heavy fermionic one-loop logarithmic vector at common scale \(\mu\) is
\[
F(\mu)=\frac43\sum_q I_q\left[3\log(\mu/M)-\tfrac12\log(-\det D_f)\right].
\]
Representation dimensions already enter the indices. The light, bosonic and mass-independent matching data are fixed. At \(\mu=M\) the vector is approximately \((-2.284587706,12.410829670,7.543826140)\). This all-cubic identity is for matching with the same fields integrated out. Both checked endpoints place all bridge masses above \(1\,\mathrm{TeV}\). A matching prescription with a changing active spectrum, individual threshold locations, momentum-dependent amplitudes or higher-loop terms has additional mass information. The common split effective ratio is about \(30.6188743\), whereas the original Q1 benchmark at this height requires about \(21698.4758\) at the same gauge and boson inputs. [Locking weights and reference matching][bridge] · [Machine certificate](certificate.json)

If a scalar insertion \(h\) deforms these mass blocks coherently and stays within the same polynomial class at fixed gauge background, write the positive leading coefficient as \(c(h)\) and mass unit as \(M(h)\). With \(A,B\) held fixed, the determinant argument gives \(\prod_i m_{qi}(h)=[M(h)c(h)]^3|\det C_A|\). The first scalar derivative of the integrated log threshold therefore depends only on \(3\,\partial_h\log[M(h)c(h)]\) per block, with the stated representation weight and the sign of the chosen logarithm. The result assumes a fixed external source with representation weights common to the three copies and a smooth positive leading coefficient. A general Yukawa matrix or an independent curvature vertex need not obey that assumption.

## Spectral moment and proper-time readout

The mass-squared moment is \(\sum_i m_{qi}^2=M^2\operatorname{Tr}(D_f^2)/2\). Along \(u=0\) the normalized positive mass-squared sum changes by
\[
v\operatorname{Tr}(D_3D_1)+\tfrac12v^2\operatorname{Tr}(D_1^2).
\]
For eigenvalues \(a_i,b_j\) of \(A,B\) and respective orthonormal eigenvectors \(x_i,y_j\),
\[
\operatorname{Tr}(D_3D_1)=\sum_{ij}
|\langle x_i,y_j\rangle|^2(a_i-b_j)^2(a_i^2+a_i b_j+b_j^2).
\]
The squared factors with the same overlaps sum to \(\operatorname{Tr}(D_1^2)>0\) for \(A\ne B\). An unequal pair contributing to this sum has positive last factor. Both coefficients are therefore strictly positive in every certified charge, and the unsigned second moment increases strictly for \(v\ge0\). In the full signed tower the Dirac contributions have weight \(-4d_q\) per positive eigenvalue, so all three changes have the same negative sign.

For the absolute gravitational example use a smooth external Riemannian four-metric, the parity-even minimally coupled operators at the electroweak-symmetric stationary locking background, and a single proper-time lower cutoff \(s=Q^{-2}\), for \(Q=1.22089\times10^{19}\,\mathrm{GeV}\). Use \(M\) equal to the pinned Q1 cubic benchmark's locking scale at the same \(\gamma\), \(7.6057872858708887\times10^{14}\,\mathrm{GeV}\) to the displayed precision. The common high couplings are about \(1.239280487719\). The replay reconstructs this benchmark scale and coupling from the pinned formula and takes them as external inputs to both split towers. No gravitational measurement is used to solve for \(Q\). Set the bare volume and Einstein coefficients and the absolute tree potential at the vacuum to zero for this example. [Benchmark scale][scale] · [Matching formula][fit] · [Locking gravity prescription][gravity]

| Modes | Count | Signed \(a_0=g_i\) | Signed \(6a_2/R=6\alpha_i\) |
| --- | ---: | ---: | ---: |
| Real scalars, including the matched fundamental | \(299\) | \(1\) | \(1\) |
| Maxwell, ghosts included | \(12\) | \(2\) | \(-4\) |
| Massive vectors, Goldstones and ghosts included | \(111\) | \(3\) | \(-3\) |
| Light Weyl components | \(45\) | \(-2\) | \(1\) |
| Heavy Dirac components | \(30\) | \(-4\) | \(2\) |

The fixed scalar rows have \(288\) massive matrix modes, one massless phase, six massive real fundamental components and four massless ones. The vector rows include the broken orbit once. The signed weights are the parity-even contributions in background Feynman gauge. A minimal real scalar gives \((a_0,a_2/R)=(1,1/6)\). A one-form gives \((4,4/6-1)\). Subtract two scalar ghosts per gauge generator and add a scalar Goldstone for each massive generator. The Lichnerowicz \(R/4\) term gives the spinor's unsigned \(a_2/R=-1/3\) per Dirac component, with the fermion determinant supplying the minus sign. The Weyl entry is half the parity-even Dirac entry. These weights give \(\sum_i g_i=446\), \(\sum_i\alpha_i=23/6\). [Physical spectrum and weights][gravity] · [Heat-kernel conventions][heat]

Let \(E_j(z)=\int_1^\infty e^{-zt}t^{-j}\,dt\), \(S_0=\sum_i g_i E_3(m_i^2/Q^2)\), and \(S_R=\sum_i\alpha_i E_2(m_i^2/Q^2)\). In the proper-time representation of the one-loop determinant, the zero-curvature heat trace per four-volume has prefactor \((4\pi s)^{-2}\). With the loop sign \(-1/2\) multiplying the signed trace integral, the local Euclidean density through linear curvature is \(\rho_{\mathrm{loop}}-R G^{-1}_{\mathrm{ind}}/(16\pi)\), where
\[
\rho_{\mathrm{loop}}/Q^4=-S_0/(32\pi^2),\qquad G^{-1}_{\mathrm{ind}}/Q^2=S_R/(2\pi).
\]
The signed mass-squared moment is \(-\frac{d}{ds}\sum_i g_i e^{-s m_i^2}\big|_{s=0}\). It is a distinct spectral observable. The gravitational coefficients use the stated integrals and, for curvature, a separate signed weight.

| Readout | \(u=0,v=0\), rounded | \(u=0,v=1\), rounded | Certified interval for second minus first |
| --- | ---: | ---: | ---: |
| \(\sum_i g_i m_i^2/M^2\) | \(-154706523.248725\) | \(-155162055.609831\) | \((-455532.361107,-455532.361106)\) |
| \(\rho_{\mathrm{loop}}/Q^4\) | \(-0.707876537248\) | \(-0.707881590103\) | \((-5.052856,-5.052855)\times10^{-6}\) |
| \(G^{-1}_{\mathrm{ind}}/Q^2\) | \(0.575768749356\) | \(0.575689733830\) | \((-7.901553,-7.901552)\times10^{-5}\) |

The fixed absolute prescription makes the loop density negative at both endpoints, with strictly greater magnitude at \(v=1\). A common finite volume counterterm preserves the difference of loop densities. Changing the absolute volume convention can change the total vacuum density. The local curvature coefficient requires the specified minimal kinetic and curvature operators, regulator, and bare action. Neither the spectral moment nor the absolute density establishes a spin-two propagator or a cosmological value. [Machine certificate](certificate.json) · [Bare action and curvature terms][gravity]

## What the original questions still require

Minimum polynomial degree, the shell symmetries, family count and all the fermionic one-loop matching logs leave \(u,v\) undetermined in this split mass ansatz. The pure monomial is a choice of rule, or the consequence of imposing exact cubic homogeneity in a fixed origin for the spectral variable. The cited action and data supply no variational rule for the lower coefficients. The literal earlier sextic locking Lagrangian ties the color–weak and weak–weak bridge masses through its shared coupling. The counterexample keeps its representations, multiplicities and bosonic background under the physical-charge split trial. Both cubic choices are in that one finite trial family. An action enforcing the original shared masses or otherwise fixing the mass operator must be analyzed with that constraint. [Original locking bridge][bridge] · [Split trial][split]

- **Q1.** The full integrated fermion logarithms lose the two polynomial parameters. Their common values at this zero fail the necessary projected one-loop benchmark condition. The same action still has to derive the heavy thresholds, two-loop crossing, Higgs mass and electroweak scale.
- **Q2.** The three positive internal directions survive every monic cubic at the certified zero. A four-dimensional interacting Weyl measure, mirror exclusion, and a topological three-family index still need a derivation.
- **Q3.** The restricted coherent derivative follows from the mass product. The flavor matrices, CP and mixing readouts, and proton selection rule still require a common-action derivation.
- **Q4.** The benchmark one-loop logarithms and count cannot identify the signed spectral moment or either fixed-regulator local coefficient. A microscopic mass selection principle, curvature operators and bare normalization, and a controlled Lorentzian graviton limit are still needed for the original gravitational predictions. [Original four questions][questions]

## Replay

Use Python 3 and \(\texttt{python-flint==0.9.0}\). The replay enumerates the exact integer shell, checks the directed link symmetries and common orbit, certifies the first positive zero by opposite Hardy signs and total strip counts \(0,1\), and computes both towers in 256-bit Arb/ACB arithmetic. It isolates all six eigenvalues in each tested block and compares determinant, mass product, trace and the full vector of logarithms. It then bounds the signed moment and regulated coefficients. Every JSON interval is a closed pair of decimal integers with a common power-of-ten denominator supplied in the third field. The proof of equality for all real \(u,v\) is the factorization above.

~~~sh
python3 -B replay.py | diff -u certificate.json -
~~~

[family]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-magnetic-cubic-family-index.md
[density]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-cubic-signature-density.md
[charged]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/standalone/ch39-first-clock-power/replay.py
[bridge]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[split]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/standalone/ch39-prime19-annealed-gauge/README.md
[scale]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[fit]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-shell-zero-mass-hierarchy.py
[gravity]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[heat]: https://arxiv.org/abs/hep-th/0306138
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/README.md#L13-L19
