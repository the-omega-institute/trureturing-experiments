# Gauge, free fermions, flavor and gravity on the same oriented cubic shell

At the first positive Riemann zeta zero, use one oriented nineteen-site shell, the same signed charge transport for every sector, and compare \(f(s)=s^3\) with \(f(s)=s^3+s\). Both give three positive internal directions for each of the five Standard Model all-left charges. In the specified split Dirac tower the complete integrated fermionic one-loop logs agree, with \(R_{\rm eff}\simeq42.7231737841\). The directed single-insertion quark Yukawas on the same three arithmetic light lines also agree. The common proper-time prescription gives different vacuum and Einstein coefficients. These are finite-model results with written proofs and outward interval certificates. The original four-question count is **0/4**. [Replay](replay.py) · [Certificate](certificate.json) · [Original questions][questions]

## Shell, orientation and spectrum

Use the nonnegative integer points of squared norm \(867\), unit undirected links of squared chord \(d\le804\), and ground \((17,17,17)\) keeping full degrees. On a directed link \(i\to j\) let \(U_{i\to j}\) be the original signed unit Berry factor times the two clock factors with their traversal signs. The clock angle for \(d=724,804\) is \(\gamma[\arccos(1-d/1734)-\arccos(1-244/1734)]\). Put \(-U_{i\to j}^{\,q}\) in \(H_q[j,i]\), including the chord-200 sign inside the power, with \(q=6Y\). The single \(\gamma=\gamma_1=14.13472514173469\ldots\) is isolated by opposite Hardy signs and total strip counts \(0,1\). The two pinned constructions produce the same restrictions at both \(\gamma_1\) and \(-\gamma_1\) in this orientation. The grounded quadratic form is a sum of charged squared edge differences plus \(\|x\|^2\), since every remaining site meets the pole. Thus \(H_q\ge I\). The least eigenvalue of the \(q=1\) restriction here is about \(8.290243555\). [Grounded shell and benchmark replay][gravity] · [Independent hopping and arithmetic-frame source][yukawa]

Fix \(R(x,y,z)=(y,z,x)\), \(\omega=e^{2\pi i/3}\) and the six-dimensional \(R=\omega\) restriction. With \(J\) exchanging the first two coordinates and \(K\) complex conjugation, \(T=JK\) is an antiunitary involution preserving this character. The exact edge symmetries give \(B_q=T A_q T^{-1}=H_q(-\gamma_1)|_\omega\) for \(A_q=H_q(\gamma_1)|_\omega\). Transposing the full site matrices with \(R\) fixed swaps the two conjugate characters since \(R\) is real, and leaves \(T\) compatible with complex conjugation. The ascending row-column convention used for the main rows of the grounded-family and gauge–gravity papers therefore evaluates a different character's spectrum. In particular, the \(q=1\) determinant lies in \((-4.074227,-4.074226)10^{-6}\) there and in \((-1.094595,-1.094594)10^{-6}\) in the destination-row convention used here. The replay computes both for all five charges. All subsequent values use destination rows. [Grounded-family convention][family] · [Density convention and proof][density] · [Gauge convention][gauge] · [49-angle convention][selector]

Set \(D_k=A_q^k-B_q^k\) and \(D_f=D_3+uD_2+vD_1\) for a real monic cubic \(f(s)=s^3+us^2+vs\) up to a constant. All twelve clock edges join the common orbit of \((13,13,23)\) to other orbits. The difference has only its row and column and vanishes on the diagonal. Writing \(e\) for its character coordinate, \(U=[e,D_1e]\) and \(S=\begin{psmallmatrix}0&1\\1&0\end{psmallmatrix}\) gives \(D_1=USU^\dagger\). Telescoping the differences gives \(D_f=C_A L C_B^\dagger\), where \(C_A=[U,A_qU,A_q^2U]\), \(C_B=[U,B_qU,B_q^2U]\) and
\[
L=\begin{pmatrix}vS&uS&S\\uS&S&0\\S&0&0\end{pmatrix}.
\]
The block permutation in \(L\) has positive sign, giving \(\det L=(\det S)^3=-1\). Replacing \(A_q\) by \(B_q=A_q-USU^\dagger\) in the Krylov columns is block triangular with identity diagonal blocks. Thus \(\det D_f=-|\det C_A|^2\), and the same telescoping bounds rank by \(2k\) for degree \(k\). Also \(TD_fT^{-1}=-D_f\). The five nonzero destination-row determinants through the certified zero give exactly three positive and three negative directions for every monic cubic. For \(q=1\) the positive values for the two examples are approximately \((1.88735\cdot10^{-5},0.0510667,1085.5155)\) and \((1.88909\cdot10^{-5},0.0509342,1087.3377)\). The separate nonzero witnesses allow the pinned Laurent-polynomial density proof in this orientation for each of these five charges. A finite union of the exceptional sets still has density zero among the counted ordinates. The determinant identity makes that one density result simultaneous across these monic cubics. [Original Krylov proof][gravity] · [Ordinate density argument][density] · [Enclosures](certificate.json)

## Gauge and proper time in common units

With \(m_i=M\lambda_i^+\), each heavy block has mass product \(M^3|\det C_A|\). The normalized products for \((-4,1,6)\) are approximately \((2.349095914,\ 0.001046228757,\ 32.19590158)\). The split locking representations \((\bar3,1)_{-2/3},(3,2)_{1/6},(1,1)_1\) then give \(9+18+3=30\) heavy Dirac components. Their ordered one-loop contributions in units of \(2\pi\alpha^{-1}\) are \(\frac43\sum_q I_q\sum_i\log(\mu/m_{qi})\), with the fixed Dynkin indices \(I_q\) already including representation multiplicities. At \(\mu=M\) the vector is approximately \((-2.773428805,\ 13.725126481,\ 8.580730630)\) for both cubics. For \(L_g=(115,-333,218)\), the contribution to \(L_g\cdot\alpha^{-1}/201\) is
\[
-\frac2\pi\log R_{\rm eff},\qquad
R_{\rm eff}=\frac{m_{-4,\mathrm{gm}}\,m_{6,\mathrm{gm}}^{23/67}}{m_{1,\mathrm{gm}}^{90/67}}.
\]
Here the \(m_{q,\mathrm{gm}}\) are the three geometric means and the exponents sum to zero. The projection equals about \(-2.390342669\). The fixed one-loop benchmark instead requires \(R_\star\simeq21698.47584894\), giving the projected excess \(2\log(R_\star/R_{\rm eff})/\pi\simeq3.966304039\). [Split threshold projection and range][gauge] · [Fixed benchmark computation][gravity]

Use the two prescribed cubics with the same benchmark input \(M=7.605787285870889\cdot10^{14}\,\mathrm{GeV}\) (rounded), equal high-side coupling \(g\simeq1.23928049\), and the same bosonic and massless rows. The benchmark \(M,g\) are inherited from the original gauge fit. Five of nine heavy mass directions in each example lie above \(M\), which is also the locking scale. The log vector uses full decoupling at \(\mu=M\), including the signed logs for those masses. The sharp step-running result has its own requirement \(1\,\mathrm{TeV}<m_i<M\). A separate trial with common *bridge* unit \(10^9\,\mathrm{GeV}\) meets that window for both cubics while keeping the locking scale fixed. It gives the same dimensionless \(R_{\rm eff}\). The absolute proper-time rows here use the larger common unit. Combining the projection with the inherited coupled light-flow interval gives an excess greater than \(3.3056\) in that sharp window. A threshold prescription that tracks the individual masses retains information about \(f\). [Benchmark and full-decupling expression][gravity] · [Step-running comparison][gauge]

For gravity use the same tower at the electroweak-symmetric locking background on a smooth external Euclidean metric. Take the minimal parity-even kinetic operators, \(Q=1.22089\cdot10^{19}\,\mathrm{GeV}\) as the proper-time cutoff, and zero bare volume, bare Einstein and tree vacuum terms. The signed \(a_0\) weights are \(g_i\). The signed coefficients of the curvature-linear heat trace are \(a_i\), with \((\sum_i g_i,\sum_i a_i)=(446,23/6)\). With \(E_j(z)=\int_1^\infty e^{-zt}t^{-j}dt\), the local Euclidean density through linear curvature is \(\rho_{\rm loop}-RG_{\rm ind}^{-1}/(16\pi)\), where
\[
\frac{\rho_{\rm loop}}{Q^4}
  =-\frac{\sum_i g_i E_3(m_i^2/Q^2)}{32\pi^2},
\qquad
\frac{G_{\rm ind}^{-1}}{Q^2}
  =\frac{\sum_i a_i E_2(m_i^2/Q^2)}{2\pi}.
\]
The positive mass-squared sum per block is \(M^2\operatorname{Tr}(D_f^2)/2\). Its change at \(u=0,v=1\) relative to \(v=0\) is \(M^2[\operatorname{Tr}(D_3D_1)+\operatorname{Tr}(D_1^2)/2]>0\). The mixed trace is the sum of \((a-b)^2(a^2+ab+b^2)\) weighted by squared overlaps between eigenvectors of \(A_q,B_q\) of eigenvalues \(a,b\). It is strictly positive because \(A_q\ne B_q\). The signed tower weights each positive heavy eigenvalue by \(-4\dim\rho_q\), so the signed moment decreases. The two curvature integrals give their own separate interval differences. [Heat-kernel weights and prescription][gravity]

| Fixed-unit readout | \(s^3\), rounded | \(s^3+s\), rounded | Enclosed second minus first |
| --- | ---: | ---: | ---: |
| \(\sum_i g_i m_i^2/M^2\) | \(-200798887.423496\) | \(-201387135.817467\) | \((-588248.3940,-588248.3939)\) |
| \(\rho_{\rm loop}/Q^4\) | \(-0.708344083871\) | \(-0.708350275633\) | \((-6.191763,-6.191762)10^{-6}\) |
| \(G_{\rm ind}^{-1}/Q^2\) | \(0.570278073640\) | \(0.570189804895\) | \((-8.826875,-8.826874)10^{-5}\) |

## Light flavor, free Wilson assignment and the residual symmetry

Fix the arithmetic frame \(F_{\rm light}\) of normalized \(3C_\omega(e_0-e_2),3C_\omega(e_9-e_{10}),3C_\omega e_6\) in the published site order. They are the \(11,17,19\) eigenlines of the neutral **unsigned** grounded Laplacian. This frame is orthonormal for the canonical kinetic form. Its subspace is \(T\)-invariant because the three neutral eigenlines are individually preserved by \(T\). For any of the five charged blocks, \(T\) exchanges its two sign subspaces. For their projectors \(P_\pm\), the traces \(\operatorname{Tr}(P_{F_{\rm light}}P_\pm)\) are therefore real and equal, summing to three, so each is \(3/2\). The arithmetic light space and the heavy positive space cannot coincide. In the specified free four-dimensional \(r=1\) Wilson–overlap construction with unit links and internal Wilson mass \(2P-I\), a rank-three \(P\) gives three Dirac cones. The \(m=\pm1\) Wilson blocks have the positive squared lower bound \(1\), and only \(m=+1,p=0\) gives overlap zeros. Thus either \(P=P_{F_{\rm light}}\) or \(P=P_+\) gives the free count, with different carriers. Selecting the first for the light sector, choosing a Weyl projection, and using the second to assign heavy Dirac masses are separate assumptions. A four-dimensional interacting chiral index still needs a derivation. [Arithmetic frame and fixed free kernel][triality] · [Free overlap proof][free]

For \((q_L,q_R)=(1,-4),(1,2)\) use the locked local Higgs insertion \(B_H=-5ee^{\mathsf T}\) in the six-mode dual-row and column bases, with \(e\) the \((13,13,23)\) orbit coordinate. In the block pencil with diagonal \(L=A_{q_L}^{\mathsf T},\,N=A_{q_R}\) and upper off-diagonal \(hB_H\), the cubic's upper derivative is \(L^2B_H+LB_HN+B_HN^2\). Subtract its value at the reflected height. The linear term contributes the same \(B_H\) before and after reflection because the Higgs source is \(J K\)-fixed in the site bilinear. Therefore the directed response of \(s^3+s\) is exactly the one of \(s^3\), including after \(F_{\rm light}^{\mathsf T}(\cdot)F_{\rm light}\) compression. The unsubtracted forward controls instead differ by the compressed \(B_H\). With canonical weak current, the left mass matrices are \(\bar Y Y^{\mathsf T}\) and the CKM readouts follow from overlaps of their left spectral projectors. In \(T\)-real arithmetic coordinates the directed \(Y\) is purely imaginary, the left mass matrices are real and the Jarlskog invariant vanishes exactly. The singular spectra have full rank and are simple. [Pinned Higgs pencil and normalization][yukawa]

| Directed readout on \(F_{\rm light}\) | Both cubics, rounded |
| --- | ---: |
| \(y_u/y_t,\ y_c/y_t\) | \(3.19256\cdot10^{-7},\ 0.3479413\) |
| \(y_d/y_b,\ y_s/y_b\) | \(2.65639\cdot10^{-7},\ 0.5657326\) |
| \(\theta_{12},\theta_{23},\theta_{13}\) (radians) | \(6.32034\cdot10^{-7},\ 0.01021184,\ 3.22338\cdot10^{-6}\) |
| \(J_{\rm CKM}\) | \(0\) |

All four ratios, all three angles and \(J_{\rm CKM}\) miss the stated 1 TeV boxes under direct tree comparison with the published running values. Within-sector normalization cancels the unknown overall Yukawa coefficients. The physical matching of the resulting kinetic terms and running remains to be supplied. [1 TeV comparison targets][benchflavor] · [Directed and forward intervals](certificate.json)

The residual order-three element of the locking vacuum is \(\mathcal F=(A_g,B_g,R^{-1})\), with \(A_g=\operatorname{diag}(\omega I_3,I_2)\), \(B_g=\operatorname{diag}(I_3,\omega I_6,1)\) in \(CC,CW,WW\) order. The supplied \(X,Y\) profiles and representation weights fix it in the specified vacuum. The projected quark vertices have residual exponents \(0+2+1=0\bmod3\) and \(0+1-1=0\). The charged hops commute with \(R\), and the light compression keeps the chosen geometric character. These calculated Yukawa terms are compatible with the residual element. All three light lines of a species carry the same residual charge, so that charge leaves their internal flavor matrix undetermined. The neutral colorless \(QQQL\) term has residual exponent \(2\) and is forbidden when the action, vacuum, domain and quantum measure preserve \(\mathcal F\). The source proves a measure construction on a restricted broken background with conjugate paired Weyl kernels, and exhibits a measure obstruction on a separate rough-background domain of its regulator. The common cubic replay supplies neither the physical measure on all configurations nor a common-action proof of this selection rule. [Residual charges and measure domains][triality]

## What a single microscopic action still has to fix

Each example uses the same shell, zero, orientation, charge rule, locking background, and polynomial across its quadratic blocks and Higgs pencil. The explicit external assignments are the polynomial itself, its conversion to vectorlike masses, the free light Wilson projector and kinetic normalization, the sourced Higgs insertion, and the gravity couplings and regulator. The original sextic locking Lagrangian ties the \(CW\) and \(WW\) bridge masses via a shared vertex. The physical-charge split tower is the specified trial retaining that spectrum's representation weights and bosonic background. Within this trial the determinant, full heavy one-loop logs and directed light test agree between the two cubics, while individual heavy masses and both gravitational coefficients differ. Gauge data on a flat background also permit independent local volume and curvature terms. A common choice of finite local terms preserves the displayed differences. An absolute dynamical prediction requires those terms' microscopic normalization and a metric fluctuation theory. [Locking and mass prescriptions][gravity] · [Higgs prescription][yukawa]

| Question | Missing derivation |
| --- | --- |
| Q1 | Derive the bridge masses, gauge scheme and heavy and mixed higher-order matching, then the Higgs pole mass and electroweak scale. |
| Q2 | Derive the physical chiral operator and its carrier and measure on interacting admissible fields, with mirror exclusion and a four-dimensional index that forces three. |
| Q3 | Derive kinetic and Higgs vertices, the observed quark and lepton flavor data and the quantum protection of the residual symmetry from that same action. |
| Q4 | Derive a stable Lorentzian graviton pole carrying the two helicities, an absolute physical \(G_N\), and the sign and size of the cosmological term with a dynamically fixed scale. |

## Replay

From a clone of the research branch containing the two pinned public source commits, use Python 3.12 and `python-flint==0.9.0` (FLINT 3.6.0). The program verifies source hashes, independently compares the restricted transport from the two pins, isolates the first zero, tests both orientations, and emits outward enclosures in `[lower_integer,upper_integer,decimal_places]` form. The endpoints are divided by \(10^{\rm decimal\_places}\). The same certificate is produced at 256 and 320 bits.

~~~sh
lab=experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic
python3 -B "$lab/replay.py" --repo . | diff -u "$lab/certificate.json" -
~~~

[gravity]: https://github.com/the-omega-institute/trureturing-experiments/blob/7cb795661184ba56eb5705266562611005e06bea/experiments/ch39-omega-research/standalone/ch39-cubic-gauge-gravity-identifiability/README.md
[yukawa]: https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/README.md
[family]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-magnetic-cubic-family-index.md
[density]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-cubic-signature-density.md
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/07f79c499e39fe6f24f9620046168f11c74738a0/experiments/ch39-omega-research/standalone/ch39-reflection-odd-cubic-gauge/README.md
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[triality]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[free]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md
[benchflavor]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/README.md#L13-L19
