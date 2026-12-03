# Induced kinetic normalization on the native nineteen-site shell

At both prescribed actual zeta zero ordinals, the linearized Gaussian pencil of the full magnetic shell has three positive simple squared masses in each charge sector. The largest-to-smallest mass ratios are about \(2.609\) for \(q=-4\) and \(2.998\) for \(q=2\). The 1 TeV reference ratios exceed \(136000\) and \(1000\), respectively. A written compression argument and a fixed-matrix Arb certificate give uniform mass-ratio ceilings of \(14\) and \(27\) for all native heights. [The original four questions][questions] · [Replay certificate](replay-output.json)

## Fixed data and model choice

Use the exact site order, oriented signed pole gauge, and family frame \(E\colon\mathbb C^3\to\mathbb C^{19}\) of the pinned quadratic clock experiment. The four support sites in order are \((14,8,7,6)\), with coordinates \((17,17,17),(23,13,13),(13,23,13),(13,13,23)\). The triangular Cholesky rows \(g_1,g_2,g_3\) from the arithmetic Gram bins have a common normal chosen with positive pole component. The last three columns of the pinned Householder reflection form the frame on these sites. Embedding them preserves \(E^*E=I_3\). The eliminated space includes the remaining line on the four sites and all fifteen other sites. [Oriented frame and quadratic predecessor][prior]

The shell graph has 135 edges. The only softened edges are the pole spokes to \(0,3,4\), with weight \(1-\delta(\gamma)\), where
\[
\delta(\gamma)=\frac{(23/25)2^{-20}}{\gamma^2+1823/60}.
\]
All other weights are one. For each of the twelve clock edges, the geometric link is multiplied by \(\exp[i\gamma(\theta_d-\theta_{244})]\), with \(d=724\) or \(804\) and \(\theta_d=\arccos(1-d/1734)\). The oriented link, including the sign on chord 200, is raised to \(q\). The complete matrix \(H_q\) uses the native weighted degrees and all nineteen sites. The two heights come from the fixed census records with ordinal \(n\) and endpoint counts \(n-1,n\). The replay recomputes both heights with FLINT and tests strict inclusion in the original dyadic windows. The prior census supplies the doublet selection and the endpoint-count records. [Native kernel and Gram data][prior] · [Counted census][census]

The model input is a complex Gaussian quadratic form with kernel \(H_q+pI_{19}\) and the fixed retained coordinates \(E^*\phi\). The parameter \(p\) is a scalar Euclidean squared momentum in shell units. Identifying the linearized pencil with prospective quark squared masses is a separate physical hypothesis. The fixed comparison uses running Yukawas at 1 TeV. An arbitrary positive overall unit in each sector cancels in its mass ratios. [1 TeV input, Table 2][reference]

## Gaussian elimination and the mass pencil

Write \(H=H_q\), let \(F\) be an orthonormal complement of \(E\), and set \(K=E^*HE\), \(D=F^*HF\), \(L=F^*HE\). Completing the square in \(\phi=Ex+Fy\) integrates out \(y\). The determinant of \(D+pI\) contributes a factor independent of \(x\). The retained inverse propagator and its two terms at zero are
\[
\begin{aligned}
 S(p)&=(E^*(H+pI)^{-1}E)^{-1}
       =K+pI-L^*(D+pI)^{-1}L,\\
 S(0)&=K-L^*D^{-1}L,\\
 Z=S'(0)&=I+L^*D^{-2}L .
\end{aligned}
\]
Positivity of \(H\) makes \(D\), \(A=E^*H^{-1}E\) and \(S(0)\) positive definite. The derivative also gives \(Z=S(0) B S(0)\), where \(B=E^*H^{-2}E=(H^{-1}E)^*(H^{-1}E)>0\). In particular \(Z\succeq I\). The replay encloses both formulas for \(S(0)\) and \(Z\), checks their entrywise agreement, and certifies \(Z-I>0\) at each of the four tested instances.

For \(v=Aw\), the mass equation \(S(0)v=m^2Zv\) is equivalent to \(Aw=m^2Bw\). Choose \(C\) by inverting the upper Cholesky factor of \(B\). Then \(C^*BC=I\), and the normalized mass matrix is
\[
 M=C^*AC=W^*HW,\qquad W=H^{-1}EC,\qquad W^*W=I.
\]
The family-coordinate vectors \(v=ACu\) obtained from Euclidean unit eigenvectors \(u\) of \(M\) have unit \(Z\)-norm. Thus the normalized eigenvalues are Rayleigh–Ritz values of \(H\) on \(\operatorname{ran}(H^{-1}E)\). The same shell bounds apply to the pole positions of the exact compressed propagator \(E^*(H+pI)^{-1}E\), since its spectral expansion has poles only at \(p=-\lambda(H)\) and projection may remove poles. The tabulated values are for the linearization at \(p=0\). The exact poles have their own spectral positions and residues.

## Uniform shell bound

Let \(H\) have its allowed native weights. A magnetic edge contributes \(w|z_i-U_{ij}z_j|^2\). Remove the twelve clock edges and lower the three soft weights to \(1-3\cdot10^{-8}\), obtaining \(K_-\) with \(K_-\preceq H\). The native deficit obeys \(0\le\delta<3\cdot10^{-8}\) at every real height. For an upper bound use the same clock-free graph with all weights one, \(K_+\), and let \(D_{\rm clk}\) be the diagonal of the deleted clock-edge degrees. The inequality \(|z_i-U_{ij}z_j|^2\le 2(|z_i|^2+|z_j|^2)\) yields \(H\preceq K_++2D_{\rm clk}\). The interval Cholesky checks give
\[
 g_qI\prec K_-\preceq H\preceq K_++2D_{\rm clk}\prec24I,\qquad
 (g_{-4},g_2)=(0.135,0.034).
\]
The proof applies to arbitrary unit phases on the deleted edges in the stated gauge. Every eigenvalue of \(W^*HW\) is in \((g_q,24)\). Hence \(m_3/m_1<\sqrt{24/g_q}\), giving the integer ceilings above for either charge, with or without a shared mass unit. The same bound applies to ratios between any two visible exact pole masses in a sector when the squared masses are identified with pole positions \(-p\). The clock-free comparison follows the already published bandwidth method. [Prior shell bandwidth proof][band]

## Interval spectra and comparisons

The table rounds the 256-bit Arb enclosures. Here the levels are ordered from lightest to heaviest, and \(m^2\) denotes the normalized squared spectrum in native shell units. The replay brackets the three roots independently by opposite characteristic-determinant signs for \(S(0)-m^2 Z\) at exact dyadic endpoints. The brackets are disjoint. Since \(Z>0\) and the polynomial has degree three, each bracket contains one simple eigenvalue.

| Ordinal | \(q\) | \(m_i^2\) | \(m_i/m_3\) | \(m_2/m_1,\ m_3/m_1,\ m_3/m_2\) |
| --- | ---: | --- | --- | --- |
| 2,852,211,511 | \(-4\) | \(2.546719196,\ 16.654710487,\ 17.329496593\) | \(0.383351845,\ 0.980337398,\ 1\) | \(2.557278415,\ 2.608569683,\ 1.020056975\) |
| 2,852,211,511 | \(2\) | \(1.955153731,\ 16.970438734,\ 17.571091664\) | \(0.333573148,\ 0.982759301,\ 1\) | \(2.946158310,\ 2.997843221,\ 1.017543155\) |
| 766,838,725,799 | \(-4\) | \(2.546712255,\ 16.654713492,\ 17.329502454\) | \(0.383351257,\ 0.980337320,\ 1\) | \(2.557282130,\ 2.608573679,\ 1.020057055\) |
| 766,838,725,799 | \(2\) | \(1.955156555,\ 16.970437050,\ 17.571089497\) | \(0.333573409,\ 0.982759313,\ 1\) | \(2.946156035,\ 2.997840871,\ 1.017543143\) |

All three within-sector ratios are strictly below their respective 1 TeV reference intervals at both ordinals. For the most separated pair, the reference lower endpoints follow from \(0.8573/0.00000629>136000\) and \(0.01392/0.0000137>1000\). The earlier quadratic prescription \(E^*H_q^2E\) had largest-to-smallest ratios near \(1.13749\) and \(1.13145\) at these same heights. The earlier Gram study also evaluated \(E^*H_q^{-1}E\) at a different zero. The present pencil tests a different spectrum since it includes the derivative of the inverse compressed propagator and compares two fixed ordinals. [Fixed 1 TeV intervals][priorref] · [Quadratic predecessor][prior] · [Earlier inverse compression][gram]

## Charged current and its metric

The pinned comparison chose the identity pairing on the common unnormalized family coordinates. Keeping that input, let \(T_q=A_qC_q\), so \(T_q^*Z_qT_q=I\). With \(U_q\) the ordered unit eigenvectors of \(M_q\), an assumed bare pairing \(J_0\) becomes
\[
 V=U_{-4}^*T_{-4}^*J_0T_2U_2 .
\]
Unitarity in the canonical kinetic norm is equivalent to \(J_0^*Z_{-4}^{-1}J_0=Z_2\). For \(J_0=I\), the established strict inequalities \(Z_q>I\) make \(V\) a strict contraction. The replay uses spectral projections to certify all nine moduli and the row and column squared norms. At both heights it finds the ordered \(|V_{ub}|\) near \(0.0199559\), above the fixed comparison interval \([0.003677,0.003787]\). Its row squared norms are approximately \((0.09668,0.85055,0.90478)\) at both heights. These are conditional current moduli, and the unitary three-angle CKM parameterization does not apply to this contraction. [Prior identity choice][prior] · [Fixed comparator][ckm]

A charged weak vertex is additional data for the two charge-diagonal Gaussian kernels. The identity on canonically normalized coordinates would prescribe a different bare vertex. For example an identity vertex on all nineteen sites, before elimination and at zero transfer in this Gaussian prescription, would pull back to \(W_{-4}^*W_2\) in the normalized bases before applying the mass eigenvectors. The calculation certifies the identity pairing from the pinned three-coordinate comparison. A physical comparison requires the charged vertex and its Ward identities from a common chiral gauge action.

## Evidence and Chapter 39 scope

The elimination, spectral compression, bounds by the two clock-free matrices and metric relation are written finite-dimensional proofs. The positivity of the comparison matrices and the two-height numerical conclusions are interval certificates. The Gaussian model and its identification with candidate quark kinetic and mass operators are assumptions.

Question 3 therefore gains an exclusion for this positive scalar shell mechanism even when its kinetic tensor is induced. The physical Higgs-dependent chirality-changing Yukawa map, renormalized charged current, lepton and neutrino operators, and Planck-scale \(\Delta B\) selection still require derivation. Question 1 still requires gauge thresholds and Higgs calibration. Question 2 still requires interacting four-dimensional chirality and a unique three-family selection. Question 4 still requires the Lorentzian spin-two limit, \(G_N\) normalization and the sign and scale of the cosmological constant. A shared-action solution requires these four derivations from one set of inputs. [Original problem][questions]

## Replay

Save [replay.py](replay.py) and [replay-output.json](replay-output.json) in the same directory. The script embeds the pinned shell convention, Gram bins and two census windows. It runs offline after installing the dependency. The recorded replay used Python 3.12 and python-flint 0.9.0 with FLINT 3.6.0. Keep Python assertions enabled.

~~~sh
python3 -m pip install python-flint==0.9.0
python3 -B replay.py > reproduced.json
cmp replay-output.json reproduced.json
~~~

[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab1b74d61c9b273ca38d062d3972a1902b4694a5/experiments/ch39-omega-research/standalone/ch39-first-clock-power/README.md
[census]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.json
[gram]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-three-gram-source-flavor.py
[ckm]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-shell-clock-ckm-blocks.py
[priorref]: https://github.com/the-omega-institute/trureturing-experiments/blob/b3ca6ae5985e46538f0cae2a09a488868bb994e2/experiments/ch39-omega-research/standalone/ch39-all-heights-monotone-quark-mass/replay-output.json
[reference]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[band]: https://github.com/the-omega-institute/trureturing-experiments/blob/463fbc72bd77337bfe6e10a98a7b35d2c4b36620/experiments/ch39-omega-research/replay/%E4%B8%8E%E9%92%9F%E6%97%A0%E5%85%B3%E7%9A%84%E5%8D%81%E4%B9%9D%E7%AB%99%E5%8E%9F%E5%A3%B3%E8%B0%B1%E5%AE%BD%E4%B8%8A%E7%95%8C.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
