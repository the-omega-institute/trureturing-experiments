# Affine full correlations of the native two-cell reset

Let \([r]_\times u=r\times u\). Under the hypotheses below the full tensor of output Pauli correlations at the product input \((r,s)\) is
\[
 F(r,s)=[r]_\times K[s]_\times^{\mathsf T}
\]
for a unique real \(3\times3\) matrix \(K\). With adaptive correlated block weights, this tensor is native on all lifts if and only if, writing \(k_1\ge k_2\ge k_3\ge0\) for the singular values of \(K\),
\[
 k_1\le\rho^2,\qquad (g+c)k_1+(g-c)k_2\le d^4,
 \qquad \rho=72/125,\quad g=\sqrt{2-c^2},\quad c=7/25,\quad d=24/25.
\tag{1}
\]
The normalized Choi condition is \(\|K\|_{\mathrm F}\le1/4\). Positivity on density matrices of the two cells has the sharp criterion in (4) below. Positivity with an additional reference qubit has a stricter test on this family. [Qubit-reference proof and replay](ch39-native-reference-qubit.md)

## Calibration and hypotheses

Use both original labeled native cells, with unit quaternion lifts \(q_A,q_B\), independently variable right Hopf gauges and rays \(q_\ell i\bar q_\ell\). Each cell uses the shortest-arc loop on \((3,0,0,0),(-1,2,-2,0),(1,0,2,-2)\), inducing \(O=\operatorname{Ad}_{(1+i+j+k)/2}\), and its reverse at the inherited midpoint. The first phases are \(p_b i^{(1-\sigma)/2}\), with \(p_0=1,p_1=(4+3i)/5\), and the second phase is \(((3+4i)/5)i^{(1-\tau)/2}\). The terminal vector is the conjugate by \(q_\ell\) of \(\tau(-ci+d\sigma x_b)\), with \(x_0=j,x_1=cj+dk\). The calibrated Pauli axes are \((X,Y,Z)=(j,k,i)\).

For each lift pair use one joint probability law on the 64 histories with zero masses allowed. Its first marginal is the first standalone reset, and the unconditional matched second signs are jointly uniform, as for the second standalone reset. The attaining law has uniform first signs conditional on the block pair and each second sign fair conditional on the full first history. The continuation may use both first labels and both inherited lifts, which recover the initial lifts as \(q=O^{-1}(q')u^{-1}\) for the known first phase \(u\). The block pair law may vary with the full lift pair and may be correlated.

Require the full unmarked output to be pointwise independent of both right gauges. Require ordinary preparation affinity, meaning the output on a mixture of product pure states depends affinely on its input density matrix and respects all product-preparation decompositions. The full-correlation model has both matched one-qubit outputs reset, which follows from conditional fairness given the full first history. Require full pointwise tensor transversality \(r^{\mathsf T}F=0\) and \(Fs=0\) on every product pair. In branch variables with tangent part \(U_\ell=d\sigma_\ell\tau_\ell\operatorname{Ad}_{q_\ell}x_{b_\ell}\), this means \(\mathbb E[\tau_A\tau_B]=0\), \(\mathbb E[\tau_A U_B]=0\), and \(\mathbb E[U_A\tau_B]=0\). The mixed cancellations are independent of fair conditional single signs. For example, fix \(b_A=b_B=0\), take \(\sigma_A,\sigma_B\) independent fair, and given the first signs take \(\tau_A\) fair and \(\tau_B=\sigma_B\tau_A\). This has both reset marginals, both matched one-qubit resets and uniform unconditional second signs, but \(\mathbb E[\tau_A U_B]=d\operatorname{Ad}_{q_B}j\). R397’s radial–radial obstruction uses unconditional joint fairness and applies under that weaker hypothesis.

## Polarization

The product projectors \((I+\Sigma(r))\otimes(I+\Sigma(s))/4\) span the Hermitian inputs, and their convex hull has interior in the trace-one hyperplane. Any affine correlation rule has a unique expansion \(D+A(r)+B(s)+L(r,s)\), with linear \(A,B\) and bilinear \(L\). For each fixed \(s\), left transversality at \(r,-r\) gives \(D+B(s)=0\). Then \(s,-s\) give \(D=B=0\). Right transversality similarly gives \(A=0\). Write \(L_{ij}(r,s)=H_{ijab}r_a s_b\) with summed indices. Polarizing \(r_iH_{ijab}r_as_b=0\) for all unit \(r,s\) gives antisymmetry under \(i\leftrightarrow a\). Polarizing \(H_{ijab}r_a s_b s_j=0\) gives antisymmetry under \(j\leftrightarrow b\). Homogeneity extends both tests from unit vectors to all vectors. The two alternating pairs are each identified with \(\mathbb R^3\) by the Levi-Civita tensor. Thus \(H_{ijab}=\sum_{m,n}\epsilon_{iam}\epsilon_{jbn}K_{mn}\) for a unique \(K\), and every such \(K\) yields the stated form. A single product of fixed skew maps corresponds to rank one, and the general double cross is a sum of these products. Even continuous, gauge-independent transversality alone admits non-affine maps, for example a small double cross multiplied by \(r_Z^2\) using weights that realize it separately at every lift.

## All-lift feasibility

In the oriented initial tangent frames write \(C\) for the two-by-two matrix of the physical tensor, \(W\) for the block pair masses, and \(N_{ab}=\mathbb E[1_{(b_A,b_B)=(a,b)}\sigma_A\tau_A\sigma_B\tau_B]\). Then
\[
 B=\begin{pmatrix}d&cd\\0&d^2\end{pmatrix},\qquad R=B^{-1},\qquad C=BNB^{\mathsf T},\qquad |N_{ab}|\le W_{ab}.
\]
The last bound follows for any joint law. Conversely, for every \(W\) dominating \(|N|\) with total one, assign each history
\[
 \frac{W_{ab}+N_{ab}\sigma_A\tau_A\sigma_B\tau_B}{16}.
\tag{2}
\]
Summing over either sign tuple gives the specified reset marginals. At each positive first history each second sign is fair. Each second sign is also fair given the block pair and the opposite wing’s complete first and second signs, since summing its own first sign removes the parity term. The expansion and the sum over first signs kill both mixed axial terms and the axial pair term, leaving \(C\). Thus the test at a fixed lift is \(\|RCR^{\mathsf T}\|_{\mathrm{entry},1}\le1\) where the norm sums absolute values of all four entries. The slack can be divided equally across the four blocks.

The gauge maximum is a finite dual problem. For sign matrices \(E\in\{\pm1\}^{2\times2}\) maximize the Frobenius pairing of \(C\) with \(R^{\mathsf T}ER\) over both tangent frame rotations. If \(E=uv^{\mathsf T}\), both transformed signs have length at most \(\rho^{-1}=\sqrt{2(1+c)}/d^2\), since \(RR^{\mathsf T}=d^{-4}\begin{pmatrix}1&-c\\-c&1\end{pmatrix}\). The product of the two maximal lengths is \(\rho^{-2}\), and the gauges align with the top singular directions. Every rank-two \(E\) has determinant of magnitude two. The transformed matrix has squared Frobenius norm \(4/d^8\) and determinant magnitude \(2(1-c^2)/d^8\), by the same Gram matrix. Its singular values are \((g+c)/d^4,(g-c)/d^4\). Swapping the rows of \(E\) flips the determinant sign while staying in this sign class. Thus one can align both pairs of singular vectors with proper rotations and choose the matching orientation. The maximum for fixed physical rays is exactly
\[
 \max\{s_1(C)/\rho^2,\big((g+c)s_1(C)+(g-c)s_2(C)\big)/d^4\}.
\tag{3}
\]
The cross products act by oriented isometries on the two tangent planes, so these singular values equal those of the compression of \(K\) to the two planes. Projection bounds them by \(k_1,k_2\) respectively by the singular-value minimax principle. Choose the rays normal to the top two left and right singular vectors to reach both bounds at once. This proves (1) with attainment through (2). The rank-one coefficient ceiling is \(\rho^2=5184/15625\). The tensor coefficient space at fixed lifts has a Euclidean inradius \(\rho^2\) by R396's sign norm argument. The ball of radius \(\rho^2\) also fits in the nine-dimensional parameter space with the Frobenius norm by (1) and \((g+c)^2+(g-c)^2=4\).

For an alternative calibration in which the whole block-pair table is fixed on each fibre, each of its four entries must dominate the corresponding gauge maximum \(s_1(C)/d^4\), because the two moment rows have length \(1/d^2\) and rotate independently. Uniform weights attain the resulting condition \(k_1\le d^4/4=82944/390625\). If only the two one-site block marginals are fibre-constant, each row or column absolute sum has maximum \(s_1(C)/(d^2\rho)\) by the single-row and signed-row norms. Uniform marginal masses \(1/2\) are feasible at each lift exactly when these four demands fit. To construct the joint table, add to \(|N|\) the product of residual row and column marginals divided by their common total if it is positive, or use \(|N|\) when it is zero. Thus this calibration has ceiling \(k_1\le d^2\rho/2=20736/78125\).

## Positivity of the operator extension

Let \(T_i(I)=0\) and \(T_i(\Sigma(v))=\Sigma(e_i\times v)\). The unique complex-linear extension is \(\Lambda_K(M)=\operatorname{tr}(M)I_4/4+\sum_{i,j}K_{ij}(T_i\otimes T_j)(M)\). It preserves trace and identity and has vanishing output one-body coefficients on every input. For any Hermitian input with trace one and correlation matrix \(X\), the output is \((I_4+\sum_{ij} (L_KX)_{ij}\sigma_i\otimes\sigma_j)/4\), with \(L_K X=\sum_{ij}K_{ij}[e_i]_\times X[e_j]_\times^{\mathsf T}\). On product inputs the sharp eigenvalue floor is \((1-k_1-k_2)/4\). To obtain it reduce the rank-at-most-two output tensor by proper Bloch rotations to diagonal form and use the four joint eigenvalues of two commuting Pauli products. The two signs vary independently. A product pair normal to the top two singular planes attains the floor. Mixtures have the same lower bound. Native laws supply a separable output on these inputs and imply \(k_1+k_2\le d^4/g<1\).

For arbitrary density inputs the sharp floor is \((1-H(K))/4\), with \(H(0)=0\) and
\[
\begin{split}
 \det K\le0:\quad &H(K)=2(k_1+k_2+k_3),\\
 \det K>0:\quad &H(K)=\max\left\{2k_1+\frac{(k_2+k_3)^2}{4k_1},\ p(k_1+k_2)+(2-p^2)k_3\right\},\\[-2pt]
 &\hspace{5em}p=\min\left(2,\frac{k_1+k_2}{2k_3}\right).
\end{split}
\tag{4}
\]
Hence positivity is the convex region \(H(K)\le1\). The determinant sign can affect positivity even at identical singular values.

To derive the floor, minimize the output expectation over pure input and pure test states. Only their correlation matrices enter. The Schmidt form gives \(\operatorname{diag}(t,-t,1)\), \(0\le t\le1\), up to proper rotations. This is a convex combination of \(\operatorname{diag}(1,-1,1)\) and \(\operatorname{diag}(-1,1,1)\), both correlation matrices of maximally entangled states. Thus both minima can use maximally entangled states. After simultaneous changes of local axes for input and output, take their correlation matrices to be \(-I\) and \(-Q\), \(Q\in SO(3)\), and let \(K\) run through its proper left/right rotation orbit. Directly \(L_K(I)=\operatorname{tr}(K)I-K^{\mathsf T}\). The pairing to minimize is therefore \(\operatorname{tr}(K((\operatorname{tr}Q)I-Q))\).

For \(Q\) of angle cosine \(t\), the latter matrix has two planar singular values \(v=\sqrt{2+2t}\) and signed axial value \(2t=v^2-2\). The planar complex scalar is a positive stretch times a proper rotation, which can be absorbed into the orbit. For sorted singular values \(a_1\ge a_2\ge a_3\) of this matrix, the negative minimum of the pairing is \(k_1a_1+k_2a_2+k_3a_3\) if the determinant signs are opposite and \(k_1a_1+k_2a_2-k_3a_3\) if they agree. Both coincide when the product determinant vanishes. To see the signed trace rule, diagonalize the second factor and first take its singular values distinct and positive. Stationarity under both rotations requires the two left/right matrix products with that diagonal factor to be symmetric, forcing the rotated first factor to be diagonal. The candidate entries are signed permutations. The unrestricted all-negative case uses rearrangement. With one positive sign required, a positive pairing can be moved to the smallest entry of each list by swapping with negative pairings, and rearrangement aligns the two remaining negative terms. Exchanging the positive and a negative signed entry between two positions moves the positive entry to the smaller \(a\). This lowers the trace by the gap in the \(a\)'s times the sum of the two \(k\)'s. The same exchange works for the \(k\)'s. Continuity gives the rule at ties and zeros.

If \(\det K\le0\), all three singular values of the second factor are at most two, and \(Q=I\) attains the bound with negative pairing. If \(\det K>0\), the sign and ordering above give \((2-v^2)k_1+v(k_2+k_3)\) for \(0\le v\le1\), and \(v(k_1+k_2)+(2-v^2)k_3\) for \(1\le v\le2\). Maximizing the two concave quadratics gives (4).

For complete positivity, use the local normalized Bell vector \(|0\rangle=|\Omega_2\rangle\) and \(|i\rangle=(I\otimes\sigma_i)|\Omega_2\rangle\) for \(1\le i\le3\). With the input factor first, \(T_i(M)=[\sigma_i,M]/(2\mathrm i)\) gives the local normalized Choi matrix \((|i\rangle\langle0|-|0\rangle\langle i|)/(2\mathrm i)\). Group the input and output factors by site. The normalized two-qubit Choi matrix has constant shift \(I_{16}/16\). Its transfer term couples \(|00\rangle\) to \(\sum_{ij}K_{ij}|ij\rangle\) with scalar \(-1/4\), and couples the three \(|i0\rangle\) to the three \(|0j\rangle\) with block \(K/4\). Its shifted spectrum is therefore \(\pm\|K\|_{\mathrm F}/4\), the three pairs \(\pm k_i/4\), and eight zeros, counting multiplicities with zeros included in the pairs. The CP ball \(\|K\|_{\mathrm F}\le1/4\) lies strictly inside (1).

For \(K=\mathrm{diag}(9/32,0,0)\) the native extension is positive with floor \(7/64\) and has Choi minimum \(-1/128\). Both \(I_3/4\) and \(-I_3/4\) are strictly native and have identical singular values and Choi spectra. Their all-state floors are \(1/16\) and \(-1/8\), respectively. For the latter, the singlet is both input and test. The previously evidenced single product of skew maps has \(K\) of rank one, giving the two-cell floors \(1/4-k_1/2\) and \(1/16-k_1/4\).

The rational coefficient \(K=\tfrac14\left(\begin{smallmatrix}0&1&0\\0&0&1\\1&0&0\end{smallmatrix}\right)\) has rank three and admits a native implementation. Both native inequalities are strict. The positive determinant and equal singular values give all-state floor \(1/16\), while the Choi minimum is \((1-\sqrt3)/16<0\). A single product of local cross maps would have a rank-one coefficient.

## Exact replay

The signed branch reduction uses the published one-cell moment law and the full parity sector of the two-cell transport. [One-cell affine bounds](ch39-native-affine-endpoints.md) · [Parity composition](ch39-native-parity-resets.md)

Run from the repository root.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-native-double-cross.py

The replay checks exact rational branch and coupling data, the signed tensor tests, positivity witnesses, and the normalized Choi matrix. The analytic argument supplies the classification for all representatives and all input density matrices.
