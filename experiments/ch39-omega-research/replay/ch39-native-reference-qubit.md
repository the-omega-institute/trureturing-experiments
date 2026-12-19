# Chapter 39 qubit-reference witness in the calibrated frame

Let \(P=\left(\begin{smallmatrix}0&1&0\\0&0&1\\1&0&0\end{smallmatrix}\right)\) and \(K=(41/187)P\). The sharp unassisted output floor is \(16/187\). The unit Gaussian-rational input and test below give a qubit-reference expectation of \(-10075977/777748859096\). On \(tP\), \(t\ge0\), the cutoff bracket is
\[
 \frac7{32}< t_2\le\frac{5-\sqrt{17}}4
   < \frac{528412001}{2410320004}
   < \frac{41}{187}.
\]
The second upper bound is the cutoff of the explicit rational test alone. The first upper bound is optimal within the two-matrix family analyzed below. The cyclic cutoff is the upper endpoint of this bracket. The equality proof and the bound over every complex two-plane appear in the subsequent exact calculation. [Sharp cyclic two-positivity](ch39-native-cyclic-two-positive.md)

## Operator and native hypotheses

Use the usual computational Pauli matrices in the calibrated axes \((X,Y,Z)=(j,k,i)\). For real \(3\times3\) \(K\), the complex-linear extension on \(M_4(\mathbb C)\) is
\[
 \Lambda_K(M)=\operatorname{tr}(M)I_4/4+\sum_{a,b}K_{ab}(T_a\otimes T_b)(M),
 \qquad T_a(H)=[\sigma_a,H]/(2\mathrm i).
\]
The operator inequalities use this formula alone. Two-positivity quantifies over arbitrary density inputs of the reference qubit and both sites together. A separable reference input only tests positivity of tensor products and their convex combinations. For the Choi tests use \(J_K=(\mathrm{id}_4\otimes\Lambda_K)(|\Omega_4\rangle\langle\Omega_4|)\), with the reference first and \(\Omega_4=\sum_{r=0}^{3}|r,r\rangle/2\). Write \(\operatorname{vec} A=\sum_{r,o}A_{or}|r,o\rangle\). This vector has Schmidt rank \(\operatorname{rank} A\). Compressing \(J_K\) onto any two-dimensional reference subspace gives half the output of a corresponding maximally entangled reference input on that support, using the conjugate input columns. Every pure input on that system support is obtained by acting on the qubit, so positivity of the compressed output is sufficient by congruence and convexity. This proves the Schmidt-rank-at-most-two test.

Native realizability uses the original labeled shortest-arc loops and inherited reverses on both sites, every independent pair of right Hopf representatives, ordinary preparation affinity on product mixtures, the calibrated standalone reset marginals, both matched one-body resets, and pointwise axial-pair and both mixed axial–tangent cancellations. The attaining law uses uniform first signs given the block pair, jointly uniform unconditional second signs, and fair second single signs given both first histories. Both inherited lifts and labels are available to the continuation. Zero weights are allowed and the correlated block law may depend on the full lift pair. With \(c=7/25,\ d=24/25,\ \rho=72/125,\ g=\sqrt{2-c^2}\), the all-lift tests are \(k_1\le\rho^2\) and \((g+c)k_1+(g-c)k_2\le d^4\), with \(k_1\ge k_2\ge k_3\) the singular values of \(K\). For the witness \(k_1=k_2=k_3=41/187\), both inequalities are strict. One can check the second by squaring \(2g(41/187)<d^4\), since both sides are positive. The witness fits the optional fixed one-site block marginal ceiling \(d^2\rho/2\). Its scale exceeds the fixed full joint block-table ceiling \(d^4/4\). Formula (4) of the double-cross source gives the sharp unassisted floor \((1-3t)/4\) on the positive cyclic ray. [Native calibration and formula (4)](ch39-native-double-cross.md)

## Rational unit input and test

Set \(Q=(I+\mathrm i(X+Y+Z))/2\), \(G=Q\otimes I\), \(a=141(1,0,0,1)^{\mathsf T}\), and \(b=(0,139+80\mathrm i,139-80\mathrm i,0)^{\mathsf T}\). In reference-first computational order the input and test are
\[
 x=\frac1{302}\binom{Ga}{G\bar b},
 \qquad
 y=\frac1{302}\binom{Ga}{Gb}.
\]
Here each pair means a vertical stack of the two four-component columns. The norms squared of the unrotated columns sum to \(302^2\), and \(G\) is a Gaussian-rational unitary. Both vectors have Schmidt rank two, with squared Schmidt coefficients \(19881/45602\) and \(25721/45602\). Conjugation by \(Q\) sends \((X,Y,Z)\) to \((Z,X,Y)\), taking \(tI_3\) to \(tP\) by conjugation of both the operator input and output. The physical calculation uses \(K=tP\) directly.

For input and test columns \(x_a,y_a\), put \(A=\sum_a y_a x_a^\dagger\). Its Choi vector is \(\sum_a\bar x_a\otimes y_a\). Expansion in matrix units gives
\[
 \langle y,(\mathrm{id}_2\otimes\Lambda_K)(xx^\dagger)y\rangle
   =4\langle \operatorname{vec} A,J_K\operatorname{vec} A\rangle.
\]
For the unit Choi vector divide the right-hand quadratic form by \(\|A\|_{\mathrm F}^2\) before applying the physical conversion factor \(4\|A\|_{\mathrm F}^2\). The factor is 2 for a maximally entangled input, and here it is \(4[(19881/45602)^2+(25721/45602)^2]\). With \(W_K=-4(J_K-I_{16}/16)\), the unit Choi slope for this test on \(P\) is \(602580001/528412001\). At \(t=41/187\) the unit Choi expectation is \(-10075977/1581008706992\). Its physical value is \(-10075977/777748859096\).

## Bounds on the cyclic cutoff

The sufficient bound uses the singlet–triplet decomposition for \(K=I_3\), which transfers to \(P\) by the displayed unitary covariance. It bounds arbitrary complex \(4\times4\) matrices \(A\) of rank at most two and unit Frobenius norm. Write \(A=\left(\begin{smallmatrix}a_0&b_0\\c_0&D\end{smallmatrix}\right)\) in this decomposition and \(d_0=\operatorname{tr}D\). The trace contribution to the \(W_{I_3}\) quadratic form is
\[
 \tfrac12\operatorname{Re}\big(\overline{a_0+d_0}(d_0-3a_0)\big).
\]
Indeed \(\sum_j\sigma_j\otimes\sigma_j=I_4-4|s\rangle\langle s|\) for the singlet \(s\). The one-site difference term is \(\|b_0^{\mathsf T}+c_0\|^2/2\le\|b_0\|^2+\|c_0\|^2\). The corresponding sum term enters as a negative square. Both identities follow from the Pauli Choi blocks and remain valid for complex, non-Hermitian \(A\).

Since \(D\) is a rank-at-most-two compression, \(|d_0|^2\le2\|D\|_{\mathrm F}^2\). A unitary diagonal in the singlet–triplet blocks aligns the trace phases, giving \(|a_0|+|d_0|\le\|A\|_*\le\sqrt2\). Together they give
\[
 \langle\operatorname{vec}A,W_{I_3}\operatorname{vec}A\rangle
 \le 1-\tfrac52 |a_0|^2+|a_0||d_0|
 \le \tfrac87-\tfrac72(|a_0|-\sqrt2/7)^2.
\]
Equality at \(8/7\) needs \(|a_0|=\sqrt2/7\) and saturation of both trace bounds. Equality in the phase-aligned nuclear norm bound forces two equal nonzero singular values and equality in the unitary trace pairing. In an SVD, the phase-aligned left and right singular vectors then coincide, up to a common phase. Therefore after the block phase rotation \(A\) is a scalar multiple of a rank-two orthogonal projection, with scalar modulus \(1/\sqrt2\) and singlet overlap \(2/7\). Its compressed projection on the triplet has eigenvalues \(1,5/7,0\). Indeed \(\Pi(I-|s\rangle\langle s|)\Pi\) on the range of the rank-two projection \(\Pi\) has eigenvalues \(1,1-\|\Pi s\|^2\), which are the nonzero eigenvalues of the reverse compression. This violates equality in the rank-two trace bound on \(D\), since its two nonzero singular values differ. The unit rank-at-most-two set is compact, so its maximum slope is strictly below \(8/7\). Thus \(7P/32\) is strictly two-positive. The rotated triplet projector gives a unit rank-three Choi expectation of \(-5/256\) at the same point.

For the upper bound, work at \(I_3\) and use the span of the two orthonormal vectorizations of \(E=vv^\dagger\) and \(F=uu^{\mathsf T}/\|u\|^2\), where \(v=(|00\rangle+|11\rangle)/\sqrt2\) and \(u=\Psi^++\mathrm i z\Psi^-\) with real \(z\). Each linear combination has matrix rank at most two. In that span the compressed \(W_{I_3}\) is
\[
 \begin{pmatrix}
 1/2&1/2\\
 1/2&3/4-4(\mu-1/4)^2
 \end{pmatrix},\qquad \mu=\frac{z^2}{1+z^2}.
\]
For the \(F\) diagonal the trace contribution is \(1/2-2\mu^2\) and the one-site difference term is \(2\mu(1-\mu)\). The one-site sum term vanishes. The off-diagonal entry \(1/2\) comes from the trace term and \(E\) has no one-site Pauli components. The largest eigenvalue increases with the lower-right entry, so it reaches \((5+\sqrt{17})/8\) at \(z=1/\sqrt3\). A quadratic form with this slope excludes \(t>(5-\sqrt{17})/4\). The rational test above uses \(z=80/139\) and relative matrix weights \(1\) and \(25721/19881\). The computational transpose in \(F\) matters for both the one-site and trace terms.

## Coefficient rank and the general spectral estimate

In the paired Pauli Bell basis the blocks of \(W_K\) are the star linking the identity to the flattened \(K\) and the two one-site sectors linked by \(-K\). Its eigenvalues are \(\pm f,\pm k_1,\pm k_2,\pm k_3\) and eight zeros, with \(f=\|K\|_{\mathrm F}\). Thus complete positivity holds exactly at \(f\le1/4\).

- For coefficient rank one, the largest eigenvalue is degenerate. In a proper signed Pauli frame one can set \(K_{ZZ}=k_1\). The vectorized even-parity projection lies in the top eigenspace and has Schmidt rank two. The corresponding maximally entangled reference witness gives \((1-4k_1)/8\), so two-positivity and complete positivity each have threshold \(k_1=1/4\). In the original frame at \(K=\operatorname{diag}(9/32,0,0)\) use \(x=y=(1,0,0,1,0,1,1,0)^{\mathsf T}/2\). The expectation is \(-1/64\) and the ordinary floor is \(7/64\).
- For coefficient rank two or three, \(f>k_1\). In proper left and right singular frames let \(h=(k_1,k_2,\epsilon k_3)\), \(\epsilon=\operatorname{sgn}\det K\) at full rank, and \(h_3=0\) at rank two. The top eigenvector is proportional to \(\operatorname{vec}(I_4+\sum_j(h_j/f)\sigma_j\otimes\sigma_j)\). Its squared Schmidt coefficients are the four \((1+e\cdot h/f)^2/8\) for sign triples \(\prod e_j=-1\). If two coefficients vanished their sign triples would share exactly one coordinate, and adding the two zero equations would give \(|h_j|=f\) for that coordinate. This contradicts \(f>k_1\). The sum \(p\) of the largest two squares is therefore strictly below one. Projection onto the reference Schmidt support bounds the squared overlap by \(p\), and the remaining spectrum is at most \(k_1\). This proves the sufficient bound \(U=k_1+(f-k_1)p\). It holds for any complex Schmidt support, with proper rotations implemented by local unitaries.

For every higher-rank direction \(K_0\) the estimate \(U(K_0)<\|K_0\|_{\mathrm F}\) gives a strict two-positive, non-CP interval just beyond \(1/(4\|K_0\|_{\mathrm F})\). The native tests have strict slack at the CP endpoint because \(k_1\le1/4<\rho^2\) and \((g+c)k_1+(g-c)k_2\le2f=1/2<d^4\). An initial portion of that interval is strictly native. For a rational rank-two example take \(\operatorname{diag}(51/250,153/1000,0)\), with two-positive normalized Choi floor at least \(1/40000\) and full Choi minimum \(-1/800\). At the rational rank-two coefficient \(\operatorname{diag}(1/4,1/8,0)\), the ordinary floor is \(1/16\) and the replay gives a negative qubit-reference expectation of \(-5/1352\). So rank two admits both behaviors under strict native and ordinary positivity. The rank-three cyclic bracket above supplies both behaviors on a single ray.

## Exact replay

Run from the experiment repository with Python 3 and SymPy 1.14.0.

    python3 -BS experiments/ch39-omega-research/replay/ch39-native-reference-qubit.py

The replay reconstructs the normalized Choi operators from matrix units, checks all nine elementary coefficient blocks and the singlet–triplet identities, and compares direct amplification with the Choi calculation. The analytic inequalities above cover the quantifiers over arbitrary input states and test vectors. [Replay source](ch39-native-reference-qubit.py)
