# Exact three-positivity on the positive isotropic native double-cross ray

Let
\[
P=\begin{pmatrix}0&1&0\\0&0&1\\1&0&0\end{pmatrix},\qquad
\Lambda_K(M)=\operatorname{tr}(M)I_4/4+\sum_{i,j}K_{ij}(T_i\otimes T_j)(M),
\qquad T_i(M)=[\sigma_i,M]/(2\mathrm i).
\]
Here \(M\) is any complex \(4\times4\) matrix, \((X,Y,Z)=(j,k,i)\) are the calibrated Pauli axes, and \(K=\alpha P\) with \(\alpha\ge0\). Three-positivity holds exactly on
\[
0\le\alpha\le\alpha_3=\frac{7-\sqrt{33}}8 .
\]
The sharp unit Schmidt-rank-at-most-three Choi expectation is
\[
\frac{1-4\alpha\lambda_*}{16},\qquad \lambda_*=\frac{7+\sqrt{33}}8 .
\]
An unrestricted pair of spectator qubits has reference dimension four, so its cutoff is \(1/(4\sqrt3)\). A qutrit spectator may be embedded in a three-dimensional subspace of the same pair. The two-positivity bracket \(7/32<\alpha_2\le(5-\sqrt{17})/4\) gives the strict ordering \(1/(4\sqrt3)<\alpha_3<\alpha_2\). [Qubit-reference cutoff](ch39-native-reference-qubit.md)

## Choi test and frame

Use \(\operatorname{vec}(A)=\sum_{r,o}A_{or}|r,o\rangle\), the Hilbert–Schmidt inner product on matrices, and the normalized Choi matrix \(J_K=(\mathrm{id}_4\otimes\Lambda_K)(|\Omega_4\rangle\langle\Omega_4|)\) for \(\Omega_4=\sum_r|r,r\rangle/2\). For an arbitrary pure input \(\sum_j|j\rangle x_j\) and test \(\sum_j|j\rangle y_j\) of reference dimension \(m\), expand the Choi matrix in matrix units to get the physical test expectation \(4\langle\operatorname{vec}(A),J_K\operatorname{vec}(A)\rangle\), where \(A=\sum_j y_jx_j^\dagger\). This has rank at most \(m\). Every rank-at-most-\(m\) matrix has such a factorization, and separately normalizing the input and test multiplies the expectation by a positive constant. Convexity extends the test from pure inputs to arbitrary density matrices. This proves the Schmidt-rank characterization including \(m=4\), which covers complete positivity since matrices \(A\) have rank at most four.

Let \(W_K=-4(J_K-I_{16}/16)\). Use \(W=W_{I_3}\) below. The Gaussian-rational unitary \(G=Q\otimes I_2\) with \(Q=(I_2+\mathrm i(X+Y+Z))/2\) sends the first-wing Pauli axes \(X,Y,Z\) to \(Z,X,Y\) under conjugation. Thus \(W_P=(\bar G\otimes G)W(\bar G\otimes G)^\dagger\), preserving the Hilbert–Schmidt norm and rank of \(A\).

Use the orthonormal physical basis \((s,t_x,t_y,t_z)\), where \(s=(|01\rangle-|10\rangle)/\sqrt2\) and \(t_j=L_js\) for \(L_j=\sigma_j\otimes I_2\). Put \(R_j=I_2\otimes\sigma_j\) and \(S=\sum_j L_jR_j=I_4-4ss^\dagger\). The one-site Choi commutator is \((|j\rangle\langle0|-|0\rangle\langle j|)/(2\mathrm i)\), with \(|j\rangle=\operatorname{vec}(\sigma_j)/\sqrt2\), including \(\sigma_0=I_2\). Its tensor product gives the trace coupling \((|I_4\rangle\langle S|+|S\rangle\langle I_4|)/4\) in \(W\), with the kets denoting unnormalized vectorizations. The other term is
\(\sum_j (|L_j-R_j\rangle\langle L_j-R_j|-|L_j+R_j\rangle\langle L_j+R_j|)/8\).
In the displayed physical basis, \(L_j-R_j\) exchanges \(s\) and \(t_j\) with coefficient 2 and annihilates the other triplet coordinates. The operators \(L_j+R_j\) annihilate \(s\) and send \(t_k\) to \(2\mathrm i\sum_l\epsilon_{jkl}t_l\). Their squared Hilbert–Schmidt norms are all eight. Consequently the trace sector in normalized coordinates \((a,\operatorname{tr}(D)/\sqrt3)\) for \(A=\begin{pmatrix}a&b\\c&D\end{pmatrix}\) is
\[
\begin{pmatrix}-3/2&-\sqrt3/2\\-\sqrt3/2&3/2\end{pmatrix}.
\]
The symmetric cross blocks have eigenvalue \(1\), the skew triplet blocks have eigenvalue \(-1\), and the orthogonal complement of these and the trace sector has eigenvalue zero. This also gives the full Choi minimum \((1-4\alpha\sqrt3)/16\). [Two-cell classification and Choi computation](ch39-native-double-cross.md)

## Uniform bound over complex kernels

For \(1<x<\sqrt3\) let \(M_x=xI_{16}-W\). It is nonsingular with one negative direction. Fix a unit right-kernel vector \(v=(u,w)\in\mathbb C\oplus\mathbb C^3\), taking \(u\) real by a common phase. The map \(R_v(A)=Av\) has adjoint \(R_v^\dagger z=zv^\dagger\). If
\[
B_v=R_v M_x^{-1}R_v^\dagger
\]
has a nonpositive Rayleigh quotient at a nonzero \(z\), then \(M_x\) is nonnegative on \(\ker R_v\). In fact \(M_x^{-1}R_v^\dagger z\) is nonzero, has nonpositive \(M_x\)-norm squared, and is \(M_x\)-orthogonal to \(\ker R_v\). To see the implication, put the form into coordinates with matrix \(\operatorname{diag}(I_{15},-1)\). A nonzero nonpositive vector \((p,q)\) has \(q\ne0\) and \(\|p\|\le |q|\). Each orthogonal vector \((d,e)\) satisfies \(|e|=|p^\dagger d|/|q|\le\|d\|\).

Write \(\ell=w^\dagger w\), \(\delta=x^2-3\), and
\[
\begin{gathered}
a_x=(x-3/2)/\delta,\quad h=-1/(2\delta),\\
p=\tfrac12((x-1)^{-1}+x^{-1}),\qquad q=\tfrac12((x-1)^{-1}-x^{-1}),\\
r=\tfrac12(x^{-1}+(x+1)^{-1}),\qquad s_0=\tfrac12(x^{-1}-(x+1)^{-1}),\\
j_0=(x+3/2)/(3\delta)-1/(3x),\qquad m=r+s_0+j_0.
\end{gathered}
\]
Inverting the trace, cross and skew actions above and applying the inverse to \(zv^\dagger\) gives
\[
B_v=
\begin{pmatrix}
a_xu^2+p\ell & u(h w^\dagger+q w^{\mathsf T})\\
u(h w+q\bar w)&(p u^2+r\ell)I_3+s_0\bar w w^{\mathsf T}+j_0 w w^\dagger
\end{pmatrix}.
\]
For \(\ell>0\), compress this matrix to the span of the singlet coordinate and \(w/\sqrt\ell\). Its first diagonal entry is fixed for a given \(\ell\). The second is at most \(p(1-\ell)+m\ell\), since \(s_0>0\) and \(|w^{\mathsf T}w|\le\ell\). The off-diagonal modulus is at least \(|h-q|\sqrt{\ell(1-\ell)}\), since \(h,q>0\) and one may write the modulus as \(|u|\,|h\ell+qw^{\mathsf T}w|/\sqrt\ell\). For this bound, the reverse triangle inequality alone gives the stated expression once \(h\ge q\). At \(x=\lambda_*\), \(h>q\) is equivalent to \(2x^2-x-3>0\), which follows from \(x>3/2\). Both extrema occur simultaneously for a purely imaginary \(w\).

The smaller eigenvalue of a Hermitian two-by-two matrix is nondecreasing in its second diagonal entry and nonincreasing in its off-diagonal modulus, by the Rayleigh principle or the quadratic formula. Thus the same eigenvalue of the compression is bounded above by that of
\[
C_x(\ell)=
\begin{pmatrix}
a_x(1-\ell)+p\ell & (h-q)\sqrt{\ell(1-\ell)}\\
(h-q)\sqrt{\ell(1-\ell)} & p(1-\ell)+m\ell
\end{pmatrix}
\]
at \(x=\lambda_*\). Its determinant is
\[
\frac{4(x+1)\ell^2+8x(x-2)\ell+x(2x-3)(2x-1)}
     {4x^2(x-1)(x^2-3)}.
\]
The numerator is
\(4(x+1)(\ell-x(2-x)/(x+1))^2+3x(4x^2-7x+1)/(x+1)\).
At \(x=\lambda_*\) the second term vanishes, the square is centered at \(1/4\), and the denominator is negative. Thus the smaller eigenvalue is nonpositive. For \(w=0\), the first entry of \(B_v\) is \(a_{\lambda_*}<0\). This proves \(\langle A,W A\rangle\le\lambda_*\|A\|_F^2\) for every singular complex \(A\), by choosing a right-kernel vector.

For equality take \(v=(1,0,0,\mathrm i/\sqrt3)\) up to normalization. The corresponding two-dimensional compression is singular and invariant under \(B_v\). Pick a nonzero \(z\) in its kernel and lift it to \(A_*=M_{\lambda_*}^{-1}(zv^\dagger)\). Then \(A_*v=0\) and
\(\langle A_*,M_{\lambda_*}A_*\rangle=\langle A_*v,z\rangle=0\).
A representative, obtained by dividing by its last diagonal entry, is
\[
A_*=\begin{pmatrix}
-1/3&0&0&-\mathrm i/\sqrt3\\
0&(1+\sqrt{33})/6&0&0\\
0&0&(1+\sqrt{33})/6&0\\
-\mathrm i/\sqrt3&0&0&1
\end{pmatrix}.
\]
Its \(s,t_z\) block has rank one and its other two diagonal entries are nonzero, giving rank exactly three. The sign of the sharp Choi floor follows from \(J_{\alpha P}=I_{16}/16-\alpha W_P/4\) and \(\alpha\ge0\).

## Gaussian-rational comparisons

At \(\alpha=4/25\), set \(b=(0,2-\mathrm i,2+\mathrm i,0)^{\mathsf T}\) and \(e_\pm=(1,0,0,\pm1)^{\mathsf T}\). Take the following ordered tuples of physical columns for the qutrit input and test:
\[
x=(4G\bar b,\ 9Ge_+,\ 9Ge_-)/22,\qquad
y=(4Gb,\ 9Ge_+,\ 9Ge_-)/22.
\]
They are unit Gaussian-rational vectors with Schmidt rank three. For the resulting \(A\), \(\|A\|_F^2=9761/29282\) and its unit Choi slope for \(W_P\) is \(15409/9761\). The unit Choi expectation is \(-2519/3904400\) and the physical expectation is \(-229/266200\). The \(8/7\) bound gives a strictly positive floor \(47/2800\) for every unit rank-at-most-two Choi test here. The triplet projector by itself gives \(1/400>0\) on the unit Choi test at this same input coefficient, and detects failure for \(\alpha>1/6\).

At \(\alpha=3/20\) the sharp rank-at-most-three Choi floor is \((19-3\sqrt{33})/640>0\). Use \(\Omega_4\) as the physical input and \(\operatorname{vec}((4/7)G(I_4-(5/4)ss^\dagger)G^\dagger)\) as the test. Both are unit Gaussian-rational vectors of Schmidt rank four across the joint reference–physical cut. Their exact physical expectation is \(-1/1568\).

## Native hypotheses and source scope

The Choi proof uses the specified complex-linear extension. Its native interpretation uses both original calibrated labeled loops and inherited reverses, independent full right Hopf gauges, ordinary product-preparation affinity, the calibrated standalone and matched one-body resets, and pointwise cancellation of the axial pair and both mixed axial–tangent moments. The attaining law permits correlated block weights adaptive to both lifts and continuation from both full first histories, uniform first signs given the block pair, jointly uniform unconditional second signs, fair matched second single signs conditional on both first histories, and zero masses. The isotropic native inequalities are \(\alpha\le \rho^2\) and \(2g\alpha\le d^4\) for \(\rho=72/125\), \(c=7/25\), \(d=24/25\), \(g=\sqrt{2-c^2}\). Both hold strictly for \(0\le\alpha\le1/4\). Both rational fixtures and \(\alpha_3\) also satisfy the stronger fibre-constant full table ceiling \(\alpha\le d^4/4\). The amplified tests are on the linear extension across the full reference–physical cut. [Two-cell classification and hypotheses and native conditions](ch39-native-double-cross.md)

## Exact replay

Run from the experiment repository with Python 3 and SymPy 1.14.0.

    python3 -BS experiments/ch39-omega-research/replay/ch39-native-reference-qutrit.py

The replay uses the qubit experiment’s matrix-unit implementation. It verifies the original Pauli frame, the resolvent identity, the complex-kernel compression, equality at rank three, and both rational witness expectations. The proof supplies the global inequality over complex matrices. [Replay source](ch39-native-reference-qutrit.py)
