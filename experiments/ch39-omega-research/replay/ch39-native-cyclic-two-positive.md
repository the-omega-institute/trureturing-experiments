# Exact two-positivity on the positive isotropic cyclic double-cross ray

Put
\[
P=\begin{pmatrix}0&1&0\\0&0&1\\1&0&0\end{pmatrix},\qquad
\Lambda_{tP}(M)=\operatorname{tr}(M)I_4/4
 +t\sum_{ij}P_{ij}(T_i\otimes T_j)(M),\qquad
 T_i(M)=[\sigma_i,M]/(2\mathrm i).
\]
The extension acts complex-linearly on \(M_4(\mathbb C)\), with calibrated Pauli axes \((X,Y,Z)=(j,k,i)\), and \(t\ge0\). For an unrestricted qubit reference, \(\mathrm{id}_2\otimes\Lambda_{tP}\) is positive exactly for
\[
0\le t\le t_2=\frac{5-\sqrt{17}}4 .
\]
The sharp normalized Choi floor on Schmidt rank at most two is \((1-4t\lambda_*)/16\), where \(\lambda_*=(5+\sqrt{17})/8\). This attains the previously established upper endpoint. At its lower comparison point \(t=7/32\), the sharp floor is \((29-7\sqrt{17})/1024>0\). [Qubit-reference comparison](ch39-native-reference-qubit.md)

## Choi convention and isotropic frame

Use reference-first \(\operatorname{vec}(A)=\sum_{r,o}A_{or}|r,o\rangle\), \(\Omega_4=\sum_r|r,r\rangle/2\), and the Choi operator \(J=(\mathrm{id}_4\otimes\Lambda)(|\Omega_4\rangle\langle\Omega_4|)\). For any reference-ordered input columns \(x_1,x_2\) and test columns \(y_1,y_2\), set \(A=\sum_j y_jx_j^\dagger\). Expansion in matrix units gives the physical expectation \(4\langle\operatorname{vec}(A),J\operatorname{vec}(A)\rangle\). Every complex matrix of rank at most two admits this factorization, and separate normalization of the two physical vectors preserves the sign. Testing pure inputs suffices by convexity. Thus only the right-kernel dimension of \(A\) enters the proof.

Let \(W=-4(J_{I_3}-I_{16}/16)\) in the isotropic frame. Conjugation by \(G=((I_2+\mathrm i(X+Y+Z))/2)\otimes I_2\) sends the first-wing axes \((X,Y,Z)\) to \((Z,X,Y)\), so \(J_{tP}=I_{16}/16-t(\bar G\otimes G)W(\bar G\otimes G)^\dagger/4\). On matrices the corresponding basis change is \(A\mapsto GAG^\dagger\).

Use the orthonormal physical basis \((s,e_1,e_2,e_3)\) formed by the singlet \(s=(|01\rangle-|10\rangle)/\sqrt2\) and \(e_j=(\sigma_j\otimes I_2)s\). Write \(A=\left(\begin{smallmatrix}a&b\\c&D\end{smallmatrix}\right)\) in this basis and put \(d=\operatorname{tr}D\). The R404 Choi block calculation gives
\[
\langle A,WA\rangle=-\tfrac32|a|^2-\operatorname{Re}(\bar a d)
 +\tfrac12|d|^2+\tfrac12\|b^{\mathsf T}+c\|^2
 -\left\|\tfrac{D-D^{\mathsf T}}2\right\|_F^2.
\]
The transpose is complex-linear here. The terms act in orthogonal sectors. The normalized trace pair \((a,d/\sqrt3)\) has matrix \(\left(\begin{smallmatrix}-3/2&-\sqrt3/2\\-\sqrt3/2&3/2\end{smallmatrix}\right)\), symmetric cross blocks have eigenvalue 1, skew triplet blocks have eigenvalue \(-1\), and the other directions have eigenvalue 0. [Qutrit-reference proof and isotropic frame](ch39-native-reference-qutrit.md)

## Resolvent for every complex two-plane

Add the orthogonal projections onto the antisymmetric cross blocks and skew triplet blocks, denoted \(\Pi_-\) and \(\Pi_{\rm sk}\), to obtain the majorant \(W_+=W+\Pi_-+\Pi_{\rm sk}\). Its form is
\[
\langle A,W_+A\rangle=-\tfrac32|a|^2-\operatorname{Re}(\bar a d)
 +\tfrac12|d|^2+\|b\|^2+\|c\|^2.
\]
It is invariant under conjugation by unitaries that preserve the singlet line and triplet space. This symmetry is applied to \(W_+\). For \(1<x<\sqrt3\), the shifts \(M=xI-W\) and \(M_+=xI-W_+\) are invertible, each with one negative direction. The unchanged trace sector and the two changed eigenspaces give the resolvent comparison
\[
M_+^{-1}-M^{-1}=\frac{\Pi_-}{x(x-1)}+\frac{\Pi_{\rm sk}}{x(x+1)}\succeq0.
\]

For any complex two-plane \(K_0\subset\mathbb C^4\), let \(V\) have orthonormal columns spanning \(K_0\) and define \(R(A)=AV\). Then \(RR^*=I_8\) and \(R^*(Z)=ZV^\dagger\). Write \(B=RM^{-1}R^*\), \(B_+=RM_+^{-1}R^*\). If \(B_+\) has a nonpositive direction \(z\ne0\), so does \(B\) by resolvent comparison. The vector \(q=M^{-1}R^*z\ne0\) has \(\langle q,Mq\rangle\le0\) and is \(M\)-orthogonal to \(\ker R\). For a Hermitian form of signature \((15,1)\), the orthogonal complement of a nonzero nonpositive vector is nonnegative. In coordinates with form \(\operatorname{diag}(I_{15},-1)\), such a vector is \((p,h)\) with \(\|p\|\le|h|\ne0\), and an orthogonal vector \((u,v)\) has \(|v|=|p^\dagger u|/|h|\le\|u\|\). The inequality is strict on nonzero orthogonal vectors when \(\|p\|<|h|\). This is the qutrit proof’s inertia argument applied to a two-dimensional kernel. [Qutrit-reference comparison](ch39-native-reference-qutrit.md)

Set \(E=K_0^\perp\) and \(\tau=\|P_Es\|^2\in[0,1]\). For \(0<\tau<1\), take \(f=P_Es/\sqrt\tau\). Its singlet coefficient is \(\sqrt\tau\) and its triplet component is \(\sqrt{1-\tau}\,u\) with \(u\) unit. The second vector spanning \(E\) is purely triplet and orthogonal to \(u\). For \(\tau=0\), choose an orthonormal pair in \(E\) and for \(\tau=1\) choose \(s\) and the triplet line in \(E\). A block unitary thus takes \(E\) to \(\operatorname{span}\{f,e_2\}\) with \(f=\sqrt\tau\,s+\sqrt{1-\tau}\,e_1\), including both endpoints.

In this canonical orientation, any \(A\in\ker R\) is \(Xf^\dagger+Ye_2^\dagger\), where \(X,Y\in\mathbb C^4\) are unrestricted. The compression of \(W_+\) is the direct sum of \(1,\tau,\tau,0,0\) and the following matrix acting on \((-X_0,X_1,Y_2)\), where \(X_0\) is the singlet coordinate.
\[
Q(\tau)=
\begin{pmatrix}
1-5\tau/2 & \sqrt{\tau(1-\tau)}/2 & \sqrt\tau/2\\
\sqrt{\tau(1-\tau)}/2 &(1+\tau)/2 &\sqrt{1-\tau}/2\\
\sqrt\tau/2 &\sqrt{1-\tau}/2 &1/2
\end{pmatrix}.
\]
Indeed \(a=\sqrt\tau X_0\), \(d=\sqrt{1-\tau}X_1+Y_2\), \(\|b\|^2=(1-\tau)|X_0|^2+|Y_0|^2\), and \(\|c\|^2=\tau\sum_{j=1}^3|X_j|^2\). The determinant identity is
\[
\det(xI_3-Q(\tau))=
(3/2-x)(\tau-1/4)^2+
(\tau/4+x/8-3/32)(8x^2-10x+1).
\]
Since \(R^*\) is an isometry onto \((\ker R)^\perp\), the complementary principal minor identity gives
\[
\det B_+
=\frac{\det(M_+|_{\ker R}\text{ compressed})}{\det M_+}
=\frac{x^2(x-1)(x-\tau)^2\det(xI_3-Q(\tau))}
{(x^2-3)(x-1)^6x^8}.
\]
The identity follows from the block determinant and the inverse Schur complement when the complementary compression is invertible, and extends to singular compressions by continuity at invertible \(M_+\). At \(x=\lambda_*\), \(8x^2-10x+1=0\) and \(1<x<3/2<\sqrt3\). The numerator is nonnegative, the denominator is negative, and \(\det B_+\le0\) gives a nonpositive direction. The index-one argument proves \(\langle A,WA\rangle\le\lambda_*\|A\|_F^2\) on this plane. Every matrix of rank at most two has such a plane in its right kernel.

The direct compression also proves the bound, with first leading minor \(x-1+5\tau/2>0\) and second \((x-1)(x-1/2)+\tau(2x-1-\tau)>0\). Lean verifies its real quadratic form by completing two squares. The same form over complex coordinates splits into the sum of the real and imaginary forms.

## Equality and the non-Hermitian audit

Put \(m=\lambda_*-1/2=(1+\sqrt{17})/8\). At \(\tau=1/4\), the vector \((m,\sqrt3 m,1)\) spans the nullspace of \(\lambda_* I_3-Q(1/4)\), as follows by multiplication and the two positive leading minors. Use \(f=(s+\mathrm i\sqrt3 e_1)/2\) and the right support \(\operatorname{span}\{f,e_2\}\). Undoing the canonical unitary gives the matrix
\[
A_*=\begin{pmatrix}
-m/2&\mathrm i\sqrt3 m/2&0&0\\
\mathrm i\sqrt3 m/2&3m/2&0&0\\
0&0&1&0\\
0&0&0&0
\end{pmatrix}.
\]
It has rank two, with kernel spanned by \((\sqrt3 s-\mathrm i e_1)/2\) and \(e_3\). Its two cross blocks are transposes and its triplet block is symmetric. Thus both added projections vanish. The squared Frobenius norm is \(1+4m^2\) and the Rayleigh quotient of \(W\) is \(\lambda_*\). The matrix has equal purely imaginary off-diagonal entries, so \(A_*^\dagger\ne A_*\). Its normalization and the cyclic basis change give the sharp Choi floor at every \(t\ge0\).

For a nonzero equality matrix, any chosen kernel plane has \(\tau=1/4\), since the determinant is strictly negative for \(B_+\) away from this overlap. Equality in the majorant requires the two added projections to vanish. In the general orientation \(f=s/2+\sqrt3 u/2\), with \(u,v\) orthonormal triplets and \(v\) the second support vector, the nullspace of the compression forces \(A\) to be proportional to
\[
(-m s+\sqrt3 m u) f^\dagger + vv^\dagger.
\]
Cross-block equality gives \(u=-\bar u\). The rank-one projector \(uu^\dagger\) is then real symmetric, and triplet symmetry forces \(vv^\dagger\) to be real too. Therefore \(u=\mathrm i n\) and \(v\) is a phase times a real vector \(p\), with \(n,p\) orthonormal. Every such pair is obtained by a real triplet rotation. Conversely these rotations preserve \(W\), so every nonzero equality matrix is a scalar multiple of a rotated \(A_*\). This includes all possible complex phases and excludes rank-one saturation.

## Native interpretation and scope corrections

The theorem uses the stated complex-linear extension. The native realization uses both calibrated labeled loops and inherited reverses, independent full right Hopf gauges, ordinary product-preparation affinity, calibrated standalone and matched one-body resets, and pointwise cancellation of the axial pair and both mixed axial–tangent moments. The adaptive block law allows correlated block weights depending on both lifts and continuation from both full first histories, uniform first signs conditional on the block pair, jointly uniform unconditional second signs, fair matched second single signs given both first histories, and zero atom masses. The native inequalities on the ray are \(t\le\rho^2\) and \(2gt\le d^4\), with \(\rho=72/125\), \(c=7/25\), \(d=24/25\), and \(g=\sqrt{2-c^2}\). Both are strict at \(t_2<1/4\). The stronger full-table ceiling \(d^4/4\) is below \(t_2\), since \(d^4/4<7/32\). [Native hypotheses](ch39-native-double-cross.md)

The rank-three cutoff \((7-\sqrt{33})/8\) lies strictly below \(t_2\). In the native classification, formula (4) applies to density matrices of the two physical sites. At \(t=41/187\) it gives \(16/187\) in that domain. The exact replay also constructs an input and test with Gaussian-rational entries before normalization on the qubit–two-site system. Write \(F=G[s,e_1,e_2,e_3]\), \(v=(1,-7\mathrm i/4,0,0)^{\mathsf T}\), and \(w=(0,0,1,0)^{\mathsf T}\). Use input columns \(\sqrt2(F\bar v,Fw)\) and test columns \(\sqrt2(-4Fv/25,Fw/2)\). The unit rank-two Choi value is \(-59/20121200\), and the physical expectation after normalizing input and test is \(-1/227205\). Applying formula (4) to that amplified input would incorrectly imply nonnegativity. [Unassisted formula (4)](ch39-native-double-cross.md)

## Exact replay

Run from the experiment repository with Python 3 and SymPy 1.14.0.

    python3 -BS experiments/ch39-omega-research/replay/ch39-native-cyclic-two-positive.py

The replay checks the Pauli Choi blocks, the shifted determinant identity over the two-plane compression, equality at Schmidt rank two, and the Gaussian-rational comparison. [Replay source](ch39-native-cyclic-two-positive.py)
