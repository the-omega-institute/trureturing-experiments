# Sharp two-positivity on the negative isotropic native ray

For the calibrated double-cross extension and \(K=-tI_3\) with \(t\geq 0\), the exact cutoff for two-positivity is
\[
t_2^-=\frac{\sqrt{13}-3}{4}=0.1513878188\ldots .
\]
Set \(\lambda=(3+\sqrt{13})/4\). The minimum of the normalized Choi quadratic form over unit Schmidt-rank-at-most-two vectors is \((1-4t\lambda)/16\). The positive-sign R405 optimum has squared singlet overlap \(1/4\) in its right support. The negative-sign optimum has squared singlet overlap \(1\), and its second right support line is circular in the triplet coordinates.

## Operator and hypotheses

The physical space is \(\mathbb C^2\otimes\mathbb C^2\), with calibrated Pauli axes \((X,Y,Z)=(j,k,i)\). Use the complex-linear map
\[
\Lambda_K(M)=\operatorname{tr}(M)I_4/4+\sum_{i,j}K_{ij}(T_i\otimes T_j)(M),
\qquad T_i(H)=[\sigma_i,H]/(2\mathrm i).
\]
Two-positivity means positivity of \(\mathrm{id}_2\otimes\Lambda_K\) on every positive operator of an unrestricted qubit reference and the physical pair. Use the reference-first normalized Choi convention \(J_K=(\mathrm{id}_4\otimes\Lambda_K)(|\Omega_4\rangle\langle\Omega_4|)\), \(\Omega_4=\sum_r|r,r\rangle/2\), and \(\operatorname{vec}(A)=\sum_{r,o}A_{or}|r,o\rangle\). The Choi Schmidt rank across reference versus the whole physical pair is the complex rank of \(A\). A pure amplified input with ordered columns \(x_j\) and a test with columns \(y_j\) give physical expectation \(4\langle\operatorname{vec}(A),J_K\operatorname{vec}(A)\rangle\), where \(A=\sum_j y_jx_j^\dagger\). This follows by expanding \(J_K\) in matrix units. Every \(A\) of rank at most two factors in this way. Normalizing nonzero input and test vectors preserves the sign, and spectral decomposition extends the pure-input test to all positive inputs.

Native realization uses both calibrated labeled loops and their inherited reverses, independent full right Hopf representatives, pointwise gauge independence of the full unmarked output, ordinary product-preparation affinity across all product decompositions, calibrated standalone and matched one-body resets, and pointwise vanishing of the axial pair and both mixed axial–tangent moments. The attaining joint 64-history law permits zero atom masses, correlated block weights adaptive to both lifts, continuation from both complete first histories, uniform first signs given the block pair, jointly uniform unconditional second signs, and fair second singles given both full first histories. The native inequalities on this ray are
\[
t\leq\rho^2,\qquad 2gt\leq d^4,\qquad
\rho=72/125,\quad c=7/25,\quad d=24/25,\quad g=\sqrt{2-c^2}.
\]
The cutoff and the separating example below fit both inequalities strictly, even the stronger \(t\leq d^4/4\) ceiling for a fibre-constant full joint block table. Thus equality and failure above the cutoff occur within the native model. The proof of the Choi minimum itself holds for all real \(t\geq0\) on the complex-linear ray.

## Signed majorant on complex right supports

Write \(W=-4(J_{-I_3}-I_{16}/16)\), so \(J_{-tI_3}=I_{16}/16-tW/4\). Regard \(W\) as an operator on matrices with the Hilbert–Schmidt inner product. In the orthonormal basis \((s,e_1,e_2,e_3)\), where \(s=(|01\rangle-|10\rangle)/\sqrt2\) and \(e_j=(\sigma_j\otimes I_2)s\), write \(A=\begin{pmatrix}a&b\\ c&D\end{pmatrix}\). The signed Choi blocks give
\[
\langle A,WA\rangle =
 \tfrac32|a|^2+\operatorname{Re}(\bar a\operatorname{tr}D)
 -\tfrac12|\operatorname{tr}D|^2
 -\tfrac12\|b^{\mathsf T}+c\|^2+\|S(D)\|_F^2,\qquad
 S(D)=(D-D^{\mathsf T})/2.
\]
Here \({\mathsf T}\) is the complex-linear transpose in the specified triplet coordinates. The cross-symmetric sector has eigenvalue \(-1\), the transpose-skew triplet sector has eigenvalue \(+1\), and the trace block on \((a,\operatorname{tr}D/\sqrt3)\) is \(\left(\begin{smallmatrix}3/2&\sqrt3/2\\\sqrt3/2&-3/2\end{smallmatrix}\right)\). Its two eigenvalues are \(\pm\sqrt3\). [Negative isotropic three-positivity](ch39-native-negative-three-positive.md)

Adapt the rank-two projection majorant on the positive ray by adding the orthogonal projection \(\Pi_{\rm sym}\) onto the now-negative cross-symmetric sector. Then \(W_0=W+\Pi_{\rm sym}\) keeps the positive skew term. Let \(E\) be any complex two-plane with \(A=AP_E\), where \(P_E\) is orthogonal projection. For \(\tau=\|P_Es\|^2\), choose orthonormal triplets \(u,v\) so that \(E=\operatorname{span}(f,v)\), \(f=\sqrt\tau\,s+\sqrt{1-\tau}\,u\). For \(0<\tau<1\) one uses \(f=P_Es/\|P_Es\|\). At \(\tau=0\), use a triplet orthonormal basis of \(E\), and at \(\tau=1\), choose any triplet unit \(u\perp v\). In the isometric coordinates
\[
A=(\alpha s+p)f^\dagger+(\beta s+q)v^\dagger,\qquad p,q\in\mathbb C^3,
\]
one has \(a=\sqrt{\tau}\alpha\) and \(D=\sqrt{1-\tau}\,p u^\dagger+qv^\dagger\). This representation keeps the signed skew projection in its original triplet coordinates. [Positive cyclic two-positivity](ch39-native-cyclic-two-positive.md)

For unit \(h\) the rank-one identity
\[
\|S(ph^\dagger)\|_F^2=(\|p\|^2-|p^{\mathsf T}h|^2)/2
\]
follows by expanding the squared norm. By Cauchy–Schwarz on the two rank-one components,
\[
\|S(D)\|_F^2\leq(2-\tau)(\|p\|^2+\|q\|^2)/2.
\]
Decompose \((p,q)\) into \(d_0\) times the unit vector \((\sqrt{1-\tau}\,u,v)/\sqrt{2-\tau}\) and an orthogonal vector \(\eta\). Then \(\operatorname{tr}D=\sqrt{2-\tau}\,d_0\). The negative trace-square term cancels the \(d_0\) square in this skew bound. Consequently the restriction of \(W_0\) to \(A=AP_E\) is bounded above by the orthogonal sum of a two-by-two block \(Q_\tau\) in \((\alpha,d_0)\), the scalar \(0\) on \(\beta\), and \((2-\tau)/2\) on the five-dimensional \(\eta\) space, where
\[
Q_\tau=\begin{pmatrix}
3\tau/2&\sqrt{\tau(2-\tau)}/2\\
\sqrt{\tau(2-\tau)}/2&0
\end{pmatrix}.
\]
Since \(\lambda^2-\tfrac32\lambda-\tfrac14=0\),
\[
\det(\lambda I_2-Q_\tau)=(1-\tau)\left(\tfrac32\lambda+\tfrac{1-\tau}{4}\right).
\]
The first leading minor \(\lambda-3\tau/2\) is strictly positive, and the scalar complement is strictly below \(\lambda\). This proves that the shifted majorant compression is positive semidefinite on every complex support plane, with positive definiteness for \(\tau<1\).

## Signed resolvent and equality

Let \(V\) have orthonormal columns spanning \(E^\perp\), let \(R_V(A)=AV\), and use \(R_V^*(Z)=ZV^\dagger\). For \(1<x<\sqrt3\), put \(H=xI-W\), \(H_0=xI-W_0\). Both have inertia \((15,1,0)\), ordered positive, negative, zero. In the signed resolvent the cross-symmetric inverse eigenvalue is \(1/(x+1)\), raised to \(1/x\) in the majorant. All other sectors agree, so
\[
H_0^{-1}-H^{-1}=\frac{\Pi_{\rm sym}}{x(x+1)}.
\]
In particular \(B=R_VH^{-1}R_V^*\leq B_0=R_VH_0^{-1}R_V^*\). Since \(R_VR_V^*=I_8\), Jacobi's complementary principal minor identity yields
\[
\det B_0=\frac{\det(H_0|_{\ker R_V})}{(x^2-3)(x-1)^3x^{11}},
\]
where the numerator is the determinant of the orthogonal compression. At \(x=\lambda\), the denominator is negative and the numerator is nonnegative by the plane bound. For \(\tau<1\) the numerator is strictly positive. Thus \(B\) has a nonpositive direction \(Z\ne0\), strictly negative if \(\tau<1\). The signed resolvent lift \(N=H^{-1}R_V^*Z\) is nonzero, has \(\langle N,HN\rangle\le0\), and is \(H\)-orthogonal to \(\ker R_V\). In coordinates \(H=\operatorname{diag}(I_{15},-1)\) by congruence, write \(N=(p_0,q_0)\). Then \(\|p_0\|\le|q_0|\) and \(q_0\ne0\). Every orthogonal vector \((d_1,e)\) satisfies \(|e|=|p_0^\dagger d_1|/|q_0|\le\|d_1\|\), yielding a nonnegative form and strict positivity on nonzero vectors if \(\langle N,HN\rangle<0\). Every matrix of rank at most two has such a right kernel plane. ·

For nonzero equality, \(\tau=1\). The strict scalar bounds force \(\beta=0\) and \(\eta=0\), while the null line of \(\lambda I_2-Q_1\) forces \(\alpha=2\lambda d_0\). Hence \(A=d_0(2\lambda P_s+P_v)\), with \(P_h=hh^\dagger\) for unit \(h\). At this point \(D=d_0 vv^\dagger\) and the skew estimate is attained exactly when \(v^{\mathsf T}v=0\), so the equal-length real and imaginary parts of a circular \(v\) are orthogonal. The added cross projection annihilates this \(A\). Thus the maximizing right support planes are precisely \(\operatorname{span}(s,v)\) with circular triplet \(v\), and the maximizing matrices are the nonzero complex multiples of \(2\lambda P_s+P_v\). The positive-sign R405 majorant instead retains the positive cross sector and attains its optimum on a singlet–triplet mixed support with \(\tau=1/4\).

An exact representative uses \(v=(e_1+\mathrm i e_2)/\sqrt2=-|00\rangle\) with the stated Pauli matrices. Its right kernel is \(\operatorname{span}(\bar v,e_3)\), with conjugation in the singlet–triplet basis. The signed operator satisfies
\[
(\lambda I-W)A_* = -(\lambda-1)P_{\bar v}-(\lambda-1/2)P_{e_3},\qquad
A_*=2\lambda P_s+P_v.
\]
For \(V=[\bar v,e_3]\), the right side is \(R_V^*Z\) for \(Z=[-(\lambda-1)\bar v,-(\lambda-1/2)e_3]\), so \(BZ=0\) and the equality matrix is an explicit signed resolvent lift. The Frobenius norm squared is \(4\lambda^2+1\). Dividing the vectorization by \(\sqrt{4\lambda^2+1}\) gives the unit Choi minimizer. The ordered physical input and test columns can both be \((\sqrt{2\lambda}\,s,\,|00\rangle)/\sqrt{2\lambda+1}\). Their output expectation is zero at the cutoff and negative for every \(t>t_2^-\).

## Native comparison and scope

The signed hierarchy has strict cutoffs \(1/(4\sqrt3)<(2-\sqrt2)/4<t_2^-<1/6\) for complete, three-, two-, and ordinary positivity, respectively. At \(t=5/32\), use unit input and test with the same ordered columns \((\sqrt3\,s,|00\rangle)/2\). The associated \(A\) is \((3P_s+P_{|00\rangle})/4\); the signed slope is \(33/20\), its normalized Choi expectation is \(-1/512\), and its actual amplified expectation is \(-5/1024\). The sharp ordinary floor is then \(+1/64\), by the frozen formula (4), and the singlet as unassisted input and test attains it. Any reading of formula (4) covering spectator-entangled inputs must restrict its domain to density matrices of the physical two-site system.

## Exact replay

Run from the experiment repository with Python 3 and SymPy 1.14.0.

    python3 -BS experiments/ch39-omega-research/replay/ch39-native-negative-two-positive.py

The replay checks the complex-plane majorant and determinant, the algebraic boundary matrix and its rank, and the physical witness using the calibrated Choi matrix. [Replay source](ch39-native-negative-two-positive.py)
