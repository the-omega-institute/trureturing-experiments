# Two-positivity on the full signed anisotropic path

For \(K=t\operatorname{diag}(1,1,h)P\), \(t\ge0\), the qubit amplification of the native double-cross map is positive on all positive semidefinite inputs exactly for \(t\le 1/(4\lambda_2(h))\). The normalized Choi floor on Frobenius-unit complex matrices of rank at most two is \((1-4t\lambda_2(h))/16\). Here \(P\) has rows \((0,1,0),(0,0,1),(1,0,0)\).

On \([-1,h_*]\) the sharp slope is \(x(h)=(2-h+\sqrt{(2-h)^2+4})/4\). Put \(h_*=2-2x_*+1/(2x_*)\), where \(x_*\) is the unique root of \(16x^4-32x^3+4x^2+8x+7\) in \((49/40,613/500)\). On \([h_*,1]\) the sharp slope is the larger root of
\[
8\lambda^2-(13-4h+h^2)\lambda+4-3h=0.
\]
The two formulas agree at \(h_*\), which lies between \(-440130249169/10^{13}\) and \(-440130249168/10^{13}\). They give an explicit attaining rank-two matrix at every \(h\). [Earlier closed interval](ch39-native-anisotropic-two-positive.md) · [Three-positivity profile](ch39-native-anisotropic-three-positive-exterior.md)

## Normalization and block decomposition

Use the complex-linear map on \(M_4(\mathbb C)\)
\[
\Lambda_K(M)=\operatorname{tr}(M)I_4/4+\sum_{ij}K_{ij}(T_i\otimes T_j)(M),\qquad T_i=[\sigma_i,\cdot]/(2i),
\]
with axes \((X,Y,Z)=(j,k,i)\), \(K=t\,\operatorname{diag}(1,1,h)P\), \(t\ge0\), and \(P\) with rows \((0,1,0),(0,0,1),(1,0,0)\). Use the normalized Choi operator for \(\Omega_4=\sum_r|r,r\rangle/2\), and the vectorization \(\operatorname{vec}(A)_{r,o}=A_{o,r}\). The pairing on a rank-one input and a test with an unrestricted reference qubit is four times the Choi form on \(A=\sum_{j=1}^2Y_j X_j^\dagger\). Every complex matrix of rank at most two has this form by singular value decomposition. The reference cut is across the whole physical pair, and spectral decomposition makes the rank-one input tests sufficient for positivity on the amplified positive cone.

In the diagonal calibration let \(s=(|01\rangle-|10\rangle)/\sqrt2\), \(e_i=(\sigma_i\otimes I)s\), \(v_\pm=(e_1\pm i e_2)/\sqrt2\), and \(P_w=ww^\dagger\) for a unit vector. Transport back by conjugation with \(G=I_2\otimes (I_2-i(X+Y+Z))/2\). Write \(J=I_{16}/16-t W/4\). In \((s,e_1,e_2,e_3)\) the diagonal block of \(W\) is \((g\mathbf1^T+\mathbf1 g^T)/4\), \(g=(-(2+h),h,h,2-h)\). Its off-diagonal blocks are \(\sum_i k_i(\Pi_{E_{0i}+E_{i0}}-\Pi_{E_{j\ell}-E_{\ell j}})\), with \(k=(1,1,h)\), \(\{i,j,\ell\}=\{1,2,3\}\), and \(\Pi\) the orthogonal line projector. This follows by expanding the double commutators, or by the exact affine matrix-unit replay in both calibrations.

For \(0\le a=-h\le1\), write \(A=\left(\begin{smallmatrix}B&u\\v^\dagger&d\end{smallmatrix}\right)\) in the displayed order, isolating \(e_3\). The axial diagonal coefficient is \(\beta=1+a/2\), and its coupling to \(B\) is \(2\operatorname{Re}(\bar d\,\ell(B))\) with \(\ell(B)=(a B_{00}+B_{11}+B_{22})/2\). The axial off-diagonal sector has nonpositive \(W\) form. Let \(W_3\) be the compression to \(B\), a \(3\) by \(3\) matrix. The diagonal block of \(W_3\) has Gershgorin upper bounds \(a/2,1/2,1/2\). Its off-diagonal block consists of the two singlet–planar symmetric projections of weight \(1\) and the planar skew projection of weight \(a\). Therefore \(W_3\preceq I\). For a rank-one unit \(B=Y X^\dagger\) with unit factors, the diagonal form is \(\operatorname{Re}(\overline{\operatorname{tr}B}\operatorname{tr}(\operatorname{diag}(-2+a,-a,-a)B))/2\ge-1\), since the trace factors have moduli at most \(1\) and \(2\). The positive off-diagonal block then gives \(\langle B,W_3B\rangle\ge-1\). Also \(|\ell(B)|\le1/2\) on every rank-one unit \(B\) by the operator norm of \(\operatorname{diag}(a,1,1)/2\).

## Upper bound for all complex rank-two tests

Let \(\lambda>\max(1,\beta)\), \(\delta=\lambda-\beta\), and \(q(B)=\lambda\|B\|_F^2-\langle B,W_3B\rangle\), which is positive definite. Suppose the rank-one inequality \(q(B)\ge|\ell(B)|^2/\delta\) holds on all complex rank-one \(B\), and
\[
(\lambda-1/2)^2/\delta>\lambda+1.
\tag{1}
\]
If \(\operatorname{rank}A\le2\) and \(d\ne0\), the Schur complement \(B-uv^\dagger/d\) has rank at most one. The singular value bound for distance to rank one implies \(\|u\|\,\|v\|\ge |d|\sigma_2(B)\). Thus \(\|u\|^2+\|v\|^2\ge 2|d|\sigma_2(B)\), which holds also when \(d=0\). Completing the square in \(|d|\), with \(\sigma_2=\sigma_2(B)\), yields
\[
\langle A,(\lambda I-W)A\rangle
\ge q(B)- (|\ell(B)|-\lambda\sigma_2)_+^2/\delta .
\]
If \(B=s_1 B_1+s_2 B_2\) is the singular value decomposition with unit orthogonal rank-one terms, let \(b=|\ell(B_1)|\), \(c=\lambda-1/2>0\) and \(r=s_2/s_1\) if \(s_1>0\). The right-hand side divided by \(s_1^2\) is bounded below by
\[
q(B_1+r B_2)-(b-cr)_+^2/\delta .
\]
On \([0,b/c]\) this is a strictly concave quadratic by \(q(B_2)\le\lambda+1<c^2/\delta\). At zero it is nonnegative by the rank-one inequality, and at \(b/c>0\) it is strictly positive by positive definiteness. For \(r>b/c\) only the positive definite form remains. If \(b=0\), positive definiteness serves throughout. This proves strict positivity for rank-two \(B\). For rank-one \(B\), direct square completion yields the nonnegative rank-one residual plus \(\delta|d-\ell(B)/\delta|^2\) and an axial off-diagonal cost at least \(\lambda(\|u\|^2+\|v\|^2)\). With \(B=0\) the form is strict on nonzero \(A\). Consequently all nonzero equality matrices have \(A=B\oplus[\ell(B)/\delta]\) with rank-one \(B\) attaining its inequality.

## Exact rank-one optimization with arbitrary complex factors

Set \(z=1/(4\delta)\). In this proof \(z\) is a scalar. We use distinct letters for planar vectors. On a rank-one unit \(B=YX^\dagger\), take \(Y_0,X_0\) real nonnegative by independent phase choices. Write \(R=Y_0 X_0\) and \(S=\|Y_{\rm pl}\|\|X_{\rm pl}\|\), so \(R+S\le1\). For unit normalized planar components \(p,q\) of \(Y,X\), let \(C_{\rm H}=|q^\dagger p|\) and \(D_{\rm T}=|p^T q|\), each in \([0,1]\). The diagonal contribution including the axial square is
\[
[-(2-a)/2+a^2 z]R^2+(z-a/2)S^2 |q^\dagger p|^2
+ (2az-1)RS\,\operatorname{Re}(q^\dagger p).
\]
The symmetric singlet–planar projections add \((1-R^2-S^2)/2+RS\operatorname{Re}(p^T q)\), and the planar skew projection adds \(a S^2(1-|p^Tq|^2)/2\). Terms where a normalized planar component is absent are interpreted by zero factors.

For \(z>a/2\), bound \(C_{\rm H}\le1\), the Hermitian-overlap cross term by \(|2az-1|RS\), and the bilinear cross term by \(RS D_{\rm T}\). This leaves \(1/2\) plus a homogeneous quadratic in \(R,S\). For \(R+S>0\) write \(R=r(R+S)\) and \(S=(1-r)(R+S)\). Any value above \(1/2\) is bounded by that quadratic evaluated on \(R+S=1\), strictly so if \(R+S<1\). Every radial-boundary value is attainable. Choose \(\tau\in\{-1,1\}\) with \(\tau(2az-1)=|2az-1|\), and take \(q=\tau p\) with \(\tau p^T p=D_{\rm T}\) real. Such unit planar vectors exist because \((\sqrt{(1+D_{\rm T})/2},i\sqrt{(1-D_{\rm T})/2})\) has the prescribed positive self-product and multiplication by \(i\) switches its sign. Choose \(Y_0=X_0=\sqrt r\), and planar norms \(\sqrt{1-r}\). Equivalently the signed singlet diagonal of \(B\) after global phase is \(\tau r\) and its planar trace is \(1-r\).

With \(m=(1-r)D_{\rm T}\), the resulting maximal expression to compare with \(\lambda\), after subtracting \(\lambda\), is
\[
(1-\tau)r+\bigl[-(2-a)/2-(1-\tau)\bigr]r^2+rm-a m^2/2
+z(1-(1-\tau a)r)^2-\lambda .
\tag{2}
\]
Here \(0\le r\le1\) and \(0\le m\le1-r\). This derivation optimizes the product of arbitrary complex left and right factors. If \(a>0\), the maximizing \(m\) is \(\min(r/a,1-r)\). The first piece is \(0\le r\le r_c=a/(1+a)\) and uses \(m=r/a\). The second uses \(m=1-r\). For \(a=0\) the second piece applies, with freedom in \(m\) at \(r=0\).

## Right join and the quadratic branch

Put \(x=(2+a+\sqrt{(2+a)^2+4})/4\), so \(a=2x-2-1/(2x)\) and \(x-\beta=1/(4x)\). First use \((1+\sqrt2)/2\le x\le32/25\) and \(x\le\lambda\le x+1/100\). Then \(a\le271/1600<17/100\), \(z>a/2\), \(2az<1\) and \(z>1\). Indeed \(z=x/(1+4(\lambda-x)x)\), with \(1207/1000<x\le32/25\). Inequality (1) follows from the strictly positive rational margin
\[
(1207/1000-1/2)^2-(129/100+1)(250/1207+1/100)=3177443/1207000000.
\]
Use \(\tau=-1\). On the first piece of (2), the quadratic has strictly negative derivative \(2-2z(1+a)\) at zero, hence its maximum occurs at one of the endpoints. On the second piece the quadratic is \(z-\lambda-a/2+U r-Cr^2\), where \(U=3+a-2z(1+a)\) and \(C=4-z(1+a)^2\). These bounds give \(C>2\), \(0<U<117/100\) and \(0<r_*=U/(2C)<1/2\). Let \(F(\lambda,a)=z-\lambda-a/2+U^2/(4C)\), the maximum on \([0,1/2]\) of this quadratic.

At \(\lambda=x+e\), \(0\le e\le1/100\), the real-piece value at a fixed \(0\le r\le1/2\) decreases strictly as \(x\) increases and \(a=a(x)\). Its derivative is
\[
a'(x)\,[r-1/2-2z r(1-(1+a)r)]+z'(x)(1-(1+a)r)^2-1,
\]
with \(z'=1/(1+4ex)^2\le1\). The first term is strictly negative throughout this \(r\) interval, and the remaining terms sum to a nonpositive value. Thus the maximum \(F\) also decreases strictly in \(x\) at fixed \(e\). At \(\lambda=x\), the sign of \(F\) is the sign of \(U^2-2a C\). Substitution of \(a(x)\) gives \(U^2-2aC=2(16x^4-32x^3+4x^2+8x+7)\). At \(x=49/40,613/500\) the signs are respectively positive and negative. Denote the unique zero on this panel by \(x_*\). For \(x\le x_*\) one has \(a<1/20,\ x<123/100\), hence \(U\ge3-2(123/100)(21/20)\) and \(C\le4\). These imply \(r_*>1/21\ge r_c\), so the real vertex is in the second piece. For \(x>x_*\), take \(\lambda=x\). The real piece is strictly negative and the first piece has value zero at \(r=0\), so the upper bound is attained only at \(r=0\).

For fixed \(a\), the real-piece value strictly decreases with \(\lambda\), since \(z\) decreases and the constant \(-\lambda\) decreases. The maximum \(F\) also strictly decreases. At \(e=1/100\) its maximum over \(x\) is at the left edge \(a=0\). There \(\lambda>1217/1000\), where \(F(1217/1000,0)=-866/38625\). For \(x<x_*\), this proves existence and uniqueness of a zero at \(\lambda\in(x,x+1/100)\). At this zero the value at \(r=0\) is strictly negative and the real vertex is the unique maximizing \(r\). At \(x=x_*\), \(\lambda=x\) attains at \(r=0\) and at the strictly interior real vertex. The first piece has no further equality because its initial derivative is strict and its value at \(r_c>0\) is strictly below the real vertex. Multiplying \(F=0\) by \(4C\delta\) and simplifying (or directly expanding \(4C(\lambda+a/2-z)=U^2\)) gives \(8\lambda^2-(13+4a+a^2)\lambda+4+3a=0\). For \(a<1/20\) its vertex is below \(1\), so the zero above \(1\) is the larger root.

## Continuation to the left endpoint

For \(32/25\le x\le(3+\sqrt{13})/4\), let \(\lambda=x\), so \(z=x>a/2\). Inequality (1) follows from \(4x^2(x-1)>1\), already strict at \(32/25\) and increasing. For \(ax\le1/2\), take \(\tau=-1\). Here \(a\le25/64<2/5\), hence \(x<7/5\) by the formula for \(x\). The coefficient \(C=4-x(1+a)^2>157/125\), \(U\le 3-2x\le11/25\), and the real-piece maximum is at most \(-a/2+(\max(U,0))^2/(4C)<0\) since \(a\ge271/1600\). The first piece has strictly negative initial derivative, so only \(r=0\) attains.

For \(ax>1/2\), take \(\tau=1\). Here \(a>1/3\) because \(x(1/3)<3/2\). Let \(b=1-a\in[0,2/3)\). The real piece is \(-a/2+U r-Cr^2\) with \(U=2-(1+2x)b\) and \(C=2-x b^2>0\). Its discriminant is
\[
U^2-2aC=-8x b(1-Mb+b^2/4),\qquad M=x/2+3/4+1/(8x).
\]
For \(a\le1/2\), \(5/4<x<3/2\), so \(M\le8/5\) and \(Mb-b^2/4\le43/45\) by maximizing \((8/5)b-b^2/4\) on \([0,2/3]\). For \(a\ge1/2\), \(x<5/3\) and \(b\le1/2\) give \(Mb\le101/120\). For \(a<1\) the real piece is strictly negative, and the first piece has strictly negative initial derivative \(2x(a-1)\), giving only \(r=0\). At \(a=1\), (2) vanishes on the full first piece at \(m=r\). The real piece equals \(-2(r-1/2)^2\), so its only equality is at the common endpoint.

## Attainment, all equality lines and the positive-h obstruction

For \(-1<h<h_*\), the \(r=0\) equality in the complex rank-one bound forces unit collinear planar factors and a zero bilinear self-product. This gives the two circular projectors \(P_{v_\pm}\), up to scalar. The axial square fixes \(d=2x\) at the unit rank-one normalization. For \(h_*\le h\le0\) the real-vertex equality has \(0<r_*<1/2\), \(m=1-r_*\), and \(2az-1<0\). Equality in the Hermitian-overlap estimate forces collinear unit planar factors and their negative relative sign in the phase convention \(Y_0,X_0\ge0\). Equality in the bilinear estimate fixes their phase to a purely imaginary planar vector in that convention. Equivalently, take any real unit \(e\in\operatorname{span}_{\mathbb R}(e_1,e_2)\) and the rank-two matrix
\[
A=(i\sqrt r\,s+\sqrt{1-r}\,e)(-i\sqrt r\,s+\sqrt{1-r}\,e)^\dagger+
2z(1-(1+a)r)P_{e_3},\qquad r=r_* .
\]
Its right kernel is spanned by the real planar perpendicular to \(e\) and \(\sqrt{1-r}\,s-i\sqrt r\,e\). The circular right kernels instead contain \(s\). Both kinds occur at the join, where \(r_*\) is positive, approximately \(0.09089219\). Only the mixed family attains above the join through \(h=0\). At \(h=-1\) the equality matrices, up to scalar, are \(P_w+2x P_{e_3}\) with \(w=\sqrt r\,s+v\), \(0\le r\le1/2\), \(v\) planar, \(\|v\|^2=1-r\) and \(v^T v=r\) in the \((e_1,e_2)\) coordinates. These conditions follow from the positive Hermitian-overlap sign and \(m=r\), and also give explicit attainment in (2).

Conjugate each equality matrix by \(G\) and divide by its Frobenius norm. All nonzero slope maximizers are the complex scalar multiples of the indicated matrices in their respective domains. For \(t>0\) these yield the unit Choi minimizers. For \(t=0\) every unit admissible test minimizes. The sharp floor for \(-1\le h\le0\) is \((1-4t\lambda_2(h))/16\). Positivity of the qubit amplification is equivalent to \(0\le t\le1/(4\lambda_2(h))\).

For every \(0<h\le1\), use \(A=P_{e_1}+2xP_{e_3}\), where \(x=(2-h+\sqrt{(2-h)^2+4})/4\) still. Direct substitution gives \(\langle A,(W-xI)A\rangle=h/2>0\). This yields strict failure of the simple branch on the entire positive side and establishes its maximal domain \([-1,h_*]\) inside the full signed interval.

## Calibration for nonnegative \(h\)

Use the map \(\Lambda_K(M)=\operatorname{tr}(M)I_4/4+\sum_{ij}K_{ij}(T_i\otimes T_j)(M)\), with \(T_i=[\sigma_i,\cdot]/(2i)\), \((X,Y,Z)=(j,k,i)\), \(K=t\operatorname{diag}(1,1,h)P\), \(t\ge0\) and \(P\) having rows \((0,1,0),(0,0,1),(1,0,0)\). Let \(e_0=(|01\rangle-|10\rangle)/\sqrt2\), \(e_i=(\sigma_i\otimes I)e_0\), and write \(V=[e_0,e_1,e_2,e_3]\). The lab lift of a matrix \(A\) in these coordinates is \(GVAV^\dagger G^\dagger\), where \(G=I_2\otimes (I_2-i(X+Y+Z))/2\). The second factor of \(G\) cycles \(X\to Y\to Z\to X\). Use reference-first \(\operatorname{vec}(A)_{r,o}=A_{o,r}\) and \(\Omega_4=\sum_r|r,r\rangle/2\).

Write \(\langle A,B\rangle=\operatorname{tr}(A^\dagger B)\). The calibrated normalized Choi pulls back to \(J=I_{16}/16-tW/4\) under the lab lift. Indeed \(J_{(r,o),(s,p)}=\Lambda_K(E_{rs})_{o,p}/4\), and for a diagonal-axis term the map derivative is \(-[L_i,[R_i,M]]/4\), with \(L_i=\sigma_i\otimes I\), \(R_i=I\otimes\sigma_i\). Expanding these commutators gives the W contribution
\[
(\,|L_iR_i\rangle\langle I|+|I\rangle\langle L_iR_i|-|L_i\rangle\langle R_i|-|R_i\rangle\langle L_i|\,)/4
\]
where matrix kets denote vectorization. In the sector frame the diagonal block is \(B=(g\mathbf1^T+\mathbf1 g^T)/4\) with \(g=(-2-h,h,h,2-h)^T\). The off-diagonal terms are \(k_i(\Pi_{E_{0i}+E_{i0}}-\Pi_{E_{j\ell}-E_{\ell j}})\), where \(k=(1,1,h)\), \(\{i,j,\ell\}=\{1,2,3\}\), and \(\Pi\) denotes the orthogonal line projector. The replay computes the normalized matrix-unit assembly for both diagonal and physical cyclic axes, entry by entry and symbolically in \(h,t\).

For pure input and test with unrestricted reference qubit and physical columns \(X_j,Y_j\), matrix-unit expansion gives the amplified expectation \(4\langle\operatorname{vec}(A_{\rm lab}),J_K\operatorname{vec}(A_{\rm lab})\rangle\) with \(A_{\rm lab}=\sum_{j=1}^2 Y_jX_j^\dagger\). Complex SVD gives such a factorization for every matrix of rank at most two. Scaling the vectors to unit norm changes the expectation by a positive factor. The reference cut is across the whole physical pair, and spectral decomposition reduces the PSD cone to pure inputs.

## Mixed witness and root

Let \(u=1-h\), \(0\le u\le1\), and let \(\lambda\) be the larger root of
\[
P_h(L)=8L^2-(13-4h+h^2)L+4-3h=0.
\]
Here \(P_h(1)=-1+h-h^2<0\) and \(P_h(5/4)=1+u/2-5u^2/4>0\), the latter by concavity and its endpoint values. Thus \(1<\lambda<5/4\). Also \(P_h(9/8)=-(3u-1)^2/8\), so \(\lambda\ge9/8\) with equality precisely at \(h=2/3\).

Put \(D=\operatorname{diag}(i,1,1,1)\) and write \(A=DFD\), preserving complex rank and Frobenius norm. This sends the diagonal block to
\[
B'=\begin{pmatrix}
-1-h/2&1/2&1/2&h/2\\1/2&h/2&h/2&1/2\\
1/2&h/2&h/2&1/2\\h/2&1/2&1/2&1-h/2
\end{pmatrix},
\]
and preserves each symmetric and skew line in the off-diagonal form. For a real planar unit \(e\), take
\(F=|\sqrt a\,e_0+\sqrt b\,e\rangle\langle\sqrt a\,e_0+\sqrt b\,e|+dP_{e_3}\) with \(a,b,d>0\). The deficit \(\langle A,(L I-W)A\rangle\) is the quadratic form of
\[
H(L)=\begin{pmatrix}
L+1+h/2&L-3/2&-h/2\\L-3/2&L-h/2&-1/2\\-h/2&-1/2&L-1+h/2
\end{pmatrix}
\]
on \((a,b,d)\). It suffices to compute for \(e=e_1\), since real planar rotations preserve all sectors. Under the substitution \(b=m-a\), the \(a^2\) coefficient of this form is 4 and its Schur complement in \((m,d)\) is \(L I_2-C_h\) for a fixed real symmetric \(C_h\). Since \(\det H(L)=P_h(L)/2\), the larger root makes the Schur complement positive semidefinite and singular. The entries coupling \(a\) to \(b\) and \(b\) to \(d\) are strictly negative. All its off-diagonal entries are nonpositive. Replacing the coordinates of a real kernel vector by their absolute values cannot increase the energy. Positive semidefiniteness then gives a nonnegative kernel vector, and the two strictly negative edges force all three entries positive. Normalize it as \(f=(r,1-r,d)\). Its last two equations give
\[
D_0=2\lambda(u+2)-u^2-4u-2,\quad
r=(4\lambda^2-4\lambda-u^2)/D_0,\quad
d=(2+2u-u^2-2\lambda u)/D_0.
\]
The numerator for \(d\) is positive since \(\lambda<5/4\), hence \(D_0>0\). These equations also give \(d=(1-u r)/(2(\lambda-1+h/2))\). With \(z=1/(4(\lambda-1+h/2))\), the formula for \(r\) agrees on the root with \((3-h-2zu)/(2(4-zu^2))\), the mixed vertex on the negative half continued to this interval. Its denominator is positive since \(\lambda\ge9/8\), \(u\le1\), and \(z\le2\).

## Complex upper bound

Use positive weights \(w_0=(\lambda-1)/\sqrt\lambda,\ w_1=w_2=\sqrt\lambda,\ w_3=(\lambda-r)/(d\sqrt\lambda)\), and \(C=\operatorname{diag}(\sqrt{w_i})\). The identity
\[
\lambda d-\lambda+r=u(6\lambda-4\lambda^2-u)/D_0
\]
implies \(w_3\le\sqrt\lambda\), strictly for \(h<1\). In fact \(6L-4L^2\) decreases on \([1,5/4]\) and equals \(5/4\) at the right endpoint.

For every complex \(F\) of rank at most two, \(Z=CFC\) has rank at most two. If \(Q\) is its range projection, then \(\operatorname{tr}Z=\langle Q,Z\rangle\), so \(\gamma(Z)=\|Z\|_F^2-|\operatorname{tr}Z|^2/2\ge0\). This argument applies to arbitrary nonnormal \(F\) and to ranks zero and one. Subtract \(\gamma(Z)\) from the deficit. Each off-diagonal pair \((i,j)\) then has coefficients \(\lambda-\omega-w_iw_j\) on lines with W eigenvalue \(\omega\). For \(01,02\) the largest eigenvalue is 1 and the weight product is \(\lambda-1\). For \(03\) the largest eigenvalue is \(h\) and the product is at most \(\lambda-1\). On triplet pairs the largest eigenvalue is zero, and the weight product is at most \(\lambda\). Thus all remaining off-diagonal coefficients are nonnegative.

The diagonal residual is \(N=\lambda I_4-B'-\operatorname{diag}(w_i^2)+ww^T/2\). Its columns 1 and 2 coincide, so its form is that of the submatrix \(N_{\rm red}\) on indices \((0,1,3)\) evaluated at \((F_{00},F_{11}+F_{22},F_{33})\). The chosen weights give \(N_{\rm red} f=H(\lambda) f=0\) directly. The leading entry and two-by-two principal determinant are
\[
(N_{\rm red})_{00}=\lambda+1+h/2-(\lambda-1)^2/(2\lambda)>0,\qquad
\det(N_{\rm red})_{\{0,1\}}=u(2\lambda-1)/\lambda\ge0.
\]
For any complex triple subtract a complex multiple of \(f\) to zero the last coordinate, using \(d>0\). The \(N_{\rm red}\) form is unchanged, and the leading principal block is positive semidefinite, including at \(h=1\). This proves \(\langle A,WA\rangle\le\lambda\|A\|_F^2\) on the entire complex rank-at-most-two cone.

At \(f=(r,1-r,d)\), the nonzero eigenvalues of \(Z\) are both \((\lambda-r)/\sqrt\lambda\), so \(\gamma=0\). The only off-diagonal coordinates of the witness are in the zero-residual symmetric singlet–planar eigenspace. Its transformed test in the original sector frame is
\[
A=(i\sqrt r\,e_0+\sqrt{1-r}\,e)(-i\sqrt r\,e_0+\sqrt{1-r}\,e)^\dagger+dP_{e_3}.
\]
Here the notation for the \(e_i\) also denotes their coordinate vectors when working in the sector. Rank is two and squared Frobenius norm is \(1+d^2\). The sharp Choi floor is \((1-4t\lambda)/16\), so \(\mathrm{id}_2\otimes\Lambda_K\) is positive exactly on \(0\le t\le1/(4\lambda)\). In the lab put \(y=G(i\sqrt r\,e_0+\sqrt{1-r}e)\), \(x=G(-i\sqrt r\,e_0+\sqrt{1-r}e)\), and \(z_{\rm ax}=Ge_3\). Take the input columns \((x,\sqrt d\,z_{\rm ax})/\sqrt{1+d}\) and test columns \((y,\sqrt d\,z_{\rm ax})/\sqrt{1+d}\). Their amplified expectation is \((1+d^2)(1-4t\lambda)/(4(1+d)^2)\).

For \(0\le h<1\) the same certificate identifies every nonzero equality matrix up to nonzero complex scaling. The diagonal triple is forced into the kernel line of \(N_{\rm red}\), axial off-diagonal entries vanish, and vanishing \(\gamma\) forces \(Z\) to be a scalar times a rank-two orthogonal projection. The scalar can be chosen to make \(F\) positive semidefinite with the diagonal triple \(f\). Since \(d>0\), its singlet–planar block has rank one. Its singlet components are real because the corresponding skew residuals vanish and the block is Hermitian. With \(r>0\), this characterizes the stated real planar vector in \(F\). At \(h=1\) the certificate instead has \(w_1=w_2=w_3\) and forces \(Z\) to be a scalar times a real rank-two orthogonal projection with fixed singlet overlap \((\lambda-1)r/(\lambda-r)\). Indeed the skew residuals are strict in every pair and the rank-one diagonal residual imposes just this linear relation between singlet mass and total trace after weighting. Real triplet rotations are transitive on such projections, by choosing the normalized projection of \(e_0\) and an orthogonal pure triplet vector in their range. Thus at \(h=1\) the witness has the full triplet rotation orbit. The endpoint parameters are \(\lambda=(5+\sqrt{17})/8,\ r=1/4,\ d=(\sqrt{17}-1)/4\). At \(h=0\) the slope is \((13+\sqrt{41})/16\), as in the negative-half proof.

## Real planar and axial branch

Use real matrix entries in the specified singlet–triplet frame, before the physical unitary lift. Write
\[
\mu=(1+\sqrt{1+(1-h)^2})/2,\qquad s=2\mu-h=u+\sqrt{1+u^2}.
\]
The real witness \(P_e+sP_{e_3}\) for any real planar unit \(e\) realizes \(\mu\) through the top eigenvalue of the compression on \((P_e,P_{e_3})\). This is the exact maximum over the whole real rank-at-most-two class in this frame.

To prove the real upper bound use the real row reflection \(A=UF\) with \(U=\operatorname{diag}(-1,1,1,1)\). The diagonal sector still has \(B'\), while symmetric and skew lines swap roles only in pairs \(0i\). Set \(v_1=v_2=\sqrt\mu,\ v_3=\sqrt\mu/s,\ v_0=(1+hs)/(2\sqrt\mu)\), \(C_R=\operatorname{diag}(\sqrt{v_i})\), and \(Z_R=C_RFC_R\). The real quadratic identity needed here is the inequality
\[
\|\operatorname{sym} Z_R\|_F^2-(\operatorname{tr}Z_R)^2/2\ge0.
\]
The kernel of \(Z_R\) is totally isotropic for its real symmetric part. A positive or negative eigenspace of that part intersects this kernel only trivially, so each such eigenspace has dimension at most \(\operatorname{rank}Z_R\le2\). According to the sign of the trace, bound its absolute value by the sum of the positive or absolute negative eigenvalues and use scalar Cauchy–Schwarz. This proves the displayed inequality with no symmetry assumption on \(F\).

Subtract this nonnegative form from the real deficit at \(\mu\). The remaining skew coefficients are \(\mu-k_i\ge0\) on the \(0i\) pairs, and \(\mu+k_i>0\) on complementary triplet pairs. Each symmetric coefficient is \(\mu-v_i v_j\ge0\). Indeed \(s\ge1\), \(hs\le1\) from \(s^{-1}=\sqrt{1+u^2}-u\ge h\), and \(v_0v_3=\mu-1+h\) using \(s^{-1}=2(\mu-1)+h\). The diagonal residual has the same weight formula as before with \(\mu,v\) and identical columns 1 and 2. Its reduction annihilates \(f_R=(0,1,s)\) since \(2\mu-h=s\) and \(s[2(\mu-1)+h]=1\). The leading reduced block has entries \(N_{00}\ge\mu/2+1+h/2\ge3/2\), \(N_{01}=(hs-1)/4\), and \(N_{11}=(\mu-h)/2\). Hence for \(h<1\) its determinant is at least \(3u/4-u^2/16>0\), and for \(h=1\) the leading block is positive semidefinite directly. Subtract a multiple of \(f_R\) to erase the third coordinate and conclude the upper bound on all real rank-at-most-two matrices. The real witness gives equality directly, and its lifted normalized Choi floor is \((1-4t\mu)/16\) on that real class.

To see the strict comparison for every \(0\le h\le1\), evaluate the mixed deficit at \(L=\mu\) on \(f_\epsilon=(\epsilon,1-\epsilon,s)\). Its value vanishes at zero and has derivative \(h-3+(1-h)s=-2-u+us<0\), using \(s\le1+\sqrt2<5/2\). The mixed witness with small positive \(\epsilon\) thus has slope strictly above \(\mu\), and the exact complex bound gives \(\lambda>\mu\) throughout. There is no positive-side crossing of these two slopes. The field restriction in this comparison is expressed in the calibrated sector coordinates and transported with the witnesses.

## Reproduce the exact checks

Run the [symbolic replay](ch39-native-anisotropic-two-positive-profile.py) with Python 3 and SymPy 1.14.0, using assertions.

    python3 -BS ch39-native-anisotropic-two-positive-profile.py

The replay derives the normalized Choi blocks directly from the channel and checks the two branch equations, the parameter join and the physical witnesses. The rank estimates above extend those exact identities to the full parameter intervals.
