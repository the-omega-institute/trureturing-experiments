# Linear stability at the fourth eigenvalue of a real five-by-five Gram

Let \(B\) be real symmetric positive semidefinite on
\(\mathbb R^5\otimes\mathbb R^5\) with
\((v\otimes w)^TB(v\otimes w)\le\|v\|^2\|w\|^2\) for all real \(v,w\).
Write \(\lambda_1\ge\cdots\ge\lambda_{25}\) for its raw eigenvalues with
multiplicities, including zeros, and let \(p_5=\sum_{j=1}^5\lambda_j\).
Then
\[
 \lambda_4\ge4-\delta\ \Longrightarrow\
 \begin{cases}
   \lambda_5\le2+58\delta & (0\le\delta\le1/100),\\
   \lambda_5\le2+31\delta & (0\le\delta\le1/10000).
 \end{cases}
\]

## Contractive pencil

For orthonormal leading eigenvectors \(u_j\), reshape them by
\(v^T\operatorname{mat}(u_j)w=\langle u_j,v\otimes w\rangle\)
and set \(A(x)=\sum_{j=1}^5 x_j\sqrt{\lambda_j}\operatorname{mat}(u_j)\).
Cauchy–Schwarz, positivity of the remaining eigenvalues, and the product
cap give \(|v^TA(x)w|\le\|x\|\|v\|\|w\|\).
Frobenius orthogonality gives \(\|A(x)\|_F^2=\sum_j\lambda_jx_j^2\).

The analytic argument below applies to any real linear pencil
\(A:\mathbb R^5\to\mathbb R^{5\times5}\) such that \(\|A(x)\|\le\|x\|\)
and \(\|A(x)\|_F^2\ge(4-\delta)\|x\|^2\) on a four-dimensional coefficient
subspace. It bounds the minimum of \(\|A(z)\|_F^2\) over unit \(z\).
For the Gram pencil the first four coordinates give the required subspace
and the minimum is \(\lambda_5\). Unmarked matrix norms are operator norms.

## A transverse slice with an invertible retained block

Assume \(0<\delta\le1/100\). The determinant of \(A\) is continuous
and odd on the unit sphere of the four-dimensional subspace. A path
between antipodes gives a unit zero \(a\). The rank at \(a\) is four
since the squared singular values are at most one and their sum exceeds
three. In a common left and right orthogonal alignment of the pencil,
\(A(a)=\operatorname{diag}(D,0)\) with \(D\) positive diagonal of order four.
For \(P=I-D^2\) we have \(P\succeq0\), \(\operatorname{tr}P\le\delta\),
and \(\|I-D\|\le\delta\).

Orthogonality to \(a\) and vanishing of the last diagonal entry of \(A(c)\)
are two linear conditions on the four-dimensional coefficient space.
Choose a plane in their common kernel. For unit \(c\) on its circle, write
\[
 C=A(c)=\begin{pmatrix}U&b\\k^T&0\end{pmatrix},\qquad
 S=\operatorname{sym}U,\quad K=(U-U^T)/2.
\]
For fixed unit \(v\in\mathbb R^4\), the map \(x\mapsto A(x)(v,0)\)
is contractive. Its Gram matrix on any orthonormal pair of coefficient
directions is at most \(I_2\). The determinant of that deficit on \(a,c\)
gives
\[
 |\langle Dv,Uv\rangle|^2
 \le (1-\|Dv\|^2)(1-\|Uv\|^2-(k^Tv)^2)\le\delta.
\]
Replacing \(D\) by \(I\) costs at most \(\delta\) in the scalar inner product
since \(\|U\|\le1\). Thus \(\|S\|\le\alpha=\sqrt{\delta}+\delta\),
and \(\|K\|\le1\) by averaging \(U\) and \(-U^T\).

For \(x=t^2>0\), the right contraction deficits of \(A(a)\pm tC\)
are \((1+t^2)I-(A(a)\pm tC)^T(A(a)\pm tC)\succeq0\).
Their last diagonal entry is \(\beta_x=1+x(1-\|b\|^2)\ge1\)
and the off-diagonal Gram columns are \(\pm tDb+t^2U^Tb\).
Take both Schur complements, average, and divide by \(t^2\) to obtain
\[
 I-U^TU-kk^T+P/x
 \succeq \frac{Dbb^TD+xU^Tbb^TU}{\beta_x}. \tag{1}
\]
Adding and subtracting \(Dbb^TD\) gives
\(\|bb^T-\beta_x^{-1}Dbb^TD\|\le 2\delta+x/4\).
In detail, the change from \(b\) to \(Db\) costs at most \(2\delta\)
and the change of scalar factor costs at most
\(x\|b\|^2(1-\|b\|^2)\le x/4\) by completing the square.
Drop the positive \(x\)-term in (1), use \(x=2\sqrt{\delta}\), and
average the resulting bound with its version for \(C^T\). Since
\((U^TU+UU^T)/2=K^TK+S^2\) and \(S^2\succeq0\), we get
\[
 M=K^TK+bb^T+kk^T\preceq(1+\beta)I,\qquad
 \beta=\sqrt{\delta}+2\delta.
\]
The slice energy bound gives
\(\operatorname{tr}M=\|C\|_F^2-\|S\|_F^2\ge4-\delta-4\alpha^2\).

Let \(\omega_K(v,w)=\langle v,Kw\rangle\) and use the Euclidean duals
\(b^\flat,k^\flat\). The scalar coefficient of
\(b^\flat\wedge k^\flat\wedge\omega_K\) in a fixed volume form
is odd and continuous on the circle because \(b,k,K\) depend linearly on
\(c\). Choose a zero. If \(b,k\) are independent, evaluation in a frame
adapted to their span gives \(\omega_K|_{V\times V}=0\) on
\(V=\operatorname{span}(b,k)^\perp\). If they are dependent, their common
orthogonal complement has dimension at least three. Choose a unit
\(v_1\) there and a unit \(v_2\) there orthogonal to \(v_1,Kv_1\).
Their span is a two-plane \(V\) with the same vanishing property.

With \(W=V^\perp\), the trace of \(M\) on \(V\) is the squared Frobenius
norm of the \(V\)-to-\(W\) block of \(K\). The trace on \(W\) is at most
\(2(1+\beta)\). Skew symmetry gives equal squared norms for the two
off-diagonal blocks, so \(\|K\|_F^2\ge4-2\rho\) with
\(\rho=\delta+4\alpha^2+2\beta\). A real skew matrix of order four has
two pairs of equal singular values by its orthogonal planar-block form.
Each singular square is at most one, so the smaller pair is at least
\(1-\rho\). Throughout the interval
\(1-\rho\ge4385/6250>(67/80)^2\) and \(\alpha\le11/100\).
Fix this \(c\). Using \(\|Uv\|\ge\|Kv\|-\|Sv\|\), we have
\(\sigma_{\min}(U)\ge291/400\) and
\[
 \epsilon=\|I-UU^T\|=\|I-U^TU\|\le75319/160000.
\]

## A second Schur comparison and the skew polar factor

Put \(d=\|b\|^2\), \(U_b=U^Tbb^TU\), \(D_b=Dbb^TD\), and
\(E=I-U^TU-kk^T-bb^T\). Equation (1) and \(\beta_x\le1+x\) give
\[
 F_x=E+P/x+bb^T-\frac{D_b+xU_b}{1+x}\succeq0 .
\]
In \(I-C^TC\succeq0\), increase the last diagonal from \(1-d\) to \(1\).
Its Schur complement gives \(F_\infty=E+bb^T-U_b\succeq0\). We have
\(\operatorname{tr}E=4-\|C\|_F^2\le\delta\) and
\(\operatorname{tr}F_\infty\le\delta+\epsilon d\).
When \(d>0\), test \(F_\infty-F_x+P/x=(D_b-U_b)/(1+x)\) on \(b/\sqrt{d}\).
There the \(D_b\) quadratic form is at least \((1-\delta)d\)
and the \(U_b\) quadratic form is at most \(d\|S\|^2\).
The trace bounds for \(F_\infty,P\) and positivity of \(F_x\) yield
\[
 [1-\delta-\|S\|^2-(1+x)\epsilon]d\le (1+x)(1+1/x)\delta . \tag{2}
\]
This also holds at \(d=0\). Transposition proves (2) for the other
border square with the same \(\epsilon\) and symmetric-part norm.

Once both border squares are at most \(m\delta\), the positive
retained-block deficit \(I-U^TU\) has trace at most \((1+2m)\delta\),
which also bounds \(\epsilon\). The positive deficit
\(I-U^TU-kk^T\) has trace at most \((1+m)\delta\).
Substitution in the two-coefficient Gram determinant bound improves
\(\|S\|\) to \((\sqrt{1+m}+1)\delta\) after replacing \(D\) by \(I\).
Iterating (2) gives the following bounds for both border squares.
The input bounds in each row hold throughout \(0<\delta\le1/100\).
The output follows by testing the positive bracket in (2) at the
largest \(\delta\) and largest input bounds.

| \(x\) | Upper bound on \(\epsilon\) | Upper bound on \(\|S\|\) | Output \(m\) |
| --- | --- | --- | --- |
| \(1/2\) | \(75319/160000\) | \(11/100\) | \(18\) |
| \(1/2\) | \(37\delta\) | \(11/100\) | \(11\) |
| \(1\) | \(23\delta\) | \(11/100\) | \(8\) |
| \(1\) | \(17\delta\) | \(11/100\) | \(7\) |
| \(1\) | \(15\delta\) | \(11/100\) | \(6\) |
| \(1\) | \(13\delta\) | \((15/4)\delta\) | \(11/2\) |

Consequently \(\operatorname{tr}(I-U^TU)\le12\delta\),
\(\|S\|\le(18/5)\delta\), and
\[
 0\preceq I-K^TK=\tfrac12[(I-U^TU)+(I-UU^T)]+S^2
 \preceq (49/4)\delta I.
\]
The bound is less than one. The positive modulus \((-K^2)^{1/2}\)
commutes with \(K\). Thus \(J=K(-K^2)^{-1/2}\) is skew orthogonal.
For \(s_0=(49/4)\delta\), the singular values of \(K\) give
\(\|J-K\|\le1-\sqrt{1-s_0}=s_0/(1+\sqrt{1-s_0})\).
Since \(\sqrt{1-s_0}\ge12/13\), we get
\(\|J-U\|\le[(13/25)(49/4)+18/5]\delta\le10\delta\).

## Compression using twelve directions

For \(z\in\operatorname{span}(a,c)^\perp\), let \(T_z\) be the retained
block of \(A(z)\), with skew part \(K_z\). The linear image of
\(z\mapsto(K_z+JK_zJ)/2\) lies in the space of skew matrices that
anticommute with \(J\). This space is two-dimensional. In a frame in
which \(J=\operatorname{diag}(J_2,J_2)\) for a planar quarter-turn \(J_2\),
each diagonal skew block is a multiple of \(J_2\) and anticommutation
forces it to vanish. The upper-right block has the form
\(\begin{pmatrix}p&q\\q&-p\end{pmatrix}\), and skew symmetry fixes the
lower-left block. The coefficient domain has dimension three, so
choose a unit vector \(z\) in the kernel.

Write \(T=T_z=S_z+K_z\) with \(S_z=\operatorname{sym}T\).
Then \(K_z\) commutes with \(J\), and \(J^TK_z\) is symmetric and
commutes with \(J\). The matrix
\(\operatorname{sym}(J^TS_z)=(S_zJ-JS_z)/2\) anticommutes with \(J\).
The two terms in \(\operatorname{sym}(J^TT)\) are Frobenius orthogonal
since conjugating by \(J\) is an orthogonal map with opposite signs on
the two terms. Hence
\[
 \|T\|_F^2\le\|\operatorname{sym}T\|_F^2+
             \|\operatorname{sym}(J^TT)\|_F^2.
\]

Take uniform expectation over the twelve unit vectors
\(v=(e_i\pm e_j)/\sqrt2\), \(1\le i<j\le4\). The second tensor is
\(\mathbb E v_iv_j=\delta_{ij}/4\). The fourth tensor is
\[
 \mathbb E v_iv_jv_kv_l=
 (\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/24,
\]
where \(\delta_{ij}\) is the Kronecker symbol. Each coordinate appears in
six vectors and each unordered pair in two, giving
\(\mathbb E v_i^4=1/8\) and \(\mathbb E v_i^2v_j^2=1/24\) for \(i\ne j\).
The two signs cancel monomials with odd powers on a two-coordinate
support. Products with more than two active coordinates vanish pointwise.
Contracting the tensor against matrix entries gives, for any real \(N\),
\[
 \mathbb E(v^TNv)^2=
 [(\operatorname{tr}N)^2+2\|\operatorname{sym}N\|_F^2]/24.
\]
It follows that
\(\|T\|_F\le\sqrt{12}\|(\langle v,Tv\rangle,\langle Jv,Tv\rangle)\|_{L^2}\),
using the Euclidean norm on each pair of scalars.

For fixed unit \(v\), the map from \(x\) to the retained output of
\(A(x)(v,0)\) is a contraction. Apply the Gram deficit determinant to
\(a,z\) and \(c,z\) to get
\[
 |\langle Dv,Tv\rangle|^2\le1-\|Dv\|^2,\qquad
 |\langle Uv,Tv\rangle|^2\le1-\|Uv\|^2 .
\]
The second tensor gives an averaged sum at most \(13\delta/4\) from
the trace bounds \(\operatorname{tr}P\le\delta\) and
\(\operatorname{tr}(I-U^TU)\le12\delta\). Replacing \(D,U\) by \(I,J\)
changes the vector of inner products pointwise by at most
\(\sqrt{101}\delta\|Tv\|\). Its \(L^2\) cost is at most
\(\sqrt{101}\delta\|T\|_F/2\), again by the second tensor.
The triangle inequality therefore gives
\[
 (1-\sqrt{303}\delta)\|T\|_F\le\sqrt{39\delta}.
\]
Use \(\sqrt{303}<35/2\) to get \(\|T\|_F^2\le39(40/33)^2\delta<58\delta\).
The last row and column of \(A(z)\) each have squared norm at most one
by contractivity, so the total energy is at most \(2+\|T\|_F^2\).

For \(0<\delta\le1/10000\), use \(x=1\), \(\epsilon\le12\delta\)
and \(\|S\|\le(18/5)\delta\) in (2) to bound both borders by
\(m\delta\) with \(m=4011/1000\). The new trace bound
\(\operatorname{tr}(I-U^TU)\le(1+2m)\delta\) changes the squared
right-hand side of the compression inequality to \(3(2+2m)\delta\).
The error factor on the left is unchanged. The squared norm of \(T\)
is at most \(31\delta\) by the endpoint comparison in the replay.
At \(\delta=0\), apply the positive-\(\delta\) bounds to the same pencil
and take \(\delta\downarrow0\) in the bound for the minimum energy.
Compactness of the unit coefficient sphere gives its attainment.

## Spectral consequences and pinned inputs

The linear stability theorem above uses only the pencil assumptions.
For the following consequences, use the known completion inequalities
for the same real product-bounded Gram class. In
`RealFiveByFivePrefixBound.lean` at Lean commit
`33d45c90f21de594ef33f8d7613b93cfd36b3cc5`, the proof
`prefix_bound_of_leadingFactor` derives \(\lambda_2\le4\) by the
odd determinant on a leading slice plane. Its completion estimates give
\(\lambda_5\le7-\lambda_1\) for \(\lambda_1\ge4\), and
\(\lambda_5\le3+\sqrt{4-\lambda_1}\) for \(19/5<\lambda_1<4\).
That argument takes a transverse slice whose skew part has rank at most
two. With leading-slice deficit \(d_*=5-\lambda_1\), positive semidefinite
completion bounds the slice energy by \(2+d_*\) plus a correction.
For \(d_*\le1\) the correction is nonpositive. For \(1<d_*<6/5\)
it is at most \(\sqrt{d_*-1}-(d_*-1)\) by the weighted completion estimate.
The least Rayleigh value \(\lambda_5\) is at most that slice energy.
The public theorem
`raw_product_bounded_five_by_five_prefix_le_305_div_16` supplies
the passage to the raw Gram and the guarded conclusion \(p_5\le19\)
for \(\lambda_1\ge4\). The classical completion argument is also
described in the earlier experiment. [Odd rectangular prefix](flat-product-odd-rectangular-prefix.md)

For \(\lambda_1\ge4\) put \(\Delta=19-p_5\). The decomposition
\[
 \Delta=\sum_{j=2}^4(4-\lambda_j)+(7-\lambda_1-\lambda_5)
\]
has nonnegative summands. For \(\Delta\le1/100\), this gives
\(\lambda_2,\lambda_3,\lambda_4\in[4-\Delta,4]\). Since
\(\lambda_1\le5\) by contractivity of the leading slice, we get
\(\lambda_5\in[2-\Delta,2+58\Delta]\) and
\(\lambda_1\in[5-59\Delta,5]\). For \(\Delta\le1/10000\) the upper
coefficient \(58\) and lower coefficient \(59\) become \(31\) and \(32\).

If \(p_5=19+\eta>19\), the guard and \(p_5\le5\lambda_1\) imply
\(19/5<\lambda_1<4\), so \(\lambda_5>3\) by ordering.
Taking \(\delta=1/100\) forces \(\lambda_4<399/100\) because
\(2+58/100=129/50<3\). For \(s=\sqrt{4-\lambda_1}\),
the middle completion bound and \(p_5\le3\lambda_1+\lambda_4+\lambda_5\)
give \(\lambda_4\ge4+\eta+3s^2-s\). It follows that \(s>1/100\),
or \(\lambda_1<4-1/10000\).

## Exact replay

Run from the experiments repository root with the Python standard library.

~~~sh
python3 -I -B experiments/quantum-geometry/replay/flat-product-five-by-five-linear-stability.py
~~~

The program requires this analytic note with the matching SHA256
before checking the rational endpoint inequalities and all sixteen
second and 256 fourth tensor entries. The analytic argument supplies
the continuous slice selection and matrix inequalities. This is a
local stability result accompanying the full-class interval certificate
landed in #2856. The sharp full-class value remains open.
[Rational interval certificate](flat-product-five-by-five-rational-cover.md)
