# The leading spectral sum for odd-width real product Grams

Let \(C\succeq0\) be a real Gram on
\(\mathbb R^m\otimes\mathbb R^n\) with \(m\ge2\) and \(n\) odd.
Suppose
\[
 (x\otimes y)^T C(x\otimes y)\le\|x\|^2\|y\|^2
 \qquad\text{for every real }x,y.
\]
The sum \(p_n(C)\) of its \(n\) largest eigenvalues satisfies
\[
 p_n(C)\le (n-1)m+1.
\]
This extends the five-column rectangular prefix from exact flatness to
an upper bound on the product directions. An upper calibration factor
\(b>0\) in the hypothesis multiplies the conclusion by \(b\), by
applying it to \(C/b\).
[The five-column Lean result](https://github.com/the-omega-institute/trureturing/pull/42791)

## Compression and the odd determinant

Take the positive square root of \(C\), followed by orthogonal
projection onto \(n\) leading eigenvectors. In their output coordinates
the resulting bilinear map is \(A(x)y\), where \(A(x)\) is a real
\(n\times n\) matrix linear in \(x\). It has operator norm at most one
when \(\|x\|=1\). The squared Frobenius norm of the compressed factor
is \(p_n(C)\).

Define the real symmetric covariance \(S\) on the first factor by
\(x^T Sx=\|A(x)\|_{\rm F}^2\). Then \(\operatorname{tr}S=p_n(C)\).
The contraction gives \(\lambda_1(S)\le n\). In the plane of two
leading eigenvectors of \(S\), the determinant of \(A(x)\) changes
sign between a unit vector and its antipode because \(n\) is odd.
Continuity along the unit semicircle gives a singular unit direction,
including the case where the determinant at the starting vector is
zero. The squared Frobenius norm there is at most \(n-1\), since
at most \(n-1\) singular values are nonzero and each is at most one.
The Rayleigh quotient there is at least \(\lambda_2(S)\).
Thus every eigenvalue of \(S\) except the first is at most \(n-1\).
Summing gives the result.

## Exact sharpness in two and three rows

The following constructions use real norm-preserving bilinear maps.
On an orthogonal decomposition of the second input, use separate
mutually orthogonal output blocks. The squared output norms sum, so
the combined map preserves the product norm. Its output covariance
is the direct sum of the individual output covariances. Its positive
eigenvalues equal those of the input Gram with multiplicity.

For \(m=2\), use complex multiplication on each complete
two-dimensional block of the second input. It gives two output
eigenvalues equal to 2 per block. On the last one-dimensional block
use scalar multiplication by the first input vector. It gives two
eigenvalues equal to 1. For odd \(n\), the first \(n\) eigenvalues
therefore sum to \(2n-1\). For even \(n\), complex multiplication
on every block instead gives \(p_n=2n\), attaining the total trace.

For \(m=3\), use the imaginary quaternion subspace as the first
input. On a complete quaternion block of the second input, each
imaginary basis unit acts by a signed permutation, so the output
covariance is \(3I_4\). If \(n\equiv1\pmod4\), use scalar
multiplication on the last coordinate. It gives three eigenvalues
equal to 1. If \(n\equiv3\pmod4\), use the last three coordinates
as the imaginary quaternion subspace. Its nine products contribute
three occurrences of the real output and two of each imaginary
output. The resulting four eigenvalues are \(3,2,2,2\).
In both cases \(p_n=3n-2\).

The exact replay reads the existing signed multiplication table.
It verifies the product-flat matrix identity on representative
widths in each residue class, computes output eigenvalues as
integer occurrence counts, and checks the sums above.

## When the odd-width ceiling is attained

For \(n\ge3\) odd, equality is attainable exactly when
\[
 m\le \max\bigl(\rho(n-1),\rho(n+1)\bigr),
\]
where \(\rho\) is the Hurwitz–Radon number. The criterion is the same
for real product upper bounds and exact product flatness. For
\(d=2^{4a+b}u\) with \(u\) odd and \(0\le b<4\),
\(\rho(d)=8a+2^b\). The Hurwitz–Radon theorem supplies the largest
size \(\rho(d)-1\) of an anticommuting family of real skew
orthogonal matrices on \(\mathbb R^d\). [Radon's matrix theorem](https://doi.org/10.1007/BF02940576)

To prove necessity, use the compressed pencil \(A\) from the
spectral bound. Equality forces the covariance eigenvalues to be
\(n,n-1,\ldots,n-1\). Choose its first direction as the first
coordinate and rotate the output to make that slice identity.
It was orthogonal because its squared Frobenius norm was \(n\)
and all its singular values were at most one. Write the other
slices as \(B(y)\) for \(y\in\mathbb R^{m-1}\).
The operator inequality
\[
 (I+tB(y))^T(I+tB(y))\preceq (1+t^2\|y\|^2)I
\]
for both signs of \(t\) makes \(B(y)\) skew. Its squared Frobenius
norm is \((n-1)\|y\|^2\) and its rank is at most \(n-1\).
Thus for \(y\ne0\) all its nonzero singular values are \(\|y\|\).
The defect \(R(y)=\|y\|^2I+B(y)^2\) is a rank-one positive
matrix with homogeneous quadratic entries and trace \(\|y\|^2\).

There are two forms for this defect. If a nonzero diagonal quadratic
\(q=R_{ii}\) is irreducible over the reals, every \(R_{ij}^2=qR_{jj}\)
forces \(q\) to divide \(R_{ij}\) in the real polynomial ring.
All entries of that row are constant multiples of \(q\).
The rank-one minors then give \(R=qcc^T\) for a fixed vector \(c\).
The trace normalizes this to \(\|y\|^2uu^T\) with \(u\) unit.
Otherwise every nonzero diagonal is a square of a real linear
form. A reducible nonnegative quadratic has this form because
two nonproportional real linear factors take opposite signs
somewhere. Choose a nonzero diagonal \(\ell_i^2\) and absorb the
sign of each \(R_{ij}=\pm\ell_i\ell_j\) into \(\ell_j\). The same
rank-one minors give \(R=(Ly)(Ly)^T\) for a linear map \(L\).
Its trace shows \(L\) is an isometry. If a diagonal vanishes,
the associated row and column vanish and use the zero linear form.

In the fixed case \(B(y)\) annihilates \(u\) and preserves its
orthogonal complement because \(R(y)\) spans the kernel for
\(y\ne0\). On that \((n-1)\)-dimensional space, \(B(y)^2=-\|y\|^2 I\).
In the moving case \(B(y)Ly=0\). The enlarged skew pencil
\[
 \begin{pmatrix}B(y)&Ly\\-(Ly)^T&0\end{pmatrix}
\]
has square \(-\|y\|^2 I\) on \(\mathbb R^{n+1}\). In either
case, evaluating on coordinate directions and polarizing
the square gives \(m-1\) anticommuting skew orthogonal matrices
in the corresponding dimension.

Conversely, a family in dimension \(d\) defines a norm-preserving
bilinear multiplication by taking the identity and the \(m-1\)
skew matrices as the first-input coefficients. At \(d=n-1\),
use this on the first \(n-1\) input coordinates and send the last
scalar coordinate to a separate \(\mathbb R^m\) output by
multiplying it by the first input. The leading \(n\) covariance
eigenvalues contain \(n-1\) copies of \(m\) and one copy of \(1\).
At \(d=n+1\), omit one unit coordinate \(e\) on the right.
If the \(m\) matrices are \(J_i\), including identity, the omitted
vectors \(J_i e\) are orthonormal by the skew and anticommutation
relations. The output covariance is \(mI\) minus the projection
onto their span. Its trace is \(mn\), its bottom eigenvalue
is \(m-1\), and its leading \(n\) sum is \(mn-m+1\).

The replay adds four-row quaternion examples for both odd residue
classes and a five-row, seven-column octonion example. Their positive
spectra at \((m,n)=(4,3),(4,5),(5,7)\) are respectively
\((3,3,3,3)\), \((4,4,4,4,1,1,1,1)\), and \((5,5,5,4,4,4,4,4)\).
For comparison, at \((5,3)\) the exact maximum is \(9\).
Indeed, decompose a vector into its three second-factor slices.
Apply the product bound on each slice to the Gram square root,
then triangle and Cauchy–Schwarz to obtain \(\|C\|_{\rm op}\le3\).
For attainment, append three scalar products of the fifth
left coordinate to the four-row quaternion witness, with new
orthogonal output coordinates. Its positive spectrum is
\((3,3,3,3,1,1,1)\).


## Quantitative gap for five rows and five columns

With only the real product upper bound, the five-by-five class satisfies
\[
 19\le \sup_C p_5(C)\le 58/3 .
\]
For the lower bound, the signed octonion Gram has exact flat real product
readouts and leading eigenvalues \(5,4,4,4,2\). The upper bound uses
the [four-parameter skew rank theorem](https://github.com/the-omega-institute/trureturing/blob/b5f0b7041b9b8e4b77f7279b09c43b1bf5caee16/D5/S3/LinearAlgebra/Matrix/SkewFiveRankTwo.lean#L251).

Use the compressed pencil above. Let \(\lambda_1,\ldots,\lambda_5\)
be its covariance eigenvalues in decreasing order, and let \(Q\)
be its value at a unit leading eigendirection. Write
\(\delta=5-\lambda_1=\operatorname{tr}(I-Q^TQ)\). Equip its
four-dimensional transverse space with orthonormal coordinates.
For the corresponding pencil \(V(x)\), contraction gives
\(\|tQ+V(x)\|_{\rm op}^2\le t^2+\|x\|^2\) for every real \(t,x\).
The odd determinant already gives \(\lambda_2\le4\).

A full real singular value decomposition of \(Q\) gives an
orthogonal \(O\) such that \(P=O^TQ\) is positive semidefinite
and \(P\preceq I\). The single left multiplication \(O^T\) applies
to every slice, preserving all Frobenius inner products. Write
\(W(x)=O^TV(x)=H(x)+K(x)\), with \(H\) symmetric and \(K\) skew.
The skew rank theorem gives a unit transverse \(x\) with
\(\operatorname{rank} K(x)\le2\). Its skew part is a contraction
because it is the average of \(W(x)\) and \(-W(x)^T\). Hence
\(\|K(x)\|_{\rm F}^2\le2\).

Fix any unit transverse \(x\) and average the squared vector
bounds for \(tP+W(x)\) and its transpose. On a unit eigenvector
\(e_i\) of \(H(x)\) with eigenvalue \(s_i\), put
\[
 d_i=1-\|Pe_i\|^2,\qquad p_i=e_i^TPe_i,\qquad k_i=\|K(x)e_i\|^2.
\]
The averaged inequality is
\[
 d_i t^2-2p_i s_i t+1-s_i^2-k_i\ge0.
\]
For \(d_i>0\) evaluate at \(t=p_i s_i/d_i\). For \(d_i=0\) the
linear coefficient must vanish. Both yield
\(s_i^2(p_i^2+d_i)\le d_i(1-k_i)\). Since \(P^2\preceq P\),
\(p_i\ge1-d_i\). In particular
\[
 p_i^2+d_i\ge (1-d_i)^2+d_i
             =3/4+(d_i-1/2)^2 .
\]
Summing over the orthonormal eigenvectors gives
\(\|H(x)\|_{\rm F}^2\le 4\delta/3\), since \(\sum_i d_i=\delta\).
Apply this estimate to the rank witness. Frobenius orthogonality
and the transverse Rayleigh quotient give
\(\lambda_5\le\|V(x)\|_{\rm F}^2\le2+4\delta/3\).

If \(\delta\le1\), the first four eigenvalues sum to at most
\(5-\delta+12\), giving \(p_5\le19+\delta/3\le58/3\).
If \(\delta\ge1\), the first four sum to at most \(4(5-\delta)\),
giving \(p_5\le22-8\delta/3\le58/3\). For an isometric top slice
this argument gives \(p_5\le19\). The replay checks the signed
octonion lower bound and the exact scalar identities used for
the deficit and the crossover at \(\delta=1\).


## Tighter five-by-five bound from positive semidefinite completion

The same model satisfies \(p_5\le305/16\), and \(p_5\le19\) if the
largest eigenvalue of the *original Gram* is at least four. The
octonion Gram attains 19 in that subclass.

For this estimate let the parameter \(z\) range over the leading
five-dimensional eigenspace of \(C\). Set \(F=C^{1/2}\) and define
\(u^TA(z)v=z^TF(u\otimes v)\). Cauchy–Schwarz and the product upper
bound give \(\|A(z)\|_{\rm op}\le\|z\|\). In an orthonormal Gram
eigenframe the parameter covariance is diagonal with the five
leading eigenvalues of \(C\), since the coefficient Gram is
\(FF^T=C\). Apply the odd determinant and the skew rank argument
to this pencil.

Use a fixed pair of orthogonal changes on every slice to diagonalize
the leading slice by singular value decomposition. In the preceding
notation \(P=\operatorname{diag}(p_i)\), with \(0\le p_i\le1\).
Use \(W=H+K\) for the same rank witness with \(\|K\|_{\rm F}^2\le2\).
The symmetric part of \(aP+bW\) has norm at most \(\sqrt{a^2+b^2}\).
At \(a=1-t^2,\ b=-2t\) this gives
\[
 X+2tH+t^2Y\succeq0\qquad(X=I-P,\ Y=I+P).
\]

There is a cross block \(Z\) with symmetric part \(H\) such that
\(\begin{pmatrix}X&Z\\Z^T&Y\end{pmatrix}\succeq0\).
For a proof, project the cone of positive semidefinite block matrices
onto their two diagonal blocks and the symmetric part of the cross
block. The image is closed because bounded diagonal traces bound
the Frobenius norms of the original positive semidefinite matrices.
The dual under the trace pairing consists of positive semidefinite
blocks \(\begin{pmatrix}A&J\\J&D\end{pmatrix}\) with \(J=J^T\).
Add a positive multiple of \(I\) to \(A\) and let it tend to zero
at the end. For \(A\) positive definite, diagonalize
\(A^{-1/2}JA^{-1/2}\) in an orthonormal basis \(q_i\) with eigenvalues
\(t_i\). Put \(u_i=A^{1/2}q_i\). The dual block is a sum of outer
products of \((u_i,t_i u_i)\) and a vertical block with diagonal
\(D-JA^{-1}J\succeq0\). Each term pairs nonnegatively with
\((X,H,Y)\) by the quadratic bound and \(Y\succeq0\). Separation
for closed convex cones gives the claimed completion.

The Schur complement with \(Y>0\) writes
\(Z=X^{1/2}L Y^{1/2}\) with \(\|L\|_{\rm op}\le1\). For the zero
diagonal of \(X\), \(ZY^{-1/2}\) has zero rows, so the corresponding
rows of \(L\) can be set to zero. With
\(a_{ij}=\sqrt{(1-p_i)(1+p_j)}\), weighted Cauchy–Schwarz gives
\[
 \|H\|_{\rm F}^2\le\sum_{ij}w_{ij}L_{ij}^2,\qquad
 w_{ij}=(a_{ij}+a_{ji})a_{ij}/2 .
\]
Indeed \(H_{ij}=(a_{ij}L_{ij}+a_{ji}L_{ji})/2\), and summing both
terms of the squared bound over ordered pairs gives the expression.
Each row and column sum of \(L_{ij}^2\) is at most one. Add the
outer product of the row and column deficits divided by their
common sum when it is positive. The result is a doubly stochastic
matrix \(M\) with \(\|H\|_{\rm F}^2\le\sum_{ij} w_{ij}M_{ij}\).

Set \(d_i=1-p_i^2\), \(\delta=\sum d_i\), \(a=p_ip_j\),
\(c=\sqrt{d_id_j}\), and \(h=a+c\le1\). Then
\[
 w_{ij}=\frac{d_i+d_j+p_j-p_i}{2}+\frac{(c-a)(1-h)}{2}.
\]
The first part sums to \(\delta\) against \(M\). The correction
vanishes on the diagonal. Its positive terms require \(d_i+d_j>1\)
because \(c^2-a^2=d_i+d_j-1\). If \(\delta\le1\), this yields
\(\|H\|_{\rm F}^2\le\delta\).

For \(1\le\delta\le6/5\), put \(x=\delta-1\). For each pair with
\(z=d_i+d_j-1>0\), \(h\ge\sqrt z\) and \(z\le x\), so the correction
is at most \((\sqrt z-z)/2\le(\sqrt x-x)/2\). The last inequality
uses \(\sqrt x+\sqrt z\le2/\sqrt5<1\). The unordered pairs with
\(z>0\) have no disjoint edges, since their four defects would sum
to more than two. They have no triangle, since three defects
would sum to more than \(3/2\). Such a family of pairs shares a
vertex. The row and column sums at that vertex bound the oriented
pair mass of \(M\) by two. Hence \(\|H\|_{\rm F}^2\le1+\sqrt x\).

For \(\lambda_1\ge4\) we have \(\delta\le1\) and
\(\lambda_5\le2+\delta\), so \(p_5\le(5-\delta)+12+2+\delta=19\).
For \(\lambda_1\le19/5\) the bound \(p_5\le5\lambda_1\) gives 19.
In the middle range take \(r=\sqrt{4-\lambda_1}\). Then
\[
 p_5\le4\lambda_1+3+r
      =19+r-4r^2=305/16-4(r-1/8)^2 .
\]

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-odd-rectangular-prefix.py
~~~

## Rigidity at a fourth eigenvalue of four

Let \(\lambda_1\ge\cdots\ge\lambda_{25}\) be the raw eigenvalues of the
same real positive semidefinite Gram with unit product cap. Then
\[
  \lambda_4\ge4\quad\Longrightarrow\quad\lambda_5\le2.
\]
The signed-octonion fixture in the replay attains both endpoints.

Compress the Gram to its first five eigenmodes. Reshape each
eigenvector, scaled by the square root of its eigenvalue, into a
five-by-five slice. Their real linear pencil \(A(z)\) satisfies
\(\|A(z)\|_{\rm op}\le\|z\|\). Indeed the product cap bounds the sum of
the squares of the five slice pairings, and Cauchy–Schwarz bounds each
linear combination. The Frobenius covariance of the five slices is
diagonal with the original leading eigenvalues.

On the top four coefficient directions, every unit slice has squared
Frobenius norm at least four. The odd determinant vanishes somewhere
on their connected unit sphere. The resulting singular contraction
has four singular values equal to one. Make one common left and right
orthogonal change of basis so the singular slice is
\(P=\operatorname{diag}(I_4,0)\), at a unit coefficient \(z_0\).

For a unit coefficient \(b\perp z_0\), write the blocks of \(B=A(b)\)
as \(K,h,k^T,d\), with \(K\) of size four. The pencil inequality
\((1+t^2)I-(P+tB)^T(P+tB)\succeq0\) for both signs of \(t\)
forces \(K+K^T=0\). Congruence by
\(\operatorname{diag}(t^{-1}I_4,1)\), followed by \(t\to0\),
gives the positive semidefinite block matrix
\[
  \begin{pmatrix}I_4-K^TK-kk^T&-h\\-h^T&1\end{pmatrix}.
\]
Thus \(D=I_4-K^TK-kk^T-hh^T\succeq0\), with trace
\(4-\|B\|_{\rm F}^2+d^2\). In the top four coefficient directions,
the constraints \(b\perp z_0\) and \(d=0\) leave a subspace of
dimension at least two. Take a two-dimensional plane in it. For every
unit \(b\) in that plane, \(D=0\) by its trace bound.

The upper-left blocks of \(I-B^TB\) and \(I-BB^T\) are now \(hh^T\)
and \(kk^T\). For a positive semidefinite block matrix the cross
column belongs to the range of its upper-left block. Skewness gives
\(Kh=Kk=0\). If \(h=k=0\), \(K\) is orthogonal. Otherwise \(K\) has a
nonzero kernel and even rank. Rank zero would require
\(I_4=kk^T+hh^T\), so the rank is two. On \(\ker K\), the identity
\(KK^T+kk^T+hh^T=I_4\) makes \(h,k\) an orthonormal basis. On their
orthogonal complement \(K\) is a skew isometry.

On the unit circle of the coefficient plane, \(\|h\|^2\) is continuous
and takes values in \(\{0,1\}\). If it were one throughout the
circle, the coefficient of the oriented volume form in
\(h^\flat\wedge k^\flat\wedge\omega_K\), where
\(\omega_K(x,y)=\langle Kx,y\rangle\), would take values in
\(\{-1,1\}\) and would change sign at the antipode. Connectedness
excludes that case. All slices in the plane therefore have
\(h=k=d=0\).

Choose orthonormal coefficients in the plane, with retained blocks
\(K_1,K_2\). For each retained vector \(x\in\mathbb R^4\) the
three outputs \(x,K_1x,K_2x\) each have norm \(\|x\|\). Their Gram
matrix is bounded above by \(\|x\|^2 I_3\) by the common pencil
bound. Its deficit has zero diagonal, hence is zero.
In particular \(K_1K_2=-K_2K_1\). Put \(J=K_1K_2\). For \(x\ne0\),
\(x,K_1x,K_2x,Jx\) form an orthogonal basis of the retained space.
For any unit coefficient perpendicular to the three reference
coefficients, add its output to the preceding Gram matrix. The
three zero deficit diagonals force its retained output to lie in
\(\mathbb R\,Jx\). If its retained block is \(T\), the linear
map \(J^TT\) preserves every line and is scalar, as seen on basis
vectors and their pairwise sums.

Consequently the map from five coefficient directions to retained
blocks has image in \(\operatorname{span}(I_4,K_1,K_2,J)\). A
unit coefficient in its kernel has a slice supported on the last
row and column. Its rank is at most two, so its squared Frobenius
norm is at most two. The least coefficient covariance eigenvalue
is \(\lambda_5\), which proves the implication.

In the subclass \(\lambda_1\ge4\), the completion estimate above
gives \(\lambda_5\le7-\lambda_1\) and the odd determinant gives
\(\lambda_2\le4\). Equality of the prefix with 19 forces
\(\lambda_2=\lambda_3=\lambda_4=4\) and
\(\lambda_5=7-\lambda_1\). Rigidity and \(\lambda_1\le5\)
then force the leading profile \((5,4,4,4,2)\).

The threshold at four also has a neighborhood free of strict witnesses.
The set of
contractive real pencils is compact, and covariance eigenvalues are
continuous. On the closed subset \(\lambda_5\ge3\), the implication
above separates \(\lambda_4\) from four by some fixed \(\delta>0\).
If this subset is empty, the strict prefix witness below is already
excluded. For any witness with \(p_5=\sum_{i=1}^5\lambda_i>19\),
the existing bounds give \(19/5<\lambda_1<4\). Write
\(s=\sqrt{4-\lambda_1}\). Ordering gives \(\lambda_5>3\), and the
completion bound \(\lambda_5\le3+s\) gives
\(\lambda_4>4+3s^2-s\). Hence \(s>\delta\).
Every strict witness has \(\lambda_1<4-\delta^2\).
This compactness argument gives a positive separation without specifying
its size.

The replay checks the signed-octonion endpoint, a compatible pair of
retained skew isometries, and the exact two-direction mixed branch
that the circle argument must exclude.

## All profiles at the fourth-eigenvalue threshold

Under the same real PSD and unit product-cap hypotheses, the preceding
rigidity and the bounds \(\lambda_1\le5\), \(\lambda_2\le4\) identify the
possible leading profiles when \(\lambda_4\ge4\) as exactly
\[
  \{(a,4,4,4,b):4\le a\le5,\quad 0\le b\le2\}.
\]
Necessity uses ordering and positive semidefiniteness in addition to
those bounds. For sufficiency take the two real skew orthogonal blocks
\[
 K_1=\begin{pmatrix}
 0&-1&0&0\\1&0&0&0\\0&0&0&-1\\0&0&1&0
 \end{pmatrix},\qquad
 K_2=\begin{pmatrix}
 0&0&-1&0\\0&0&0&1\\1&0&0&0\\0&-1&0&0
 \end{pmatrix}.
\]
For \(J=K_1K_2\), \(k=e_0\), \(h=Jk\), and
\(z=(r_0,r_1,r_2,r_3,t)\), put
\[
 Q=r_0I_4+r_1K_1+r_2K_2+r_3J,\qquad
 A(z)=\begin{pmatrix}Q&th\\tk^T&-r_3\end{pmatrix}.
\]
The three blocks \(K_1,K_2,J\) are skew orthogonal and pairwise
anticommute. In particular
\(Q^TQ=\|r\|^2 I_4\), \(h^TQk=r_3\), and
\(\|Q^Th-r_3k\|^2=r_0^2+r_1^2+r_2^2\).
With \(E=I_4-kk^T\) and \(g=Q^Th-r_3k\), we have
\(Eg=g\), and the exact matrix polynomial identity is
\[
 \|z\|^2I_5-A(z)^TA(z)=
 \begin{pmatrix}t^2E&-tg\\-tg^T&g^Tg\end{pmatrix}
 =M(z)^TM(z),\qquad M(z)=\begin{pmatrix}tE&-g\end{pmatrix}.
\]
Thus \(\|A(z)\|_{\rm op}\le\|z\|\) for all real coefficients.
The slices \(A_i=A(e_i)\), indexed from zero, are pairwise
Frobenius orthogonal with squared norms \((4,4,4,5,2)\).

Let \(v_i=\operatorname{vec}(A_i)\) in ordered tensor coordinates,
so \(v_i^T(x\otimes y)=x^TA_i y\). For all real \(x,y\), the
supremum of \((x^TA(z)y)^2\) over unit real \(z\) equals
\(\sum_i(x^TA_i y)^2\) by the Euclidean dual norm. It is at most
\(\|x\|^2\|y\|^2\) by the polynomial deficit. Now define
\[
 C(a,b)=\sum_{i=0}^2 v_iv_i^T
       +\frac{a}{5}v_3v_3^T+\frac{b}{2}v_4v_4^T.
\]
The weights lie in \([0,1]\), so \(0\preceq C(a,b)\preceq C(5,2)\)
and the product cap holds. Orthogonality gives eigenvalues
\(4,4,4,a,b\) on the five mutually orthogonal vectors, and zero on
their twenty-dimensional orthogonal complement. Sorting gives the
claimed profile, including both boundary values \(a=4\) and \(b=0\).
The rank is four if \(b=0\) and five if \(b>0\).
The prefix equals \(a+12+b\), attaining 19 only at \((a,b)=(5,2)\).
This construction allows arbitrary real parameters in the rectangle
and requires only rational arithmetic when \(a,b\) are rational.

The replay checks the fifteen homogeneous quadratic matrix coefficients
of \(A^TA+M^TM=\|z\|^2I_5\), every Frobenius pairing, and the
spectral action of each of the three coefficient matrices of
\(C(a,b)\). These coefficient identities establish the whole family.
It also checks the sign of the bottom-right entry in \(A(z)\) by a
product direction on which reversing that sign would violate the cap.
## An explicit separation from four

In the same real five-by-five positive semidefinite unit-product-cap
model, the fourth-eigenvalue implication has the following quantitative
form:
\[
  \lambda_4\ge 4-\frac1{400}
  \quad\Longrightarrow\quad
  \lambda_5<\frac{1912043}{640000}<3 .
\]
Consequently \(p_5>19\) implies
\[
  \frac{19}{5}<\lambda_1<4-\frac1{160000}.
\]

Use the common pencil on the five leading Gram eigenmodes from the
rigidity proof. Put \(\delta=1/400\), \(\tau=1/20\), and
\(\alpha=\tau+\delta\). In the top four coefficient directions choose
a singular unit slice by the odd determinant. Its squared Frobenius norm
is at least \(4-\delta>3\). Hence its rank is four, and one common left
and right orthogonal change makes the slice
\(P=A(z_0)=\operatorname{diag}(D,0)\), with \(D\) diagonal and
\(0\preceq D\preceq I_4\). The squared singular deficits on the retained
space sum to at most \(\delta\), so
\(\|I-D^2\|\le\delta\) and \(\|I-D\|\le\delta\).
Here matrix norms without a subscript are operator norms.

For a unit \(b\perp z_0\) write
\(B=A(b)=\begin{pmatrix}L&h\\k^T&d\end{pmatrix}\) and
\(L=S+K\) with \(S\) symmetric and \(K\) skew. For each retained unit
vector \(x\), the evaluation map on the orthonormal coefficients
\(z_0,b\), applied to \((x,0)\), is a contraction. Its two-by-two Gram
deficit gives
\[
 |\langle Dx,Lx\rangle|^2
 \le (1-\|Dx\|^2)(1-\|B(x,0)\|^2)\le\delta.
\]
Since \(\|L\|\le1\), this yields \(\|S\|\le\alpha\).
Also \(\|K\|\le1\) by averaging \(L\) with \(-L^T\).
In the top four coefficient directions, the constraints \(b\perp z_0\)
and \(d=0\) leave a subspace of dimension at least two. Fix a two-plane
there and restrict \(b\) to its unit circle.

For \(t\ne0\), apply congruence by
\(\operatorname{diag}((\pm t)^{-1}I_4,1)\) to the respective deficits
\((1+t^2)I_5-(P\pm tB)^T(P\pm tB)\) and average. The result is positive
semidefinite and has blocks
\[
 \begin{pmatrix}
 (I-D^2)/t^2+I_4-L^TL-kk^T & -Dh\\
 -h^TD & g
 \end{pmatrix},
 \qquad g=1+t^2(1-\|h\|^2)\ge1.
\]
The Schur complement bounds \(L^TL+kk^T+g^{-1}Dhh^TD\) by
\(I_4+(I-D^2)/t^2\). To replace the last term by \(hh^T\), use
\[
 \|hh^T-g^{-1}Dhh^TD\|
 \le 2\delta\|h\|^2+t^2\|h\|^2(1-\|h\|^2)
 \le 2\delta+t^2/4 .
\]
The first estimate uses \(hh^T-Dhh^TD=(I-D)hh^T+Dhh^T(I-D)\),
\(1-g^{-1}\le g-1\), and \(\|Dh\|\le\|h\|\).
Apply the same argument to \(B^T\) and average the two operator
bounds. Since \((L^TL+LL^T)/2=K^TK+S^2\), taking \(t^2=2\tau\) gives
\[
 M:=K^TK+hh^T+kk^T\preceq (1+\beta) I_4,\qquad
 \beta=\tau+2\delta.
\]
Here \(\delta/t^2+t^2/4=\tau\).
Frobenius orthogonality and \(d=0\) give
\(\operatorname{tr}M=\|B\|_{\rm F}^2-\|S\|_{\rm F}^2
 \ge4-\delta-4\alpha^2\).

On the coefficient circle the scalar coefficient of the volume form in
\(h^\flat\wedge k^\flat\wedge\omega_K\) is continuous and odd, so choose
a unit \(b\) where it vanishes. If \(h,k\) are independent, let
\(W=\operatorname{span}(h,k)\) and \(V=W^\perp\). The wedge vanishes
exactly when the \(V\)-to-\(V\) compression of \(K\) is zero. If
\(h,k\) are dependent, their common orthogonal complement has dimension
at least three. Choose a unit vector \(v_1\) there and a unit vector
\(v_2\) there perpendicular to both \(v_1\) and \(Kv_1\). Set
\(V=\operatorname{span}(v_1,v_2)\) and \(W=V^\perp\). In both cases
\(h,k\in W\) and \(K=\begin{pmatrix}0&-G^T\\G&H\end{pmatrix}\)
on \(V\oplus W\). The trace of the \(W\)-compression of \(M\) is
at most \(2(1+\beta)\), so the trace of its \(V\)-compression is
\(\|G\|_{\rm F}^2\ge2-\rho\), with
\[
 \rho=\delta+4\alpha^2+2\beta=\frac{4941}{40000}.
\]
It follows that \(\|K\|_{\rm F}^2\ge2\|G\|_{\rm F}^2\ge4-2\rho\).
The squared singular values of a real skew matrix in dimension four
occur in pairs and are at most one here. Thus \(K^TK\succeq(1-\rho)I_4\).
Its polar factor \(J=K(K^TK)^{-1/2}\) is skew orthogonal, since \(K\)
commutes with \(K^TK=-K^2\) and its positive square root. For every
retained unit vector \(x\), \((Jx)^TKx\ge\sqrt{1-\rho}\).

Write \(T_z=S_z+K_z\) for the retained block of the slice at a unit
coefficient \(z\perp z_0,b\). The scalar evaluations at \(x,Jx\) for
the orthonormal coefficients \(b,z\) have sum of squares at most one.
Because \((Jx)^TLx\ge\sqrt{1-\rho}-\alpha>0\), this gives
\[
 |(Jx)^TT_zx|^2
 \le1-(\sqrt{1-\rho}-\alpha)^2
 <(15/32)^2.
\]
For the strict bound use
\(0<\alpha^2<1-\rho<(15/16)^2\) and
\(\rho+2\alpha(15/16)-\alpha^2<(15/32)^2\).

On the three-dimensional coefficient complement of \(z_0,b\), the
linear map \(z\mapsto(K_z+JK_zJ)/2\) has range in the space of skew
matrices anticommuting with \(J\). This space has dimension two. In a
frame with two identical planar rotation blocks for \(J\), an
anticommuting skew matrix has zero diagonal blocks and its upper-right
block has the form \(\begin{pmatrix}u&v\\v&-u\end{pmatrix}\).
Hence the map has a unit kernel vector \(z\). For this \(z\), \(K_z\)
commutes with \(J\) and \(J^TK_z\) is symmetric. Using the preceding
scalar bound and \(\|S_z\|\le\alpha\) yields
\[
 \|T_z\|\le\|S_z\|+\|J^TK_z\|
 <15/32+2\alpha=459/800 .
\]
The difference \(A(z)-\operatorname{diag}(T_z,0)\) has rank at most two.
On its kernel, of dimension at least three, the operator norm of
\(A(z)\) is at most \(\|T_z\|\). The singular-value min-max principle
therefore bounds the third through fifth singular values by \(\|T_z\|\).
The first two are at most one. The least covariance eigenvalue satisfies
\(\lambda_5\le\|A(z)\|_{\rm F}^2<2+3(459/800)^2=1912043/640000<3\).

Finally, if \(p_5=19+\eta\) with \(\eta>0\), ordering and the
previous completion bound give \(19/5<\lambda_1<4\). Put
\(s=\sqrt{4-\lambda_1}\). Ordering gives
\(\lambda_5\ge3+\eta+4s^2>3\). Using \(\lambda_5\le3+s\) also gives
\(\lambda_4\ge4+\eta+3s^2-s\). The quantitative implication forces
\(\lambda_4<4-\delta\), hence \(s>\delta+\eta+3s^2>\delta\).
Squaring gives the stated gap.

The two conclusions apply to the same raw Gram. At exact saturation
\(\lambda_4=4\), the rectangle gives the sharper bound \(\lambda_5\le2\).
Its \(p_5=19\) endpoint has \(\lambda_1=5\), and is also the unique
leading profile at equality anywhere in the guard \(\lambda_1\ge4\).
The rank-five endpoint witness has trace 19 and zero energy on
\(e_4\otimes e_1\), so equality of the leading profile permits
nonflat Grams.

For \(p_5=19\) with \(19/5<\lambda_1<4\), the same scalar argument
with \(\eta=0\) gives \(\lambda_5\ge3+4s^2>3\) and
\(s>\delta+3s^2\). When \(\lambda_1=19/5\), the upper separation
already holds by direct comparison. Thus every \(p_5\ge19\) with
\(\lambda_1<4\) satisfies \(\lambda_1<4-1/160000\), and ordering
and the quantitative estimate give \(\lambda_4<4-1/400\).
The remaining region \(19/5<\lambda_1<4-1/160000\) remains open
to strict witnesses under these estimates.
