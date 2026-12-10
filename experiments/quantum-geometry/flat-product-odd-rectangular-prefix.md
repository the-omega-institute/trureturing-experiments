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

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-odd-rectangular-prefix.py
~~~
