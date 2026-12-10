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

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-odd-rectangular-prefix.py
~~~
