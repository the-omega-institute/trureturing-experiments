# No nonzero common vector for two transverse cutoff rows

In the matched Fock representation, the radial cutoff images of a nonzero vector cannot remain bounded for both the constant transverse mediator row and a smooth nonconstant one. This holds with independent scalar subtractions for the two rows. For a strictly positive nonconstant test, the quadratic form domains of the two continuum generators also intersect only at zero. [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2069) · [Actual transverse pair divergence](https://github.com/the-omega-institute/trureturing-experiments/pull/2042) · [One-row operator limit](https://github.com/the-omega-institute/trureturing-experiments/pull/2054)

## From the homogeneous row to its energy domain

Let \(W\) be the free one-particle frequency operator with \(w_k=(c^2|k|^2+\mu^2)^{1/2}\), \(\mu>0\). Let \(P_R\) retain the nonzero modes with \(|k|\le R\). In units \(\hbar=1\), the vacuum-normal-ordered homogeneous row is \((2h)^{-1}d\Gamma(WP_R)\). Its natural full one-particle energy domain on Fock space is \(\operatorname{Dom}d\Gamma(W)\).

Suppose the images of a nonzero vector \(\psi\) under the homogeneous cutoff row minus real scalars \(s_R\) are bounded. Choose a finite-occupation eigenvector \(\chi\) with \(\langle\chi,\psi\rangle\ne0\). For large \(R\) it has the same finite eigenvalue for the homogeneous cutoff row, because its occupied modes are all retained. Taking the matrix element against \(\chi\) bounds \(s_R\). The unshifted cutoff images are then bounded. The cutoff occupation energies are nonnegative and increase pointwise to the full occupation energy. Monotone convergence of their squares shows that \(\psi\in\operatorname{Dom}d\Gamma(W)\).

## The nonconstant row on each fixed particle sector

For smooth real \(f\), write its normal-ordered cutoff row as
\[
 H_R(f)=d\Gamma(A_R)+\tfrac12\bigl(a^\dagger(B_R)+a(B_R)\bigr),\quad
 a^\dagger(B_R)=\sum_{i,j}(B_R)_{ij}a_i^\dagger a_j^\dagger .
\]
Here \(a(B_R)\) is the adjoint pair annihilation polynomial, \(A_R\) is the number block, and \(B_R\) is symmetric. Finite cutoffs act on \(\operatorname{Dom}d\Gamma(W)\) since the frequency gap gives \(\operatorname{Dom}d\Gamma(W)\subset\operatorname{Dom}N\), where \(N\) is particle number.

The uniform bounds needed for the two regular contributions are
\[
 \sup_R\|A_RW^{-1}\|<\infty,\qquad
 \sup_R\sum_{i,j}\frac{|(B_R)_{ij}|^2}{(w_i+w_j)^2}<\infty .
\]
For the first one, the number kernel entries are bounded by \(C|\widehat f(k-q)|\sqrt{w_kw_q}\). After division by the second frequency, the factor \(\sqrt{w_k/w_q}\) is bounded by \(C(1+|k-q|)^{1/2}\), using the gap and Lipschitz dispersion. Smoothness and the Schur test then give the uniform bound. For the second inequality, the exact pair kernel is bounded at total momentum \(t=k+q\) by \(C|\widehat f(t)||t|^2/\sqrt{w_kw_q}\). Dividing by \(w_k+w_q\) and taking the square gives at most \(C|\widehat f(t)|^2|t|^4/(w_k^2w_q^2)\). Summing in \(k\) at fixed \(t\) is bounded by \(\sum_k w_k^{-4}\) by Cauchy–Schwarz.

On a fixed \(m\)-particle sector, the number term \(d\Gamma(A_R)\) is consequently bounded on each fixed vector in the energy domain, by bounding each of its \(m\) legs with \(W\). The pair annihilator from the \(m+2\)-particle sector is also uniformly bounded on such a vector. Its coordinate contraction uses Cauchy–Schwarz with coefficient \(B_R/(w_i+w_j)\) and with \((w_i+w_j)\) acting on the two contracted tensor slots. This two-slot energy is bounded by the full \(m+2\)-slot energy. The elementary symmetrization factor \(\sqrt{(m+2)(m+1)}\) is fixed at the chosen sector.

## A growing component for every nonzero vector

Let \(n\) be the lowest occupied sector of \(\psi\in\operatorname{Dom}d\Gamma(W)\), so \(\psi_n\ne0\). In the \(n+2\) sector, the creation term comes only from \(\psi_n\). The number and annihilation terms use \(\psi_{n+2}\) and \(\psi_{n+4}\) and are bounded there. The bosonic commutation relations give on the \(n\)-particle sector
\[
 \|a^\dagger(B_R)\psi_n\|^2
   =\|a(B_R)\psi_n\|^2+
     4\langle\psi_n,d\Gamma(B_RB_R^*)\psi_n\rangle+
     2\|B_R\|_{\rm HS}^2\|\psi_n\|^2 .
\]
In particular the last term is a lower bound.

For a nonconstant \(f\), \(\|B_R\|_{\rm HS}^2\) grows linearly by the pair asymptote of #2042. The normalized matrices \(B_R/\|B_R\|_{\rm HS}\) tend weakly to zero in Hilbert–Schmidt space, because every fixed matrix entry stabilizes before division and the normalized norms equal one. Pair creation on a fixed \(n\)-particle vector is a bounded linear map from Hilbert–Schmidt matrices to the \(n+2\) sector by symmetric tensor multiplication. Thus \(a^\dagger(B_R)\psi_n/\|B_R\|_{\rm HS}\) also tends weakly to zero. Projecting this sector orthogonally to the fixed vector \(\psi_{n+2}\) removes any scalar subtraction; it removes only \(o(\|B_R\|_{\rm HS})\) from the creation term. If \(\psi_{n+2}=0\), take the full sector projection.

For every real scalar sequence \(s_R\), the resulting norm estimate is
\[
 \liminf_{R\to\infty}
 \frac{\|(H_R(f)-s_R)\psi\|^2}{R}
 \ \ge\
 \frac{\pi c^2}{30h^2}\!
 \left(\sum_t|\widehat f(t)|^2|t|^4\right)\|\psi_n\|^2>0 .
\]
The factor \(1/2\) relating the squared vacuum column to \(\|B_R\|_{\rm HS}^2\) is exactly the factor in the creation estimate after inserting the Hamiltonian coefficient \(1/2\). This precludes a common fixed vector of bounded cutoff action. The preceding bound concerns direct action of the cutoff rows on a fixed vector.

## Disjoint quadratic form domains of the continuum generators

Now assume \(f>0\). Let \(\mathcal A\) be its classical doubled positive form in the homogeneous complex coordinates. It is comparable to \(\operatorname{diag}(W,\bar W)\). Let \(M\) send the old annihilation and creation columns \((a,a^\dagger)\) to the diagonal ones \((b,b^\dagger)\). The bounded implementable Bogoliubov diagonalization gives
\[
 \mathcal A=M^*\operatorname{diag}(\xi,\bar\xi)M,\qquad
 b_i=\sum_j(p_{ij}a_j+q_{ij}a_j^\dagger),
\]
with positive one-particle \(\xi\). The inverse of \(\xi\) is compact since the inverse of the doubled form is compact and \(M\) is bounded invertible. Choose its eigenbasis for the output index \(i\). The zero-infimum generator \(H_f^+\) has quadratic form \(\sum_i \xi_i\|b_i\psi\|^2\), where \(\xi_i\) are the eigenvalues. The homogeneous form domain embeds in \(\operatorname{Dom}N^{1/2}\) by the gap of \(W\). On this domain, the row identities for \(b_i\) extend from finite-particle vectors by approximation in the number form norm and closedness of each conjugated annihilator. [Implementable diagonalization in the marked block](https://github.com/the-omega-institute/trureturing-experiments/pull/2049) · [Positive generator and its cutoff limit](https://github.com/the-omega-institute/trureturing-experiments/pull/2054)

The number block in the classical congruence controls \(\xi^{1/2}pW^{-1/2}\) as a bounded operator. Consequently for \(\psi\in\operatorname{Dom}d\Gamma(W)^{1/2}\), the weighted annihilation column \(\bigl(\sqrt{\xi_i}\sum_j p_{ij}a_j\psi\bigr)_i\) is square summable. This follows by applying the bounded matrix tensored with the Fock identity to the square-summable column \((\sqrt{w_j}a_j\psi)_j\). If \(\psi\) is also in \(\operatorname{Dom}(H_f^+)^{1/2}\), subtracting this column from \((\sqrt{\xi_i}b_i\psi)_i\) gives a square-summable weighted creation column. The CCR bound \(\|a^\dagger(v)\psi\|^2\ge\|v\|^2\|\psi\|^2\) for each row would then force \(\|\xi^{1/2}q\|_{\rm HS}<\infty\) for any such nonzero \(\psi\).

That weighted Hilbert–Schmidt norm is infinite. If it were finite, on every finite-mode finite-particle vector \(\phi\) the weighted creation column would be bounded by \(\|\xi^{1/2}q\|_{\rm HS}(\|N^{1/2}\phi\|^2+\|\phi\|^2)^{1/2}\). Both columns would be square summable and could be normal-ordered in the positive form \(\sum_i\xi_i\|b_i\phi\|^2\). The normal-ordered number and pair coefficients are exactly the old classical blocks \(A,B\) by the same congruence. The only extra term from the CCR is \(\|\xi^{1/2}q\|_{\rm HS}^2\|\phi\|^2\). This would bound the vacuum-normal-ordered algebraic form from below by a finite constant, contrary to the negative logarithmic variational bound and its finite-particle approximation. Therefore the form domains have trivial intersection, and so do the operator domains. This is a property of the two projected continuum generators for a nonconstant positive weight. The full marked constraints and their coupled representation remain open. [Unboundedness of the algebraic normal-ordered form](https://github.com/the-omega-institute/trureturing-experiments/pull/2049)

## Replay

    python3 -B ch39-transverse-common-vector.py

An exact occupation-basis calculation uses rational coefficients and factorial norms for unnormalized Fock basis vectors. It verifies the pair commutator identity for a two-particle input with three modes, including diagonal and off-diagonal pairing. A finite-mode example shows that a growing creation component can remain orthogonal to a fixed scalar-subtraction direction. A rational one-mode squeeze checks the weighted creation contribution to the positive form and its scalar after normal ordering.
