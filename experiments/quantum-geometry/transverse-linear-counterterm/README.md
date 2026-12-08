# Scalar subtractions cannot stay linear across positive transverse weights

Each strictly positive smooth spatial test of the projected transverse mediator admits a ground-shifted radial limit in the same Fock representation. For two nonproportional positive tests and their sum, a scalar subtraction additive on those tests cannot produce three self-adjoint strong resolvent limits. The obstruction is the strict additivity defect of the local ground-energy logarithm. [Research issue #2067](https://github.com/the-omega-institute/trureturing-experiments/issues/2067) · [Ground-shifted strong resolvent limits](https://github.com/the-omega-institute/trureturing-experiments/pull/2054) · [Exact ground-energy logarithm](https://github.com/the-omega-institute/trureturing-experiments/pull/2068)

## The strictly positive additivity defect

Write \(Tf=(\nabla^2 f)_{\mathrm{tf}}\) and \(\mathcal E(f)=V^{-1}\int |Tf|^2/f\), where \(V\) is the coordinate volume of the \(2\pi\)-torus. In the normalization \(\hbar=1\), the logarithm in the cutoff ground energy is
\[
 E_R(f)=-\frac{\pi c}{20h}\mathcal E(f)\log R+O(1).
\]
The functional is positively homogeneous, and the exact additivity defect is
\[
 \mathcal E(f)+\mathcal E(g)-\mathcal E(f+g)
 = \frac1V\int\frac{fg}{f+g}
       \left|\frac{Tf}{f}-\frac{Tg}{g}\right|^2\,dx .
\]
This follows by expanding the weighted square pointwise. Equality requires \(Tf/f=Tg/g\) everywhere.

To identify its equality case, put \(u=f/g\) and \(X=g^2\nabla u\). The displayed equality and the product rule give
\[
 \bigl(\operatorname{sym}\nabla X\bigr)_{\mathrm{tf}}
    = g\,T(gu)-gu\,Tg=0 .
\]
At any nonzero Fourier vector \(k\), write \(x\) for the Fourier coefficient of \(X\). The equation is
\(k_i x_j+k_j x_i=(2/3)(k\cdot x)\delta_{ij}\).
Testing two directions perpendicular to \(k\) gives \(k\cdot x=0\), and contracting with \(k\) then gives \(x=0\). Thus \(X\) is constant. The integral of \(\nabla u=X/g^2\) over the torus vanishes, and the integral of \(1/g^2\) is positive. Hence \(X=0\), so \(u\) is constant. Conversely proportional positive weights have equality by homogeneity.

## Why changing the scalar phases cannot restore additivity

Let \(H_R(f)\) denote the vacuum-normal-ordered cutoff row extended by identity on the exterior Hilbert factor. This family is linear in the test. Let \(A_R(f)=H_R(f)-E_R(f)\); it converges in strong resolvent sense to the positive zero-infimum generator \(A(f)\). Suppose \(H_R(f)-s_R(f)=A_R(f)+d_R(f)\) also converges in strong resolvent sense to a self-adjoint operator, where \(d_R(f)=E_R(f)-s_R(f)\) is a real number.

The scalar shifts \(d_R(f)\) must converge to a finite real number. To see boundedness, strong resolvent convergence of \(A_R(f)\) implies weak convergence and tightness of every vector spectral measure of \(A_R(f)\). For a subsequence with \(|d_R(f)|\to\infty\), the shifted resolvent applied to any fixed vector tends to zero. On a bounded energy interval its squared spectral multiplier tends to zero uniformly, and the complement is controlled by tightness and the uniform bound \(|\operatorname{Im}z|^{-2}\) for a fixed nonreal resolvent parameter \(z\). The zero operator cannot be the resolvent of a self-adjoint operator on a nonzero Hilbert space. This rules out an unbounded subsequence. For each subsequential finite limit \(d\), the shifted operators converge to \(A(f)+d\) by the resolvent identity. Two distinct shifts give distinct resolvents, so uniqueness forces \(d_R(f)\) to converge.

It follows that the leading coefficient of \(s_R(f)/\log R\) is \(-\pi c\mathcal E(f)/(20h)\) for each test with a self-adjoint limit. If \(s_R(f+g)=s_R(f)+s_R(g)\) at every cutoff, those limits would give \(\mathcal E(f+g)=\mathcal E(f)+\mathcal E(g)\). The equality classification permits this only for proportional positive weights. For proportional tests and their sum the ground energy subtractions themselves are additive, since the finite operators scale by the same positive scalar. This gives the exact boundary. The result concerns scalar subtractions of these projected rows in the matched representation. Changes to the coupled constraint symbols and their operator representation remain open.

## Replay

For \(f=1+\tfrac35\cos x\), \(g=1-\tfrac35\cos x\), one has \(\mathcal E(f)=\mathcal E(g)=1/6\) and \(\mathcal E(f+g)=0\). The exact values use the elementary cosine integral in the ground-logarithm replay. The script uses its finite-matrix diagonalization to check the nonzero defect, including the homogeneous sum. NumPy is required by that sibling calculation.

    python3 -B ch39-transverse-linear-counterterm.py
