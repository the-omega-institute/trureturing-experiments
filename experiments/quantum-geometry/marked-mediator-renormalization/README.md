# A renormalized generator for a positive transverse mediator row

A smooth positive spatial weight in the equal-time transverse mediator subblock defines a positive self-adjoint bosonic generator on the matched homogeneous Fock space. For a nonconstant weight, the ground energy of the vacuum-normal-ordered cutoff Hamiltonian goes to minus infinity at logarithmic order. Both statements concern the projected transverse quadratic dynamics on the aligned expanding slice. [Research issue #2043](https://github.com/the-omega-institute/trureturing-experiments/issues/2043) · [Marked density and its mediator coefficient](https://github.com/the-omega-institute/trureturing-experiments/pull/2036) · [Two-particle kernel and vacuum growth](https://github.com/the-omega-institute/trureturing-experiments/pull/2042)

## One positive row in the homogeneous Fock space

Use \(\hbar=1\), \(c=c_X/\ell\), \(\mu^2=M^2+\beta^2>0\), and matched frequencies \(w_k=(c^2|k|^2+\mu^2)^{1/2}\). Work with the nonzero transverse modes on the coordinate \(2\pi\)-torus and denote by \(W\) the diagonal one-particle operator with entries \(w_k\), repeated for the two polarizations. Use the density normalization \(1/(4h)\), where \(h>0\) is the background expansion. After separating the scalar vacuum term, write the quadratic expression using a self-adjoint number matrix \(A\) and symmetric pairing matrix \(B\),
\[
 d\Gamma(A)+\frac12\sum_{i,j}
       \left(B_{ij}a_i^\dagger a_j^\dagger+\overline{B_{ij}}a_i a_j\right).
\]
A rotation to real Fourier standing waves makes both matrices real because the classical form has only coordinate-coordinate and momentum-momentum terms. The Fourier calculation can still use traveling waves. In that basis \(B_{ij}\) is twice the ordered two-creation coefficient from the equal-time kernel. Conjugacy identifies the two momentum bases when \(B\) is viewed as a map from the conjugate one-particle space.

If \(0<f_{\min}\le f(x)\le f_{\max}\), the configuration and momentum forms are between \(f_{\min}\) and \(f_{\max}\) times their homogeneous counterparts. On the doubled one-particle space the full form \(\mathcal A\) is therefore between \(m\operatorname{diag}(W,\overline W)\) and \(M_1\operatorname{diag}(W,\overline W)\), where \(m=f_{\min}/(2h)\), \(M_1=f_{\max}/(2h)\). The number block \(A\) satisfies \(mW\le A\le M_1 W\). The full form bound gives
\(\mathcal A\ge (m/M_1)\operatorname{diag}(A,\overline A)\). After normalizing its diagonal to the identity this implies
\(\|A^{-1/2}B\overline A^{-1/2}\|\le 1-m/M_1<1\).
Here \(A\) is the self-adjoint operator defined by its closed Friedrichs form.

At \(t=k+q\), the pair numerator of #2042 is bounded by \(C|t|^2\), so each matrix norm satisfies
\(\|B_{kq}\|\le C|\widehat f(t)||t|^2/\sqrt{w_k w_q}\).
Smoothness of \(f\) makes the majorant summable along every row and column, so \(B\) is bounded. The normalized \(W\)-weighted Hilbert–Schmidt square is bounded by
\[
 C\sum_t|\widehat f(t)|^2|t|^4
       \sum_{\substack{k\ne0\\t-k\ne0}}(w_k w_{t-k})^{-2}.
\]
By Cauchy–Schwarz the inner sum is bounded by \(\sum_k w_k^{-4}<\infty\). The \(A\)-weighted matrix is also Hilbert–Schmidt, since \(A^{-1/2}W^{1/2}\) extends boundedly by the form comparison. The hypotheses of implementable bosonic diagonalization hold. Its unitary implementation yields a positive generator of the transverse symplectic flow, unitarily equivalent to \(d\Gamma(\xi)\) for a positive one-particle \(\xi\). Its lowest energy is zero under this normalization. [Nam, Napiórkowski and Solovej, Theorem 1](https://arxiv.org/pdf/1508.07321#page=7) · [Dereziński, Theorems 3.20–3.21](https://arxiv.org/pdf/1608.03289#page=32)

## The size of the cutoff ground energy

Let \(A_R,B_R,W_R\) be the compressions to \(0<|k|\le R\). Define
\[
 L_R=\sum_{i,j}\frac{|(B_R)_{ij}|^2}{w_i+w_j},\qquad
 T_R=\sum_{i,j}\frac{|(B_R)_{ij}|^2}{w_j}.
\]
At fixed \(t\) the leading \(L_R\) summand, summed over both polarizations, is
\[
 \frac{c\,|\widehat f(t)|^2}{64h^2}
      \frac{|\Pi_u t|^4}{r^3}
\]
for \(r=|k|\), \(u=k/r\), with error \(O_{t,f}(r^{-4})\). This follows from the pair numerator in #2042 and \(w_k+w_{t-k}=2cr+O_t(1)\). The \(T_R\) summand has twice this leading term. On the large-\(r\) lattice, comparing the smooth homogeneous degree-minus-three leading term with its integral on each unit cube has summable \(O_t(r^{-4})\) error. At the cutoff the second ball removes a shell of bounded thickness at fixed \(t\). After dividing by \(\log R\), both sums have the corresponding angular limit. The angular integral of \(|\Pi_u t|^4\) is \(32\pi |t|^4/15\).

For the sum over \(t\), the elementary bounds
\[
 \frac1{w_k w_q(w_k+w_q)}\le \frac1{2(w_k w_q)^{3/2}},
 \qquad
 \sum_{\substack{|k|\le R\\|t-k|\le R}}
        w_k^{-1} w_{t-k}^{-2}\le \sum_{|k|\le R} w_k^{-3}
\]
follow from the arithmetic-geometric mean inequality and Hölder respectively. Cauchy–Schwarz gives the same uniform \(O(1+\log R)\) bound for the first sum. The test Fourier coefficients therefore permit dominated convergence. The exact limits are
\[
 \frac{L_R}{\log R}\longrightarrow
     \frac{\pi c}{30h^2}\sum_t|\widehat f(t)|^2|t|^4,
 \qquad
 \frac{T_R}{\log R}\longrightarrow
     \frac{\pi c}{15h^2}\sum_t|\widehat f(t)|^2|t|^4 .
\]

The finite-dimensional ground energy \(E_R\) of the vacuum-normal-ordered Hamiltonian is at least
\(-\|B_R A_R^{-1/2}\|_{\rm HS}^2/2\ge -T_R/(2m)\)
by the quadratic Hamiltonian lower bound and \(A_R\ge m W_R\). For the other direction solve
\[
 W_RY_R+Y_RW_R=B_R,\qquad
 (Y_R)_{ij}=(B_R)_{ij}/(w_i+w_j)
\]
in real Fourier standing waves. The inequality \(w_i+w_j\ge 2\sqrt{w_iw_j}\) gives a uniform Hilbert–Schmidt bound on \(Y_R\).
Use the normalized squeezed vacuum with parameter \(X=-\alpha Y_R\), where \(0<\alpha\) is small and independent of \(R\). Its number and pair expectations are
\[
 \gamma=\alpha^2Y_R^2(I-\alpha^2Y_R^2)^{-1},\qquad
 \sigma=-\alpha Y_R(I-\alpha^2Y_R^2)^{-1}.
\]
These follow by orthogonally diagonalizing real \(X\) and using the one-oscillator squeezed vacuum in each eigenmode. The trace identities
\(\operatorname{Tr}(B_RY_R)=L_R=2\operatorname{Tr}(W_RY_R^2)\)
give the main term \(-\alpha L_R\). The number term is bounded by
\(M_1\alpha^2 L_R/[2(1-\alpha^2\|Y_R\|^2)]\).
The absolute remaining pair term is at most
\[
 \frac{\alpha^3 \|Y_R\|^2}{1-\alpha^2\|Y_R\|^2}
       \sqrt{T_R L_R/2}.
\]
To see this, use the Hilbert–Schmidt trace inequality with \(B_RW_R^{-1/2}\) on the left and \(W_R^{1/2}Y_R\) on the right. The remaining two factors are \(Y_R^2\) and \((I-\alpha^2Y_R^2)^{-1}\), which have the stated operator norm bound. For nonconstant \(f\), the ratio \(T_R/L_R\) stays bounded for large \(R\). Choose \(\alpha\) small enough that the two error terms are at most \(\alpha L_R/2\). The variational principle then gives \(E_R\le -\alpha L_R/2\). [Finite quadratic lower bound, Eq. (25)](https://arxiv.org/pdf/1508.07321#page=8)

Together these estimates bound \(-E_R\) above and below by positive multiples of \(\log R\) for a fixed positive nonconstant \(f\). The vacuum-normal-ordered matrix form on finite-mode finite-particle vectors is unbounded below. Approximate each finite-mode squeezed trial by its particle-number truncations, which converge in the finite-oscillator quadratic form by the exponential number tail. Terms involving exterior modes have zero expectation in the exterior vacuum. The resulting vectors have arbitrarily negative expectation for the full matrix form. The homogeneous weight has \(B_R=0\) and \(E_R=0\). The zero-infimum continuum generator is obtained from the classical flow and its Fock implementation. Strong resolvent convergence of the individually ground-shifted cutoffs and a common realization for the coupled constraint family remain open.

## Replay

    python3 -B ch39-marked-mediator-renormalization.py

The replay uses the independently checked transverse pair weight from #2042 and sums its logarithmic increments for two harmonics. A rational two-mode example with noncommuting number, pairing and frequency matrices checks the signed squeezed bounds. The integral and operator estimates above give the continuum conclusions.
