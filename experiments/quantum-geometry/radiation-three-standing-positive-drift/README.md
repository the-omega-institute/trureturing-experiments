# Positive discounted physical energy drift for three standing radiation modes

The actual coupled three-standing-mode quartic has strictly positive discounted derivative at fixed physical oscillator coordinates throughout the rational parameter interval
\[
                         0.00766\le X\le0.00768 .
\]
This interval contains the exact first mixed critical threshold proved in the preceding three-standing geometry result. The discount can be taken equal to \(200\), as in the earlier two-standing construction. A rational Bernstein Gram certificate proves this derivative sign on all six-amplitude directions.

## Actual fixed-quadrature derivative

Use the earlier three-standing trace normalization, \(X=t^2\), and real oscillator coordinates
\[
 A_n=\alpha\sqrt{\omega_n}(\xi_n-2b_n q_n),\qquad
 W_n=-3\alpha\sqrt{\omega_n}(\xi_n-b_nq_n),\quad
 b_n=(\omega_nt)^{-1},\ n=1,2,3.
\]
At fixed \((q_n,\xi_n)\), direct differentiation gives
\[
 t A_n'=-2(A_n+W_n/3),\qquad t W_n'=3A_n+W_n.
\]
The normalization of the degree-four conformal Hamiltonian is the positive time-independent prefactor \(M^2a_{\rm rad}^2{\cal V}\) multiplying the exact Fourier quartic \(F_4\). The physical quartic derivative of \(t^{-200}F_4\) at fixed oscillator quadratures is \(t^{-201}G\), where
\[
 G=({\cal L}-200)F_4,\qquad
 {\cal L}=2X\partial_X+
       \sum_{n=1}^3
        \left[-2(A_n+W_n/3)\partial_{A_n}
                         +(3 A_n+W_n)\partial_{W_n}\right].
\]
The physical prefactor and \(t^{-201}\) are positive. A positive derivative in these variables also gives one in the analytic clock whose derivative is the inverse discount, exactly as in the two-standing drift proof. In that clock the full generator includes the free quadratics and the actual cubic and quartic Wick terms. At degree four the drift is independent of the lower-order Weyl corrections. A smooth affine scalar addition to the generator absorbs the lower form bound on any compact positive-time interval where the principal drift has the uniform positive margin.

The replay differentiates the exact degree-three-in-\(X\), degree-four-in-amplitudes coefficient table from the actual three-standing Fourier trace. It also checks that restricting this derivative to the \((1,2)\) amplitude block agrees with the earlier pinned two-standing drift implementation, coefficient by coefficient. [Two-standing drift construction](https://github.com/the-omega-institute/trureturing-experiments/blob/e7a7c0e4e949e9ef99af357225b099f3849e362d/experiments/quantum-geometry/radiation-two-standing-drift/README.md)

## Exact Gram certificate

Take the rational endpoints
\[
 X_-=\frac{383}{50000},\qquad X_+=\frac{96}{12500}=\frac{24}{3125}.
\]
Use the fixed amplitude rescaling \(A_n=a_n/S,\ W_n=w_n\), with \(S=2959/10000\). This scaling is invertible and independent of \(X\), so it preserves the sign of the already differentiated physical polynomial. In the variables \((a_1,w_1,a_2,w_2,a_3,w_3)\) the drift is a quartic in the six amplitudes, with parameter polynomial degree at most three. Write it as a degree-three Bernstein expansion on \(X\in[X_-,X_+]\),
\[
 G(X)=\sum_{k=0}^3 B_{k,3}((X-X_-)/(X_+-X_-))G_k .
\]
Each control \(G_k\) is a rational quartic. The exact coefficient conversion follows by expanding \(X^j=(X_-+(X_+-X_-)z)^j\) and converting each power \(z^\ell\) to Bernstein coefficients \(\binom{k}{\ell}/\binom{3}{\ell}\) for \(k\ge\ell\).

Use the vector of 21 quadratic monomials in the six amplitude coordinates. For each of the four controls, the integer seed table defines a symmetric Gram matrix of denominator \(10^{10}\). For each group of ordered entries having a common product monomial, distribute the difference from the exact quartic coefficient equally over that group. This produces a rational symmetric matrix with the exact controlled quartic polynomial as its Gram form. The verifier uses the earlier [global-threshold exact Gram implementation](https://github.com/the-omega-institute/trureturing-experiments/blob/651e8234e7d98c38f3b52cfcd1de8e86e8a1d084/experiments/quantum-geometry/radiation-three-standing-global-bracket/README.md) for this coefficient correction, checking every coefficient including zeros.

Exact rational \(LDL^T\) elimination gives strictly positive pivots throughout all four matrices. The smallest pivots of the four controls, displayed decimally for orientation, are
\[
 0.0051790940,\quad 0.0046197429,\quad
 0.0039454542,\quad 0.0030340797 .
\]
All 84 pivots exceed the rational bound \(10^{-5}\) strictly. Thus each \(G_k\) is positive definite as a quartic, and the Bernstein convex combination proves
\[
                \boxed{({\cal L}-200)F_4(X,z)>0}
\]
for every nonzero real six-dimensional amplitude \(z\) and \(X_-\le X\le X_+\). In the actual physical oscillator chart this yields a uniform positive principal drift on compact subintervals, because the amplitude map and its inverse are smooth there.

The [certified first mixed critical threshold](https://github.com/the-omega-institute/trureturing-experiments/blob/dbdf4395bdbd7f8f3077a44f957648ee73148d22/experiments/quantum-geometry/radiation-three-standing-critical-geometry/README.md) \(0.007667659099087\ldots\) lies strictly inside this interval. Thus the positive analytic drift structure required for the common complex-time shift construction persists at the actual three-standing threshold. The operator limit and physical boundary record closure still require the corresponding coupled analysis in six phase-space dimensions.

## Replay

The standard-library verifier uses the pinned earlier two-standing and three-standing Fourier recurrences, and the exact Gram implementation from the three-standing global threshold bracket. It reconstructs all four rational Bernstein controls, corrects the integer seed matrices, and verifies each rational pivot. All checks passed. The pinned scripts can be supplied through --two, --three and --bracket, and the finite seed table through --seeds.
