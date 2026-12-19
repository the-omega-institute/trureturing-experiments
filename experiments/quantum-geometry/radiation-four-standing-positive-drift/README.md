# Positive fixed-quadrature drift at the four-standing radiation threshold

The quartic of the four-standing reduced ADM Hamiltonian has a positive discounted time derivative through its first mixed threshold, even though the two critical quartic rays carry nonzero cubic terms. The certificate uses the discount \(10^6\) on the rational interval
\[
 I=[0.00270242788498912196,\ 0.00270242788498912200]
\]
for \(X=t^2\). The exact first critical \(X_c\) is strictly inside \(I\). The drift gives a unique joint weak limit for the common real total-occupation cutoff on the corresponding time square.

## Fixed physical coordinates and rational positivity

Use the conformal normalization \(M^2a_{\rm rad}^2(2\pi)^3F_4\) of the actual quartic trace with positive constant prefactor. For each \(n=1,2,3,4\) and fixed real oscillator quadratures,
\[
 \begin{split}
 A_n&=\alpha\sqrt{\omega_n}(\xi_n-2b_nq_n),\\
 W_n&=-3\alpha\sqrt{\omega_n}(\xi_n-b_nq_n),\qquad b_n=(\omega_nt)^{-1}.
 \end{split}
\]
Direct differentiation gives \(t A_n'=-2(A_n+W_n/3)\) and \(t W_n'=3A_n+W_n\). Thus the derivative of \(t^{-d}F_4\), evaluated at fixed physical quadratures with \(d=10^6\), is \(t^{-d-1}G\), where
\[
 G=\left(2X\partial_X+
 \sum_{n=1}^4\left[-2(A_n+W_n/3)\partial_{A_n}
                     +(3A_n+W_n)\partial_{W_n}\right]-d\right)F_4 .
\]
The verifier reconstructs \(F_4\) from the four-standing trace recurrence and checks the restriction of the derivative to the first three modes against the earlier exact implementation. [Four-standing threshold certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

The coordinate rescaling \(A_n=a_n/S,\ W_n=w_n\) uses the fixed rational \(S=0.2280019326928541\). In these scaled coordinates use a constant basis with the first and last columns equal to \(2/5\) times the rational center ray and its translate by \(\pi\), with the middle six columns the corresponding original coordinate vectors. The final entry of the center ray is positive and translation changes the signs of the odd modes only, so the change of basis is invertible. Both transformations are applied after differentiation.

Each coefficient of the resulting quartic is a polynomial of degree at most three in \(X\). With \(z=(X-\inf I)/|I|\), expand it in Bernstein weights \(\binom{3}{k}z^k(1-z)^{3-k}\) for \(k=0,\ldots,3\). For a monomial \(X^p\), first substitute \(X=\inf I+|I|z\), then write each \(z^j\) with coefficients \(\binom{k}{j}/\binom{3}{j}\) on the controls \(k\ge j\). All four control quartics are represented in the same 36 quadratic monomials. For each group of ordered matrix entries with the same product monomial, the verifier distributes the difference between its target coefficient and its current sum equally across the group. This constructs the exact Gram form of the control. Rational interval arithmetic encloses these corrections and each Schur pivot. The four least lower pivots are approximately
\[
 0.00185079057,\quad 0.00185079620,\quad 0.00185080183,\quad 0.00185080746 .
\]
All 144 lower pivots exceed \(10^{-5}\). The exact root-box replay places \(X_c\) in the interior of \(I\), and the positive Gram matrices with Bernstein weights prove \(G(X)>0\) on every nonzero physical phase-space direction for \(X\in I\). Compactness gives a uniform lower bound by a positive multiple of the radial quartic. This calculation certifies a sufficient discount and interval for the construction.

## Analytic shifts and the real weak occupation limit

Choose the real analytic clock with \(d\tau/dt=t^d\) and use the generator \(t^{-d}H(t)\) in that clock. The coupling is fixed and nonzero. The principal derivative of this generator in \(\tau\) has the sign proved above. All free, cubic and Weyl-contraction terms in its derivative have degree less than four. In \(\ell^2(\mathbb N_0^4)\) put \(N=\sum_{j=1}^4N_j\), \(W=1+N\). The anti-Wick symbol of the derivative differs from its positive quartic principal part by terms of lower degree. Young's inequality bounds it below by a positive multiple of the radial fourth power minus a scalar. In coherent coordinates the anti-Wick operator of that radial fourth power is \(4(N+4)(N+5)\), by integrating the second moment of the Gamma law of shape \(N+4\). A smooth affine real scalar added to the generator therefore makes its derivative bounded below by \(cW^2\) in form sense for some \(c>0\). The scalar changes real evolution by the corresponding scalar phase.

Every Wick term shifts finitely many occupations and its entries are bounded by \(C W^2\), so the conjugated form \(W^{-1}A(\tau)W^{-1}\) has a norm-analytic continuation to a complex neighborhood of the interval. The analytic Taylor expansion and adjoint symmetry give
\[
  \operatorname{Im}\langle u,A(\tau-i\delta)u\rangle
     \le -\tfrac{c}{2}\delta\|Wu\|^2
\]
for all sufficiently small \(\delta>0\), uniformly in \(\tau\). These conclusions are the Hilbert-scale assumptions of the earlier common-shift proof. The proof applies with four ladder indices because the total occupation projections commute with \(W\), fixed occupation tests have uniformly bounded generator images, and the finite increments still have order at most \(W^2\). [Common-shift variational and weak-boundary argument](https://github.com/the-omega-institute/trureturing-experiments/blob/e7a7c0e4e949e9ef99af357225b099f3849e362d/experiments/quantum-geometry/radiation-two-standing-drift/README.md)

In particular, the strictly lower shifts give unique contractive variational propagators through the threshold. Integrating the scalar Cauchy–Riemann equation against a compactly supported real-shift test bounds the difference from the real weak boundary by \(O(\delta)\), uniformly over the finite occupation cutoffs. Together with joint scalar equicontinuity of the real cutoff family, this identifies every weak subsequential limit on the closed ordered time square. The limit is continuous in scalar matrix elements, with convergence uniform on the square for each pair of fixed vectors. Undoing the clock and scalar phase gives the corresponding result in the physical conformal clock. Strong endpoint laws require estimates on the individual boundary channels.

## Replay

The standard-library verifier reconstructs the trace, verifies the critical root enclosure, compares the derivative on the three-mode restriction and checks all four Gram controls. Default paths use the published sibling experiments.

```sh
python ch39-radiation-four-standing-positive-drift.py
```
