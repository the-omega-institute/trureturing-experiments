# A small change of time direction for the Hilbert mediator equations

The frozen continuum gauge symbol has a positive energy in æther time. Its first-order derivative prolongation has a smooth, positive symmetrizer after sufficiently small changes of the time covector. The construction has constants independent of the number of species and includes continuous spectrum. [Frozen continuum gauge](https://github.com/the-omega-institute/trureturing-experiments/pull/1719) · [Derivative prolongation](https://github.com/the-omega-institute/trureturing-experiments/pull/1707) · [Research issue #1720](https://github.com/the-omega-institute/trureturing-experiments/issues/1720)

## The tilted resolvent

Use the fields and derivative one-forms of the first-order prolongation. In the æther frame its longitudinal derivative companion is invertible, since all physical and auxiliary waves have speeds separated from zero. Its remaining derivative and field components have zero speed. The finite horizontal shear using the inverse longitudinal block is a bounded operator on the Hilbert phase space and yields a smooth positive energy there. This separation is uniform for the small backgrounds and the strictly positive bare speed bounds of the continuum calculation.

Write the normalized first-order pencil as \(sI-B(k)\), with \(B(k)\) linear in spatial covectors, and let \(S_0(k)>0\) be its direction-dependent symmetrizer, homogeneous of degree zero. All operator bounds below are uniform for unit \(k\) on a local family of admissible coefficients. A new time normal \(e^0+b\) gives a pencil
\[
L_b(s,k)=sJ-B(k),\qquad J=I-B(b).
\]
Take \(b\) sufficiently small so that \(J^{-1}\) is bounded. Put \(T=J^{-1}B(k)\). Choose a compact real interval containing \([-2\|T\|,2\|T\|]\) in its interior uniformly throughout the family, and shrink the allowed \(b\) until \(k+s b\ne0\) for all real \(s\) in that interval. The form
\[
F(s)=S_0(k+s b)J
\]
then satisfies \(F(s)(sI-T)=(F(s)(sI-T))^\dagger\). Its Hermitian part is uniformly positive, since \(J-I\) can be made arbitrarily small in norm while \(S_0\) stays uniformly bounded and positive.

For \(z=s+i y\) in this strip, the imaginary part of the quadratic form of \(F(s)(zI-T)\) is \(y\operatorname{Re}F(s)\). Thus both this operator and its adjoint are bounded below in norm by \(c|y|\) for a uniform \(c>0\). The operator has closed range and the adjoint has trivial kernel, so it is invertible and \(\|(zI-T)^{-1}\|\le C/|y|\). Off the strip this bound follows directly from the Neumann series because \(|z|\ge|\operatorname{Re}z|>2\|T\|\). In particular the tilted companion has real spectrum.

## Constructing a smooth positive energy

Use simple-profile approximants to \(x\) in \(L^2\) and to the speed coefficient in \(L^\infty\). Refine their partitions jointly and keep the cell constants where the approximated background has finite-measure support. Each system splits into a finite coupled system and finitely many uncoupled constant-speed cell operators tensored with the identity on their passive species spaces. The same decomposition holds for the first-order derivative variables. The symmetrizer and these coefficient operators converge in norm, with their directional derivatives, by the explicit Schur, projection, and Riesz formulas of the æther-time calculation. This is approximation on a common Hilbert space, including the passive complement.

The tilted approximant \(T_j\) has finitely many real spectral values. Each is semisimple, since a nontrivial Jordan block of its finite matrices would contradict the first-order resolvent bound. Write \(P_\lambda\) for its spectral projection. On each approximant set
\[
H_j=\sum_\lambda P_\lambda^\dagger F_j(\lambda)P_\lambda .
\]
The frequency symmetry shows that \(F_j(\lambda)^\dagger\) maps \(\ker(\lambda I-T_j)\) onto \(\ker(\lambda I-T_j^\dagger)\). In fact the first kernel is exactly the inverse image of the second, because \(F_j(\lambda)\) is invertible. The form of \(F_j(\lambda)\) restricted to the first kernel is Hermitian. This follows by applying the frequency symmetry at \(\lambda+h\) to two vectors in that kernel, dividing by \(h\), and letting \(h\) tend to zero. Consequently \(H_j\) is positive and \(H_jT_j=T_j^\dagger H_j\). It acts on the eigenspace for \(\lambda\) by \(F_j(\lambda)^\dagger\). This gives the two identities
\[
H_j=\sum_\lambda F_j(\lambda)^\dagger P_\lambda,\qquad
H_j^{-1}=\sum_\lambda (F_j(\lambda)^\dagger)^{-1}P_\lambda^\dagger .
\]
The finite-spectrum form is the same construction as the finite-dimensional full symmetrizer argument. [Métivier, Theorem 6.5](https://arxiv.org/abs/1310.4760)

Bounds obtained by estimating the summands separately could depend on the number of spectral values. Instead multiply the smooth functions \(F_j(s)^\dagger\) and \((F_j(s)^\dagger)^{-1}\) by a compactly supported real-frequency cutoff equal to one around the spectra. For such an operator-valued function \(f\) use the one-sided formula
\[
-\frac1\pi\int_{\mathbb C}
  (\partial_{\bar z}\tilde f)(z)\,(zI-T_j)^{-1}\,d^2z.
\]
Here \(\tilde f\) is the truncated Taylor series in the imaginary coordinate times a smooth cutoff there. It is a compactly supported almost-analytic extension. Substitution of the finite spectral resolvent and scalar Cauchy–Green formula gives precisely \(\sum f(\lambda)P_\lambda\), with the operator coefficient on the left. Use \(T_j^\dagger\) in the same formula for the inverse. Uniform real-frequency derivatives of \(f\) give a uniform bound on the extension, and its \(\partial_{\bar z}\) vanishes to high order at the real axis. The uniform \(1/|y|\) resolvent bounds then give norm-integrable bounds for both formulas. Thus \(H_j\) and \(H_j^{-1}\) have uniform operator bounds.

Both integrals converge in operator norm when the approximants converge, by resolvent convergence for \(y\ne0\) and the integrable bounds. The identities, positivity and uniform inverse bound pass to the limit. Higher angular or parameter derivatives use the same formulas with a higher Taylor order, since each differentiated resolvent uses at most one extra factor of \(1/|y|\) per derivative. The resulting symmetrizer is smooth near the reference time direction, with norm bounds independent of the number of species.

This result concerns the frozen first-order symbol. The corresponding variable-coefficient quasilinear evolution estimate for the continuum remains open here.

## Replay

The rational fixture tilts a direction-dependent shear symmetrizer, checks the full frequency identity at a spectral crossing, and verifies the one-sided finite-spectrum formulas for the energy and its inverse.

```text
python3 ch39-hilbert-time-tilt.py
```
