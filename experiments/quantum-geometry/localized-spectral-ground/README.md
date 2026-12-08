# Spectral ground for one spatially weighted Wick probe

A single strictly positive smooth spatial weight \(g\) and a nonzero nonnegative smooth time window \(h\) define a positive self-adjoint operator in a regular pure quasifree state on the marked isotropic radiation branch. In the state's exact normal modes, finite spectral cutoffs converge on a common finite-particle core and in strong resolvent sense. The construction applies to the strain square and to the combined horizontal curvature and strain square. Its regulators are the spectral modes of the chosen quadratic. The sharp physical Fourier regulators can have different pair terms. [Research issue #1978](https://github.com/the-omega-institute/trureturing-experiments/issues/1978) · [Radial Fourier variance obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/1977)

## The positive quadratic form

Use \(a=\sqrt t\), the isotropic radiation solution, and the active horizontal-curl sector of the three-torus. Work on the real Hilbert space of square-summable canonical phase coordinates in the ground-mode basis of the spatially uniform window. Let \(J\) be the standard orthogonal skew complex structure in these coordinates. The positive matrix of the uniform probe is the diagonal oscillator weight \(W\), which commutes with \(J\). Material weights are comparable to \(|k_h|^2|k|^4\), and the curvature weights, when included, are comparable to \(|k_h|^4|k|\). Here \(k_h\ne0\). Each active weight is bounded below and tends to infinity as \(|k|\) tends to infinity, so \(W^{-1}\) is compact. The unused coordinates can have an independent regular vacuum and carry zero probe weight.

For finite-mode real vectors, the classical quadratic with spatial multiplier \(g\) is the integral of \(h(t)g(x)\) times the indicated squares. Assume \(0<c\le g(x)\le C<\infty\). Pointwise positivity gives \(cW\le G\le CW\) as quadratic forms. Thus the localized quadratic closes on \(D(W^{1/2})\) and its associated positive self-adjoint operator is denoted by \(G\). In particular \(G^{-1}\) is bounded and compact. These comparisons hold for the fully mixed spatial kernel, including the off-diagonal material pair term.

## Exact symplectic coordinates

On the real Hilbert space define

\[
 C_0=G^{-1/2}J^{-1}G^{-1/2},\qquad B=C_0^{-1},\qquad D=|B|.
\]

The bounded compact skew operator \(C_0\) is injective with dense range. Its inverse on that range is skew-adjoint. Since \(J\) commutes with \(W\), the inverse form comparison gives \(J^*G^{-1}J\) comparable to \(G^{-1}\). Consequently

\[
 C_0^*C_0=G^{-1/2}J^*G^{-1}JG^{-1/2}\asymp G^{-2}.
\]

The operator monotonicity of the square root and order reversal under inversion give \(D=|C_0|^{-1}\asymp G\) in form order. In particular \(D\) and \(G\) have the same form domain. The operator \(D^{1/2}G^{-1/2}\) and its inverse \(G^{1/2}D^{-1/2}\) are bounded and everywhere defined. Let \(S\) be its bounded adjoint. On \(D(D^{1/2})\) one has \(S=G^{-1/2}D^{1/2}\). This expression maps that domain onto \(D(G^{1/2})\), and equality of the quadratic forms gives \(S^*GS=D\).

The polar complex structure \(\Omega=BD^{-1}\) is orthogonal and skew, squares to \(-I\), and commutes with \(D\). Since \(C_0=-\Omega D^{-1}\), testing first on \(D(D^{1/2})\) and extending by boundedness gives

\[
 S^*J^{-1}S=D^{1/2}C_0D^{1/2}=-\Omega,
 \qquad S\Omega S^*=J.
\]

Thus the real phase map \(S\) identifies the original symplectic structure with the normal-mode one. The Weyl representation of an original test vector \(f\) is the Fock Weyl operator with label \(S^*f\) in the normal coordinates. Take the one-particle scalar product to have imaginary part \(\langle f,\Omega g\rangle_{\mathbb R}\) with the antilinear-first convention. Its complex multiplication is \(-\Omega\). The resulting original covariance is \(SS^*/2\). It is bounded and positive with bounded inverse, hence defines a regular state on smooth original tests. The transformed dense test space gives the irreducible Fock representation, so the state is pure. [Bosonic quadratic Hamiltonians](https://arxiv.org/abs/1608.03289) · [Bogoliubov diagonalization of positive forms](https://arxiv.org/abs/1508.07321)

## Positive Wick generator and its spectral cutoffs

In the normal coordinates, a real canonical plane with weight \(d_j>0\) contributes \(d_j(q_j^2+p_j^2)\). Subtracting its own vacuum expectation \(d_j\) leaves \(2d_j N_j\). The full operator is the positive self-adjoint second quantization \(d\Gamma(2D)\). It implements the linear canonical flow of \(G\). Indeed \(S^*GS=D\) gives \(JG=S\Omega D S^{-1}\) on \(S D(D)\), so the normal rotation and original Hamiltonian flow are conjugate with the corresponding factor two.

Since \(D^{-1}=|C_0|\) is compact, its bounded spectral intervals give finite-rank projections of \(D\) commuting with \(\Omega\). Let \(P_L=\mathbf 1_{[0,L]}(D)\). Centering the Wick square on each finite set of whole canonical planes gives \(d\Gamma(2D P_L)\). These operators agree with \(d\Gamma(2D)\) eventually on each finite-particle vector using a finite set of normal eigenmodes. Such vectors are a core. The operators are diagonal in the joint occupation basis, and the scalar resolvents converge there and then strongly by their common bounded resolvent norm.

The phase-space regulator in the original coordinates is \(SP_LS^{-1}\). Its symplectic range can mix the original Fourier modes. The rational replay exhibits a two-mode difference.

## Coordinate cutoffs under the abstract form hypotheses

Form comparability alone also allows a sequence where the original coordinate cutoffs diverge on the adapted vacuum. Take disjoint consecutive pairs of canonical planes with a common weight \(d_n\) in pair \(n\), increasing to infinity. In each pair use the same symmetric two-mode squeeze \(S_n\), with \(q_1=u q'_1+v q'_2\), \(p_1=u p'_1-v p'_2\), and the formulas with the labels exchanged for the second plane. Here \(u^2-v^2=1\) and \(v\ne0\). Set \(G_n=d_n S_n^{-2}\). These forms are uniformly comparable to the original \(W_n=d_n I\) and are exactly diagonalized by \(S_n\).

A raw coordinate cutoff after an even number of planes retains entire squeezed pairs and its centered operator annihilates the adapted vacuum. An odd cutoff splits the final pair, leaving the physical first-plane quadratic \(d_n(u^2+v^2)(q_1^2+p_1^2)\). Its adapted two-particle creation coefficient is \(2d_n(u^2+v^2)uv\), so its vacuum norm diverges along odd cutoffs. This abstract example uses general uniformly comparable forms. For the actual space-weighted probe, equality with the original Fourier cutoff limit and extension to a multiplier with zeros remain open.

## Replay

```sh
python3 -B ch39-localized-spectral-ground.py
```

A rational symplectic shear mixes two original canonical modes. The full quadratic and its intrinsic one-mode spectral restriction have zero vacuum variance in the chosen ground. Keeping one original canonical plane instead gives a strictly positive variance. The script checks the symplectic map, the classical generator, and exact variance identities for several shears and frequency ratios. A second control checks the split-plane coefficient for the uniformly squeezed pairs.
