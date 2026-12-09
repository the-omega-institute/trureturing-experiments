# Strong commutation for spatially weighted isotropic Wick probes

Fix one nonzero nonnegative smooth compactly supported proper-time profile on the exact isotropic radiation solution. In the Fock representation of the uniform window ground, two strain Wick generators with strictly positive smooth spatial weights strongly commute exactly when their weights are proportional. The same result holds with the horizontal curvature square included in both probes. The generators are the physical radial strong resolvent limits. The argument uses bounded Weyl operators and applies even when the uniform vacuum is outside an operator domain. [Research issue #1984](https://github.com/the-omega-institute/trureturing-experiments/issues/1984) · [Physical radial realizations](https://github.com/the-omega-institute/trureturing-experiments/pull/1983)

## Strong commutation implies a classical generator identity

Let \(G_g\) be the original real classical quadratic for spatial weight \(g\), and let \(H_g\) be its self-adjoint Wick generator in the uniform Fock representation. The implemented diagonalization gives the bounded real symplectic flow \(S_g(t)\) with generator \(2JG_g\) and domain \(D(G_g)\). In the convention \([X_i,X_j]=iJ_{ij}\), conjugation by \(e^{itH_g}\) acts on the Weyl label \(f\) as \(S_g(t)^* f\). A scalar normal-ordering shift cancels in this identity. Faithfulness of these labels follows directly from their commutation phases with all real multiples of every test label and nondegeneracy of \(J\).

Strong commutation of \(H_{g_1}\) and \(H_{g_2}\) makes the implementing unitaries commute, and hence the classical flows commute. Each flow then preserves the other generator's domain and intertwines that generator. The smooth Fourier multipliers and polynomial mode factors map Schwartz phase vectors to Schwartz phase vectors. Such a vector belongs to \(D(G_g)\) since its matrix image is in the Hilbert space and represents its form pairing. Both generator products are therefore defined on these vectors. Differentiating the commuting groups there gives \([JG_{g_1},JG_{g_2}]=0\). More explicitly one may apply the first closed generator to the second flow's difference quotient and use the corresponding quotient with the first generator already applied to the vector. This proof uses no products of the two quantum operators on the vacuum.

## The fixed-harmonic commutator

The material and radiation classical systems are exactly decoupled at zero shear. In the material sector use the original canonical phase coordinates \((Q_k,p_k)\), with the paired reality convention at \(k,-k\). Their relation to the uniform ground coordinates is a bounded symplectic change with uniformly bounded inverse on the compact set of inverse squared radii. Thus the classical generator identity can be checked in those coordinates.

Write \(I=a^{-2}\), \(\epsilon_k=|k|^{-2}\), \(v_k(t)=(1,\theta(t)+\epsilon_k\chi(t))^\top\), and

\[
 M_{kl}=\int h(t)I(t)^2v_k(t)v_l(t)^\top\,dt,\qquad
 M_0=\int h(t)I(t)^2(1,\theta(t))^\top(1,\theta(t))\,dt.
\]

The matrix \(M_0\) is positive definite because \(\theta\) is strictly increasing where \(h>0\). Let \(D_k\) be the strain multiplier after factoring out \(I(t)\), which has magnitude \(|k_h||k|^2\) and satisfies \(D_{-k}=\overline D_k\). Set \(P(k)=|D_k|^2=|k_h|^2|k|^4\), a homogeneous polynomial of degree six. Fourier coefficients use \(e^{-ik\cdot x}\). The material quadratic matrix has entry \(\overline D_kD_l\widehat g(k-l)M_{kl}\). In a generator product, the phase at the internal mode \(j\) cancels and leaves \(P(j)\). Since \(P=0\) when the horizontal momentum is zero, extending the sum to that axis has no effect.

Fix \(\ell=k-l\) and write \(p=k-j\). Define

\[
 b_p=\widehat g_1(p)\widehat g_2(\ell-p)
    -\widehat g_2(p)\widehat g_1(\ell-p).
\]

The commutator entry divided by \(\overline D_kD_l\) is

\[
 \sum_p b_p P(k-p)(JM_{k,k-p})(JM_{k-p,k-\ell}).
\]

For \(k=nv\) along a fixed retained integer direction \(v\), the factors \(M\) are \(M_0+O(n^{-2})\) uniformly in \(|p|\le c_v n\) for a sufficiently small \(c_v>0\). The complementary sum is smaller than every inverse power by smooth Fourier decay, even after polynomial factors from \(P(k-p)\). The normalized commutator can thus be computed with \((JM_0)^2=-\det(M_0)I_2\) at error \(O(n^4)\). Convolution gives \(\sum_p b_p=0\). The Taylor polynomial of \(P(nv-p)\) then gives

\[
 \frac{[JG_{g_1},JG_{g_2}]_{nv,nv-\ell}}{\overline D_{nv}D_{nv-\ell}}
  =n^5\det(M_0)\left(\nabla P(v)\cdot\sum_p p b_p\right) I_2+O(n^4).
\]

The Taylor error is bounded in the near sum by a constant times \(n^4|p|^2\), which is summable against the rapidly decreasing Fourier coefficients. The vector \(i\sum_p p b_p\) is the \(\ell\) Fourier coefficient of \(g_2\nabla g_1-g_1\nabla g_2\). Use the three directions \(e_x,e_y,e_x+e_z\). Their gradients under \(P\) are \((6,0,0),(0,6,0),(16,0,8)\). They span \(\mathbb R^3\), so a zero generator commutator forces every Fourier coefficient of \(g_2\nabla g_1-g_1\nabla g_2\) to vanish. Strict positivity and connectedness imply that \(g_1/g_2\) is constant. Conversely proportional weights give proportional Wick cutoffs and proportional closed forms and generators, so their spectral projections commute. Spatial multipliers with zeros, distinct proper-time profiles, and nonlinear couplings remain open in this calculation.

## Replay

```sh
python3 -B ch39-spatial-wick-commutation.py
```

The exact rational replay uses two positive single-harmonic spatial weights and discrete material time controls. It verifies the fixed-harmonic summation with the exact mixed matrices, the sign and first power after rescaling, and the three independent gradient directions. The proof uses smooth proper-time profiles and arbitrary strictly positive smooth spatial weights.
