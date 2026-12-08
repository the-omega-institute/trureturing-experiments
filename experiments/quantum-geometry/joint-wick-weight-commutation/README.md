# Strong commutation under joint time and space weighting

On the exact isotropic radiation background, let two nonzero nonnegative smooth proper-time profiles have common normalized material moments. Give them strictly positive real trigonometric spatial weights. Their combined horizontal curvature and strain Wick operators have physical radial strong resolvent limits in a common regular pure Fock representation. These limits strongly commute exactly when the spatial weights are proportional and the time profiles are proportional. [Research issue #1987](https://github.com/the-omega-institute/trureturing-experiments/issues/1987) · [Spatial rigidity with fixed time](https://github.com/the-omega-institute/trureturing-experiments/pull/1986) · [Physical radial realizations](https://github.com/the-omega-institute/trureturing-experiments/pull/1983)

## A common Fock representation and the spatial weights

Write \(I=a^{-2}\), \(a=\sqrt t\), \(\eta=2\sqrt t\), and \(\epsilon_k=|k|^{-2}\) on retained modes \(k_h\ne0\). For profile \(h_i\), let \(m_i=\int h_i I^2dt\) and use the probability measure \(h_i I^2dt/m_i\). The material vector for mode \(k\) is \((1,\theta+\epsilon_k\chi)\). Matching the normalized polynomial Gram on equal modes fixes the means of \(\theta,\chi,\theta^2,\theta\chi,\chi^2\) in these measures. Hence the normalized mixed matrices for any \(\epsilon_k,\epsilon_l\) also agree. Their bottom-right entry is the mean of \(\theta^2+(\epsilon_k+\epsilon_l)\theta\chi+\epsilon_k\epsilon_l\chi^2\), and the other entries are linear moments. Thus the two material quadratic matrices differ only through the positive factors \(m_i\) and their spatial weights. In particular the uniform material grounds agree.

Use this common material ground and conformal radiation modes. For both profiles the exact uniform radiation ground differs from the conformal one by a rapid implementable squeeze. In the conformal coordinates its uniform classical form is still comparable to the standard positive number weight, since the normalized anomalous coefficient is strictly less than one for each retained radius and decreases rapidly. With strictly positive spatial weights the full classical forms obey uniform upper and lower comparisons with the same one-body weight. Material pair kernels have the weighted Hilbert–Schmidt estimate from the mixed Gram. Radiation pair kernels decrease rapidly in the sum of the two frequencies. The closed-form argument for physical radial cutoffs therefore works in this common Fock space, and the limits implement the respective classical symplectic groups on bounded Weyl operators.

If the quantum limits strongly commute, faithfulness of the Weyl labels gives commuting classical generators on Schwartz phase labels, as for a common temporal profile. The separated material sector then forces the spatial weights to be proportional. The proof of spatial rigidity applies because every mixed material matrix is the same up to the constant \(m_i\). Rescale one operator to use a common spatial weight \(g\). If it is constant, the uniform-window result already forces proportional time profiles. [Uniform time-window rigidity](https://github.com/the-omega-institute/trureturing-experiments/tree/e0d1762014484ecefe40b6be4ad415e9b484abf5/experiments/quantum-geometry/radiation-window-commutation)

## A finite spatial harmonic detects the temporal Wronskian

Now suppose \(g\) is nonconstant. Let \(\ell\ne0\) be a unique exposed point of its finite Fourier support, chosen by maximizing a linear functional strictly at that point. Such a point exists because the support is finite and symmetric. If two support frequencies sum to \(2\ell\), both equal \(\ell\) by the same functional.

For the two radiation profiles put

\[
 Z_i(s)=\int h_i(t)a(t)^{-2}e^{is\eta(t)}dt,\qquad d_k=|k_h|^2\sqrt{|k|/m},
\]

where \(m\) is the positive radiative normalization parameter of the model. In the conventional number and pair blocks with one half multiplying the pair expression, the radiation kernels are

\[
 A_i(k,l)=2d_kd_l\widehat g(k-l)Z_i(|k|-|l|),\qquad
 K_i(k,l)=2d_kd_l\widehat g(k+l)Z_i(|k|+|l|).
\]

Strong commutation forces the particle block of the classical generator commutator to vanish. It is a common sign times \([A_1,A_2]-K_1\overline K_2+K_2\overline K_1\). The pair products are bounded because the \(K_i\) are Hilbert–Schmidt. The normal products are well-defined on Schwartz sequences by smoothness and polynomial mode growth.

At the matrix entry from \(l=k-2\ell\) to \(k\), the number commutator has only the intermediate mode \(j=k-\ell\). It is

\[
 4d_kd_l d_j^2\widehat g(\ell)^2
 \bigl[Z_1(s_1)Z_2(s_2)-Z_2(s_1)Z_1(s_2)\bigr],
 \qquad s_1=|k|-|j|,\quad s_2=|j|-|l|.
\]

Use \(k=nv\) with retained integer direction \(v\) not parallel to \(\ell\), and write \(s=\widehat v\cdot\ell\), \(b=|\ell|^2-s^2>0\). The expansion of the Euclidean norm gives

\[
 s_1=s-\frac{b}{2n|v|}+O(n^{-2}),\qquad
 s_2=s-\frac{3b}{2n|v|}+O(n^{-2}).
\]

The bracket is \(b(Z_1'(s)Z_2(s)-Z_1(s)Z_2'(s))/(n|v|)+O(n^{-2})\). The preceding weight is a nonzero constant times \(n^{10}\) at leading order. The vanishing particle-block commutator therefore forces the Wronskian to vanish at \(s\), since bounded pair products cannot cancel an order-\(n^9\) term. Integer directions with the two exclusions still give a dense set of \(s\) in \((-|\ell|,|\ell|)\).

Each \(Z_i\) extends to an entire function by compact proper-time support. The Wronskian vanishes identically by the identity theorem. Since \(Z_2(0)>0\), the ratio is constant near zero and then \(Z_1\) is proportional to \(Z_2\) everywhere. Fourier injectivity in conformal time now gives proportional time profiles. Conversely, proportional spatial weights and proportional time profiles scale the full form by a positive constant. The corresponding self-adjoint generators then have commuting spectral projections. The harmonic isolation uses finite spatial Fourier support. Strictly positive smooth weights with infinite support, zero spatial weights, and nonlinear couplings remain open here.

## Replay

```sh
python3 -B ch39-joint-wick-weight-commutation.py
```

The exact replay checks the mixed material Gram coefficients and the exposed-frequency decomposition. It uses a retained orthogonal ray so the leading Doppler difference is zero, and certifies the second-difference coefficient and the temporal Wronskian using rational enclosures. This verifies the sign and power for a finite control, while the analytic argument uses dense directions and smooth windows.
