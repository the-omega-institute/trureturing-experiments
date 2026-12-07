# A support-local realization for signed Wick tests

On the fixed-clock axial Fourier ray, every smooth real spatial test has a self-adjoint mixed density obtained by separating its positive and negative spatial regions. The density agrees with the differential formula on the smooth finite-particle domain. For disjoint spatial supports the spectral projections commute. For \(f(x)=2\cos x\) this realization differs from both parity limits of the sharp Fourier cutoff. [Research issue #1899](https://github.com/the-omega-institute/trureturing-experiments/issues/1899) · [Nonnegative smearing and spectral locality](https://github.com/the-omega-institute/trureturing-experiments/tree/bec3558de996efc081a74e1fa489494160d6b37d/experiments/quantum-geometry/mixed-wick-friedrichs) · [Signed sharp Fourier cutoff](https://github.com/the-omega-institute/trureturing-experiments/pull/1898)

## Closed form of the absolute weight

Work first on full \(H=L^2(\mathbb T,dx/(2\pi))\). Let \(Z=\{f=0\}\), and let \(I\) run over the connected components of its complement. On \(L^2(I)\), take the closure of
\[
 q_I[u]=\int_I |f(x)|\,|u'(x)|^2\,\frac{dx}{2\pi},
 \qquad u\in C_c^\infty(I).
\]
The initial form is closable because the weighted derivative is closable on interior compact sets where \(|f|>0\). If \(u_j\to0\) in \(L^2\) and the weighted derivatives converge in \(L^2\), their limit is zero on every such compact set by the distributional derivative. In the everywhere nonzero case use periodic smooth functions on \(I=\mathbb T\). Define a closed form \(q\) as the direct sum of the \(q_I\) and the zero form on \(L^2(Z)\), with domain given by finite total form norm.

On an interval \(I\) with an endpoint at \(x_0\), smoothness gives \(|f(x)|\le C|x-x_0|\). A cutoff changing from zero to one for endpoint distances \(s\) between \(\delta^2\) and \(\delta\) can be chosen with \(|\chi_\delta'(s)|\le C/(s|\log\delta|)\). Its weighted derivative energy is \(O(|\log\delta|^{-1})\), and its \(L^2\) error on a bounded smooth function tends to zero. At the two endpoints use the product of these cutoffs. It follows that every global smooth restriction \(u|_I\) is in the closed form domain with its usual weighted derivative. Summing over the components shows that \(q[u]=\int_{\mathbb T}|f||u'|^2\,dx/(2\pi)\) on global smooth functions.

The global smooth functions are a core for \(q\). The compactly supported smooth functions in each sign component already give a core for that part, and finite-component sums are dense in the direct sum of the form norms. To approximate the zero-set part, let \(Z_0=\{f=f'=0\}\). The remaining zeros are isolated, so have measure zero. Smooth cutoffs \(\eta_\epsilon\) equal to one near \(Z_0\), supported at distance at most \(\epsilon\) from \(Z_0\), can be chosen with gradient \(O(\epsilon^{-1})\), for instance by smoothing an indicator of a smaller neighborhood. Taylor expansion at a closest point of \(Z_0\) gives \(|f(x)|\le C\epsilon^2\) on their supports. For smooth \(w\), the approximants \(\eta_\epsilon w\) converge to \(1_{Z_0}w\) in \(L^2\) and their weighted derivative energies tend to zero. Indeed \(f=0\) on \(Z_0\), and the measure of the remaining part of the \(\epsilon\)-neighborhood tends to zero while the weighted energy density stays bounded there. Smooth \(w\) restricted to \(Z_0\) are dense in \(L^2(Z_0)\). This proves the core assertion even when \(Z\) has positive measure and empty interior.

## Signed realization and locality

Let \(L_I\ge0\) be the Friedrichs operator of \(q_I\), and let \(\sigma_I\) be the sign of \(f\) on \(I\). Define
\[
 L_f^{\rm loc}=\bigoplus_I \sigma_I L_I\ \oplus\ 0_{L^2(Z)} .
\]
The direct sum is self-adjoint with the usual square-summability of the component operator norms. For smooth \(u\), integration by parts against each form core identifies \(\sigma_I L_Iu=-\partial_x(f\partial_xu)\) on \(I\). This is in \(L^2\) with square-summable norms across the components. On \(Z\) the smooth differential expression vanishes almost everywhere, since \(f'=0\) on \(Z_0\). Thus \(L_f^{\rm loc}\) extends the global smooth differential expression. In terms of the operator of \(q\), it is the signed operator obtained by multiplying that nonnegative operator by \(\operatorname{sgn}(f)\), which reduces the component forms. When \(f\ge0\) it recovers the nonnegative Friedrichs realization.

Constants on individual components have zero form energy by the endpoint cutoff argument. In particular the global constants are in the kernel. Their orthocomplement \(H_0\) therefore reduces \(L_f^{\rm loc}\). With \(D=-i\partial_x\) and \(S=\operatorname{sgn}(D)\) on \(H_0\),
\[
 \mathsf Q(f)=2b\,d\Gamma\bigl(S L_f^{\rm loc}|_{H_0} S\bigr)
\]
is a self-adjoint extension of the fixed-clock signed Wick density on the smooth finite-particle domain. If \(f,g\) have disjoint closed supports, disjoint open neighborhoods \(U,V\) give reducing support projections on full \(H\). All components where \(f\ne0\) are contained in \(U\), and the operator is zero on \(L^2(U^c)\). The analogous statement holds for \(g\) and \(V\), so the full-space spectral measures commute. The common constants then permit restriction, conjugation and second quantization, preserving strong commutation. These statements concern projected spatial supports.

## Distinction from sharp Fourier cutoff

For \(f=2\cos x\), there are two connected nonzero arcs and the zero set has measure zero. On each connected arc, a form vector with zero energy has zero derivative on every compact subinterval and is constant there. The one-particle kernel on full \(H\) consists precisely of the constants on the two arcs. After restriction to \(H_0\), its dimension is one.

The sharp cutoff limits each preserve the two nonzero Fourier half-lines. In each half-line, a zero eigenvector must have \(v_{2j+1}=(-1)^j v_1\), \(v_{2j+2}=0\), with \(v_n=nu_n\). The even-cutoff boundary condition \(\alpha=0\) excludes it, while the odd-cutoff boundary condition \(\beta=0\) admits it. Thus their kernel dimensions on \(H_0\) are zero and two. The support-local realization has a different kernel dimension from both. The example gives three distinct self-adjoint realizations that agree on the global smooth domain. The support-local choice derives from the spatial form.

## Replay

The standard-library replay checks the signed flux matrices on a cyclic lattice with two zero-weight edges. It verifies the one-dimensional mean-zero kernel, disjoint-support block commutation and the parity kernel dimensions of the finite Jacobi matrices. The analytic argument establishes the continuum domains.

~~~sh
python3 -B ch39-signed-wick-local.py
~~~
