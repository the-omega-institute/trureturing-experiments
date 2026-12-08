# Ray coverage and common quadratic forms for transverse spacetime tests

In the corrected initial transverse Gaussian, a nonnegative smooth interior spacetime test is uniformly coercive at high frequencies exactly when it has positive averages along every straight conformal ray of each species. On a common high-mode sector, any finite family of such tests gives closed quadratic forms with a common dense form domain. The vacuum-normal-ordered radial cutoffs converge in strong resolvent sense with the same scalar convention for the whole family. [Research issue #2090](https://github.com/the-omega-institute/trureturing-experiments/issues/2090) · [Corrected transverse vacuum](https://github.com/the-omega-institute/trureturing-experiments/pull/2096)

## The ray criterion

Use the two positive conformal speeds \(c_i\) on the expanding \(2\pi\)-torus and the same initial correction and time interval \([\eta_0,\eta_1]\) as the spacetime vacuum calculation. Put \(\lambda=1/(2h\ell)\) and let \(F(\eta,x)\ge0\) be smooth and supported in the interior in time. Define
\[
 J_i(x,u)=\int_{\eta_0}^{\eta_1}
             \lambda(\eta) F(\eta,x+c_i u(\eta-\eta_0))\,d\eta,
 \qquad u\in S^2.
\]
Write \(W_k=\langle k\rangle=(1+|k|^2)^{1/2}\), set \(\hbar=1\), and denote by \(A\) and \(B\) the number and pair matrices of the transported, spatially and temporally smeared quadratic expression in the corrected initial modes. The pairing coefficient in the ordered creation sum is \(B/2\).

The number matrix has principal symbol \(r\) times
\(a(x,u)=\Pi_u\otimes\operatorname{diag}(c_i J_i(x,u))\)
at \(k=ru\). Indeed, the same-sign transport of its leading local number coefficient multiplies a spatial harmonic \(t\) by \(e^{ic_i u\cdot t(\eta-\eta_0)}\). The internal same-speed unitary cancels by the scalar principal matrix on its block. The terms from the \(K\) corrections affect the number block at lower order. The Fourier entry error is bounded by \(C_N\langle t\rangle^{-N}\) for every \(N\) after subtracting the leading symbol. This follows from the one-frequency transport estimates and smooth Fourier decay, extending the estimate to \(|t|>r/2\) using rapid decay. The full pair matrix \(B\) has entries bounded by \(C_N\langle t\rangle^{-N}\langle k\rangle^{-2}\), so \(B\) is Hilbert–Schmidt. These estimates are valid on any fixed choice of sufficiently high original modes and under later projections onto higher modes.

Let \(P\) be the transverse projection and let \(D=W^{-1/2}AW^{-1/2}\) on the one-particle transverse space. It has order zero and principal symbol \(a(x,u)\) on the screen. Here order \(j\) means a \(k,m\) entry bounded by \(C_N\langle k-m\rangle^{-N}\langle k\rangle^j\), with the leading Fourier coefficient removed leaving one lower order. The rapid Fourier coefficient product rule and its adjoint version hold for these symbols by Taylor expanding around \(k\) and using summable convolution tails.

Suppose each \(J_i(x,u)\) is positive everywhere. Its minimum over both species, \(x\) and \(u\) is positive by compactness. To prove the lower form bound, extend \(a\) to the ambient vector space by adding the identity on the longitudinal complement. Let \(Q\) have principal symbol this positive matrix's square root and \(L\) its inverse square root. Define them by their leading Fourier coefficients, with any fixed regularization at low modes. Both are bounded matrices by the Schur test, \(LQ-I\) has order \(-1\), and \(D=P Q^* Q P+E\) with \(E\) of order \(-1\) on transverse data. For any matrix of order \(-1\), its restriction on the right to \(|k|>K\) tends to zero in operator norm. This follows by bounding its left-cutoff norm in the near-diagonal region and using rapid Fourier decay in the remaining region. Thus for high-mode \(v\), the identity \(v=LQv+(I-LQ)v\) gives \(\|Qv\|\ge(2\|L\|)^{-1}\|v\|\) at sufficiently large \(K\). The remainder \(E\) is absorbed at larger \(K\). Returning to \(A\), there are \(m,M>0\) with \(mW\le A\le MW\) as forms on that sector. The off-diagonal pairing normalized by \(W^{-1/2}\) tends to zero when compressed to higher modes. After increasing \(K\) the whole doubled form is comparable to \(W\oplus\overline W\). Any finite collection can use the largest necessary \(K\).

Conversely, if \(J_i(x_0,u_0)=0\), choose lattice vectors \(k_n\) with \(|k_n|\to\infty\) and \(k_n/|k_n|\to u_0\). Choose a nonzero \(e\perp u_0\), the species \(i\), and a smooth spatial envelope \(\rho\) supported near \(x_0\). Multiply the plane wave \(e^{ik_nx}\) by \(\rho e\) and project to the high-mode transverse subspace. After removal of its plane wave and \(L^2\) normalization, the quadratic form of \(D\) tends to the \(|\rho|^2\)-average of \(c_iJ_i(x,u_0)\). For a finite Fourier envelope this is direct from the principal Fourier coefficients and the limit of the shifted transverse cutoff projector. Boundedness of \(D\) extends the statement to every smooth envelope by \(L^2\) approximation. Choosing the support of \(\rho\) arbitrarily close to \(x_0\) makes this average arbitrarily small. Thus there is no uniform lower bound by \(W\) on any high sector. This proves the criterion for a high-frequency coercivity bound.

## Common form domain and the cutoff limit

For a covered test choose the high sector just established. On its Fock space, use the domain \(\mathcal V=\operatorname{Dom}d\Gamma(W)^{1/2}\). The uniform lower and upper comparison of \(A\) with \(W\) gives the same form domain for \(d\Gamma(A)\). The normalized pairing \(A^{-1/2}B\overline A^{-1/2}\) has norm \(q<1\) by positivity of the full doubled form, and \(B\overline A^{-1/2}\) is Hilbert–Schmidt. The quadratic pairing form has relative bound less than one after an additive scalar. On finite-particle vectors the expectation of the ordered pair is bounded by Cauchy–Schwarz in the annihilation and creation columns by
\[
 |\operatorname{Re}\langle a^\dagger(B)\rangle|
 \le \sqrt{\langle d\Gamma(A)\rangle}\,
       \sqrt{q^2\langle d\Gamma(A)\rangle+
                \|B\overline A^{-1/2}\|_{\rm HS}^2\,\|\psi\|^2}.
\]
The CCR gives the Hilbert–Schmidt term, and the relative pairing norm gives the other term on commuting a creation column past an annihilation column. The estimate extends to \(\mathcal V\). It bounds the absolute value of the pairing form by \(\theta\langle d\Gamma(A)\rangle+C_\theta\|\psi\|^2\) for some \(q<\theta<1\). Hence the full vacuum-normal-ordered form is closed and bounded below on \(\mathcal V\), by the relative form theorem. It defines a self-adjoint operator. On a fixed common high sector the number and pair matrices are linear in \(F\), so the normal-ordered forms add and scale positively on \(\mathcal V\). [Quadratic boson form bound and diagonalization](https://arxiv.org/pdf/1508.07321#page=8)

For radial cutoffs, pad the exterior by \(d\Gamma(W(1-P_R))\), and leave the pairing only inside \(P_R\). The forms \(q_R\) then have the common domain \(\mathcal V\) and uniform lower and upper bounds in its graph norm after adding a fixed constant. The weaker scalar choice is common across all radii for a fixed test. The compressed and padded relative number matrices converge strongly, and \(B_R\to B\) in Hilbert–Schmidt norm. In particular for each fixed \(v\in\mathcal V\), \((q_R-q)(v,\cdot)\to0\) in the dual norm of \(\mathcal V\). For the number part this follows by applying the strongly convergent relative matrices to \((\sqrt{W_j}a_j v)_j\). The pair part follows from the Hilbert–Schmidt bound on the difference in the Cauchy–Schwarz estimate, or from boundedness by the number form and the frequency gap.

Choose a fixed scalar shift making all forms strictly coercive in the \(\mathcal V\) norm. The variational equation for the real resolvent at that shift and the dual convergence at its limiting solution yield convergence of resolvent outputs in \(\mathcal V\), hence strong resolvent convergence. The exterior free evolution converges strongly to the identity, since every fixed finite-mode vector is eventually in its vacuum. The spectral theorem for strong resolvent limits gives convergence of the padded groups. Removing the exterior factor gives strong group convergence and hence the same strong resolvent limit for the original normal-ordered radial cutoffs. This proves a common quadratic form domain for the covered spacetime family. It concerns the corrected transverse block of the quadratic theory. The coupled nonlinear constraints remain open.

## A moving zero set

Take an interior nonnegative temporal bump \(\chi\) positive on an interval and
\[
 F(\eta,x)=\chi(\eta)\bigl[1+\cos(x_1+\gamma(\eta-\eta_0)^2)\bigr],\qquad \gamma\ne0 .
\]
At every time for which \(\chi>0\), the spatial test has zeros. Along each straight ray the cosine argument has nonzero quadratic second derivative, so it cannot stay equal to \(\pi\) modulo \(2\pi\) on the interval where the bump is positive. Every ray integral is therefore positive and compactness gives a uniform minimum. A stationary zero set, given by \(\gamma=0\), instead has uncovered rays tangent to its zero plane.

## Replay

    python3 -B ch39-transverse-spacetime-forms.py

The replay estimates the direction-dependent lower averages in the moving-zero fixture and in the stationary control. The strict coverage and the form conclusions follow from the analytic arguments above.
