# Form domains for two positive transverse weights

Take two strictly positive smooth spatial weights in the projected transverse mediator block. Their individual ground-shifted Fock generators have a nonzero vector in both quadratic form domains exactly when the weights are proportional. The leading difference of the two squeezed vacuum parameters detects the difference of their trace-free Hessians divided by the weights. [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2072) · [Strong resolvent construction](https://github.com/the-omega-institute/trureturing-experiments/pull/2054) · [Weighted Sylvester estimates](https://github.com/the-omega-institute/trureturing-experiments/pull/2068)

## The ground parameters and the Sylvester equation

Use the matched homogeneous representation and the nonzero transverse Fourier modes on the coordinate \(2\pi\)-torus. The one-particle frequency is \(W=(c^2(-\Delta)+\mu^2)^{1/2}\), with \(c>0,\mu>0\). For each positive \(f\) let \(A_f\) and \(B_f\) be the normal and pairing matrices with the same \(1/(4h)\) density normalization as the ground-energy calculation. In a real standing-wave basis the matrices are real symmetric. The positive quadratic doubled form is comparable to \(\operatorname{diag}(W,\bar W)\). It admits the implementable Bogoliubov diagonalization used in the strong resolvent limit.

Let \(\Omega_f\) be the zero-energy normalized Gaussian ground state, in the phase with positive overlap against the homogeneous vacuum. Its symmetric squeeze parameter \(Z_f\) is defined by \(a\Omega_f=Z_f a^\dagger\Omega_f\), where \(a,a^\dagger\) are the homogeneous annihilation and creation columns. It is Hilbert–Schmidt with \(\|Z_f\|<1\). In the cutoff argument pad the exterior with the free energy. The padded ground energies remain zero, and there is a common positive gap because the doubled forms are uniformly coercive and the diagonalizers uniformly bounded. The padded operators converge in strong resolvent sense. Taking a continuous spectral cutoff supported below the common gap gives strong convergence of the ground projections. Applying them to the homogeneous vacuum and fixing the positive overlap gives strong convergence of the ground vectors. Their vacuum and two-particle components then show \(Z_{f,R}\to Z_f\) in Hilbert–Schmidt norm. The exterior diagonalizer is the identity, so \(Z_{f,R}\) is extended by zero there.

At finite radius \(R\), the negative-frequency graph consists of the columns \((Z_{f,R}v,v)\), since these columns have zero diagonal annihilation component. It is invariant under the matrix with blocks \(A_R,B_R,-B_R,-A_R\). This gives the exact Riccati equation
\[
 A_R Z_{f,R}+Z_{f,R}A_R+B_R+Z_{f,R}B_R Z_{f,R}=0 .
\]
Here and in the following identities the subscript \(f\) is suppressed on \(A_R,B_R\). If \(X_R=(A_R\,\cdot+\cdot\,A_R)^{-1}B_R\), then
\[
 A_R(Z_{f,R}+X_R)+(Z_{f,R}+X_R)A_R=-Z_{f,R}B_RZ_{f,R}.
\]
The right side is uniformly Hilbert–Schmidt because \(B_R\) is uniformly bounded and \(Z_{f,R}\) is uniformly Hilbert–Schmidt. For a Hilbert–Schmidt right side \(Y\), left multiplication of its Sylvester solution by \(A_R\) has Hilbert–Schmidt norm at most \(\|Y\|_{\rm HS}\): in an eigenbasis of \(A_R\) this multiplies the entries by \(a_i/(a_i+a_j)\). The uniform gap and \(W_R\le C A_R\) therefore give a uniform Hilbert–Schmidt bound on \(W^{1/2}(Z_{f,R}+X_R)\). Passing to the limits in the matrix entries preserves the weighted bound by Fatou.

Use the explicit approximation \(X^{(0)}_f=h(\Pi f^{-1}\Pi)W^{-1}B_f\), where \(\Pi\) is the transverse projector. The radial residual for \(P_RX^{(0)}_fP_R\) in the Sylvester equation is uniformly Hilbert–Schmidt by the Fourier boundary analysis. Applying the same left-weighted estimate and passing to the limit gives
\[
 W^{1/2}(Z_f+X^{(0)}_f)\ \text{Hilbert--Schmidt}.
\]
In particular \(W^{1/2}Z_f\) is bounded as an operator: the expression just proved is Hilbert–Schmidt, and \(W^{1/2}X^{(0)}_f\) is a bounded Fourier matrix of order \(-3/2\).

## The difference of the two ground parameters

The principal symbol of \(X^{(0)}_f\), at \(k=ru\), is
\[
 \frac{r^{-2}}4 \left[
 -\Pi_u\frac{\nabla^2 f}{f}\Pi_u
 +\frac12\operatorname{tr}\!\left(\Pi_u\frac{\nabla^2 f}{f}\Pi_u\right)\Pi_u
 \right].
\]
This is the weighted Sylvester approximation in the ground-energy calculation, after inserting its actual pair symbol. The trace-free screen projection removes the scalar part of the Hessian. Write \(Tf=(\nabla^2 f)_{\rm tf}\). The lattice sum of the squared weighted leading difference gives
\[
 \lim_{R\to\infty}
 \frac{\bigl\|W^{1/2}P_R(Z_f-Z_g)P_R\bigr\|_{\rm HS}^2}{\log R}
 =\frac{\pi c}{10V}\int_{\mathbb T^3}
         \left|\frac{Tf}{f}-\frac{Tg}{g}\right|^2 dx .
\]
Indeed, left weighting by \(W^{1/2}\) turns \(r^{-2}/4\) into \(\sqrt c\,r^{-3/2}/4\). The squared entries at fixed row, summed over Fourier harmonics, are the normalized spatial squared norm of the matrix symbol by Parseval. The second ball in the radial compression removes a shell of bounded thickness at each fixed harmonic, which contributes \(O(R^{-1})\) for the leading squared terms. Smooth Fourier coefficients bound the combined tails uniformly in the harmonic by rapidly decreasing multiples of \(\log R\). Thus the spherical integral is the same as for the single diagonal trace. It multiplies the squared trace-free spatial tensor by \(8\pi/5\). Remainders of order \(-5/2\) after left weighting are Hilbert–Schmidt. Replacing \(X^{(0)}\) by \(-Z\) also adds only a bounded Hilbert–Schmidt error before taking the squared norm divided by \(\log R\). The same limit holds with the two finite ground parameters, since the weighted Riccati and radial Sylvester residual estimates were uniform before taking the limit.

The right side is zero exactly when \(Tf/f=Tg/g\). With \(u=f/g\) this is the trace-free symmetrized gradient equation for \(g^2\nabla u\). All its nonzero torus Fourier coefficients vanish, so \(g^2\nabla u\) is a constant vector. Its division by \(g^2\) has zero spatial integral, so the constant vanishes and \(f/g\) is constant. [Normalized Hessian equality](https://github.com/the-omega-institute/trureturing-experiments/pull/2070)

## From the ground difference to the form domains

Write the annihilator part of the diagonalization for \(g\) as \(b_g=p_g a+q_g a^\dagger\), and let \(\xi_g\) be its positive diagonal energy. The classical congruence and its inverse give bounded
\(\xi_g^{1/2}p_g W^{-1/2}\) and \(W^{1/2}p_g^*\xi_g^{-1/2}\). The symplectic conditions and \(q_g=-p_g Z_g\) give \(p_g^{-1}=(I-Z_gZ_g^*)p_g^*\). Since \(W^{1/2}Z_g\) is a bounded operator and \(W\) has a gap,
\(W^{1/2}(I-Z_gZ_g^*)W^{-1/2}\) is also bounded. Hence \(W^{1/2}p_g^{-1}\xi_g^{-1/2}\) is bounded. It follows that
\(\xi_g^{1/2}p_g (Z_f-Z_g)\) is Hilbert–Schmidt exactly when \(W^{1/2}(Z_f-Z_g)\) is.

In the state \(\Omega_f\) the \(g\) annihilator acts as the creation column \(p_g(Z_f-Z_g)a^\dagger\Omega_f\). The norm of a creation operator on \(\Omega_f\) is bounded below by the norm of its coefficient and bounded above by that norm times \((1+\langle N\rangle_{\Omega_f})^{1/2}\). The latter is finite for the implementable squeeze. Summing this relation with weights \(\xi_g\) shows that \(\Omega_f\) has finite \(g\) form energy exactly when \(W^{1/2}(Z_f-Z_g)\) is Hilbert–Schmidt. For nonproportional weights the logarithmic limit above excludes it.

Now use the diagonal \(f\) fields as the reference fields. The relative diagonalization of \(g\) has linear and creation blocks \(p_{gf},q_{gf}\), with \(\xi_g^{1/2}p_{gf}\xi_f^{-1/2}\) bounded. This follows by comparing the classical \(g\) form to the classical \(f\) form, then using their two diagonalizations. If a vector has both finite form energies, its \(g\) annihilator column weighted by \(\xi_g^{1/2}\) is square summable. The part linear in the \(f\) annihilator is also square summable by the block bound. The remaining weighted creation part, by the CCR lower bound on any nonzero vector, would force \(\xi_g^{1/2}q_{gf}\) to be Hilbert–Schmidt. That condition would give finite \(g\) energy to the \(f\) vacuum, which was just excluded. The field-row identities extend on the relevant number form domains by closedness of the conjugated annihilators, as in the homogeneous comparison. [Homogeneous form-domain comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/2071)

For proportional positive weights, the zero-infimum generators are positive scalar multiples and have the same form domain. The conclusion concerns the projected transverse quadratic family on one expanding slice. The coupled marked constraints remain to be treated.

## Replay

The NumPy replay diagonalizes the finite transverse matrices for \(f=1+\epsilon\cos x\) and \(g=1-\epsilon\cos x\). It computes \(Z\) from the ground Gaussian position matrix, and compares increments of the weighted covariance difference with the logarithmic prediction. For this pair the right side reduces to \(2\pi c\epsilon^2/[15(1-\epsilon^2)^{3/2}]\).

    python3 -B ch39-transverse-relative-domains.py
