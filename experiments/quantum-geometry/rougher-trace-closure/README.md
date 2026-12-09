# Rougher trace profiles for the projected spacetime constraints

The projected transverse constraints with a fixed interior time window admit a common strongly commuting representation when the trace profile has one absolutely summable Fourier derivative. The independent Gaussian with widths \(\langle k\rangle^{-s}\) then works for every \(s>4\). In the same rougher trace class the original full equal-time constant-test quadratic has a divergent centered vacuum column under a stated complementary covariance bound. [Research issue #2116](https://github.com/the-omega-institute/trureturing-experiments/issues/2116) · [Projected continuum trace construction](https://github.com/the-omega-institute/trureturing-experiments/pull/2105)

## Sum the pair matrix by transfer

Use the same high-frequency transverse sector, fixed smooth real interior window \(\chi\), and corrected initial vacuum as in #2105. For the spacetime test \(\chi(\eta)f(x)\), write the number and reflected pair matrices as \(A_f(k,j)\) and \(B_f(k,j)\). Let \(t=k-j\), \(r=\langle k\rangle\), \(s_k=\langle j\rangle\), and \(T=\langle t\rangle\). The uniform oscillator estimate is
\[
 \|A_f(k,j)\|\le C\sqrt{rs_k}\,|\widehat f(t)|.
\]
Let \(r\) and \(s_k\) remain above one fixed high-mode radius. In the two instantaneous blocks of each mode, the conformal generator has a block-diagonal part \(G_r\) with positive and negative frequencies of size \(r\), and an off-diagonal part \(E_r=O(r^{-1})\). Its leading speed matrix is constant in conformal time. The corrected propagator is \(U_r-K_r U_r+O(r^{-3})\), with \(U_r\) the block-diagonal unitary evolution and \(K_r=O(r^{-2})\) off diagonal. These are the expansions of #2092 and #2096. All coefficients are smooth on the compact temporal support. The bounds for the local symbols, \(K_r\), and the frequency corrections remain valid for the first three derivatives by differentiating the homogeneous gapped matrix expansion. Only the uniform size of the \(O(r^{-3})\) propagation error is used here. Factor \(\widehat f(t)\) out of the following estimates. [Initial Gaussian correction and propagation](https://github.com/the-omega-institute/trureturing-experiments/pull/2092) · [Spacetime matrix](https://github.com/the-omega-institute/trureturing-experiments/pull/2096)

When \(|t|\le |k|/2\), the local pair and the pair from one terminal \(K\) acting on the local number block have size at most \(CT^2/r\), including the indicated derivatives. After conjugation by the two block-diagonal propagators, integrate these terms three times using the inverse mixed-sign Sylvester map at each step. It divides by the positive frequency sum, with inverse norm \(O(r^{-1})\). Differentiation preserves that bound since the leading conformal frequencies are constant. The time window removes all endpoint terms. The contribution is \(O(T^2/r^4)\). One propagated error multiplied by an order-\(r\) local entry gives \(O(r^{-2})\), as do the remaining products of the off-diagonal corrections. Thus the pair bound in this region is \(C(T^2/r^4+r^{-2})\).

For \(|t|>|k|/2\), both radii are \(O(T)\) and at least one is comparable to \(T\). If the two radii are comparable to each other, both are comparable to \(T\). Use the same propagator expansion and the unexpanded local symbol bound \(O(T)\). Three mixed-sign integrations give \(O(T^{-2})\) for the block-diagonal transport of the local pair and for the terms with one \(K\) and a number block. An error \(O(T^{-3})\) times the local symbol and the remaining products are likewise \(O(T^{-2})\).

When one radius is much smaller, use the exact doubled evolution with generators \(F_r=G_r+E_r\) and \(F_{s_k}=G_{s_k}+E_{s_k}\). The exact propagators and the initial frame changes are uniformly bounded. Write \(M=\max(r,s_k)\). The map \(L\mapsto F_r^*L+LF_{s_k}\) is invertible with inverse norm \(O(M^{-1})\). Factor out multiplication by the larger generator, whose inverse is \(O(M^{-1})\) by its nonzero principal frequencies, and sum the Neumann series for the smaller term. Choose the fixed radius ratio separating the cases sufficiently large. Differentiating the map and its inverse gives the same inverse bound through the required derivative orders, because the generators have bounded derivatives. Integration of the derivative of \(V_r^* L V_{s_k}\) against the compact time window then gives three factors \(O(M^{-1})\) for the full local matrix, of size \(O(\sqrt{rs_k})\) with the corresponding derivatives. This is \(O(T^{-2})\). A fixed low-mode deletion in the common transverse sector preserves all bounds.

Finally, at a fixed transfer \(t\), the near-region sum of \(T^4 r^{-8}+r^{-4}\) is \(O(T^{-1})\) on the three-dimensional lattice. The far region has at most \(CT^3\) terms, each with squared size \(O(T^{-4})\). Therefore
\[
 \sum_k\|B_f(k,k-t)\|^2\le C T^{-1}|\widehat f(t)|^2.
\]
The pair map is bounded from \(H^{-1/2}\) to Hilbert–Schmidt matrices. In particular it is bounded by the one-derivative absolute Fourier norm used for the number part. The exponent here is a sufficient estimate.

## One Fourier derivative for the number operator

Use the diagonal cutoffs \(\theta_R(k)=\theta(r/R)\), where \(\theta=1\) for \(r/R\le1\), is zero for \(r/R\ge2\), and is Lipschitz. The cutoff difference satisfies the symmetric estimate
\[
 \sqrt{rs_k}\,|\theta_R(k)-\theta_R(j)|\le C |t|.
\]
Indeed if \(\max(r,s_k)\le3R\), the Lipschitz bound is \(C|t|/R\) and the prefactor is at most \(3R\). Otherwise a nonzero difference requires \(\min(r,s_k)<2R\). Then \(\max(r,s_k)\le3|r-s_k|\le3|t|\), which bounds the prefactor. This gives a uniform operator bound on \([A_f,\theta_R]\) by the Schur test with \(\sum_t T|\widehat f(t)|\). For each fixed finite Fourier vector \(\phi\), \(A_f\phi\) exists in the one-particle space, since a single column is bounded by \(C_j\sqrt{\langle k-j\rangle}|\widehat f(k-j)|\). Therefore the commutator tends strongly to zero on finite vectors and then on the whole Hilbert space. The adjoint graph cutoff argument gives essential self-adjointness on finite Fourier vectors for every real signed \(f\) in the profile space
\[
 \mathcal X_1=\left\{f\ {\rm real}:
        \sum_t T|\widehat f(t)|<\infty\right\}.
\]
The fixed particle-sector pair bounds and particle-number cutoff then give a common algebraic Fock core for the self-adjoint signed quadratics \(H(f)\). Fourier polynomials approximate a profile in this norm, and the estimates give convergence on each vector of that core. This also gives strong resolvent continuity and convergence of the simultaneous profile and transverse cutoffs. [Graph cutoff and signed Fock construction](https://github.com/the-omega-institute/trureturing-experiments/pull/2101)

## Gaussian realization

Take independent real Fourier amplitudes with centered standard deviations \(\sigma_j=\langle k_j\rangle^{-s}\), \(s>4\). Then
\[
 \mathbb E\sum_j\langle k_j\rangle |q_j|
       =\sqrt{2/\pi}\sum_j\langle k_j\rangle^{1-s}<\infty.
\]
Here \(e_j\) are the real orthonormal Fourier modes and \(f_q=\sum_j q_j e_j\). The same weighted Fourier norm is also in \(L^2\) by Minkowski's inequality. Hence \(f_q\) is almost surely in \(\mathcal X_1\), where it is the strong limit of its measurable Fourier truncations. The same argument allows \(\sigma_j=\langle k_j\rangle^{-4}(\log(2+|k_j|))^{-\alpha}\) for \(\alpha>1\). All smooth direction profiles are still in the Cameron–Martin space of each product. The direct-integral generators \(G\psi(q)=H(f_q)\psi(q)\), with Gaussian translations, therefore have the same common conjugation construction and first variation as in #2105. They give strongly commuting momenta for every smooth spatial label in the transverse model. No lower endpoint for this construction is asserted.

## The full marked row in the rougher class

Use the aligned marked radiation slice and the original unit-spatial-test full quadratic. Keep the same positive pressure square and positive density-root momentum square as in the regrouped estimate. Write \(d_j=\langle k_j\rangle\|Q_j\Omega\|\) and \(\delta_R=\sum_{R/2<|k_j|\le R}d_j\). For a centered joint quasifree state with almost surely one absolutely summable Fourier derivative of \(Q\), \(\sum_jd_j<\infty\), by the Gaussian first and second moment argument. This includes the product Gaussians above as trace marginals. In a real Fourier block the longitudinal row has canonical uncertainty \(\|L^\parallel_j\Omega\|\ge c |k_j|/\|Q_j\Omega\|\). Hence the summed squared norm \(W_R^2\) of the positive weighted columns is at least \(cR^4\sum_{\rm ann}d_j^{-2}\). For \(N_{\rm ann}\) of order \(R^3\), Jensen gives \(W_R\ge cR^{13/2}/\delta_R\). The imaginary Gram square is \(O(R^5)\), so the leading tensor norm is at least \(cW_R^2/R^{3/2}\ge c'R^{23/2}/\delta_R^2\). Its squared norm is at least \(c''R^{23}/\delta_R^4\). [Quasifree trace width argument](https://github.com/the-omega-institute/trureturing-experiments/pull/2112) · [Positive pressure regrouping](https://github.com/the-omega-institute/trureturing-experiments/pull/2117)

Let \(S_\nu(R)=\sum_{|k|\le R,a}\langle k\rangle^\nu\|Z_{k,a}\Omega\|^2\) for \(\nu=0,2\), where \(Z\) denotes the adapted complementary fields. The same coefficient estimates bound the mixed tensor by \(C W_R(1+\sqrt{S_0(R)})\), using \(\sum_j\langle k_j\rangle^2\|Q_j\Omega\|^2=\sum_jd_j^2<\infty\). Its relative norm tends to zero if \(\delta_R^2 S_0(R)=o(R^{10})\). The remaining tensor is bounded by \(C(S_2(R)+R^2\sum_jd_j^2+1)\). Here the \(QQ\) bound uses at most four derivatives, and the \(ZQ\) bound follows by Cauchy–Schwarz using \(\langle k\rangle Z\) and \(\langle k\rangle^2 Q\). This tensor is negligible if \(\delta_R^2 S_2(R)=o(R^{23/2})\). Both conditions follow if the per-block complementary variance is \(O(\langle k\rangle^{13/2})\). Consequently the squared centered vacuum norm of the full unmodified unit test, divided by \(R^{23}\), tends to infinity in this joint class. The conclusion is an equal-time vacuum obstruction in the stated quasifree class. The common nonlinear representation and the sharp regularity threshold for the projected time-window construction remain open.

## Replay

    python3 -B ch39-rougher-trace-closure.py

The replay checks the symmetric cutoff factor on a finite three-dimensional lattice and verifies the transfer powers in the time-averaging bounds and the rougher trace estimate. The infinite-lattice estimates and self-adjointness follow from the argument above.
