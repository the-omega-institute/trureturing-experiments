# Time averaging and the initial transverse vacuum

A smooth interior time window can leave a divergent vacuum column for the homogeneous marked transverse density when the state starts in an instantaneous ground at one endpoint. The leading term comes from the derivative of the initial ground covariance. An explicit initial Gaussian correction removes that term. The corrected state belongs to the same Fock representation. [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2085) · [Instantaneous frame and dynamical transport](https://github.com/the-omega-institute/trureturing-experiments/pull/2086)

## Quadratic evolution and the time window

Use the conformal-time transverse block on a compact expanding marked radiation interval \([\eta_0,\eta_1]\). Use the fixed canonical covectors of the regular chart and omit a fixed finite set of low modes if necessary. Write \(c_i=\widetilde c_i>0\) for the conformal species speeds. The affine momentum matrix of the action is
\[
 C=\begin{pmatrix}-d\ell h&\beta\ell\\0&0\end{pmatrix},
 \qquad d=3c_2/c_{14}.
\]
For the original homogeneous spatial test, the normalized quadratic marked row is \(\lambda(\eta) H_r(\eta)\) in the two transverse vectors, with \(\lambda=1/(2h\ell)>0\) relative to the conformal action Hamiltonian. Take a real \(\chi\in C_c^\infty((\eta_0,\eta_1))\). We evaluate the time-smeared quadratic form in the Heisenberg picture on the initial canonical data and order it relative to the chosen initial vacuum. Write \(I=\int\chi(\eta)\lambda(\eta)\,d\eta\). [Fixed-slice density normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/2036)

At momentum \(r=|k|\), work with the instantaneous homogeneous normal frame \(S_\eta(r)\) of the doubled evolution. Its upper-right block is \(\zeta(\eta)/r+O(r^{-2})\), where
\[
 \zeta_{im}(\eta)=
   \frac{i(c_i C_{im}+c_m C_{mi})}{2(c_i+c_m)\sqrt{c_i c_m}} .
\]
Writing \(a,a^\dagger\) as a doubled column, the Hamiltonian form in this frame is \(\mathcal D_r=\operatorname{diag}(D_r,\bar D_r)\) with \(D_r=r\,\operatorname{diag}(c_i)+O(1)\). The frame propagator \(V(\eta,\eta_0)\) has generator \(G+E\). Here \(G=\operatorname{diag}(-i D_+,i D_-)\), with the block-diagonal piece of \(-S^{-1}S'\) included, and \(E\) is its off-diagonal part. In particular \(E_{+-}=-\zeta'/r+O(r^{-2})\), \(D_\pm\ge c_*rI\) for large \(r\), and their first time derivatives are \(O(1)\).

## The part that survives time averaging

Choose the off-diagonal matrix \(K\) solving \([G,K]=E\) at each time. The inverse Sylvester multiplier is bounded by \(C/r\). The symplectic Lie algebra identities give \(K^*=K\) with symmetric upper-right block in the conjugate basis. Its leading entry is
\[
 K_{+-,im}=-\frac{i\,\zeta'_{im}}{(c_i+c_m)r^2}+O(r^{-3}).
\]
The smooth compact interval and the separated spectral signs give uniform derivatives of the expansions. In particular \(K',K''=O(r^{-2})\).

Let \(V_0\) be the block-diagonal unitary propagator of \(G\). Integrating the derivative of \(V_0(\eta,s)K(s)V(s,\eta_0)\) gives the two \(K\) boundary terms and the integral of \(V_0(K'+KE)V\). The latter is \(O(r^{-3})\). The part with \(KE\) is already of that order. For \(K'\), solve \([G,L]=K'\) on the off-diagonal blocks and integrate once more. The same gap gives \(L,L'=O(r^{-3})\). Using the uniform propagator bounds,
\[
 V=V_0+V_0K(\eta_0)-K(\eta)V_0+O(r^{-3}).
\]
No expansion of individual eigenvectors is required, so equal species speeds are allowed.

The time-smeared Nambu form in the initial frame is \(\int\chi\lambda V^*\mathcal D_r V\). The number part is block diagonal up to the terms displayed above. To compute the leading pair, put \(\mathcal D_r^0=V_0^*\mathcal D_r V_0\). Then the two order-\(r^{-1}\) pair contributions before time integration are the upper-right blocks of
\[
 \mathcal D_r^0 K(\eta_0)+K(\eta_0)^*\mathcal D_r^0,\qquad
 -V_0^*\bigl(\mathcal D_r K(\eta)+K(\eta)^*\mathcal D_r\bigr)V_0.
\]
For the first contribution \(\mathcal D_r^0=r\,\operatorname{diag}(c_i,c_i)+O(1)\) uniformly in time. Indeed, if the instantaneous energy part alone supplied \(G\), its commutator with \(\mathcal D_r\) would vanish pointwise. The diagonal connection is \(O(r^{-2})\), so its commutator is \(O(r^{-1})\). The remaining derivative of \(V_0^*\mathcal D_r V_0\) is bounded because \(\mathcal D_r'=O(1)\). Integrating this derivative proves the estimate with fixed initial principal matrix.

For the second contribution, let \(H_{\rm off}=-\chi\lambda(\mathcal D_rK+K^*\mathcal D_r)\), of order \(r^{-1}\) with the same derivative bound. Solve \([G,L]=-H_{\rm off}\) on the off-diagonal blocks. Then \(L,L'=O(r^{-2})\). Integrating the derivative of \(V_0^* L V_0\) controls the contribution by \(O(r^{-2})\), since the boundary term vanishes outside the window. Consequently the time-smeared pair matrix in the initial instantaneous frame has upper-right block
\[
  B_{\chi}(k)=-\frac{i I}{r}\,\zeta'(\eta_0)+O(r^{-2})
\]
for each transverse polarization.

With the ordered pair convention \(B/2\), the squared vacuum column is \(\hbar^2\|B\|_{\rm HS}^2/2\). Restoring both polarizations and using the radial lattice sum gives
\[
 \lim_{R\to\infty}\frac{\|\widehat F_{\chi,R}\Omega_0\|^2}{R}
      =4\pi\hbar^2 I^2\|\zeta'(\eta_0)\|_{\rm HS}^2.
\]
Here the quadratic expression is vacuum-normal-ordered. For \(I\zeta'(\eta_0)\ne0\), the columns fail to converge even though the time window is supported inside the interval. For \(I\zeta'(\eta_0)=0\), the remaining \(O(r^{-2})\) pair is Hilbert–Schmidt and the normal-ordered vacuum columns converge. On an expanding radiation solution, \(\beta\ell\) or \(d\ell h\) has a nonzero derivative whenever \(\beta\ne0\) or \(d\ne0\). Every nonzero nonnegative window then has the first behavior.

## An implementable initial correction

Use the new initial frame \(S_{\eta_0}(r)\exp[-K(\eta_0,r)]\). The correction is symplectic and its upper-right block is \(O(r^{-2})\), so it is implementable in the initial instantaneous Fock space. In the corrected variables the integrated Nambu form is the congruence by \(\exp[-K(\eta_0,r)]\) of the preceding integral. The integral of \(\mathcal D_r^0\) has leading term \(I r\,\operatorname{diag}(c_i,c_i)\). Its two first-order changes in the congruence cancel the initial \(K(\eta_0)\) contribution exactly at order \(r^{-1}\). All other terms have order at most \(r^{-2}\). One can use the leading coefficient of \(K(\eta_0,r)\) alone, because an \(O(r^{-3})\) change of frame changes the pair by \(O(r^{-2})\). Thus the time-smeared normal-ordered vacuum column converges for this corrected Gaussian.

The result compares initial Gaussian states for the spatially homogeneous test in the two-vector quadratic model. It leaves a joint realization of the full nonlinear marked family open.

## Replay

The NumPy control integrates the two-species conformal flow and a smooth interior time window. It compares the two initial states with the derived boundary coefficient and verifies the integration step by refinement.

    python3 -B ch39-transverse-time-smeared-vacuum.py
