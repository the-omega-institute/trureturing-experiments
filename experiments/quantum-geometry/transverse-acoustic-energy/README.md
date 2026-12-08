# Reference energy of the marked transverse propagator

For the actual linear transverse æther–mediator block of the marked radiation model, positive-time transport between the frozen instantaneous polarizations is unitarily implementable. The transported vacuum has a logarithmically divergent reference energy whenever either the expansion coupling or the acceleration coupling is present. Using the signed correction from the transverse spacetime calculation at both endpoints gives transport that preserves the reference energy form domain. [Research issue #2162](https://github.com/the-omega-institute/trureturing-experiments/issues/2162) · [Transverse quadratic action](https://github.com/the-omega-institute/trureturing-experiments/pull/2086) · [Earlier signed correction](https://github.com/the-omega-institute/trureturing-experiments/pull/2096)

## The two endpoint terms

Use the \(2\pi\)-periodic three-torus and conformal time \(\eta\) with the expanding radiation normalization \(\ell=\eta\) and the transverse model parameter \(c_{13}=0\). Fix distinct positive times \(0<\eta_0<\eta_1\), write \(\Delta=\eta_1-\eta_0\), and use \(r=|k|\) for each nonzero Fourier wave number. In either transverse polarization the conformal Hamiltonian in the original covector coordinates is
\[
 H_r=\tfrac12\left[|P-Cq|^2+q^{\mathsf T}
             (r^2\mathsf C^2+V)q\right],
 \quad
 C=\begin{pmatrix}-d/\eta&b\eta\\0&0\end{pmatrix},\quad
 V=\operatorname{diag}(d/\eta^2,M^2\eta^2),\quad
 \mathsf C=\operatorname{diag}(c_A,c_Y),
\]
with \(c_A,c_Y>0\). Here \(d=3c_2/c_{14}\) is the expansion coefficient and \(b\) is the acceleration coupling in the constant species normalization. No other perturbations enter this transverse quadratic block. The high modes have positive frozen energies. Finitely many low modes can use separately fixed compatible normalizations.

Let \(S_\eta(r)\) map the instantaneous normal coordinates to fixed reference coordinates with frequencies \(r c_i+O(r^{-1})\). The prior graph calculation gives its antilinear term \(\zeta(\eta)/r+O(r^{-2})\), with
\[
 \zeta_{ij}=
 \frac{i(c_i C_{ij}+c_j C_{ji})}{2(c_i+c_j)\sqrt{c_i c_j}}.
\]
All needed time derivatives are uniform on the compact positive interval. The pairing from the moving instantaneous frame begins at \(-\zeta'/r\). The off-diagonal solution \(K_r\) of the prior Sylvester equation \([G_r,K_r]=E_r\) has upper-right block \(W/r^2+O(r^{-3})\), where
\[
 W_{ij}=\frac{-i\zeta'_{ij}}{c_i+c_j},\qquad
 W_{AA}=\frac{d}{4c_A^2\eta^2},\quad
 W_{AY}=W_{YA}=\frac{b\sqrt{c_A/c_Y}}{2(c_A+c_Y)^2},\quad W_{YY}=0.
\]
The two integrations in the transverse spacetime calculation give the instantaneous transport coefficient
\[
 \beta_r=\frac{U_+ W_0-W_1 U_-}{r^2}+O(r^{-3}),
 \qquad U_-=\overline{U_+},
\]
where \(W_j=W(\eta_j)\) and \(U_\pm\) are the number-block propagators between the same two slices.

For the high-frequency unitary, set \(F=\mathsf C^{1/2} C\mathsf C^{-1/2}\). In the normalized reference coordinates, the principal-frequency part of the number generator is \(-ir\mathsf C\) and its order-one term is \(D_0=(F^{\mathsf T}-F)/2\). Indeed the terms \(-F x\) in \(x'\) and \(F^{\mathsf T}y\) in \(y'\) give this term when \(z=(x+iy)/\sqrt2\). The contribution of \(V\), and of the two first-order graph corrections in the number block, is \(O(r^{-1})\). The order-one part of the instantaneous connection affects only terms of lower order. In the interaction picture of the principal unitary, the part of \(D_0\) between different speeds oscillates at the nonzero difference of the speeds times \(r\). One integration by parts in the integral equation bounds its contribution by \(O(r^{-1})\). The part within each repeated speed block evolves unitarily. Thus
\[
 U_+=e^{-ir\mathsf C\Delta}Q+O(r^{-1}),
\]
where the real orthogonal \(Q\) is the propagator of the same-speed blocks of \(D_0\) and commutes with \(\mathsf C\). In the two-species model \(Q=I\) for distinct speeds. For \(c_A=c_Y\), it is the rotation \(\exp[b(\eta_1^2-\eta_0^2)J/4]\) with \(J_{21}=-J_{12}=1\). Keeping this rotation accounts for the leading intra-cluster transport.

## The sharp energy coefficient

Use \(\hbar=1\) and the normal-ordered free reference energy \(H_0=d\Gamma(r\mathsf C)\) in the endpoint coordinates. A real sine and cosine for each pair \(\{k,-k\}\) give full nonzero lattice counting. The transverse polarizations give a separate factor two. Consequently the spherical cutoff vacuum energy is
\[
 E_R=2\sum_{0<|k|\le R}r
             \operatorname{tr}(\mathsf C\beta_r\beta_r^*).
\]
Weights \(r c_i+O(r^{-1})\) give the same logarithmic coefficient. The \(O(r^{-3})\) error in \(\beta_r\) contributes an absolutely summable \(O(r^{-4})\) weighted remainder.

Because \(Q\) commutes with \(\mathsf C\), the two squared endpoint terms have total weight
\(\operatorname{tr}(\mathsf C[W_0W_0^*+W_1W_1^*])\). Each interference term after expanding the matrices has phase \(\exp[-ir(c_i+c_j)\Delta]\). These frequencies are positive for distinct endpoints even when principal speeds coincide. The sharp oscillatory estimate in the scalar energy calculation sums every term with weight \(r^{-3}\), with \(O(R^{-1})\) tails. It also covers exact reciprocal-lattice resonance. The nonoscillating sum has leading coefficient \(4\pi\log R\) per lattice species. [Sharp lattice estimate](https://github.com/the-omega-institute/trureturing-experiments/pull/2155)

We obtain
\[
 E_R=L\log R+C_{\eta_0,\eta_1}+O(R^{-1}),\qquad
 L=\frac{\pi d^2}{2c_A^3}\bigl(\eta_0^{-4}+\eta_1^{-4}\bigr)
       +\frac{4\pi b^2(c_A/c_Y)}{(c_A+c_Y)^3}.
\]
The coefficient is positive exactly when \(d\ne0\) or \(b\ne0\). At all positive endpoints \(\beta_r=O(r^{-2})\) gives square summability without the energy weight, hence a Fock implementer.

## Comparing the form domains

The energy graph norm can use \(r I\) in place of \(r\mathsf C\), since \(c_A,c_Y>0\) are fixed. With a Fock implementer \(U\) of the instantaneous transport and \(L>0\), the domains \(D(H_0^{1/2})\) and \(U D(H_0^{1/2})\) intersect only in zero. Membership in both domains makes the original and transformed annihilation sequences square summable with weight \(r\). Subtract their bounded number-block part. On each finite oscillator block the canonical commutators give
\[
 \sum_i\Big\|\sum_j\beta_{ij}a_j^\dagger\psi\Big\|^2
 =\sum_i\Big\|\sum_j\bar\beta_{ij}a_j\psi\Big\|^2
       +\|\beta\|_{\mathrm{HS}}^2\|\psi\|^2 .
\]
Thus the weighted sequence has squared norm bounded below by
\(\|\psi\|^2\sum r\|\beta_r\|_{\mathrm{HS}}^2\), which is infinite for each nonzero \(\psi\). The single-block identity extends from finite occupation vectors by the occupation form norm. When \(d=b=0\), the pairing is \(O(r^{-3})\), so both weighted transformations are bounded in the energy graph norm and the domains agree.

For general \(d,b\), the corrected coordinate chart to the original reference variables is \(S_\eta e^{-K_r(\eta)}\). The sign follows from \([G_r,K_r]=E_r\), since the updated coordinate generator has \([K_r,G_r]\) canceling its leading pairing. Equivalently, the endpoint comparison \(e^{K_r(\eta_1)}V_r e^{-K_r(\eta_0)}\) cancels the two explicit \(r^{-2}\) terms. The corrected creation coefficient is \(O(r^{-3})\), the energy-weighted Hilbert–Schmidt sum converges, and the transformed annihilation graph norms for the map and its inverse bound each other. This gives equality of the reference energy form domains for transport between the corrected endpoint coordinates. At a single slice, comparison of its corrected and frozen instantaneous coordinates still has order \(r^{-2}\) when \(W\ne0\), so those two fixed-slice energy form domains intersect only in zero. The correction and its higher orders were already constructed for the transverse spacetime vacuum. Here they resolve the energy-domain comparison of this actual quadratic block. [All-order transverse frame](https://github.com/the-omega-institute/trureturing-experiments/pull/2123)

## Replay

    python3 -B ch39-transverse-acoustic-energy.py

The replay uses Python 3 with NumPy and SciPy. The recorded run used NumPy 2.5.5 and SciPy 1.18.1. The finite tests use the exact instantaneous normal graphs and the original covector ODE for distinct and repeated speeds. They compare the resulting creation block to the endpoint formula and check the signed correction. The sharp lattice coefficient and form-domain conclusions follow from the analytic estimates above. The interacting constrained system remains open.
