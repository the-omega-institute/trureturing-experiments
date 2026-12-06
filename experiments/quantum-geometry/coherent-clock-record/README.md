# Coherent generation of a Walsh whitening record

A controlled unitary can prepare the conditional side states used for Walsh whitening. The same side states may leave different amounts of spin interference, depending on the relative phases in the controller. This calculation optimizes that interference for a fixed pair and over all pairs with a specified side-qubit spectrum. [Research issue #1090](https://github.com/the-omega-institute/trureturing-experiments/issues/1090) · [Rational whitening fixture #1083](https://github.com/the-omega-institute/trureturing-experiments/pull/1083)

## Controlled detector and visibility

In the product Walsh basis the specimen has spin index \(s=0,1\) and a spectator of dimension four. The side qubit starts in a fixed density \(\sigma\) with eigenvalues \(p>q>0\), \(p+q=1\), independently of the specimen. Define the controller
\[
C=\sum_{s=0}^1 |s\rangle\langle s|\otimes I_4\otimes U_s.
\]
For a specimen density with spin blocks \(\rho_{st}\), the outgoing joint blocks are \(\rho_{st}\otimes U_s\sigma U_t^\dagger\). Hence a product Walsh label retains its specimen vector and gets side record \(\sigma_s=U_s\sigma U_s^\dagger\). The subsequent computational pinching at strength \(\eta\) acts on that specimen label alone and therefore gives the product input to the whitening experiment. On a coherent spin superposition, tracing the side register multiplies the \(01\) block by \(\gamma=\operatorname{tr}(\sigma U_1^\dagger U_0)\). For a phase-referenced balanced spin probe, \(v=|\gamma|\) is the visibility before specimen pinching. [Englert, controlled-detector fringe visibility](https://doi.org/10.1103/PhysRevLett.77.2154)

Fix two side states with that spectrum and choose ordered eigenvectors \(e_s,f_s\). In an ordered eigenbasis of \(\sigma\), the possible \(U_s\) send its eigenvectors to \(e_s,f_s\) with arbitrary phases. The \(2\times2\) unitary change of eigenbasis satisfies \(|\langle e_1,e_0\rangle|=|\langle f_1,f_0\rangle|=\cos\theta\) with \(0\le\theta\le\pi/2\). The two contributions to \(\gamma\) thus have magnitudes \(p\cos\theta,q\cos\theta\). Independent phase differences attain every
\[
(p-q)\cos\theta\ \le v\le\ \cos\theta.
\]

## Whitening threshold and maximum visibility

In a pinched Walsh label the true and opposite spin masses are \(1-\eta/2\) and \(\eta/2\). Set \(L=(2-\eta)/\eta>1\). For full-rank side states, the projective criterion is that the largest to smallest generalized eigenvalue ratio of \((\sigma_1,\sigma_0)\) is at least \(L^2\). To see the role of the ratio, the label-retaining reduction requires side effects \(F_0,F_1\) with \(\operatorname{tr}(\sigma_0F_1)=L\operatorname{tr}(\sigma_0F_0)\) and \(\operatorname{tr}(\sigma_1F_0)=L\operatorname{tr}(\sigma_1F_1)\). A positive effect's ratio \(\operatorname{tr}(\sigma_1F)/\operatorname{tr}(\sigma_0F)\) lies in the generalized eigenvalue interval. The two required effect ratios differ by a factor \(L^2\). Conversely, choose two ratios in that interval with factor \(L^2\), use positive effects attaining them, and scale their two matching traces to satisfy the balances. The effects can then be reduced by a common positive scale to make their sum at most \(I\), which also allows a fixed side-first measurement with positive success. The reduction to label retention follows from the spectator miss-count saturation in the earlier experiment. [Projective whitening criterion #1087](https://github.com/the-omega-institute/trureturing-experiments/issues/1087) · [Label-retaining reduction #1083](https://github.com/the-omega-institute/trureturing-experiments/pull/1083)

The equal determinants of the side states make the generalized eigenvalues \(\ell,\ell^{-1}\) with \(\ell\ge1\). Measuring the trace in the eigenbasis of \(\sigma_0\) gives
\[
c=\operatorname{tr}(\sigma_0^{-1}\sigma_1)-2
=\frac{(p-q)^2}{pq}\sin^2\theta.
\]
Consequently exact whitening with positive success on every label is feasible exactly when \(c\ge L+L^{-1}-2\). Some pair of that spectrum is feasible if and only if \(p/q\ge L\), or \(p\ge1-\eta/2\). In the feasible regime the greatest visibility has square
\[
v_{\max}^2=1-\frac{pq}{(p-q)^2}\bigl(L+L^{-1}-2\bigr).
\]
Choose the eigenvector overlap at equality in the whitening condition and align the two controller phases. At the spectral endpoint the optimum is zero and the large-eigenvalue directions of the two states are orthogonal.

## Exact test

Run `python3 ch39-coherent-clock-record.py` from this directory with the sibling Walsh experiment directories present.

For \(\sigma_0=\frac15\begin{psmallmatrix}4&1\\1&1\end{psmallmatrix}\) and \(\sigma_1=\frac15\begin{psmallmatrix}4&-1\\-1&1\end{psmallmatrix}\), take \(\sigma=\sigma_0\) and \(U_0=I\). Both \(U_1=Z\) and \(U_1=\begin{psmallmatrix}3&2\\-2&3\end{psmallmatrix}/\sqrt{13}\) give the same conditional states, with \(c=4/3\) at the half-pinching threshold. They give \(v^2=9/25\) and \(9/13\), the two ends of the fixed-pair phase interval. The replay checks the full spin–side block matrices with their exact normalization factors, the conditional states, and the whitening outputs on all eight labels with joint and side-first access.

The controlled-unitary visibility refers to a Walsh-spin phase measurement before the final pinching. At half pinching the \(Z\) controller sends the balanced phase-aligned pure Walsh-spin input to the reduced spin density with off-diagonal entries \(3/10\) in the Walsh basis. In the computational basis this density is diagonal with entries \(4/5,1/5\). With a computational-basis spectator, the full specimen's computational pinching preserves it. A pinching performed in the Walsh basis would halve that off-diagonal entry. The choice of basis therefore matters when predicting interference after the additional specimen pinching.
