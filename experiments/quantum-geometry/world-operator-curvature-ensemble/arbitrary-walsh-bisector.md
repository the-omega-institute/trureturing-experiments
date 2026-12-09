# Near-parallel detectors about any Walsh direction

Use the eight-path half-pinching model with a single marker record. Let \(A,B\) be the independent unit Walsh signs, \(C\) the covariance of their posterior means, \(u=(a,b)\) a unit vector in those coordinates, and \(w=(-b,a)\). The normalized detector pair \(\sqrt{1-\epsilon/2}\,u\pm\sqrt{\epsilon/2}\,w\) has dot product \(1-\epsilon\) for \(0\le\epsilon\le1\). Its maximum summed explained variance is
\[
H_u(\epsilon)=\sup_C\bigl[(2-\epsilon)u^TCu+\epsilon w^TCw\bigr].
\]
The largest transverse variance among records satisfying \(u^TCu=3/5\) is
\[
V_u=\frac14+\frac{567D}{256+1620D},\qquad D=4a^2b^2.
\]
For every fixed \(u\), the near-parallel deficit is
\[
\frac65-H_u(\epsilon)=\frac{112}{5(64+405D)}\,\epsilon+O_u(\epsilon^2).
\]
The linear coefficient is \(7/20\) at a single Walsh axis and \(16/335\) at either diagonal. [Exact all-angle result about the Walsh diagonals](tilted-walsh-support.md)

## Optimizing the transverse direction at primary equality

Compress each marker effect to the two invariant four-mode blocks and refine to rank one. Both operations weakly increase the two scores by convexity and preserve completeness. The primary score cannot exceed \(3/5\). Its squared-remainder identity forces the range of every nonzero effect in an optimizing record into one eigenspace of the primary symmetric logarithmic derivative \(L_u\). Refinement within any degenerate eigenspace keeps primary equality and can maximize the transverse score there. [Single-contrast identity and eight-slot marker states](pinching-stress-variance.md) · [Bayesian measurement incompatibility](https://arxiv.org/abs/2511.16645)

The block without the constant mode contributes \(1/4\) to the transverse variance, attained by resolving the common eigenvectors of both Walsh shifts. In the other block, order the coordinates as \((1,AB)\) and \((A,B)\). In this order the primary logarithmic derivative has off-diagonal block \(T\), and \(1/16\) times \(U\) is the corresponding block of the transverse numerator:
\[
T=\begin{pmatrix}\gamma a&\gamma b\\b&a\end{pmatrix},
\quad
U=\begin{pmatrix}-3b&3a\\a&-b\end{pmatrix},
\quad
\gamma=3/5 .
\]
For \(0<D<1\), the singular values \(\sqrt{\mu_\pm}\) of \(T\) are positive and distinct. Let \(r_\pm\) be corresponding left singular unit vectors. The eigenvectors of \(L_u\) are \((r_i,\pm T^Tr_i/\sqrt{\mu_i})/\sqrt2\). Each sign pair gives transverse variance
\[
\frac{(r_i^TUT^Tr_i)^2}{4\mu_i(2+8r_{i,0}^2)} .
\]
Here \(UT^T=(a^2-b^2)\begin{pmatrix}0&3\\\gamma&0\end{pmatrix}\). Write \(h=1-\gamma^2\) and \(\Delta=\sqrt{h^2+4\gamma^2D}\). Then \(\mu_+-\mu_-=\Delta\), \(\mu_+\mu_-=\gamma^2(1-D)\), and \(r_{\pm,0}^2=(1\mp h/\Delta)/2\). Summing the two sign pairs gives
\[
\frac{(3+\gamma)^2D\bigl(6(1+\gamma^2)-4h\bigr)}
     {4(36\Delta^2-16h^2)}
=\frac{567D}{256+1620D}.
\]

At \(D=0\), the constant-containing block still has four simple eigenvalues. Its transverse score vanishes since the two even singular vectors are coordinate vectors. Resolving the complementary Walsh block is necessary to recover its \(1/4\) contribution when its eigenvalues coincide with the primary ones. At \(D=1\), the nonzero primary eigenvectors give zero transverse score in the constant-containing block. The zero eigenspace has one even and one odd coordinate. Up to signs the even vector is \((1,-\gamma)/\sqrt{1+\gamma^2}\), and the transverse numerator couples it to the odd vector with magnitude \((3+\gamma)/(16\sqrt{1+\gamma^2})\). The restricted logarithmic derivative has zero diagonal, and its two balanced eigenvectors contribute
\[
\frac{(3+\gamma)^2}{4(2(1+\gamma^2)+8)}=\frac{81}{268}.
\]
Including the complementary block gives \(37/67\), the endpoint of the continuous expression \(V_u\). Reporting only the primary eigenvalue merges outcomes and can lose transverse information at both ends.

## Finite-angle error from spectral separation

Let \(g>0\) be the smallest gap between distinct eigenvalues of \(L_u\) within either of the two blocks. At a degeneracy use its entire eigenspace as one spectral subspace. Write outcome effects of a refined record as \(|e_i\rangle\langle e_i|\) and its primary posterior means as \(\alpha_i\). Put \(d=3/5-u^TCu\). Project \(e_i\) to \(p_i\) in the spectral subspace whose eigenvalue is closest to \(\alpha_i\), and let \(q_i=e_i-p_i\). The squared-remainder identity yields
\[
d\ge\lambda_{\min}(\rho)\sum_i\|(L_u-\alpha_i I)e_i\|^2
\ge \frac{\lambda_{\min}(\rho)g^2}{4}\sum_i\|q_i\|^2 .
\]
Any eigenvalue other than the chosen nearest is at least \(g/2\) from \(\alpha_i\). Inside each spectral subspace the effects \(|p_i\rangle\langle p_i|\) sum to at most its projector. Complete them with the positive remaining effect in that subspace. The completed measurement attains the primary optimum, so the projected outcomes alone give transverse score at most \(V_u\).

For the transverse numerator \(X=\rho^{1/2}A_w\rho^{1/2}\), the explained variance per rank-one effect is the maximum of
\[
\langle e,(2mX-m^2\rho)e\rangle
\]
over \(|m|\le\|A_w\|\le\sqrt2\). Throughout that range \(\|2mX-m^2\rho\|\le 6\|\rho\|=27/8\). The change in each maximum under \(e_i\mapsto p_i\) is bounded by \((27/4)\|e_i\|\|q_i\|\). Cauchy–Schwarz and \(\sum_i\|e_i\|^2=8,\ \lambda_{\min}(\rho)=1/16\) now give
\[
w^TCw\le V_u+K\sqrt d,\qquad K=\frac{108\sqrt2}{g}.
\]
The same upper bound on the weighted objective applies to an unrefined record by first passing to a refinement. Completing the square in \(\sqrt d\), and using the optimizing face as a witness for the lower bound, yields for all \(0\le\epsilon\le1\)
\[
0\le H_u(\epsilon)-\big[(2-\epsilon)(3/5)+\epsilon V_u\big]
\le\frac{\epsilon^2 K^2}{4(2-\epsilon)} .
\]
The constant is pointwise in bisector orientation and can become large near a spectral coincidence. The leading coefficient remains continuous there. At any chosen fixed orientation, the displayed upper bound gives a sufficient rejection threshold for two normalized, calibrated curvature variances conditioned on the same received record, under the stated conserved-source and linear retarded-response assumptions. [Calibration model](shared-detector-mixing.md)

Run `python3 ch39-arbitrary-walsh-bisector.py` from this directory. The independent replay constructs Born numerators from the original marker vectors and checks 112 directions using floating-point spectral calculations and residual checks. At the axes and diagonals it resolves the auxiliary transverse equation on each degenerate eigenspace.
