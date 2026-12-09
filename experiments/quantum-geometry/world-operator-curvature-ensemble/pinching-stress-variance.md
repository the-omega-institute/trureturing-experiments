# Stress variance explained by a common marker record

Use a uniform prior for the path label \(j\) on \(d\ge2\) slots. Couple each path to a unit marker \(\lvert m_j\rangle\) with real Gram matrix \(G=(1-s)I+s\mathbf1\mathbf1^T\), where \(0\le s\le1\). Ignoring the marker record retains a factor \(s\) on every off-diagonal path entry, so the pinching strength of §39.13 is \(\eta=1-s\). All complete marker measurements give the same unconditioned path state for a fixed path preparation.

## Single contrast

For a centered diagonal source contrast \(A=\operatorname{diag}(a_j)\) with real entries, let \(V=d^{-1}\sum_j a_j^2\). Let \(p_h\) be the probability of record \(h\) and \(\alpha_h\) the mean of \(a_j\) conditional on it. The joint probabilities are \(d^{-1}\langle m_j,E_h m_j\rangle\) for a marker POVM \((E_h)\). The explained variance is \(J_A=\sum_{h:p_h>0}p_h\alpha_h^2\). The average conditional variance is \(V-J_A\).

Represent the markers by the columns of \(G^{1/2}\), put \(\rho=G/d\) and \(\Delta=G^{1/2}AG^{1/2}/d\), and solve \(\Delta=(\rho L+L\rho)/2\) for Hermitian \(L\). Expanding the squared remainder gives
\[
\operatorname{tr}(\rho L^2)-J_A
=\sum_{h:p_h>0}\operatorname{tr}\bigl(E_h(L-\alpha_h I)\rho(L-\alpha_h I)\bigr)\ge0.
\]
At \(s<1\) the marker density matrix has full rank. A zero-probability outcome then has zero effect. The spectral measurement of \(L\) attains equality. [Macieszczak, Fraas and Demkowicz-Dobrzański, Appendix A](https://doi.org/10.1088/1367-2630/16/11/113002)

Write \(P=\mathbf1\mathbf1^T/d,\ Q=I-P,\ \lambda_0=1+(d-1)s,\ \lambda_1=1-s\). Centering gives \(PAP=0\). Then \(L=QAQ+\gamma(PAQ+QAP)\) for \(\gamma=2\sqrt{\lambda_0\lambda_1}/(\lambda_0+\lambda_1)\). Since \(\operatorname{tr}(PAQAP)=V\) and \(\operatorname{tr}((QAQ)^2)=(d-2)V\),
\[
J_A^{\max}=\frac{V}{d}\left((d-2)\lambda_1+\frac{4\lambda_0\lambda_1}{\lambda_0+\lambda_1}\right).
\]
A one-outcome record gives zero. Randomizing between these measurements and keeping the setting in the record realizes the whole interval. At \(s=1\) the markers are identical and the interval collapses to zero. At \(d=8,\ s=1/2\) the coefficient of \(V\) is \(3/5\), with the same flat-input purity-loss budget \(21/32\) for every marker measurement.

## Two contrasts, one record

Use two independent Walsh signs \(A,B\) on the eight paths at \(s=1/2\). Each has prior variance one. In the Walsh marker basis \(\rho=\operatorname{diag}(9,1,\ldots,1)/16\), and the two contrast operators act by XOR shifts. These shifts split the eight modes into two four-dimensional blocks. The block containing the constant mode has weight \(3/4\). The other has weight \(1/4\).

Refine the POVM by compressing each effect to the two blocks and decomposing each compression into rank-one effects. This preserves completeness. The two numerator operators and the probability operator are block diagonal, so summing the refined numerators and probabilities recovers the original ones. Convexity of the square then makes both explained variances weakly larger under refinement. For a refined effect \(v_hv_h^*\) with \(p_h>0\), the unit vector \(x_h=\sqrt{\rho}\,v_h/\sqrt{p_h}\) gives the conditional means \(x_h^*Ax_h\) and \(x_h^*Bx_h\). Completeness gives \(\sum_h p_h x_hx_h^*=\rho\).

In the constant-containing block use coordinates for \(1,A,B,AB\), with moduli \(u,y,z,v\) and \(S=y^2+z^2\). The two squared means sum to at most
\[
4\big((uy+vz)^2+(uz+vy)^2\big)\le 4S(u+v)^2
\le (16/9)v^2+(40/9)S.
\]
The first bound uses the triangle inequality for the complex coordinate products. The second uses \(2yz\le S\). The last bound follows for \(v^2+S>0\) from
\[
(v^2+S)\,[4v^2+10S-9S(u+v)^2]
=9S(uv-v^2-S)^2+(S-2v^2)^2,
\qquad u^2+v^2+S=1.
\]
For \(v^2+S=0\) the score vanishes. The weighted moments of \(v^2\) and \(S\) are \(1/16\) and \(1/8\) in this block. It contributes at most \(2/3\). In the other block both means lie in \([-1,1]\), giving at most \(1/2\) in sum.

Measure the marker in the four Hadamard sign vectors \((1,\epsilon,\delta,\epsilon\delta)/2\) in each block, with \(\epsilon,\delta\in\{-1,1\}\). These vectors form an orthonormal basis. In the first block the posterior vectors have moduli \((3,1,1,1)/\sqrt{12}\) and sign means of magnitude \(2/3\). In the other block both means have magnitude one. The common-record optimum is \(J_A+J_B=7/6\), with \(J_A=J_B=7/12\). The average conditional variance of each contrast is \(5/12\), compared with \(2/5\) for its separate optimal readout. The exact joint loss relative to the two separate optima is \(6/5-7/6=1/30\).

## Retarded curvature comparison

A model can collect the record at a local actuator, use its posterior means to scale two conserved source profiles, and use a fixed linear retarded curvature response at the detector. With independently calibrated nonzero gains \(g_A,g_B\) for the respective outputs, it predicts that the sum of between-record curvature variances divided by their respective \(g_A^2,g_B^2\) is at most \(7/6\). The comparison uses a single marker and the same received record for both posterior means. Varying the marker measurement tests the prediction while holding the unread path channel fixed. A physical use of the bound requires calibrated linear actuation, stress conservation, and a detector response in the future of the source. [Compact conserved source and finite-distance curvature calibration](../compact-ward-density/README.md)

Run `python3 ch39-pinching-stress-variance.py` from this directory. The replay solves the single-contrast operator equation in the original marker basis in 16 cases and independently computes the half-pinching Born probabilities with rational arithmetic. It checks marker Gram entries, common basis completeness, the per-effect bound on 500 integer seeds, and equality for the achieving measurement.
