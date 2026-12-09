# Stress variance explained by a common marker record

Use a uniform prior for the path label (j) on (dge2) slots. Couple each path to a unit marker (lvert m_j
angle), with real Gram matrix (G=(1-s)I+smathbf1mathbf1^T) and (0le sle1). Ignoring the marker record retains a factor (s) on every off-diagonal path entry, so the pinching strength of §39.13 is (eta=1-s). Starting with the same path preparation, all complete marker measurements give the same unconditioned path state.

## Single contrast

For a centered real diagonal source contrast (A=operatorname{diag}(a_j)), write (V=d^{-1}sum_j a_j^2). Let (p_h) be the probability of record (h) and (alpha_h) the conditional mean of (a_j) under the joint probabilities (d^{-1}langle m_j,E_h m_j
angle) of a marker POVM ((E_h)). The explained variance is (J_A=sum_{h:p_h>0}p_halpha_h^2). The average conditional variance is (V-J_A).

Represent the markers by the columns of (G^{1/2}), put (
ho=G/d, Delta=G^{1/2}AG^{1/2}/d), and solve (Delta=(
ho L+L
ho)/2) for Hermitian (L). Expanding the squared remainder gives
[
operatorname{tr}(
ho L^2)-J_A
=sum_{h:p_h>0}operatorname{tr}igl(E_h(L-alpha_h I)
ho(L-alpha_h I)igr)ge0.
]
At (s<1), a zero-probability outcome has zero effect. The spectral measurement of (L) attains equality. This is the Bayesian squared-error calculation for the specified finite contrast. [Macieszczak, Fraas and Demkowicz-Dobrzański, Appendix A](https://doi.org/10.1088/1367-2630/16/11/113002)

Write (P=mathbf1mathbf1^T/d, Q=I-P, lambda_0=1+(d-1)s, lambda_1=1-s). Centering gives (PAP=0). Then (L=QAQ+gamma(PAQ+QAP)) for (gamma=2sqrt{lambda_0lambda_1}/(lambda_0+lambda_1)). The identities (operatorname{tr}(PAQAP)=V) and (operatorname{tr}((QAQ)^2)=(d-2)V) give
[
J_A^{max}=rac{V}{d}left((d-2)lambda_1+rac{4lambda_0lambda_1}{lambda_0+lambda_1}
ight).
]
A one-outcome record gives zero. Randomizing between these measurements and keeping the setting in the record realizes the whole interval. At (s=1) the markers are identical and the interval collapses to zero. At (d=8, s=1/2) the coefficient of (V) is (3/5), with the same flat-input purity-loss budget (21/32) for every marker measurement.

## Two contrasts, one record

Use two independent Walsh signs (A,B) on the eight paths at (s=1/2). Each has prior variance one. In the Walsh marker basis (
ho=operatorname{diag}(9,1,ldots,1)/16), and (A,B) act by their two XOR shifts. These shifts split the eight modes into two four-dimensional blocks. The block containing the constant mode has weight (3/4). The other has weight (1/4).

Refine the POVM by first compressing each effect to the two blocks and then decomposing each compression into rank-one effects. This preserves completeness. The two numerator operators and the probability operator are block diagonal. Summing the refined outcome probabilities and numerators recovers the original ones. Weighted convexity of the square makes both explained variances weakly larger under refinement. For a refined effect (v_hv_h^*) with (p_h>0), the unit vector (x_h=sqrt{
ho},v_h/sqrt{p_h}) gives the conditional means (x_h^*Ax_h) and (x_h^*Bx_h). Completeness gives (sum_h p_h x_hx_h^*=
ho).

In the constant-containing block use coordinates for (1,A,B,AB), with moduli (u,y,z,v) and (S=y^2+z^2). The two squared means sum to at most
[
4ig((uy+vz)^2+(uz+vy)^2ig)le 4S(u+v)^2
le (16/9)v^2+(40/9)S .
]
The first bound uses the triangle inequality for the complex coordinate products and the second uses (2yzle S). The last bound follows for (v^2+S>0) from the identity
[
(v^2+S),[4v^2+10S-9S(u+v)^2]
=9S(uv-v^2-S)^2+(S-2v^2)^2,
qquad u^2+v^2+S=1 .
]
For (v^2+S=0), the score vanishes. In this block the weighted moments of (v^2) and (S) are (1/16) and (1/8), respectively. Its contribution is therefore at most (2/3). In the other block both means lie in ([-1,1]), giving at most (1/2) in sum.

Measure the marker in the four Hadamard sign vectors ((1,epsilon,delta,epsilondelta)/2) in each block, with (epsilon,deltain{-1,1}). They form an orthonormal basis. In the first block the posterior vectors have moduli ((3,1,1,1)/sqrt{12}) and sign means of magnitude (2/3). In the other block both means have magnitude one. The common-record optimum is (J_A+J_B=7/6), with (J_A=J_B=7/12). The average conditional variance of each contrast is (5/12), compared with (2/5) for its separate optimal readout. The exact joint loss relative to the two separate optima is (6/5-7/6=1/30).

## Retarded curvature comparison

A calibrated model could collect the record at a local actuator, use its posterior mean to scale a conserved source profile, and use a fixed linear retarded curvature response at the detector. For unit detector gains (g_A,g_B
e0), known independently for the two source calibrations, this model predicts that the sum of between-record curvature variances divided by their respective (g_A^2,g_B^2) is at most (7/6). The comparison uses a single marker and the same received record for the two posterior means. Varying the marker measurement tests the prediction while holding the unread path channel fixed. A physical use of this bound requires calibrated linear actuation, stress conservation, and a detector response in the future of the source. [Compact conserved source and finite-distance curvature calibration](../compact-ward-density/README.md)

Run `python3 ch39-pinching-stress-variance.py` from this directory. The replay solves the single-contrast operator equation in the original path basis in 16 cases and independently computes the half-pinching Born probabilities with rational arithmetic. It checks marker Gram entries, common basis completeness, the per-effect bound on 500 integer seeds, and equality for the achieving measurement.
