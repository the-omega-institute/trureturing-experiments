# Sharp isotropic Wick cutoff orders \(R^{15}\), \(R^{11}\), and \(R^7\)

On the expanding isotropic radiation solution, the joint variance of two spatially uniform combined Wick probes has a finite classification. The first distinct coefficient of their calibrated material Gram matrices gives sharp radial cutoff order \(R^{15}\), \(R^{11}\), or \(R^7\). If all material coefficients match, the two operators have a common regular pure state and are essentially self-adjoint on the same finite-mode core. All three divergent powers occur for smooth nonnegative time profiles. [Research issue #1970](https://github.com/the-omega-institute/trureturing-experiments/issues/1970) · [Exact zero-shear common state](https://github.com/the-omega-institute/trureturing-experiments/pull/1969)

## The normalized material polynomial

Use the marked \(a(t)=\sqrt t\) radiation solution on a smooth proper-time slab with \(t>0\). At nonzero horizontal wave number \(\lambda=|k_h|\), the strain amplitude is \(\lambda IK^2 q\) with \(K=|k|\), \(I=a^{-2}\), and exact separated material displacement \(q=Q+(\theta+K^{-2}\chi)p\). Here \(\theta\) is affine in \(u=\sqrt t\) and \(\chi\) is affine in \(u^{-1}\), both with nonzero slopes and with fixed reference values. The curvature is purely radiative. Two nonzero smooth nonnegative time profiles \(h_j\) have material quadratic matrices \(\lambda^2K^4 a_j P_j(\epsilon)\), where \(\epsilon=K^{-2}\),
\[
 a_j=\int h_j I^2>0,\qquad
 P_j(\epsilon)=\frac{1}{a_j}\int h_j I^2
       \begin{pmatrix}1&\theta+\epsilon\chi\\
                    \theta+\epsilon\chi&(\theta+\epsilon\chi)^2\end{pmatrix}.
\]
Write \(P_j=N_j+\epsilon C_j+\epsilon^2 D_j\). The upper left entry of \(P_j\) is one at every \(\epsilon\). Both \(N_j\) are positive definite by the strict increase of \(\theta\), and \(P_j\) are uniformly positive and bounded at sufficiently high modes. The positive constants \(a_j\) fix the scale calibration. Modes with \(\lambda=0\) carry neither of these readings.

## Lower and upper bounds

For a positive two-by-two matrix \(P\), denote its pure oscillator ground covariance by \(\mathcal S(P)=\sqrt{\det P}\,P^{-1}/2\). A positive scalar multiplying \(P\) leaves \(\mathcal S(P)\) unchanged. On the positive matrices with upper left entry one, \(\mathcal S\) is injective, and its derivative has no nonzero kernel in the tangent plane with upper left entry zero. More generally the derivative on all symmetric matrices has kernel exactly the span of \(P\), by differentiation of determinant and inverse. If \(d\in\{0,1,2\}\) is the first differing power of \(\epsilon\), the distance between the two material ground covariances is therefore bounded above and below by positive constants times \(K^{-2d}\). At \(d=0\) this follows from the distinct limiting matrices, and at \(d\ge1\) from the derivative at their common limit.

The one-pair Wick variance of a positive matrix comparable to the identity bounds the square of the distance from its ground covariance. To see it, use oscillator coordinates with quadratic coefficient \(\nu=\sqrt{\det P}\) and covariance \(\Sigma\). The physical determinant bound gives \(\operatorname{tr}\Sigma\ge1\), so
\[
 \nu^2\left(2\operatorname{tr}\Sigma^2-1\right)
       \ge 2\nu^2\|\Sigma-I/2\|_{\mathrm{HS}}^2 .
\]
Transforming back costs only uniform constants. The sum of the two material variances in one mode is bounded below by \(c\lambda^4K^8 K^{-4d}\), since one covariance cannot approach both grounds more closely than half their distance. The material and radiation quadratic blocks commute, so their mutual covariance in any centered quasifree state is a nonnegative trace. Covariances between distinct real mode blocks are likewise nonnegative. A solid cone with \(\lambda/K\) bounded below has order \(R^3\) modes per upper dyadic shell, giving a radial lower bound \(cR^{15-4d}\) independent of covariance.

For the upper bound choose the exact material ground for the first profile in each mode, together with the independent conformal radiative state. This is one regular pure state because those ground covariances are uniformly bounded. The first material pair-creation coefficient vanishes, and the second comes entirely from the difference \(P_2-P_1=O(K^{-2d})\). Hence its raw pair amplitude is \(O(\lambda^2K^{4-2d})\) in the state of the first material ground. Radiation pair amplitudes decay rapidly in the conformal state for either time profile. There are no mixed material–radiation coefficients at zero shear. The radial variance is at most \(CR^{15-4d}\) in this state, proving sharpness. When all coefficients match, the material pair terms vanish for both profiles and the common state yields the two self-adjoint operators already constructed.

## All three powers occur

After weighting by \(I^2dt\), the material moments are functions of \(u=\sqrt t\) in the Laurent span of \(u^{-2},u^{-1},1,u,u^2\). Leading matching requires the moments against \(1,u,u^2\). Matching the first correction in addition requires the \(u^{-1}\) moment, since \(\theta\chi\) lies in the span of \(1,\theta,\chi\). Matching the second correction adds the \(u^{-2}\) moment from \(\chi^2\). These five functions are linearly independent on each time interval with positive length in the slab. For any prescribed first mismatch, choose a signed smooth compactly supported perturbation that annihilates the earlier moments and is nonzero against one of the new moments. If every such perturbation annihilated the new moment, its function would belong to the earlier span. Add and subtract a small multiple of the perturbation from a common positive baseline on its support. This gives distinct smooth nonnegative profiles with matching \(a_j\) and the desired first coefficient difference. The classification holds for these spatially uniform linear-model tests and leaves mutual operator commutation open.

## Replay

The rational control uses positive atomic moment measures to exhibit each first mismatch. First and third finite differences in \(u\) and a fourth finite difference after the extra \(u\) weight give the three cases. The matched earlier moments, positive material matrices, ground covariance ratios, and radial powers are checked exactly. The smooth-profile existence proof is given above.

~~~sh
python3 -B ch39-3d-window-isotropic-order.py
~~~
