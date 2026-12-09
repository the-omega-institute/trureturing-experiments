# Distinct shear-window profiles cannot match both material orders

On a connected proper-time interval with nonzero shear, two nonzero smooth nonnegative time profiles uniform in space have the following alternatives for their combined curvature–strain Wick probes. If the profiles are proportional, a common pure state has zero variance for the centered combined observables. If the leading material Grams are nonproportional in some direction, the sharp radial variance order is \(R^{15}\). Otherwise, distinct profiles up to scale have sharp order \(R^{11}\). The first shift correction distinguishes them. [Research issue #1966](https://github.com/the-omega-institute/trureturing-experiments/issues/1966) · [Leading-moment growth](https://github.com/the-omega-institute/trureturing-experiments/pull/1963) · [First-correction lower bound](https://github.com/the-omega-institute/trureturing-experiments/pull/1965)

## Direction-dependent proportionality reduces to one constant

Let the supports of the two tests \(h_1,h_2\) lie in a common compact interval \([a,b]\) inside the smooth positive-density slab. Put \(q=I_z/I_h>0\). In the aligned LRS geometry \(q'/q=2(H_x-H_z)\), so \(q\) is strictly monotone on this interval. The material time profile \(\theta\) has \(\theta'=f^{-1}>0\). A nonvertical direction is represented by \(x=\widehat k_z^2/|\widehat k_h|^2\ge0\). Up to a common factor depending only on the direction, the entries of the leading matrix are the degree-two polynomials
\[
 P_j(x)=\int h_j I_h^2(1+xq)^2,\quad
 Q_j(x)=\int h_j I_h^2(1+xq)^2\theta,\quad
 T_j(x)=\int h_j I_h^2(1+xq)^2\theta^2 .
\]
All time integrals run over \([a,b]\). Suppose the leading matrices are proportional at every nonvertical direction, so \(P_1 Q_2=P_2 Q_1\) and \(P_1 T_2=P_2 T_1\) as polynomials.

The discriminant of \(P_1\) is strictly negative. Under the positive normalized measure \(h_1 I_h^2\,dt/\int h_1 I_h^2\,dt\), this is the strict variance of \(q\) with a negative factor. Also \(Q_1\) cannot be proportional to \(P_1\). Equality of their two lowest coefficients up to scale would give zero covariance between \(q\) and \(\theta\). The double-integral identity for this covariance has integrand \((q(t)-q(u))(\theta(t)-\theta(u))/2\), of strict fixed sign off the diagonal on the nonzero interval. This works for either sign of shear.

Therefore the irreducible polynomial \(P_1\) is relatively prime to \(Q_1\). The first polynomial equation forces \(P_1\) to divide \(P_2\), and both have degree two. It follows that \(P_2=\alpha P_1\) for a single positive constant \(\alpha\). The two other entries have the same factor. Thus for the signed profile \(g=h_2-\alpha h_1\), every leading moment \(\int g I_h^2 q^i\theta^j\), \(0\le i,j\le2\), vanishes.

## The angular shift correction determines the profile

The first shift correction has upper left entry zero. If the calibrated first corrections agree modulo the common leading Gram, they must agree exactly because the common Gram has positive upper left entry. In particular their difference in the off-diagonal entry vanishes at every nonvertical direction. The formula for that entry, after multiplying out the positive direction normalization, gives
\[
 F(x)=\int_a^b g(t) I_h(t)^2(1+xq(t))^2
               \int_a^t \frac{du}{\kappa(u) I_h(u)(1+xq(u))}\,dt .
\]
Replacing the reference epoch in the inner integral by \(a\) changes \(F\) by a constant for each \(x\) times \(\int g I_h^2(1+xq)^2=0\). This handles reference epochs outside the support interval. With
\[
 A_i(u)=\int_u^b g(t)I_h(t)^2 q(t)^i\,dt,\qquad W(u)=(\kappa(u)I_h(u))^{-1},
\]
interchange the two integrals and divide the resulting numerator in \(x\) by \(1+xq(u)\). The result is
\[
 F(x)=x\int W A_2/q+\int W(2A_1/q-A_2/q^2)
             +\int \frac{W\mathcal R}{1+xq},
 \qquad \mathcal R=A_0-2A_1/q+A_2/q^2 .
\]
The last term is \(O(x^{-1})\) as \(x\to+\infty\), since \(q\) is bounded away from zero. If \(F\) vanishes for all \(x\ge0\), the two affine coefficients vanish, leaving the Stieltjes integral equal to zero. For \(x\) close to zero the geometric series is uniformly convergent and yields \(\int W\mathcal R q^n=0\) for every \(n\ge0\). The strict monotonicity of \(q\) on the compact interval makes continuous functions of \(u\) continuous functions of \(q(u)\). Polynomial approximation then gives \(\int W\mathcal R^2=0\). Since \(W>0\), \(\mathcal R\) vanishes everywhere.

Multiply by \(q^2\). The identity \(D=q^2 A_0-2qA_1+A_2=0\) differentiates to
\[
 D'=2q'(qA_0-A_1),\qquad (qA_0-A_1)'=q'A_0 .
\]
All terms with a differentiated \(A_i\) cancel in the first row because \(A_i'=-g I_h^2 q^i\). Nonzero shear gives \(q'\ne0\), so the first row implies \(qA_0-A_1=0\), and the second gives \(A_0=0\). Thus \(g=0\). Both signs of \(q'\) give the same conclusion.

## Cutoff consequences

If the profiles are proportional, the single-window oscillator covariance gives a common state and zero variance after centering for both combined observables. If their leading Grams are nonproportional somewhere, the leading material lower bound and its matching upper bound give sharp \(R^{15}\). In the remaining case the leading matrices are proportional by a constant. Subtract that multiple of the first profile. If the profiles differ up to scale, the calculation above forces a first-correction discrepancy, and continuity gives a solid cone with that discrepancy. The subleading material lower bound and the matched-window upper bound then give sharp \(R^{11}\). These are statements about a common radial cutoff, real smooth nonnegative time tests uniform in space, and centered regular quasifree states of the linear model.

## Replay

A rational coefficient control verifies the nine matched leading moments, the Volterra derivative identities, and detection by a nonzero Stieltjes moment for increasing and decreasing scale ratios. It also checks the strict discriminant and covariance conditions. The continuum argument uses polynomial density on the monotone range.

~~~sh
python3 -B ch39-3d-window-rigidity.py
~~~
