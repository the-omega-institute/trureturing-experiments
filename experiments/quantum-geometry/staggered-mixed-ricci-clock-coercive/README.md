# Uniform spatial coercivity for the curvature-square clock

A fixed negative scalar-curvature square in the Lagrangian gives a coercive reduced lapse Hessian on the plane-symmetric conformal and matter-position chart near the flat data. The estimate is uniform over wave numbers and persists on the homogeneous lapse tangent. [Localized unregularized Hessian](https://github.com/the-omega-institute/trureturing-experiments/pull/1537) · [Frozen curvature-square test](https://github.com/the-omega-institute/trureturing-experiments/pull/1535) · [Research issue #1538](https://github.com/the-omega-institute/trureturing-experiments/issues/1538)

## Flat Hessian

Use the clock coefficients \(c,f\) with \(c>0,\ 0<f<2c\), and add \(-g\mathcal R^2\) for fixed \(g>0\). This adds \(-g\mathcal R^2\) to the ground-state lapse operator of the compact data. The metric \(\gamma=e^{2w(x)}\delta\), matter positions and constant pure trace momentum specify the same canonical chart as in #1537. Let \(u\) be the positive ground eigenfunction and let \(\ell\) be its eigenvalue. Normalize \(\int e^{3w}u^2=1\) with spatial coordinate volume normalized to one. Use \(\mathcal E=q^2/(3S)-\ell\) at fixed \(q\), \(S=a+3b<0\).

Let \(a_\epsilon\) and \(b_\epsilon\) be the operator and normalization forms, with \(b_\epsilon(v,z)=\int e^{3w}vz\). At the flat data, the eigenfunction is \(1\) and the lowest eigenvalue is \(0\). For a direction \((\zeta,\chi_h,\chi_l)\), the first-order lapse force is \(-4c\zeta''\), and the inverse flat lapse operator on mean-zero functions is \((-4f\partial_x^2)^{-1}\). Its contribution to \(-\ell''\) is \(8c^2\|\zeta'\|_2^2/f\). Integrated conformal curvature gives \(-4c\|\zeta'\|_2^2\) in the direct term. The scalar-curvature square contributes \(32g\|\zeta''\|_2^2\), since the first curvature variation is \(-4\zeta''\). Thus the exact flat Hessian is
\[
 \mathcal E_0''=
 \left(\frac{8c^2}{f}-4c\right)\|\zeta'\|_2^2
 +32g\|\zeta''\|_2^2
 +\sum_{A=h,l}\left(\|\chi_A'\|_2^2+m_A^2\|\chi_A\|_2^2\right).
\]
The mixed Ricci term starts at third order at the flat data. Poincaré's inequality for mean-zero \(\zeta\) and positivity of the two masses give a lower bound by a positive constant times \(\|\zeta\|_{H^2}^2+\sum_A\|\chi_A\|_{H^1}^2\). The matter directions include their homogeneous modes.

## Uniform control near the flat data

Use smooth backgrounds tending to the flat data with their spatial derivatives through order two. In particular take the explicit conformal and matter family of #1531 with \(|\epsilon|\) sufficiently small. The background norm here supplies bounded \(w''\) and \(\phi_A'\). The weaker energy norms \(H^2\times H^1\times H^1\) apply to the directions in the Hessian. For example, the mixed second variation contains \(\phi_h'\zeta''\chi_l'\) and \(w''\chi_h'\chi_l'\). Each pairs two square-integrable variations with a bounded background coefficient. This estimate uses the smooth background topology.

For the nonlinear lapse response, consider the positive form
\[
 \mathcal A_\epsilon(v,z)=a_\epsilon(v,z)-\ell_\epsilon b_\epsilon(v,z)
                       +b_\epsilon(u_\epsilon,v)b_\epsilon(u_\epsilon,z).
\]
At the flat background it controls \(H^1\) by the Poincaré bound and the constant-mode term. For the nearby backgrounds the positive lowest eigenfunction and its eigenvalue vary continuously. The forms \(\mathcal A_\epsilon\) converge in operator norm \(H^1\to H^{-1}\), so the inverse response is uniformly bounded and converges in \(H^{-1}\to H^1\). This also yields operator-norm continuity of the Hessian. In detail, define \(j=(a'-\ell b')(u,\cdot)\) and \(j_\perp=j-j(u)b(u,\cdot)\), where primes denote variation in the chosen direction. The exact Hessian of \(-\ell\) is
\[
 -(a''-\ell b'')(u,u)+2\langle j_\perp,\mathcal A_\epsilon^{-1}j_\perp\rangle
          +2j(u)b'(u,u).
\]
The direct terms have bounds given by the two directional norms, since \(H^1\) functions are bounded in one spatial dimension. For the resolvent term, \(j_\perp\) depends continuously on the background as a bounded map from the perturbation space to \(H^{-1}\). Each term of \(j\) has at most a second conformal derivative or a first matter derivative and acts on \(H^1\). The rank-one projection and the normalization term use the same bounds. Hence the difference from the flat Hessian has form norm tending to zero on \(H^2\times H^1\times H^1\). For small enough smooth backgrounds, at least half the flat coercivity bound persists. Restricting to \(\ell'=0\) preserves that bound.

The ground-state trace tuning still gives exact initial constraints. For the stated \(w=\epsilon\cos x\) family, the regularized lowest eigenvalue has coefficient \(-15/2-8g\) at order \(\epsilon^2\). The additional contribution comes from \(16\langle\cos^2x\rangle=8\). Negative \(S\) gives a real signed \(q\) through \(q^2=3S\ell\). The linear flat TT scalar curvature is zero, so the flat TT shell is preserved. The inequality concerns a spatial quadratic form on one slice. Variable-coefficient time evolution and a quantization remain open. [Ground-state lapse construction](https://github.com/the-omega-institute/trureturing-experiments/pull/1531)

## Concentrated backgrounds in the weaker topology

The bound can fail on exact constraint data converging only in the weaker Sobolev norm. For fixed \(A\) with \(|\lambda A|>1/2\), take \(w_\delta(x)=A\delta^2\psi((x-x_0)/\delta)\), where \(\psi\) is a smooth supported function with \(\psi''=1\) on an interior interval. Then \(w_\delta\to0\) in \(H^2\), while \(w_\delta''=A\) on the rescaled inner interval. Set both background scalars to zero. The conformal square and \(-g\mathcal R^2\) give a strictly negative ground eigenvalue for this nonconstant metric, so retuning the constant trace momentum gives exact constraint data. The lapse forms converge to their flat forms since \(w_\delta''\to0\) in \(L^2\), \((w_\delta'')^2\to0\) in \(L^1\), and test functions in \(H^1\) are bounded. The normalized lapse square root tends to one in \(H^1\).

Set \(\zeta=0\) and take matter directions \(\chi_h=\sqrt\delta\,\chi((x-x_0)/\delta)\), \(\chi_l=-\operatorname{sign}(\lambda A)\chi_h\) with support inside that inner interval. Their first lapse variation vanishes because the two background scalars vanish. Their gradient contribution to the Hessian is
\[
 \int u^2\bigl(2e^{w_\delta}-4|\lambda A|e^{-w_\delta}\bigr)|\chi_h'|^2.
\]
It tends to a strictly negative value, while both mass terms are \(O(\delta^2)\). These directions are tangent to the homogeneous condition. Smallness of the smooth background derivatives is thus substantive for the positive estimate.


## Rational replay

The replay checks the flat resolvent contribution and the resulting gap on several wave numbers, including the homogeneous massive matter sector. At \(c=f=3,\ g=1/32,\ S=-9\) it checks the retuned trace-momentum square coefficient \(837/4\).

~~~sh
python3 ch39-mixed-ricci-clock-coercive.py
~~~
