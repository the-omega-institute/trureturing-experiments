# Conditional stability for separated Wick-square measurements

Use the two-state Gaussian density class on the common exact radiation background. Write \(\Omega=\{(q,\delta):\delta>0,\ q+\delta>s_*,\ q+2\delta<T\}\), where the equal-time pair has \(t=q+\delta\) and spatial separation \(2\delta\). The measured connected Wick-square correlation is \(2W_j(t,2\delta)^2\). Normalize the covariance by \(M_j(q,\delta)=2\delta a_0(t)^2W_j(t,2\delta)\). This known multiplier and the factor two convert the correlation to \(M_j^2\). On any compact interior region the multiplier and its inverse are bounded. [Separated Wick-square observation](https://github.com/the-omega-institute/trureturing-experiments/blob/9157a6c1275fbf71950f6f22b5a1cc096f1a37a0/experiments/quantum-geometry/radiation-wick-square-observation/README.md)

Let \(U\) be a bounded open neighborhood of a target compact set \(K\) with \(\overline U\subset\Omega\). Assume uniform \(C^k\) bounds on \(M_1,M_2\) on this neighborhood, for a fixed integer \(k\ge1\), and put \(\varepsilon=\|M_1^2-M_2^2\|_{C^0(U)}\). Then, for \(0\le\varepsilon\le1\),
\[
 \|M_1-M_2\|_{C^0(K)}\le C\varepsilon^{k/(k+1)}.
\]
The constant can depend on the neighborhood, the regularity bound, the horizon and the fixed anomaly coefficient. Uniform bounds on enough absolute moments of the state densities, with the infrared weighted cross bound, give the required regularity away from zero separation by differentiation of the covariance formula. With \(k=2\), interpolation gives a bound of order \(\varepsilon^{1/3}\) for the first derivatives on smaller compacts.

## The trace term supplies a mixed difference

The late Wick profile is \(J_{\rm late}(t)=A_2t^2+Dt-\gamma/t^2\), with \(\gamma>0\); here \(A_2\) denotes the quadratic Wick coefficient. For each state's free profile, \(J_j''\) is the sum of Fourier transforms of integrable radial densities. In the angular formula these densities are constant multiples of \(k^2(A_k-A_0(k))\), \(k^2U_k\), and \(E(k)\), with \(A_0(k)=\mathfrak h k\). The Riemann–Lebesgue lemma gives \(J_j''(t)\to0\), hence \(A_2=0\). Also \(J_j(t)\) is bounded below uniformly in \(t\). At \(k\le1\), positive mode variance yields the lower bound \(-A_0(k)\) for the variance minus its vacuum diagonal. At \(k\ge1\), the absolute integrability of the vacuum-subtracted diagonal entries and of \(U_k\) gives a time-independent lower bound. The late profile consequently has \(D\ge0\).

Set \(P=M_1+M_2\), \(N=M_2-M_1\). The exact equal-time formula yields
\[
 P_{q\delta}=4J_{\rm late}'(q+2\delta)
 =4D+\frac{8\gamma}{(q+2\delta)^3}\ge\mu>0
 \quad\hbox{on }U.
\]
The difference is additive:
\[
 N(q,\delta)=A(\delta)+B(q),\qquad
 A(\delta)=-2\Delta I_E(\delta),\quad B(q)=\int_q^{\eta_0}G(v)dv.
\]
Here \(G=J_2-J_1\) and its late part is zero. The measured error is \(\|PN\|_\infty\). The mixed derivative bound depends only on the anomaly and the largest upper endpoint in \(U\); the separate stationary functions may differ. [Equal-time inverse](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md) · [Spectral moment hypotheses](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md)

## A sampling bound on a rectangle

Let \(z_0=(q_0,\delta_0)\), \(d=|N(z_0)|>0\), and assume the square of radius \(\rho\) about \(z_0\) lies in \(U\). Take a thin step \(0<r\le\rho\) so that either coordinate change by \(r\) varies \(N\) by at most \(d/8\) anywhere in the square. Sample the increments \(P(q_0+r,\delta)-P(q_0,\delta)\) at \(\delta=\delta_0-\rho,\delta_0,\delta_0+\rho\). Consecutive increments differ by at least \(\mu r\rho\), by integration of the mixed derivative. At least two increments have absolute value at least \(\mu r\rho/3\). On each corresponding row at least one \(P\) sample has magnitude at least \(\mu r\rho/6\). Thus those two rows have \(|N(q_0,\delta)|\le d/8+6\varepsilon/(\mu r\rho)\). Interchanging the coordinates yields two columns, separated by at least \(\rho\), with the corresponding small values of \(N(q,\delta_0)\).

If \(\varepsilon<\mu d r\rho/48\), both bounds are less than \(d/4\). At all four intersections additivity then gives \(|N|\ge d/2\), so \(|P|\le 2\varepsilon/d\). The rectangular mixed difference of \(P\) is at least \(\mu\rho^2\) and at most \(8\varepsilon/d\), which contradicts the assumed upper bound on \(\varepsilon\). We have proved \(\varepsilon\ge\mu d r\rho/48\). Taking a fixed \(\rho\) on a compact interior and \(r\) proportional to \(d\) under a \(C^1\) bound already gives the square-root estimate.

For the stated higher-regularity bound, maximize \(w(z)|N(z)|\) over \(\overline U\), where \(w(z)=\min(1,\operatorname{dist}_\infty(z,U^c))^2\). If the maximum is positive, at a maximizing \(z_0\) take \(\rho=\sqrt{w(z_0)}/8\). The square of radius \(2\rho\) lies in \(U\), and on it \(|N|\le C d\) because the weight is comparable to its value at \(z_0\). A finite-difference estimate on the inner square gives \(\|\nabla N\|_\infty\le C(d/\rho+d^{1-1/k})\). For \(k\ge2\), interpolate in each coordinate using \(k\) equally spaced values with step proportional to \(\min(\rho,d^{1/k})\). The derivative error from the bounded \(k\)-th derivative is \(O(\mathrm{step}^{k-1})\) and the value contribution is \(O(d/\mathrm{step})\). For \(k=1\) use the assumed bound. Thus an admissible thin step can be chosen with \(r\ge c\min(\rho,d^{1/k})\). It follows that \(\varepsilon\ge c_1 d\rho\min(\rho,d^{1/k})\). When \(\rho\le d^{1/k}\) this controls \(w(z_0)d\) linearly. Otherwise \((w(z_0)d)^{1+1/k}\le C\varepsilon\), since \(\rho\le1\). The weight is bounded below on \(K\), proving the estimate.

## Recover the profiles on compact interior windows

The coordinate derivatives are \(N_q=-G(q)\) and \(N_\delta=-2\Delta I_E'(\delta)\). A bound of order \(\varepsilon^{1/3}\) for these two derivatives follows from the exponent \(2/3\) and the finite-difference estimate under a uniform \(C^2\) bound, using a compact neighborhood slightly larger than the target. To recover the stationary primitive itself, choose one interior point with \(q_a>\eta_0\) and require the same noise bound and regularity on an interior neighborhood of the convex hull of that point and the target. The chart \(\Omega\) is convex. Along the projected \(q\)-interval, the derivative bound controls \(G\); integration from \(q_a\), where \(B=0\), controls \(B\) on the target. Then \(A=N-B\) gives the same exponent for \(\Delta I_E\).

The exponent \(k/(k+1)\) is sharp for the abstract additive observation equation with bounded \(C^k\) norms and \(P_{q\delta}\) bounded below. For example take \(P=q\delta\) on a fixed square around the origin and \(N=d\chi(q/d^{1/k})\) with a fixed nonzero smooth compact bump \(\chi\) satisfying \(\chi(0)=1\). The resulting \(M_{1,2}=(P\mp N)/2\) have uniform \(C^k\) bounds, \(|N(0,0)|=d\), and product error \(O(d^{1+1/k})\). These functions are an abstract sharpness fixture. The optimal exponent under the additional spectral positivity and radiation constraints remains open.

## Replay

Run the companion with Python 3. It checks the thin and wide differences, the derivative calibration, and the sharp scaling of the additive fixture. Pass the pinned Wick-square, Weyl and covariance reconstruction READMEs in that order to replay against immutable versions.
