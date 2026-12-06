# Exact two-clock precision at bounded rapidity

Once a marked connection has restricted the metric to \(g'=\alpha g+\beta\,du^2\), two opposed boosts give the sharp worst-case component errors under a bound on each squared-time reading. A rational fixture verifies both the estimator and a pair of indistinguishable metrics over the whole rapidity range. [Research issue #1259](https://github.com/the-omega-institute/trureturing-experiments/issues/1259) · [Marked connection calibration](../parallel-clock-calibration/README.md)

## Choice of clocks

Use affine geodesics over a parameter interval of length one. Each marked tangent \(X\) is future timelike and unit for the reference metric \(g\). Fix a unit reference observer \(U\) and orient the parallel null covector \(du\) so that \(c=du(U)>0\). At the mark, write \(X=U\cosh r+E\sinh r\) with \(E\) a unit spatial vector in \(U^\perp\). The reference rapidity constraint is \(0\le r\le R\). Since \(du\) is null for \(g\), its spatial restriction has norm \(c\), so \(|du(E)|\le c\). Consequently the squared sensitivity \(x=du(X)^2\) ranges over
\[
L=c^2e^{-2R}\le x\le H=c^2e^{2R}.
\]
Opposite maximal boosts along the spatial direction singled out by \(du\) attain the endpoints. Take the required geodesic segments as supplied in the marked connection. The covector is parallel, so its reading stays constant along a segment. For \(\alpha>0\) and \(\alpha-\beta x>0\), these same geodesics are timelike in \(g'\), and their exact squared times are \(y(x)=\alpha-\beta x\).

## Sharp errors with bounded reading perturbations

Let \(R>0\) and let each observed squared time differ from \(y(x)\) by at most \(\varepsilon\). The two endpoint readings give
\[
\widehat\beta=\frac{\widetilde y(L)-\widetilde y(H)}{H-L},
\qquad
\widehat\alpha=\frac{H\widetilde y(L)-L\widetilde y(H)}{H-L}.
\]
Their component errors are bounded by
\[
d_\beta=\frac{2\varepsilon}{H-L},\qquad
d_\alpha=\frac{(H+L)\varepsilon}{H-L}.
\]
For sharpness, fix a center \((\alpha,\beta)\) and a prior containing both parameter vectors \((\alpha,\beta)\pm(d_\alpha,d_\beta)\). Both vectors must have positive reference coefficient and positive squared times throughout the allowed range. These conditions hold for sufficiently small \(\varepsilon\) at a center in the interior of the feasible prior. The difference \(d_\alpha-xd_\beta\) varies linearly from \(+\varepsilon\) at \(L\) to \(-\varepsilon\) at \(H\). An adversary can report the center reading \(y(x)\) under either parameter vector at every allowed direction. This gives identical transcripts for adaptive choices and any number of readings. Each componentwise worst-case error is at least half the separation of that component. The two endpoint readings attain both lower bounds in this deterministic error model for squared times.

At \(R=0\) every allowed clock has \(x=c^2\) and supplies the same linear functional. A prior with nonempty interior then leaves one metric degree of freedom even at zero reading error.

## Rational fixture

Use the marked null basis \((\ell,e_1,e_2,k)\), with \(g(\ell,k)=-1\), \(du(\ell)=0\) and \(du(k)=1\). Take \(U=\ell/2+k\) and \(E=-\ell/2+k\). They are orthogonal and have reference squares \(-1,1\). At \(e^R=2\), the two tangent vectors are \(\ell+k/2\) and \(\ell/4+2k\). Both are rational, future unit timelike, and satisfy the rapidity bound at equality. They give \(L=1/4\) and \(H=4\). Let \((\alpha,\beta)=(2,1/4)\) and \(\varepsilon=1/20\). The sharp errors are \(d_\alpha=17/300\) and \(d_\beta=2/75\). For both alternative metrics the exact squared times stay positive over the whole sensitivity interval. The replay verifies the reconstruction at the extreme reading perturbations and the affine interpolation identity behind the indistinguishability bound.

~~~sh
python3 experiments/quantum-geometry/rapidity-clock-calibration/ch39-rapidity-clock-calibration.py
~~~
