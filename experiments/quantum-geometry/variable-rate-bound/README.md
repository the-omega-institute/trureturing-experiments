# Existence and upper bounds for Brinkmann shear with variable rates

Run `python3 ch39-variable-rate-bound.py` from this directory. The replay separates the maximum relative shear under an actual proper acceleration cap from two established bounds at \(k=V=1\), \(a=4\), and \(\tau_0=1/2\). An earlier construction proves a strict gain from a varying rate at these parameters. [Saturated constant-rate reference](https://github.com/the-omega-institute/trureturing-experiments/blob/efeffef9d3dc68623a6f0b144bac4472f3b40881/experiments/quantum-geometry/saturated-rate-shear/README.md)

Use the defocusing axis of \(K=\operatorname{diag}(k,-k)\), \(k>0\), on \(0\le u\le1\). Fix \(V=2\Delta v\), a rate floor \(\tau_0>0\), and a finite actual proper acceleration cap \(a\ge0\). Admissible transverse positions belong to \(W^{2,\infty}\) and have \(x=x'=0\) at both endpoints. The rate \(\tau\) is Lipschitz, with \(\tau\ge\tau_0\). Put \(T=-\partial_u^2+k\) with Dirichlet conditions, \(f=Tx\), and \(E(f)=\int fT^{-1}f=\int(x'^2+kx^2)\). All integrals run over \(0\le u\le1\). The clamped slopes impose zero moments against \(\cosh(\sqrt{k}(u-1/2))\) and \(\sinh(\sqrt{k}(u-1/2))\). The proper acceleration cap and longitudinal displacement impose
\[
 f^2+(\tau')^2\le a^2\tau^4\quad\text{almost everywhere},\qquad E(f)+\int\tau^2=V.
\]
The signed shear of a pair is \(F(f_1)-F(f_2)\), where \(F(f)=\int f=k\int x\). The reflection \(x\mapsto-x\) preserves feasibility and negates \(F\). Thus the largest absolute relative shear is twice the supremum of \(F\). An opposite pair has the same shared rate and longitudinal lift \(v'=(\tau^2+x'^2+kx^2)/2\), and therefore the same endpoint unit tangents. [Variable-rate acceleration and lift](https://github.com/the-omega-institute/trureturing-experiments/blob/97639a69c7583c04af6f84fef5117a16314ba3c0/experiments/quantum-geometry/scheduled-rate-gain/README.md)

## Attainment

There are feasible paths exactly when \(V\ge\tau_0^2\), by the central path with rate \(\sqrt V\). At equality the central path is the only solution. If \(a=0\), the cap also forces a central path with constant rate.

For any feasible path let \(r=1/\tau\) and \(S=\int\tau^2=V-E(f)\). The cap becomes \(r^4f^2+(r')^2\le a^2\). In particular \(r\) is \(a\)-Lipschitz and \(r\le1/\tau_0\). If its minimum \(m\) occurs at \(u_*\), then \(r(u)\le m+a|u-u_*|\). Let \(I(\ell)=\int_0^\ell (m+as)^{-2}ds\). Since \(I\) is concave and \(I(0)=0\), \(I(u_*)+I(1-u_*)\ge I(1)\). Consequently
\[
 S\ge \frac1{m(m+a)},\qquad
 \tau\le M(S)=\frac{aS+\sqrt{a^2 S^2+4S}}2\le M(V).
\]
This gives a uniform positive lower bound for \(r\) and the uniform control bound \(|f|\le aM(V)^2\).

In any maximizing sequence, pass to a subsequence with \(r_j\) uniformly convergent and \(f_j,r_j'\) weakly convergent in \(L^2\). The weak limit of \(r_j'\) is the derivative of the uniform limit \(r\). Uniform convergence and the uniform bounds imply that \((r_j^2 f_j,r_j')\) converges weakly to \((r^2 f,r')\). The set of \(L^2\) pairs in the pointwise radius-\(a\) ball is convex and norm closed, hence weakly closed. The cap persists and \(f\in L^\infty\) by the lower bound on \(r\). The Dirichlet inverse maps \(L^2\) continuously into \(H^2\) and compactly into \(H^1\), so \(E(f_j)\to E(f)\). Both slope moments, the rate floor, the longitudinal budget and \(F\) pass to the limit. The resulting \(x=T^{-1}f\) belongs to \(W^{2,\infty}\), the reciprocal rate is Lipschitz, and the longitudinal lift belongs to \(W^{2,\infty}\). Thus the maximum is attained in this class. Whether the smooth supremum always equals this maximum remains open.

## A uniform shear bound

Write \(C(u)=\cosh(\sqrt{k}(u-1/2))\), \(C_m=\cosh(\sqrt{k}/2)\), and define
\[
 \phi=1-\frac{2C}{1+C_m},\qquad
 W=|\phi|,\qquad \sigma=\max W=\frac{C_m-1}{C_m+1},\qquad
 \bar W=\int W.
\]
The clamped cosine moment gives \(F=\int\phi f\). The pointwise bound \(|f|\le a\tau^2\), and \(\tau^2-\tau_0^2\ge0\), give
\[
 |F|\le a\int W\tau^2\le a\left[\sigma(V-\tau_0^2-E(f))+\tau_0^2\bar W\right].
\]
To bound \(E(f)\) at a given \(F\), let \(g=kT^{-1}1=1-C/C_m\). In the energy inner product, \(F=\langle g,x\rangle_E\) and
\[
 G=\|g\|_E^2=k\left(1-\frac{2}{\sqrt{k}}\tanh(\sqrt{k}/2)\right)>0.
\]
Cauchy–Schwarz gives \(E(f)\ge F^2/G\) and \(|F|\le\sqrt{G(V-\tau_0^2)}\). At a positive causal bound, equality would force \(x\) to be a nonzero multiple of \(g\), whose endpoint slopes are nonzero. Attainment in the admissible class therefore makes the causal bound strictly larger than the maximum whenever \(V>\tau_0^2\). [Causal energy bound](https://github.com/the-omega-institute/trureturing-experiments/pull/1156)

A quantitative bound follows by combining the two inequalities. With \(y=|F|\), every admissible path satisfies
\[
 \frac{a\sigma}{G}y^2+y
 \le a\left[\sigma(V-\tau_0^2)+\tau_0^2\bar W\right].
\]
The left side increases on \(y\ge0\). Thus the unique nonnegative root gives an explicit upper bound for \(y\), and twice that root bounds the relative shear.

## Rational separation

At \(k=V=1\), \(a=4\), and \(\tau_0=1/2\), the replay certifies \(G<0.076\), \(\sigma<0.060\), and \(\bar W<0.037\). The quadratic bounds the maximum relative shear strictly below \(0.30\), while the causal bound exceeds \(0.47\). The actual cap permits a relative shear greater than \(0.19\) already with a saturated constant-rate pair.

The energy-dependent coordinate relaxation \(|f|\le aM(V-E(f))^2\) admits the clamped polynomial \(x=(11/2)u^2(1-u)^2\). It has \(E=1573/2520\), \(|Tx|\le 11\), and \(S=947/2520>25/69=(5/3)^2/(1+4(5/3))\). Hence \(M(S)>5/3\) and the relaxed cap allows this path. The pair with its reflection has relative shear \(11/30>0.30\). Thus the moment-based upper bound certifies a gap even against the coordinate-envelope relaxation evaluated at each path's energy.
