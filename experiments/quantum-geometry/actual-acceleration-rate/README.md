# Optimal constant clock rate under a proper acceleration cap

Run `python3 ch39-actual-acceleration-rate.py` from this directory. The replay certifies a case where the optimal rate lies strictly above the specified floor and the optimum is reached before the coordinate control becomes fully saturated. [Experiment #1216](https://github.com/the-omega-institute/trureturing-experiments/issues/1216) · [Joint coordinate-control budget](https://github.com/the-omega-institute/trureturing-experiments/blob/b81d9e89739a2e70cc119ad3a320a872195f71d1/experiments/quantum-geometry/joint-clock-acceleration-budget/README.md)

Take the constant vacuum profile \(K=\operatorname{diag}(k,-k)\) with \(k>0\) and motion along its defocusing axis, with position and slope clamped to zero at \(u=0,1\). The longitudinal displacement \(\Delta v\) is fixed, and \(V=2\Delta v\). Each path has a single constant proper-time rate \(\tau\ge\tau_0>0\). Candidate paths may use different rates. Impose the actual proper acceleration cap \(a\ge0\). For \(f=-x''+kx\), the lift and acceleration formulas give
\[
 \tau^2=V-E,\qquad E=\int_0^1(x'^2+kx^2)\,du,\qquad |f|\le A=a(V-E).
\]
Opposite paths share the rate and endpoint tangents. They attain twice the largest one-path signed shear, since \(z=\int_0^1(f_1-f_2)\). If \(V<\tau_0^2\) no path is feasible. When \(V\ge\tau_0^2\) and either \(V=\tau_0^2\) or \(a=0\), the central path gives the only possible transverse trajectory and the shear is zero. Assume below that \(V>\tau_0^2\) and \(a>0\).

## Rate and shear optimization

Write \(e(s)\), \(z(s)\) for the energy and relative shear of the unit-coordinate-cap optimizer at central control \(s\in[0,1]\) in the preceding experiment. In particular \(e(0)=z(0)=0\). A coordinate cap \(A>0\) scales the frontier to \(A^2e(s)\), \(Az(s)\). The switch radius solves \((1+s)\sinh(\sqrt{k}r_s)=\sinh(\sqrt{k}/2)\), and \(z(s)=4((1+s)r_s-1/2)\). Thus
\[
 z'(s)=4\left(r_s-\frac{\tanh(\sqrt{k}r_s)}{\sqrt{k}}\right)>0,\qquad z''(s)<0 .
\]
The last sign follows because \(r_s\) strictly decreases and the displayed function of \(r_s\) strictly increases. The strict penalized optimality bounds from the preceding experiment give \(e'(s)=s z'(s)/k\) for \(s>0\) by taking two levels to the same limit.

Define \(A(s)>0\) by \(A(s)+a A(s)^2e(s)=aV\). Then \(E(s)=A(s)^2e(s)\) is strictly increasing, since \(E(s)/(V-E(s))^2=a^2e(s)\). For an energy \(E\in[0,E(1)]\), choose its unique \(s\) and apply the joint coordinate-cap bound at \(A=a(V-E)\). This gives the exact greatest relative shear \(A(s)z(s)\) at that energy, with equality for opposite paths. If paths have different individual energies, each path has magnitude at most half the largest such pair value, so allowing distinct rates within a pair cannot increase the global maximum. For \(E>E(1)\) the acceleration-only upper bound is \(a(V-E) z(1)<A(1)z(1)\). When those energies satisfy the floor, \(E(1)\) is also feasible. It follows that the global optimum comes from \(s\in[0,s_{\rm end}]\), where \(s_{\rm end}=1\) if \(E(1)\le V-\tau_0^2\), and \(E(s_{\rm end})=V-\tau_0^2\) otherwise.

For \(s>0\), set
\[
 D(s)=\frac{s z(s)}{k}-2e(s),\qquad
 H(s)=\frac1{D(s)}+\frac{e(s)}{D(s)^2}.
\]
Differentiating the relation for \(A(s)\) gives
\[
 \frac{d}{ds}\bigl(A(s)z(s)\bigr)=
 \frac{A(s)z'(s)}{1+2aA(s)e(s)}\bigl(1-aA(s)D(s)\bigr).
\]
Strict concavity of \(z\) gives \(D'(s)=(z-s z')/k>0\). Since \(D\) extends continuously to \(D(0)=0\), it is positive for \(s>0\). The sign of the derivative is positive precisely when \(a^2V<H(s)\). Indeed \(\alpha=aA(s)\) satisfies \(\alpha+\alpha^2e(s)=a^2V\), with left side strictly increasing for \(\alpha\ge0\) and equal to \(H(s)\) at \(\alpha=1/D(s)\).

The threshold \(H(s)\) decreases strictly. Its derivative has the sign of \(e'D-D'(D+2e)=(s/k)(z'D-D'z)\). Using \(e'=s z'/k\), one has
\[
 k(D'z-Dz')=z(s)^2-2z'(s)\int_0^s z(t)\,dt .
\]
The tangent at \(s\) bounds \(z(t)\) from above for \(0\le t\le s\). Therefore the right-hand side is at least \((z(s)-s z'(s))^2>0\). Also \(H(s)\to+\infty\) as \(s\downarrow0\). If \(a^2V>H(s_{\rm end})\), the maximum is at the unique solution of \(H(s)=a^2V\) in \(0<s<s_{\rm end}\). Otherwise the maximum is at \(s_{\rm end}\). Its value is \(A(s)z(s)\) and the attaining pair has rate \(\sqrt{V-E(s)}\). The rate exceeds the floor when the optimum is at the interior root or at saturation with \(E(1)<V-\tau_0^2\).

At positive optimum the pair is piecewise smooth. Its controls jump at the switches, so smooth paths approach the extrema as suprema. For a fixed optimizing rate, choose the unit-cap smooth exact-moment approximants from the preceding experiment with energy below \(e(s)\) and converging to it. Scale them by the optimal coordinate cap \(A(s)\). The lift at fixed \(V\) then gives a slightly larger rate and hence an actual effective cap at least \(A(s)\), preserving admissibility and the rate floor.

## Rational certificate

For \(k=1\), \(a=20\), \(V=1\) and \(\tau_0=1/2\), the replay gives \(E(1)<3/4\) and \(H(3/5)>400>H(7/10)\). Thus the optimal central fraction is between \(3/5\) and \(7/10\) and the optimal rate is between \(0.58\) and \(0.61\). A feasible pair at central fraction \(13/20\) has relative shear above \(0.362\). The saturated pair has relative shear below \(0.356\).

## A rate varying along a path

If a positive rate \(\tau(u)\) varies along a path, its lift satisfies \(V=E+\int_0^1\tau(u)^2\,du\). In the comoving null frame the coordinate tangent is \(W=(1,\tau^2/2,0)\), and its covariant derivative along itself has components \((0,\tau\tau',-f)\). The proper acceleration \(\nabla_{W/\tau}(W/\tau)\) has components \((-\tau'/\tau^3,\tau'/(2\tau),-f/\tau^2)\) with metric \(-2\,du\,dv+dx^2\). Consequently the proper acceleration cap is \(f^2+(\tau')^2\le a^2\tau^4\). Optimizing with a rate schedule along each path is open in this model.
