# Rate scheduling at a saturated Brinkmann shear optimum

Run `python3 ch39-saturated-rate-shear.py` from this directory. The replay checks that the constant benchmarks have two saturated control levels and certifies the improving variations. Both paths have the same endpoints, rate profile and endpoint tangents. [Experiment #1254](https://github.com/the-omega-institute/trureturing-experiments/issues/1254) · [Constant-rate frontier](https://github.com/the-omega-institute/trureturing-experiments/blob/3b8fe08d94adcf00adf527734438d3aa6cbc7857/experiments/quantum-geometry/actual-acceleration-rate/README.md)

Use the defocusing axis of \(K=\operatorname{diag}(k,-k)\), \(k>0\), with \(x=x'=0\) at \(u=0,1\). Write \(t=u-1/2\), \(C=\cosh(\sqrt{k}t)\), \(T=-\partial_u^2+k\) with Dirichlet conditions, \(f=Tx\) and \(E(f)=\int fT^{-1}f\). All integrals run from \(0\) to \(1\). Even controls with \(\int Cf=0\) give clamped slopes. A rate profile \(\tau\ge\tau_0>0\) must satisfy \(E(f)+\int\tau^2=V\) and \(f^2+(\tau')^2\le a^2\tau^4\) for the actual proper acceleration cap \(a>0\). Opposite transverse paths share the lift \(v'=(\tau^2+x'^2+kx^2)/2\), giving displacement \(V/2\), and their relative shear is \(2\int f\). [Variable-rate constraints](https://github.com/the-omega-institute/trureturing-experiments/blob/97639a69c7583c04af6f84fef5117a16314ba3c0/experiments/quantum-geometry/scheduled-rate-gain/README.md)

Suppose the optimal constant-rate pair uses rate \(\tau_*\) and saturated levels \(f_*=\sigma A\) with \(A=a\tau_*^2\), \(\sigma=+1\) for \(|t|<r\) and \(\sigma=-1\) for \(|t|>r\). Here \(2\sinh(\sqrt{k}r)=\sinh(\sqrt{k}/2)\). Write \(x_*=T^{-1}f_*\). Piecewise smooth positions and rates have continuous positions, first transverse derivatives and rates. The cap holds on their smooth segments.

## Saturation with a strict rate floor

If \(\tau_*>\tau_0\), a varying rate always gives a strict gain. On even smooth controls supported away from the switches and endpoints consider the three integrals against \(1,C,Q\), where \(Q=x_*+\sigma/(2a)\). They are linearly independent. On the interior interval an affine combination of \(1,C\) vanishes identically only when both coefficients vanish. The one-sided values of \(Q\) differ by \(1/a\) at the switch, whereas \(1,C\) are continuous. Thus choose an even smooth control variation \(g\) with
\[
 \int g=1,\qquad \int Cg=0,\qquad \int Qg=-1.
\]
Take a nonnegative even smooth squared bump \(b\) supported away from the switches and endpoints, equal to one on a neighborhood of the support of \(g\). Define \(h=\sigma g/(2a\tau_*)+\eta b\), with \(\eta\tau_*\int b=1\). The first variation of the longitudinal budget for \((f_*+\epsilon g,\tau_*+\epsilon h)\) is
\[
 2\int x_*g+2\tau_*\int h=2\int Qg+2\eta\tau_*\int b=0.
\]
On the support of \(b\) the proper-acceleration slack has first variation \(4a^2\tau_*^3\eta b\). The terms of order \(\epsilon^2\) and higher are bounded in absolute value by \(C_1\epsilon^2b\) for a finite constant \(C_1\). On the plateau this follows from boundedness, and outside the plateau \(g=0\) and \((b')^2\le 4\|(\sqrt b)'\|_\infty^2 b\) using the chosen smooth square root. Adding \(\lambda b\) to the rate restores the exact longitudinal budget, with \(\lambda=O(\epsilon^2)\) from its nonzero budget derivative \(2\tau_*\int b\). The same acceleration estimate persists for small positive \(\epsilon\), and the strict rate-floor slack persists by continuity. The relative shear increases by exactly \(2\epsilon\).

## Saturation at the rate floor

If \(\tau_*=\tau_0\), the constant pair is globally optimal among schedules exactly when
\[
 2am\le\mu,\qquad \mu=k/A,\qquad
 m=2\bigl(\cosh(\sqrt{k}(1/2-r))-1\bigr).
\]
Indeed use the multiplier with central level \(c=A\). It is zero inside and equals \(\phi=-2(\cosh(\sqrt{k}(|t|-r))-1)\) outside. The global bound from the rate-floor theorem depends only on the saturated outer control and \(\phi=0\) inside, so it applies at \(c=A\), including uniqueness at equality. [Rate-floor bound](https://github.com/the-omega-institute/trureturing-experiments/blob/d9b8a8046415d38ec4a6cefac3edb9e95caecd2c/experiments/quantum-geometry/floor-rate-shear/README.md)

When \(2am>\mu\), fix \(0<\beta<2\) with \(\beta am>\mu\). Use even nonnegative smooth unit-integral squared bumps \(h,p,q\), with disjoint supports. Put \(h\) near the endpoints, \(p\) just outside the switches and \(q\) around the center. Use rate variation \(h\) and control variation
\[
 g=-\beta a\tau_0 h+Y p-N q .
\]
Choose \(Y,N\) so that \(\int Cg=0\) and \(\int x_*g=-\tau_0\). Write \(C_j=\int Cj\), \(X_j=\int x_*j\) for \(j=h,p,q\), and \(M=\beta a\tau_0\). The solution is
\[
 N=\frac{\tau_0+M(C_h X_p/C_p-X_h)}{X_q-C_q X_p/C_p},\qquad
 Y=(M C_h+N C_q)/C_p .
\]
In the limit of supports approaching the endpoints, switches and center, the denominator tends to \((A/k)(1-1/C(r))>0\). This uses \(x_*=A/k+D C\) inside and continuity at \(r\). The numerator has a positive limit since \(X_h\) tends to zero and \(x_*(r)>0\). Thus \(N,Y\) are strictly positive and bounded for sufficiently narrow bumps. The multiplier identity gives
\[
 \int g=\tau_0\bigl(\beta a\int|\phi|h-\mu\bigr)-Y\int|\phi|p>0
\]
for sufficiently narrow bumps, since \(|\phi|\) tends to \(m\) near the endpoints and vanishes at the switch. The zero-moment direction \(p-(C_p/C_q)q\) has nonzero energy derivative by the same denominator test. A change of order \(\epsilon^2\) in that direction restores the exact budget alongside \(\tau=\tau_0+\epsilon h\). For small positive \(\epsilon\) the corrected coefficients on \(p,q\) still move both \(-A\) and \(+A\) strictly inward where those bumps are positive.

On the support of \(h\), acceleration slack is at least \(2(2-\beta)a^2\tau_0^3\epsilon h-\epsilon^2(h')^2\), and \((h')^2\le C_2 h\) for some finite \(C_2\) by the squared bump construction. The strict choice \(\beta<2\) provides the first-order margin to absorb the rate derivative. The perturbations obey the floor and vanish near the endpoints. The corrected shear is strictly larger for small positive \(\epsilon\).

In both cases, opposite transverse paths use the same rate. All corrections preserve the transverse clamps, and the equal rates then give equal endpoint unit tangents. Smooth paths also gain strictly. Round the two switches where the rate remains constant, keeping the interpolated controls in \([-A,A]\). Restore the small cosine moment with a control correction in a region of strict acceleration slack and restore the longitudinal budget with the same budget direction as above. For the floor case the budget direction has zero cosine moment. Strict margins on smaller supports inside the positive bumps permit both corrections. The corrected controls converge in energy and in shear as the rounding neighborhoods shrink. The optimal value among schedules in the strict gain regimes remains open.

## Certified parameters

Use \(k=1,a=4\). With \(V=1,\tau_0=1/2\), the constant optimum reaches the saturated branch at \(\tau_*^2\) between \(0.78\) and \(0.80\). The replay verifies the rate floor and the one-sided derivative test at the saturated endpoint. It also verifies the independence test for inner control bumps supported in \(0<|t|<0.05\) and \(0.10<|t|<0.15\), and an outer bump in \(0.26<|t|<0.27\).

For the simultaneous floor and saturation example let \(\tau_0=1\) and set \(V=1+16e(1)\) exactly, where \(e(1)\) is the unit-cap saturated energy. The replay verifies the derivative test at this endpoint and the signs of the two control corrections with \(0.48<|t|<0.49\) for \(h\), \(0.259<|t|<0.260\) for \(p\), and \(|t|<0.01\) for \(q\). At \(\beta=3/2\), the certified first variation of one-path shear is greater than \(0.04\). A second simultaneous-boundary fixture takes \(a=2,\tau_0=1,V=1+4e(1)\), where the constant-rate pair passes the global optimality test.
