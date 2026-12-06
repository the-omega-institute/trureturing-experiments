# The rate-floor threshold for Brinkmann shear

Run `python3 ch39-floor-rate-shear.py` from this directory. The replay certifies two floor-active examples with opposite answers to whether changing the rate along each path can increase relative shear. [Experiment #1245](https://github.com/the-omega-institute/trureturing-experiments/issues/1245) · [Constant-rate optimum](https://github.com/the-omega-institute/trureturing-experiments/blob/3b8fe08d94adcf00adf527734438d3aa6cbc7857/experiments/quantum-geometry/actual-acceleration-rate/README.md)

Use \(K=\operatorname{diag}(k,-k)\), \(k>0\), with motion along the defocusing axis and \(x=x'=0\) at both endpoints of \(0\le u\le1\). In centered time \(t=u-1/2\) let \(C(t)=\cosh(\sqrt{k}t)\). A path uses the control \(f=Tx\), with \(T=-\partial_u^2+k\) and the Dirichlet inverse. The clamped slopes are equivalent to zero moments against \(C(t)\) and \(\sinh(\sqrt{k}t)\). Write \(F(f)=\int f=k\int x\), \(E(f)=\int fT^{-1}f\), and take all integrals over \(0\le u\le1\). The proper-time rate \(\tau\) must satisfy
\[
 \tau\ge\tau_0>0,\qquad E(f)+\int \tau^2=V,\qquad f^2+(\tau')^2\le a^2\tau^4 ,
\]
where \(V=2\Delta v\) and \(a>0\) is the actual proper acceleration cap. The relative Levi-Civita shear of a pair is \(F(f_1)-F(f_2)\). The mate of a positive one-path extremizer is its transverse reflection with the same rate and longitudinal lift. These paths share their endpoint unit tangents. [Variable-rate acceleration and displacement](https://github.com/the-omega-institute/trureturing-experiments/blob/97639a69c7583c04af6f84fef5117a16314ba3c0/experiments/quantum-geometry/scheduled-rate-gain/README.md)

Suppose the best constant-rate path has \(\tau=\tau_0\) and central control \(0<c<A=a\tau_0^2\). Its control \(f_*\) equals \(c\) when \(|t|<r\) and \(-A\) when \(|t|>r\), where \((A+c)\sinh(\sqrt{k}r)=A\sinh(\sqrt{k}/2)\). For \(x_*=T^{-1}f_*\) the earlier coordinate-budget proof gives a multiplier \(\phi=1-\mu x_*-\nu C\) with \(\mu=k/c\). It vanishes on the central interval and is \(-(1+A/c)(\cosh(\sqrt{k}(|t|-r))-1)\) on the outer intervals. Define
\[
 m=\max|\phi|=(1+A/c)\bigl(\cosh(\sqrt{k}(1/2-r))-1\bigr).
\]
The constant-rate pair is globally optimal across all allowed schedules exactly when \(2am\le\mu\). [Coordinate-budget multiplier](https://github.com/the-omega-institute/trureturing-experiments/blob/b81d9e89739a2e70cc119ad3a320a872195f71d1/experiments/quantum-geometry/joint-clock-acceleration-budget/README.md)

## Global bound, including equality

For any feasible \((f,\tau)\), set \(\delta f=f-f_*\) and \(S=\int(\tau^2-\tau_0^2)=E(f_*)-E(f)\ge0\). The quadratic energy identity and the shared moments give
\[
 F(f)-F(f_*)=-\frac{\mu}{2}S+\int\phi\,\delta f-\frac{\mu}{2}E(\delta f).
\]
On the outer intervals \(\delta f\ge-a(\tau^2-\tau_0^2)\), by the acceleration bound and \(f_*=-a\tau_0^2\). Therefore
\[
 F(f)-F(f_*)\le (am-\mu/2)S-\frac{\mu}{2}E(\delta f).
\]
When \(2am\le\mu\), equality of objectives forces \(\delta f=0\) almost everywhere by positivity of the Dirichlet energy. The floor and budget then force \(\tau=\tau_0\). Thus the positive signed one-path maximum is unique in transverse position and rate, as is the ordered pair achieving the positive relative maximum, with impulses excluded and fixed initial longitudinal position. Reversing the order gives the negative maximum. The bound holds for continuous piecewise smooth rates and continuously differentiable piecewise smooth positions. The optimizing control has two jumps. The smooth constant-rate approximants from the coordinate-budget proof recover its supremum at the fixed \(V\) by using the small energy slack to raise the constant rate above the floor. The increase also preserves the actual acceleration cap.

## Strict improvement

If \(2am>\mu\), choose \(0<\beta<2\) and a nonzero even bump \(h=\psi^2\) supported strictly inside the outer intervals where \(\beta a|\phi|>\mu\). Use the rate \(\tau_\epsilon=\tau_0+\epsilon h\). On the outer intervals take \(\delta f_1=-\beta a\tau_0 h\). Add an even inner correction to \(\delta f_1\) so that \(\int C\,\delta f_1=0\) and \(\int x_*\delta f_1=-\tau_0\int h\). Such a correction uses two nonnegative even central bumps supported at disjoint ranges of \(|t|\). Their averages of \(C\) differ, and on the central interval \(x_*=c/k+D C\) for some constant \(D\). The two rows of the moment system are independent. Evenness cancels the hyperbolic sine moment.

The control \(f_*+\epsilon\delta f_1\) and the scheduled rate satisfy the longitudinal budget to first order. The linear shear change has positive coefficient because the multiplier identity gives
\[
 F(\delta f_1)=\tau_0\int h\bigl(\beta a|\phi|-\mu\bigr)>0.
\]
For exact displacement, add \(\lambda g\) to the control. Choose an even central \(g\) with \(\int Cg=0\) and \(\int x_*g>0\), which exists by the same two-bump independence. The derivative of the budget with respect to \(\lambda\) is \(2\int x_*g>0\) at \((\epsilon,\lambda)=(0,0)\). The small root of the resulting quadratic has \(\lambda=O(\epsilon^2)\) and restores the budget exactly. All controls retain both moment constraints, hence clamped endpoint slopes.

The interior cap has slack because \(c<A\) where the control corrections lie. On the outer support the cap residual is
\[
 a^2(\tau_0+\epsilon h)^4-(A+\epsilon\beta a\tau_0 h)^2-\epsilon^2(h')^2
 \ \ge\ 2(2-\beta)a^2\tau_0^3\epsilon h-\epsilon^2(h')^2 .
\]
The inequality uses \(6-\beta^2>0\). Since \((h')^2\le4\|\psi'\|_\infty^2 h\), the residual is nonnegative for small enough positive \(\epsilon\). The rate always meets its floor. The change \(\lambda F(g)=O(\epsilon^2)\) preserves the positive shear gain for small \(\epsilon\). Opposite paths share the same rate, longitudinal lift, and endpoint tangents.

For smooth trajectories, round the two switches in neighborhoods disjoint from all control and rate bumps. The interpolated control stays in \([-A,c]\) there and the rate equals \(\tau_0\). Repair the small cosine moment with one central bump, and then repair the energy with a small change along \(g\), whose budget derivative remains positive. The central cap remains strict so these corrections preserve feasibility. The smoothed controls converge in \(L^2\), hence in energy and shear, and retain a strict gain. On this side of the threshold the optimal value across schedules remains open.

## Two rational parameter sets

Write \(s=c/A\), and let \(e(s),z(s)\) denote the energy and relative shear of the coordinate-budget solution with unit cap. For \(D(s)=s z(s)/k-2e(s)\), the constant-rate objective is increasing at its floor-limited endpoint when \(a^2\tau_0^2 D(s)<1\). The rate floor has no better schedule exactly when \(a^2\tau_0^2 U(s)\le1\) for \(U(s)=2sm/k\). The normalized control and multiplier give \(D(s)=(2s/k)\int|\phi|\) by integrating \(\phi f_*\) at unit cap. Hence \(D(s)<U(s)\) and the scheduled criterion can change sign while the floor still limits the constant-rate optimum.

At \(k=\tau_0=1\), take \((a,V)=(4,29/25)\) and \((8,41/25)\). Both have unit-cap energy \((V-\tau_0^2)/A^2=1/100\), which places \(s\) between \(0.53\) and \(0.54\). Rational bounds give \(a^2D(s)<1\) in both models, and bracket \(U(s)\) between \(0.04\) and \(0.05\). The constant-rate solution is globally optimal for \(a=4\). At \(a=8\) the replay bounds the positive first-order shear coefficient for any nonzero bump supported in \(0.47<|t|<0.49\), using \(\beta=3/2\).
