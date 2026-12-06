# A shear gain from scheduling proper-time rate along a path

Run `python3 ch39-scheduled-rate-gain.py` from this directory. The replay certifies a strictly feasible gain over the best constant-rate pair at the same endpoints, rate floor, and actual proper acceleration cap. The trajectory model uses a supplied vacuum Brinkmann profile. [Experiment #1229](https://github.com/the-omega-institute/trureturing-experiments/issues/1229) · [Constant-rate optimum #1228](https://github.com/the-omega-institute/trureturing-experiments/blob/3b8fe08d94adcf00adf527734438d3aa6cbc7857/experiments/quantum-geometry/actual-acceleration-rate/README.md)

For \(K=\operatorname{diag}(k,-k)\), \(k>0\), let \(x(u)\) move along the defocusing axis, clamped in position and slope at both endpoints of \(0\le u\le1\). Let \(T=-\partial_u^2+k\), \(f=Tx\), and \(E(x)=\int_0^1(x'^2+kx^2)\,du\). A common even proper-time rate \(\tau(u)\ge\tau_0>0\) lifts opposite trajectories \(x,-x\) to paths with equal longitudinal displacement \(V/2\) when
\[
 E(x)+\int_0^1\tau^2=V.
\]
The coordinate lift has \(v'=(\tau^2+x'^2+kx^2)/2\) on both paths. An actual proper acceleration cap \(a\) requires \(f^2+(\tau')^2\le a^2\tau^4\) pointwise on the smooth segments. The relative Levi-Civita shear is \(2k\int_0^1x\,du\).

## Perturbation at the constant-rate optimum

Suppose the best constant rate \(\tau_*\) exceeds the floor and the optimal control \(f_*=Tx_*\) has an unsaturated central value \(0<c<A=a\tau_*^2\), with \(f_*=-A\) on the outer intervals. Write \(t=u-1/2\) and take an even nonnegative smooth function \(P\) supported strictly in the outer intervals, with \(P_0=\int P>0\). Set \(x_\epsilon=x_*+\epsilon P\). The endpoint clamps persist, and the shear increases by exactly \(2k\epsilon P_0\). Integration by parts gives the exact energy change
\[
 E(x_\epsilon)-E(x_*)=2\epsilon\int f_*P+\epsilon^2E(P)
 =-2 A\epsilon P_0+\epsilon^2E(P).
\]

Choose an even nonnegative outer rate bump \(w=\psi^2\), constant at \(M>0\) on a neighborhood of the support of \(P\), with \(a\tau_* M\ge\|TP\|_\infty\). Keep its support away from the switches and the endpoints. Choose an even nonnegative bump \(b\) supported strictly in the central interval, with \(\int b>0\). Define \(h=w+\alpha b\) with \(\alpha=(A P_0/\tau_*-\int w)/\int b\). This compensates the first-order energy change in the longitudinal budget. For \(\tau_\epsilon=\tau_*+\epsilon h+\lambda b\), the remaining residual is
\[
 \epsilon^2 R+2C_\epsilon\lambda+B\lambda^2,\qquad
 R=E(P)+\int h^2,\quad C_\epsilon=\int(\tau_*+\epsilon h)b,\quad B=\int b^2.
\]
For small positive \(\epsilon\), \(C_\epsilon>0\) and \(C_\epsilon^2-B\epsilon^2R>0\). The choice
\[
 \lambda=-\frac{\epsilon^2 R}{C_\epsilon+\sqrt{C_\epsilon^2-B\epsilon^2 R}}
\]
restores the exact longitudinal displacement and has magnitude \(O(\epsilon^2)\).

On the outer plateau, \(\tau_\epsilon'=0\) and \(|f_*+\epsilon TP|\le A+\epsilon a\tau_*M\le a(\tau_*+\epsilon M)^2\). On the varying part of the outer rate bump, \(TP=0\) and \(|w'|^2\le4\|\psi'\|_\infty^2w\). There
\[
 a^2(\tau_*+\epsilon w)^4-A^2-\epsilon^2(w')^2
 \ \ge\ \epsilon w\bigl(4a^2\tau_*^3-4\epsilon\|\psi'\|_\infty^2\bigr)\ \ge\ 0
\]
for small enough \(\epsilon\). The central rate perturbation lies where \(f_*=c<A\). The strict cap margin there and the strict rate floor persist by continuity. Elsewhere the original constraints hold. The two branches have the same rate and endpoint unit tangents, since all perturbations vanish near the endpoints.

The general construction uses smooth auxiliary bumps, with two remaining jumps in \(f_*+\epsilon TP\). Smooth those jumps in neighborhoods where the rate is exactly \(\tau_*\). Interpolants taking values between \(-A\) and \(c\) preserve the acceleration cap there. Correct the resulting small hyperbolic cosine moment with one even central control bump where the acceleration bound has strict slack. The hyperbolic sine moment vanishes by evenness. Solving the Dirichlet equation for the corrected smooth control therefore preserves the clamped slopes. The smoothed transverse paths converge in energy and shear as the smoothing neighborhoods shrink. A small extra rate correction along \(b\) restores the exact displacement, since the derivative of the longitudinal budget along \(b\) is \(2\int\tau_\epsilon b>0\). Thus a smooth pair retains a strict gain over the constant-rate optimum. The optimization over general rate schedules remains open.

## Rational certificate

Use \(k=1\), \(a=20\), \(V=1\) and \(\tau_0=1/2\). The constant-rate optimum has \(\tau_*\in(0.58,0.61)\) and \(c/A\in(0.6,0.7)\). Its switch radius is between \(0.30\) and \(0.33\). Let \(L=1/50\), \(F(s)=(1-s^2)^3\) for \(|s|\le1\) and zero outside. Use two position bumps \(P(t)=L^2 F((|t|-2/5)/L)\), and the central rate bump \(b(t)=F(5t)\). Take \(\psi=1\) on \(||t|-2/5|\le L\) and zero on \(||t|-2/5|\ge2L\). On each ramp use \(3s^2-2s^3\) in a linear coordinate \(s\) running from \(0\) to \(1\) toward the plateau. With \(\epsilon=1/100\), the rational replay checks the cap and rate bounds on every region and bounds the exact budget correction by \(|\lambda|<1/500\). The pair gains exactly \(4/13671875\) in shear before smoothing.
