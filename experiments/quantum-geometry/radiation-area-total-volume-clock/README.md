# Total volume increases on the initial-null-foot area slices

The periodic area clock of the marked weak Einstein–Euler development admits an increasing total-volume reparametrization. The spatial volume density may vary along a leaf. The total volume is a strictly increasing Lipschitz function of the area reading on a sufficiently short future interval, and its inverse is Lipschitz. Thus these slices also provide a periodic total-volume clock with bounded positive lapse and conserved material coordinates.

[Initial-null-foot area clock](https://github.com/the-omega-institute/trureturing-experiments/blob/e5754f30059f5f01f373cbf103d6d7986f9b1b5d/experiments/quantum-geometry/radiation-null-foot-area-clock/README.md) · [Marked development](https://github.com/the-omega-institute/trureturing-experiments/pull/2809)

## Control of the leaf slopes

Use conformal coordinates with longitudinal period \(L_x\) and unit transverse coordinate area. Set \(G=\alpha+2\beta\), \(J=e^{2\beta}\), \(K_0=J_t(0,\cdot)>0\), and \(f=2\kappa e^{2\alpha}\rho J/3\). Write \(C(t,x)\) for the null-foot area clock and \(t=g(s,x)\) for its levels. Its null derivatives \(A_\pm=C_t\pm C_x\) are continuous and bounded between constants \(0<m<M\):
\[
 A_\pm(t,x)=K_0(x\pm t)+I_\pm(t,x\pm t),\qquad
 I_\pm(t,z)=\int_0^t f(q,z\mp q)\,dq .
\]
The initial metric and its first normal derivatives are Lipschitz, so \(K_0\) is Lipschitz. In particular
\[
 |C_x(t,x)|\le \operatorname{Lip}(K_0)t+t\|f\|_\infty .
\]
Since \(g(s,x)\le s/m\), there is a uniform bound \(|g_x(s,x)|\le c_1s\). Here and below the constants depend on the fixed finite initial data.

The BV argument for the area clock gives finite atomless measures \(\mu_\pm\) on the longitudinal circle satisfying
\[
 |I_\pm(t,z')-I_\pm(t,z)|\le \mu_\pm([z,z']),\qquad
 |I_\pm(t',z)-I_\pm(t,z)|\le\|f\|_\infty |t'-t|
\]
on the periodic lift, with the interval taken between the spatial arguments in either order. For readings \(s_1<s_2\), put \(\Delta=s_2-s_1\). Since \(1/M\le g_s\le1/m\), the two null feet \(z_i^\pm(x)=x\pm g(s_i,x)\) differ by at most \(\Delta/m\). Each map \(x\mapsto z_i^\pm(x)\) is a winding-one increasing \(C^1\) diffeomorphism whose derivative is at least \(m/M\). For sufficiently small readings, integrating the interval measure estimate gives
\[
 \int_0^{L_x}\mu_\pm([z_1^\pm(x),z_2^\pm(x)])\,dx
       \le \frac{2M}{m^2}\Delta\,\mu_\pm(\mathbb S^1).
\]
Indeed, for every fixed \(z\), the set of \(x\)'s with \(z\) between the two feet lies in the inverse image of an interval centered at \(z\) of radius \(\Delta/m\) under \(z_1^\pm\). Its length is bounded by the displayed prefactor times \(\Delta\). Periodicity permits this estimate even if the interval crosses the coordinate seam. Together with the time bound for \(I_\pm\) and the Lipschitz bound for \(K_0\), this shows that the null derivatives evaluated on two leaves are Lipschitz in the reading in \(L^1_x\). The graph slope
\[
 p(s,x)=g_x(s,x)=-\frac{A_+(g(s,x),x)-A_-(g(s,x),x)}
                          {A_+(g(s,x),x)+A_-(g(s,x),x)}
\]
is a smooth function of the two positive bounded null derivatives. Consequently there is a finite \(c_2\) with
\[
             \|p(s_2,\cdot)-p(s_1,\cdot)\|_{L^1_x}\le c_2\Delta .
\]

## Strict increase of total volume

The initial normal trace has strictly positive geometric expansion, because the exact trace magnitude and the initial conformal lapse are strictly positive. Thus \(G_t(0,x)>0\) everywhere, with a positive minimum. In the split first-order geometry equations, the linear characteristic variables travel at speeds \(0,\pm1\) and have bounded sources on the fixed finite state range. Their initial profiles are Lipschitz. The distributional characteristic integral formula yields an essential uniform error of order \(t\) from the initial profiles at the current location. Therefore \(0<c\le G_t(t,x)\le C_1\) almost everywhere for sufficiently short time. Integrating at fixed \(x\) and using continuity gives the corresponding difference bounds for \(G\) on all vertical line segments.

The physical volume of the periodic graph per unit transverse coordinate area is
\[
       \mathcal V(s)=\int_0^{L_x} e^{G(g(s,x),x)}\sqrt{1-p(s,x)^2}\,dx .
\]
The material-coordinate expression gives the same integral by the spatial change of variable on each leaf. Set \(M_i=e^{G(g(s_i,x),x)}\) and \(R_i=\sqrt{1-p(s_i,x)^2}\). On a short interval both factors are bounded above and below by positive constants. In addition, \(M_2-M_1\ge c_3\Delta\) everywhere, since \(g(s_2,x)-g(s_1,x)\ge\Delta/M\) and \(G_t\ge c>0\). Compare the integrands by
\[
 M_2R_2-M_1R_1=(M_2-M_1)R_1+M_2(R_2-R_1).
\]
For \(|p_i|\le c_1s_{\max}\le1/2\), the derivative of \(\sqrt{1-p^2}\) has magnitude at most \(2c_1s_{\max}\). The integral of the adverse second term is therefore bounded below by \(-c_4s_{\max}\Delta\), by the \(L^1\) estimate on slopes. Shrinking \(s_{\max}\) makes this smaller in magnitude than half the positive lower bound \(c_3 L_x(\inf R_1)\Delta\). An upper Lipschitz bound follows from the upper bound on \(M_2-M_1\) and the same slope estimate. Hence for constants \(d_-,d_+>0\),
\[
 d_-(s_2-s_1)\le\mathcal V(s_2)-\mathcal V(s_1)
                    \le d_+(s_2-s_1).
\]
These inequalities concern finite differences of actual volumes across the weak fluid evolution.

Use the clock reading \(q=(2/3)\log(\mathcal V(s)/\mathcal V(0))\). Its map and inverse are increasing and bi-Lipschitz. In the periodic material chart of the area clock the new positive lapse equals the old lapse multiplied by \(ds/dq\) almost everywhere. It retains finite positive upper and lower bounds. This is a global-in-space small-time clock on the same weak solution where a homogeneous pointwise volume increase can fail. Its scalar volume reading is defined by the integral induced by the area leaves. The reduction of the canonical constraints in this clock, including its inherited initial null-foot choice, remains open.


## Replay

The standard-library script checks the pinned source documents and the finite-difference estimates on rational monotone maps and spacelike slope ranges. The BV argument establishes the total-volume conclusion for the periodic radiation development.

~~~sh
python3 ch39-radiation-area-total-volume-clock.py
~~~

Use the optional source-directory argument if the pinned experiments are outside the sibling layout.
