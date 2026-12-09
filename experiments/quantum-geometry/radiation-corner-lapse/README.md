# Lapse degeneration at an exact planar radiation trace corner

Consider the flat planar marked ADM radiation slice with standing momentum amplitude \(\delta>0\). Let \(w=\delta\cos\theta-y\), \(y=-T/\Pi_*>0\), and take its unique periodic viscosity trace. Assume that this trace has a strict corner at \(\theta=0\). This happens in the negative local Hessian discriminant range, and also in the certified nonlocal example \(X=10,\delta=9/2\).

A nonnegative integrable lapse preserving the material labels and the homogeneous expanding log-volume clock must vanish at the corner. At the other reflection point its boundedness is determined by a different threshold, \(X t_0(1+t_0)=12\), where \(t_0=\delta/\sqrt{9+\delta^2}\). Beyond that threshold the unique nonnegative integrable lapse is unbounded. [Periodic viscosity trace](https://github.com/the-omega-institute/trureturing-experiments/pull/2401) · [Nonlocal corner](https://github.com/the-omega-institute/trureturing-experiments/pull/2403) · [Smooth local volume clock](https://github.com/the-omega-institute/trureturing-experiments/pull/2136)

## The gauge-preserving lapse equation

The dimensionless coordinate is \(\theta=N_{\rm wave} x^1\), \(X=(N_{\rm wave}/(ah))^2\), and \(\Pi_*=M^2a^3h\). Use \(N\) for the proper lapse, and \(v^1\) for the normal material label velocity in the spatial gauge. The material label momentum is \(-C_{\rm grav}\). Preserving the material labels requires the compensating shift \(\beta^1=-Nv^1\). The trace derivative of the scalar row has coefficients
\[
        a_T=-\frac{2T}{3M^2a^3}=\frac{2hy}{3},
        \qquad b^1=\frac23 v^1 .
\]
Indeed the derivative of the material covector with respect to the trace is \(2\partial_1(\delta T)/3\), while the material energy derivative gives \(v^1\). The formal adjoint trace equation, or equivalently the volume-rate equation with this compensating shift, is
\[
             a_T N-\partial_1(b^1N)=2ah .
\]
Here the canonical log-volume coordinate is \(Q=(2/3)\log(a^3/V_*)\) with prescribed conformal rate \(2ah\). The equation is evaluated distributionally on the weak trace. Its source is constant and positive.

On the open half-cycle \(0<\theta<\pi\), \(w'<0\). The momentum constraint gives \(C_{\rm grav}=-2\Pi_*N_{\rm wave}w'/3\), so \(v^1<0\). Write \(\lambda=(1-u)^{-1/3}\), where \(u\) is the physical speed squared. The exact inverse constitutive law yields
\[
        k=-N_{\rm wave} b^1
           =\frac{hX(-w')}{9\lambda}>0,\qquad
        z=X(w')^2/36=\lambda^2-\lambda^{-1}.
\]
The lapse equation on this half becomes
\[
           q'=L-\frac{a_T}{k}q,\qquad q=kN,\qquad L=2ah.
\]

At the strict corner \(\theta=0\), the derivative of the even \(w\) changes from a positive left limit to an equal negative right limit. The coefficient \(b^1\) changes sign with nonzero limiting magnitudes. If \(N\ge0\) is integrable, the distributional equation gives \(b^1N\in W^{1,1}\), hence a continuous flux. The flux on the left is nonnegative, while on the right it is nonpositive. Its common limit must be zero. Thus the one-sided lapse limits are zero. The half-cycle equation has initial condition \(q(0)=0\), and \(k\) has a positive right limit there. Its unique solution is positive for \(0<\theta<\pi\), with
\[
                N(\theta)\sim L\theta/k(0^+)
                           \quad(\theta\downarrow0).
\]

## The other reflection point

Set \(s=\pi-\theta\), \(y_0=\sqrt{9+\delta^2}\), \(t_0=\delta/y_0\), and \(d=\delta(1+t_0)\). At \(\theta=\pi\), \(w=-\delta-y_0\), and the derivative vanishes. Let \(w_*(\theta)=\delta\cos\theta-\sqrt{9+\delta^2\cos^2\theta}\) and let \(g(s)=w_*(\pi-s)-w(\pi-s)\). The barrier bounds give \(0\le g(s)=O(s^2)\). The half-cycle equation gives
\[
 g'=d s-C\sqrt g+O(s^3),\qquad C=\sqrt{12y_0/X}.
\]
The error follows from the even Taylor expansion of the upper profile and the small-momentum expansion of the exact energy, using \(g=O(s^2)\). For \(G=g/s^2\), this becomes
\[
            sG'=d-C\sqrt G-2G+O(s^2).
\]
There is a unique positive root \(G_0\) of \(2G_0+C\sqrt{G_0}=d\). Subtracting this equation gives
\[
       s(G-G_0)'=-\left(2+\frac{C}{\sqrt G+\sqrt{G_0}}\right)(G-G_0)
                                                         +O(s^2).
\]
The coefficient is at least 2. Integrating from an initial \(s=\varepsilon>0\) with the integrating factor, then taking \(\varepsilon\downarrow0\), eliminates the initial term because \(G\) is bounded. It follows that \(G-G_0=O(s^2)\). Therefore
\[
        -w'(\pi-s)=\mu s+O(s^3),\qquad
        \mu=C\sqrt{G_0}>0,\qquad X\mu^2+6y_0\mu-6y_0d=0.
\]
The coefficients of the lapse equation consequently satisfy \(k=\kappa s+O(s^3)\), \(a_T=a_0+O(s^2)\), with \(\kappa=hX\mu/9\), \(a_0=2hy_0/3\).

Put \(r=a_0/\kappa\). Then
\[
 r=\frac{6y_0}{X\mu}
     =\frac{2}{\sqrt{1+\frac23Xt_0(1+t_0)}-1}.
\]
In the endpoint variable \(s\), the equation for \(q\) is \(q_s=(r/s+O(s))q-L\). The positive solution starting at the corner has the following asymptotics, obtained by variation of constants. Its homogeneous integrating factor is a positive constant times \(s^r(1+O(s^2))\). The integral of the source divided by that factor diverges as \(s^{1-r}/(r-1)\) for \(r>1\), diverges logarithmically at \(r=1\), and has a finite positive limit for \(0<r<1\). Dividing \(q\) by \(k\) gives
\[
 \begin{array}{c|c|c}
 \text{Parameter} & r & \text{Lapse at the other reflection point}\\ \hline
 Xt_0(1+t_0)<12 & r>1 & N\to L/(a_0-\kappa)\\
 Xt_0(1+t_0)=12 & r=1 & N\sim (L/\kappa)\log(1/s)\\
 Xt_0(1+t_0)>12 & 0<r<1 & N\sim c_* s^{r-1},\ c_*>0 .
 \end{array}
\]
The flux \(q\) tends to zero in all three cases. Both divergent cases are integrable. Reflection of the half-cycle solution gives a distributionally valid nonnegative integrable lapse on the circle. The corner flux condition and uniqueness of the first-order equation show that this is the unique nonnegative integrable solution up to equality almost everywhere. It vanishes at the original corner in every case, and is bounded exactly when \(Xt_0(1+t_0)<12\).

Thus a nondegenerate positive continuous lapse cannot preserve both gauges on any strict-corner slice. At the previously certified nonlocal example \(X=10,\delta=9/2\), \(r\approx0.85433\), and bounded nonnegative lapses already fail at the opposite reflection point.

## Replay

    python3 -B ch39-radiation-corner-lapse.py

The replay uses the pinned half-cycle viscosity solver to compute the trace and approximates the coefficients of the lapse equation as constants on each cell. It propagates the positive flux using its exact constant-coefficient exponential solution. For \(a=h=1\), the fixtures \((X,\delta)=(10,\sqrt3),(16,\sqrt3),(10,9/2)\) cover \(r>1,r=1,r<1\). In all cases the midpoint lapse closest to the original corner decreases toward zero and the terminal flux decreases toward zero with grid refinement. At 4096 cells the last midpoint lapse values are about \(2.5252,6.1260,5.8903\). The bounded case has the analytically predicted limiting value about \(3.1463\), with a slow approach at this resolution. The other two cases increase with resolution as expected from the logarithmic and power singularities. These computations illustrate the exact analytic boundedness classification. The extension of the weak data to an evolving spacetime remains open.
