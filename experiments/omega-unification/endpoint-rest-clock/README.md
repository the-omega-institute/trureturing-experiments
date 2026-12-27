# Endpoint-rest clock rates after throat inversion

This note accompanies the endpoint-rest calculation in Appendix G of *OMEGA Unification*. It concerns the specified ultrastatic clock model with $av=1/13$, $(b/a)^2=3$, and active inversion $J(q)=\bar q i$. Time is set by $s=vt$, $0\le s\le\pi$. The two fiber rates are $w,o$, both 1-Lipschitz, both zero at the endpoints, with $|w|\le1$ and $0\le o\le1$. Compare the instantaneous post-inversion rates at the same station, with matching pre-inversion histories. The two readings at a station share an additive offset and each has an independent bounded absolute error.

Put $u=\cos^2s$, $C=(1-u)/(1+u)$, $B=1-C^2$, $H=1/(1+u)^2$, and $D=H-1/4$. On departure put $A=Cw+B/2$. The pre-inversion squared speeds are $H+3w^2$ and $1/4+3o^2$. Their equality requires $o^2=w^2+D/3$. The post-inversion squared speeds are $Y_S=H+w^2+2A^2$ and $Y_O=3/4+o^2$. The rates are $\lambda(Y)=\sqrt{1-Y/169}$. These formulas follow from differentiating the chart lift and using $J(iq)=-J(q)i$. The quaternion program checks the speeds directly at a marked station and along a grid. It also gives signed horizontal rates $+1/2$ and $-1/2$ at the terminal station after inversion.

## Pointwise minimizing controls

Equality after inversion requires $A^2=a_*^2=1/4-D/3$. For $x=\cos s\ge0$, $U=1+x^2$ and $g=\sqrt{(2+x^2)/3}$, the free solution on departure is
$$
w_0=\frac{x(2-5x^2-x^4)}{3U(Ug+2x)},
\qquad
o_0=\sqrt{w_0^2+D/3}.
$$
Use odd and even reflection respectively on arrival. The explicit expression gives $|w_0|\le a_*$ and $o_0\le1/2$. The interval program bounds the squared derivative of $w_0$ plus the squared derivative of $\sqrt D$ by $0.666993$. The Euclidean norm formula for $o_0$ then bounds its slew by the same squared bound.

Rest and the Lipschitz condition imply $o\le s$ on departure and therefore $|w|\le W=\sqrt{s^2-D/3}$. For $0\le s\le1/5$, $R=\sqrt{D/3}$ is convex with $R'<1$, as follows by differentiating the expression $16u/((3+u)(1+u)^4)$ for the squared derivative of $\sqrt D$. From $R'\ge R/s$ and $R\le s$ it follows that $0\le W'\le W/s\le1$ for $s>0$. At $s=1/5$ the free rate satisfies $|w_0|<9/50$, $D/3<1/250$, so $o_0<1/5$. Use $w=\max(w_0,-W)$ and $o=\min(o_0,s)$ on departure, the free pair in the middle, and the same odd and even reflections on arrival. The controls agree at the joins and preserve $o^2=w^2+D/3$.

At a station where clipping is necessary, $W<-w_0$. For a fixed $h=|w|\le W$ take $w=-h$ to minimize $Y_S$ while $Y_O$ stays fixed. Then $A=B/2-Ch>a_*>0$. Writing $\Delta=Y_S-Y_O=2(A^2-a_*^2)$ gives $0<\Delta\le 2D/3\le C/2$. The derivative of $\lambda(Y_O)-\lambda(Y_S)$ with respect to $h$ has the sign of
$$
h(1-\lambda(Y_S)/\lambda(Y_O))-2CA.
$$
The first term is bounded by $(1/5)\Delta/(169-Y_O)$ because $h\le1/5$, while $Y_O<1$ and $A>2/5$ on this edge. Hence the derivative is negative for $s>0$. The chosen control attains the minimum at $h=W$ at each clipped point. The free control matches the rates at the remaining points. The maximum of these pointwise minimum differences, divided by two, is the threshold for a shared report. Midpoint errors attain that threshold, since the shared offset cancels.

## Continuous bound and replay

With $A_W=B/2-CW$ and $d_+=\max(0,2C(-w_0-W)(A_W+a_*))$, the half-gap on departure is
$$
\frac{d_+}{26\big(\sqrt{673/4-s^2}+\sqrt{673/4-s^2-d_+}\big)}.
$$
The exact rational interval program covers $x=\sin s$ in $[0,1/5]$, which contains the required departure range. It estimates $\arcsin(x)/x$ with its first eight terms and a positive geometric remainder bound. The lower witness $x=281/2500$ lies in the physical range because $\sin(1/5)\ge 1/5-(1/5)^3/6>281/2500$. The resulting enclosure is $1.060890\cdot10^{-6}<\eta_*<1.060901\cdot10^{-6}$.

Run `python3 -B clock_geometry.py` and `python3 -B clock_interval.py` with the Python 3 standard library. The latter uses exact rational interval operations and outward square-root bounds. It covers the departure segment in 1766 cells. The programs are extracted from the [original clock certificate](https://github.com/the-omega-institute/trureturing-books/issues/6171#issuecomment-7390187460). This computation uses prescribed routes and labeled instantaneous rates. An arrival-time integral or stochastic calibration would specify a different observation.
