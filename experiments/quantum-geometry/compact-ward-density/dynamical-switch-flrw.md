# A dynamical scalar switch in flat FLRW

The retarded donor and pointer benchmark used a prescribed function of time in the interaction. Here a canonical scalar \(s\) supplies the interaction strength and receives the corresponding force. Take a spatially flat FLRW metric, zero cosmological constant, and units \(8\pi G=3\). Use homogeneous canonical scalars \(s,c,p\), where \(c\) is the donor and \(p\) is the pointer. The spatial sections may be taken to be a flat three-torus. The prescribed sign \(\sigma\) labels three potential settings \(-1,0,+1\). The potential is nonnegative everywhere:
\[
F=c-\sigma s^2p,\qquad V_\sigma=\tfrac12(F^2+p^2).
\]
The square includes a stabilizing term \(\sigma^2s^4p^2/2\). This is part of the model choice. At small proper time \(s^2=t^2+O(t^3)\), which recovers the time dependence of the earlier gate at leading order.

## Matter and metric equations

Use \(H=\dot a/a\) and \(W=\dot s^2+\dot c^2+\dot p^2\). The canonical scalar and homogeneous Einstein equations give
\[
\begin{aligned}
\ddot s&=-3H\dot s+2\sigma spF, &
\ddot c&=-3H\dot c-F, &
\ddot p&=-3H\dot p+\sigma s^2F-p,\\
\dot H&=-\tfrac32 W,& \dot a&=Ha.
\end{aligned}
\]
The initial fields are \((s,c,p)=(0,1,0)\) and their velocities are \((1,0,0)\). Set \(H(0)=a(0)=1\). The density \(\rho=W/2+V_\sigma\) is initially one. Multiplying the three matter equations by the respective velocities gives \(\dot\rho=-3HW\), which also equals \((H^2)^{\boldsymbol{\cdot}}\). The constraint \(H^2=\rho\) therefore holds along the local solution. With isotropic pressure \(\mathfrak p=W/2-V_\sigma\), this implies \(\ddot a/a=V_\sigma-W\). The system is autonomous with a polynomial right-hand side, so it has a unique analytic solution locally.

The transformation \((\sigma,p,\dot p)\mapsto(-\sigma,-p,-\dot p)\) leaves the other fields and their initial data fixed. It preserves the residual \(F\), density, pressure, and metric. By uniqueness these equalities hold throughout the common solution interval for the two signed settings. A comparison of the signed signals uses the same pointer orientation for both settings.

## Leading response

The exact rational recurrence gives
\[
p_\sigma(t)=\frac{\sigma}{12}t^4+O(t^5),\qquad
H_\sigma(t)-H_0(t)=-\frac{1}{28}t^7+O(t^8)
\quad (\sigma=\pm1).
\]
The geometric comparison uses common FLRW proper time measured from the initial slice. The leading switch velocity difference is \(t^6/36\). Its contribution to the leading difference in \(W\) is \(t^6/18\), while the pointer velocity contributes \(t^6/9\). Thus the switch contributes one third of the leading change in \(\dot H\). The order-six changes in kinetic and potential energy cancel in \(\rho\); the same terms add in \(\mathfrak p\). The scalar curvature difference is \(-3t^6/2+O(t^7)\) using \(R=6(\dot H+2H^2)\).

Run `python3 -B ch39-dynamical-switch-flrw.py` from this directory. It solves the three coefficient recurrences independently and checks the parities and Friedmann constraint through degree ten. This is a homogeneous classical model of a dynamical gate. The setting and initial data specify the interaction, and the analysis gives the resulting classical geometry and pointer coordinate.
