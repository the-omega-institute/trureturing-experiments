# First variation of material volume on the periodic area clock

The area clock provides a distributional first variation of spatial volume in the conserved material labels. Its singular part includes a positive atom at the separating cusp. The same variation can be negative in regions of smooth compressing contact. This gives a signed spatial measure for the initial change of the volume density, even while the total volume increases.

[Periodic area clock](https://github.com/the-omega-institute/trureturing-experiments/blob/e5754f30059f5f01f373cbf103d6d7986f9b1b5d/experiments/quantum-geometry/radiation-null-foot-area-clock/README.md)

## Material-coordinate volume measure

Use the conformal metric and the marked periodic development. Write \(G=\alpha+2\beta\), let \(s\) be the area-clock reading, and write \(t=g(s,x)\) for its conformal leaves. The initial volume density \(V_0=e^{G(0,x)}\) is constant. Put \(K_0(x)=\partial_t e^{2\beta}(0,x)>0\). The clock has the initial derivatives \(C_t(0,x)=K_0(x)\) and \(C_x(0,x)=0\). Its null integral representation and the Lipschitz initial data give
\[
             g(s,x)/s\longrightarrow 1/K_0(x)
             \quad\text{uniformly},\qquad g_x(s,x)=O(s).
\]
The induced spatial volume measure in Eulerian coordinates is \(m_s(x)\,dx\), where
\[
           m_s=e^{G(g(s,x),x)}\sqrt{1-g_x(s,x)^2}.
\]
Let \(Y_s(x)=Z(g(s,x),x)\), with the conserved material map \(Z\) normalized by \(Z(0,x)=x\). The actual volume measure in material coordinates is \(\mu_s=(Y_s)_*(m_s\,dx)\). The maps \(Y_s\) are winding-one increasing bi-Lipschitz maps. At the initial reading \(\mu_0=V_0\,dZ\).

We prove
\[
  \frac{\mu_s-\mu_0}{s}\ \rightharpoonup^*\
       V_0\left(\frac{G_t(0,Z)}{K_0(Z)}\,dZ+
                          D_Z\!\left(\frac{v(0,Z)}{K_0(Z)}\right)\right)
       =:\mathcal M .
\]
Here \(D_Z\) denotes the distributional derivative on the circle, which is a finite signed measure because the velocity has bounded variation and \(K_0\) is positive Lipschitz.

## Weak derivative and uniform variation

The conserved material current has coordinate density \(D=e^Gn\gamma\) and initial value \(D_0>0\) constant. Its label satisfies \(Z_t=-vD/D_0\), \(Z_x=D/D_0\) almost everywhere. The bounded first-order fields and their strong initial \(L^1_x\) traces imply
\[
 \frac{Y_s-x}{s}\longrightarrow-\frac{v(0,x)}{K_0(x)},\qquad
 \frac{G(g(s,x),x)-G(0,x)}{s}\longrightarrow \frac{G_t(0,x)}{K_0(x)}
                  \quad\text{in }L^1_x.
\]
For example integrate \(Z_t\) from zero to \(g(s,x)\). Since \(g(s,x)\le Cs\), the \(L^1_x\) error after division by \(s\) is bounded by a constant times the supremum of the \(L^1_x\) initial-trace error of \(vD/D_0\) for almost every \(t\le Cs\), tending to zero. The principle for \(G\) is identical. These vertical integral identities hold for almost every fixed \(x\) and all endpoints, using the Lipschitz representatives.

The slope factor in \(m_s\) differs from one by \(O(s^2)\) uniformly. The previous limits and boundedness of the difference quotients imply the first variation against a \(C^1\) periodic test \(\phi\):
\[
 \begin{split}
 \lim_{s\downarrow0}\frac{\int\phi(Y_s(x))m_s(x)\,dx
                           -V_0\int\phi(x)\,dx}{s}
   &=V_0\int\left(\phi(x)\frac{G_t(0,x)}{K_0(x)}
                  -\phi'(x)\frac{v(0,x)}{K_0(x)}\right)dx\\
   &=\int\phi\,d\mathcal M.
 \end{split}
\]
The positional Taylor remainder is uniform after division by \(s\), because \(|Y_s-x|\le Cs\) on a fixed lift.

For weak-* convergence on all continuous tests it remains to bound the total variation of the difference quotients. The current equation and uniform spatial variation of the first-order state give
\[
 |D_tD|((0,t_*)\times\mathbb S^1)
       \le t_*\,\operatorname{ess\,sup}_{0<t<t_*}
                       \operatorname{TV}_x(vD(t,\cdot)).
\]
This follows directly from the measure identity \(D_tD=-D_x(vD)\) and BV spatial slicing. The vertical BV slicing inequality and the initial trace \(D_0\) then bound
\[
              \int |D(g(s,x),x)-D_0|\,dx\le C s
\]
for almost every \(s\). In detail, a one-dimensional BV slice of \(D\) along time has variation on \((0,Cs)\) bounding its deviation from the trace at every Lebesgue point there. The BV initial trace agrees for almost every vertical slice with the initial value, by the strong \(L^1\) trace and slicing. The change of variables \((s,x)\mapsto(g(s,x),x)\) is bi-Lipschitz, so these statements hold for almost every clock slice. On those leaves
\[
 Y_s'=\frac{D(g(s,x),x)}{D_0}(1-v(g(s,x),x)g_x(s,x))
\]
almost everywhere. Both the current estimate and \(|g_x|=O(s)\) give \(\|Y_s'-1\|_1\le Cs\). The volume integrand has \(\|m_s-V_0\|_1\le Cs\). Thus
\[
 \|\mu_s-\mu_0\|_{\rm TV}
              =\int |m_s-V_0Y_s'|\,dx\le Cs .
\]
The pushforward measures \(\mu_s\) are weakly continuous in \(s\): the maps \(Y_s\), \(m_s\) are jointly continuous and uniformly bounded on a short closed cylinder. Lower semicontinuity of total variation extends the bound to every \(s\). Density of \(C^1\) tests in continuous tests now proves the asserted weak-* limit. All the estimates concern the positive-time area chart of the weak development and the actual undeformed material labels.

## The separating cusp and compressing contacts

At the reflection cusp, the one-sided velocities are \(-v_*,+v_*\), \(v_*>0\). Since \(K_0\) is continuous and positive, the atom of \(\mathcal M\) there has mass
\[
                     2V_0 v_*/K_0(0).
\]
The smooth normal expansion term has no atoms. Away from jumps of the initial velocity, on a \(C^1\) interval the density of the variation is
\[
 V_0\left(\frac{G_t(0,Z)+v_x(0,Z)}{K_0(Z)}
                          -\frac{v(0,Z)K_0'(Z)}{K_0(Z)^2}\right).
\]
At a fluid-rest contact where \(v=0\), this density is \(V_0(G_t+v_x)/K_0\). For the compressing contacts proved in the single-mode fixture and the sufficiently large four-standing rays, conservation gives \((\log n)_t=-(G_t+v_x)>0\) there. Their spatial first-variation density is strictly negative. [Periodic contact compression](https://github.com/the-omega-institute/trureturing-experiments/blob/293685e0dfa3488e1347c95080b8e88848e8ba8a/experiments/quantum-geometry/radiation-periodic-volume-growth/README.md) · [Four-standing contact compression](https://github.com/the-omega-institute/trureturing-experiments/blob/cf1f1d4c1d3f52fe03f3d5c68d5bf4ae640e7de1/experiments/quantum-geometry/radiation-four-standing-volume-growth/README.md)

The derivative measure on the circle has zero total mass. In particular the first variation of the total volume equals \(V_0\int G_t(0,x)/K_0(x)\,dx>0\). The area reading can be rescaled by total volume using this derivative and the strictly increasing volume result. The signed local density change and the positive total-volume change are properties of the same geometric foliation.

## Replay

The standard-library script pins the area-clock construction and checks the signed distributional derivative on periodic piecewise affine velocities using exact rational arithmetic. The analytic argument establishes the weak-* variation for the weak evolution.

~~~sh
python3 ch39-radiation-area-volume-first-variation.py
~~~

Use the optional source-directory argument if the pinned experiment is outside the sibling layout.
