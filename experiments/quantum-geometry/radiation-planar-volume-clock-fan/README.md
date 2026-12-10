# Homogeneous-volume leaves across a radiation double rarefaction

The symmetric double rarefaction in flat spacetime gives a positive lower bound on the height of every positive \(C^1\) material-coordinate graph of constant spatial volume density. The bound allows asymmetric graphs and applies to every differentiable graph satisfying the volume equation pointwise. There is a nested family of spacelike Lipschitz graphs at the initial volume density. A single corner in each leaf allows the slope to switch between the two separated roots of the volume equation, and its position can break reflection.

## The material coordinate

Take the flat polarized metric \(-d\tau^2+dx^2+dy^2+dz^2\), with unit transverse coordinate area. The frozen comparison has initial radiation energy density \(\rho_1>0\) on both sides and velocities \(-v_0,+v_0\), where \(0<v_0<1\). Set \(c_s=1/\sqrt3\), \(k=\sqrt3/4\), \(\mu=\operatorname{artanh}v_0\), and \(\xi=x/\tau\) for \(\tau>0\). The double rarefaction has
\[
 v=0,\qquad \rho_c=\rho_1e^{-\mu/k},\qquad |\xi|\le c_s.
\]
Its right fan occupies \(c_s\le \xi\le \xi_e=(v_0+c_s)/(1+c_sv_0)\), where \(v=(\xi-c_s)/(1-c_s\xi)\) and \(\rho=\rho_1\exp[(\operatorname{artanh}v-\mu)/k]\). The right exterior has \((v,\rho)=(v_0,\rho_1)\). Reflection gives the left side. These profiles are continuous on the positive-time region. The calculation uses the flat Riemann comparison at the signed planar corner. [Signed radiation double rarefaction](https://github.com/the-omega-institute/trureturing-experiments/blob/ec335f0747a40300632bb3e36c679f30c1c0cf82/experiments/quantum-geometry/radiation-planar-reflection-rarefaction/README.md)

Fix the rest coefficient \(C_{\rm mat}>0\) and let \(n=(\rho/C_{\rm mat})^{3/4}\) be the proper particle density. Write \(n_1=(\rho_1/C_{\rm mat})^{3/4}\), \(\gamma=(1-v^2)^{-1/2}\), \(\gamma_0=(1-v_0^2)^{-1/2}\), and \(D=n\gamma\). The coordinate particle density on the initial slice is the same constant \(D_0=n_1\gamma_0\) on both sides. Use the normalized material coordinate \(Z\) fixed by \(Z(0,x)=x\). Since \(D_\tau+(vD)_x=0\), the similarity profile satisfies \(((\xi-v)D)'=D\) distributionally. Thus
\[
 Z(\tau,x)=\tau\zeta(\xi),\qquad
 \zeta(\xi)=\frac{(\xi-v(\xi))D(\xi)}{D_0},\qquad
 Z_x=\frac{D}{D_0},\quad Z_\tau=-\frac{vD}{D_0}.                  \tag{1}
\]
The exterior formula is \(Z=x\mp v_0\tau\), which also gives the initial trace. The map \(\xi\mapsto\zeta\) is increasing onto \(\mathbb R\) because \(\zeta'(\xi)=D(\xi)/D_0\) is bounded above and below by positive constants. Below, \(v,D\) are evaluated at the inverse similarity variable \(\xi(\zeta)\). In the \((\tau,Z)\) chart, \(\zeta=Z/\tau\) and the inverse position obeys \(x_Z=m=D_0/D\), \(x_\tau=v\). We have \(m\ge1\) since \(n\le n_1\) and \(\gamma\le\gamma_0\). The material exterior begins at \(|\zeta|=\zeta_e=\xi_e-v_0>0\). The flat metric in this chart is
\[
 -d\tau^2+(v\,d\tau+m\,dZ)^2+dy^2+dz^2 .
\]
In particular the untilted initial leaf has volume density \(1\) in \(dZ\,dy\,dz\).

## Obstruction without reflection

For a positive-time graph \(\tau=f(Z)\), the induced volume density \(V\) obeys
\[
 V^2=m^2+2mv f'-(1-v^2)(f')^2,\qquad
 \big[(1-v^2)f'-mv\big]^2
   =(1-v^2)\big[(D_0/n)^2-V^2\big].                              \tag{2}
\]
The maximum over the slope is \(D_0/n\ge\gamma_0\), with equality on both exteriors. For a \(C^1\) graph, continuity extends an almost-everywhere volume equality to every point. For an everywhere differentiable graph satisfying the equality pointwise, the branch is also fixed when \(0<V<\gamma_0\). Indeed, along the graph the slope midpoint \(b=mv/(1-v^2)\) is continuous. The function \(f'-b\) is the derivative of \(f\) minus a primitive of \(b\), so it has the intermediate value property by Darboux's theorem. Equation (2) excludes zero, so \(f'-b\) has constant sign. The two roots are
\[
 F_\pm(\zeta;V)=\frac{m(\zeta)v(\zeta)\pm
       \sqrt{m(\zeta)^2-(1-v(\zeta)^2)V^2}}{1-v(\zeta)^2}.
                                                                    \tag{3}
\]

Fix any \(L>0\), put \(H=\sup_{[-L,L]}f\), and set \(a_0=\gamma_0^2v_0>0\). If \(\zeta_e H<L\), all points with \(Z\ge\zeta_e H\) or \(Z\le-\zeta_e H\) lie in their respective exteriors, including the edges. The graph must have \(V\le\gamma_0\) by (2). For \(V<\gamma_0\), the plus root gives \(f'\ge a_0\) throughout the right exterior interval, and the minus root gives \(f'\le-a_0\) throughout the left one. At \(V=\gamma_0\) both roots coincide on each exterior and the same bounds hold there. The mean value theorem on the exterior interval with this slope bound gives \(H\ge a_0(L-\zeta_e H)\). The inequality is automatic when \(\zeta_e H\ge L\). Consequently
\[
 H\ \ge\ \frac{La_0}{1+\zeta_e a_0}
 \ \ge\ \min\big\{L/(2\zeta_e),\,La_0/2\big\}.                       \tag{4}
\]
For the second inequality, write \(r=\zeta_e a_0\). If \(r\le1\) then \(1+r\le2\), and if \(r\ge1\) then \(1+r\le2r\). The bound holds even when the constant density varies from leaf to leaf. It bars uniform convergence to the initial slice on a fixed neighborhood of the corner. For a nested family approaching the initial slice monotonically, pointwise convergence on that compact neighborhood would imply uniform convergence by Dini's theorem.

## A Lipschitz foliation with the initial volume density

Set \(V=1\). The inequality \(m\ge1\) gives \(F_-\le0\le F_+\) throughout. In the left exterior \(F_+=0\), and in the right exterior \(F_-=0\). Choose a fixed switch \(\zeta_b\) in the central constant strip, sufficiently close to zero that \(|\zeta_b|\sup_\zeta\max(|F_+|,|F_-|)<1/2\). Define \(F=F_+(\cdot;1)\) for \(\zeta<\zeta_b\), and \(F=F_-(\cdot;1)\) for \(\zeta>\zeta_b\). The positive function \(1-\zeta F(\zeta)\) is at least \(1/2\). Indeed \(\zeta F\le0\) wherever the switch assigns the root of sign opposite to \(\zeta\). Elsewhere \(|\zeta|\le|\zeta_b|\). It is uniformly bounded above since \(F=0\) outside a bounded interval.

The similarity construction for a leaf with \(\tau_s(0)=s>0\) uses
\[
 A(\zeta)=\exp\!\left(\int_0^\zeta\frac{F(u)}{1-uF(u)}\,du\right),
 \qquad f_s(\zeta)=s A(\zeta),\qquad Z_s(\zeta)=\zeta f_s(\zeta).
                                                                    \tag{5}
\]
Here \(A\) is bounded above and below by positive constants, since the integrand vanishes in the exteriors and its denominator is bounded below. Formula (5) follows from differentiating \(Z=\zeta f\) in \(df/dZ=F(\zeta)\). Conversely it gives
\[
 \frac{dZ_s}{d\zeta}=\frac{f_s}{1-\zeta F},\qquad
 \frac{d f_s}{dZ_s}=F \quad\text{a.e.}
\]
Thus \(Z_s\) is increasing onto \(\mathbb R\). Define the leaf \(\tau_s(Z)=f_s(Z_s^{-1}(Z))\). It has positive time, tends uniformly to the initial time as \(s\downarrow0\), and has volume density \(1\) almost everywhere by (2). The profile \(F\) is continuous within each of its two branches, including across the fan boundaries. The only corner of the graph is the switch, where the slope jumps from \(F_+\) to \(F_-\).

At fixed material position, \(Z=s\zeta A(\zeta)\) gives
\[
 \partial_s\tau_s=\frac{\tau_s}{s}(1-\zeta F)\quad\text{a.e.}          \tag{6}
\]
This derivative is bounded above and below by positive constants, and \(\partial_Z\tau_s=F\) is bounded. The leaves are strictly nested, and \((s,Z)\mapsto(\tau_s(Z),Z)\) is bi-Lipschitz, extending to \(s=0\). The Lorentzian two-dimensional determinant changes from \(-m^2\) in \((\tau,Z)\) to \(-m^2(\partial_s\tau_s)^2\) in \((s,Z)\). The positive lapse is therefore \(m\partial_s\tau_s/V=m\partial_s\tau_s\) almost everywhere. It is bounded above and below by positive constants.

For the symmetric switch \(\zeta_b=0\), the one-sided lapse values match at the center. For a central switch with \(\zeta_b>0\), put \(m_c=D_0/n_c\) and \(B=\sqrt{m_c^2-1}\). In the central strip, \(F_\pm=\pm B\). The switch position and time are \(Z_b=s\zeta_b/(1-B\zeta_b)\) and \(\tau_b=s/(1-B\zeta_b)\). The leaf is \(s+BZ\) locally on its left and \(s(1+B\zeta_b)/(1-B\zeta_b)-BZ\) locally on its right. The one-sided lapse values are \(m_c\) and \(m_c(1+B\zeta_b)/(1-B\zeta_b)\), respectively. They differ. Thus exact preservation of the volume density admits asymmetric Lipschitz clocks for this flat fan, with bounded positive lapse and a jump along the moving corner.

## The volume identity in a conformal metric

In the polarized conformal metric, the longitudinal part is \(e^{2\alpha}(-d\tau^2+dx^2)\), and the transverse area density is \(e^{2\beta}\). Write \(G=\alpha+2\beta\). In material coordinates with \(Z_x=e^G n\gamma/D_0\) and \(x_\tau=v\), put \(m=x_Z=D_0/(e^G n\gamma)\). Equation (2) for the induced volume holds with its left-hand volume replaced by \(e^{-G}V\). The maximum physical volume density over slopes is again exactly \(D_0/n\).

One local stability condition can be stated for \(C^1\) leaves. Along the graph on \([-L,L]\), suppose the curved coefficients \((v,m,G)\) are uniformly close almost everywhere to the flat coefficients evaluated at the same \(Z/f(Z)\). For densities in any fixed compact subinterval of \((0,\gamma_0)\), the flat roots have a uniform separation. This gives two disjoint slope intervals around the flat roots for the uniformly close curved coefficients. The flat midpoint is continuous along the graph, and the slope avoids an open interval around it almost everywhere. Continuity of \(f'\) makes the slope choose the same side throughout the graph. For sufficiently small coefficient error, the adverse exterior slope has magnitude at least \(a_0/2\), giving \(H\ge L(a_0/2)/(1+\zeta_e a_0/2)\) by integration. This condition requires control along the candidate leaves. The existence of such control for general curved BV evolutions remains open here.

## Replay

The standard-library script checks the source digest and uses exact rational bounds for \(v_0=3/5\). It checks the material fan edges, exterior slopes, both height bounds in (4), the admissible central switch, and the one-sided lapse gap. The proof above gives the flat family for every \(0<v_0<1\).

~~~sh
python3 ch39-radiation-planar-volume-clock-fan.py
~~~

Use `--source PATH` for a pinned copy of the signed rarefaction source outside the sibling experiment directory.
