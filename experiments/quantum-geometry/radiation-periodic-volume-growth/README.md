# An opposite contact obstructs a periodic nondecreasing volume clock

The exact flat-shape radiation momentum slice at \(X=10,\ \delta=9/2\) admits a local periodic marked Einstein–Euler development. Its other reflection point, opposite the separating corner, initially has zero fluid speed. The proper particle density increases there immediately in the coupled development. As a consequence, every sufficiently short positive-time spacelike Lipschitz graph over the full material circle has constant volume density strictly below the initial value if it has constant volume at all. A uniformly positive time derivative in material coordinates forces a linear decrease in that constant. The parameter certificate concerns this single-mode flat-shape fixture.

## The certified trace and contact

Use the convention \(K=\tfrac12\mathcal L_N\gamma\), with expanding reference rate \(H>0\), scale \(a>0\), and the unscaled longitudinal conformal coordinate \(x\), so that \(\theta=N_{\rm wave}x\) and \(X=N_{\rm wave}^2/(a^2H^2)\). Let \(\delta\cos\theta\) denote the normalized trace-free momentum profile. The scalar trace variables are \(w=\delta\cos\theta-y\) and \(y=-T/\Pi_*>0\). The periodic viscosity solution at \(X=10,\delta=9/2\) has a strict downward corner at \(\theta=0\), certified by a gap exceeding \(1/50\). At \(\theta=\pi\) it has contact with zero slope. Set
\[
 y_*=\sqrt{9+\delta^2},\qquad t_*=\delta/y_*,
 \qquad L_*=\delta(1+t_*).
\]
The contact expansion, in \(r=\pi-\theta\downarrow0\), is
\[
 -w'(\pi-r)=\mu r+O(r^3),\qquad
 X\mu^2+6y_*\mu-6y_*L_*=0,\qquad \mu>0.
                                                               \tag{1}
\]
The solution at the opposite contact has even reflection. [Certified corner and exact parameters](https://github.com/the-omega-institute/trureturing-experiments/blob/0b6cdfc2b1721e14e3f5438e4da8949640e7f5cd/experiments/quantum-geometry/radiation-nonlocal-corner/README.md) · [Opposite contact expansion](https://github.com/the-omega-institute/trureturing-experiments/blob/739d67f621316a052ff68451bcfd58f639c48534/experiments/quantum-geometry/radiation-corner-lapse/README.md)

The expansion gives \(C^1\) initial fluid data in a neighborhood of the contact. To check the derivative, write \(c=\delta\cos\theta\), \(y_{\rm b}=(9+c^2)^{1/2}\), and \(g=c-y_{\rm b}-w\). On the open branch next to the contact,
\[
 -w'=\sqrt g\,Q_*(r,g),
\]
where \(Q_*\) is smooth and positive near \(r=g=0\). Indeed the exact constitutive row takes \(R(X(w')^2/36)-9=(2y_{\rm b}+g)g\), where \(R(0)=9\) and \(R'(0)>0\). The half-cycle equation gives \(g=r^2(G_*+O(r^2))\) with \(G_*>0\) and \(dg/dr=2G_*r+O(r^3)\). Differentiating the factored slope on the open branch gives \(d(-w')/dr\to\mu\). Reflection gives matching derivatives of the signed slope across \(\pi\). The signed fluid speed is \(v=-\sqrt X w'/(6\ell)\), with \(\ell=1+O((w')^2)\) a smooth function of \((w')^2\). Hence \(v\) is \(C^1\) there and, at \(x_*=\pi/N_{\rm wave}\),
\[
      v(0,x_*)=0,\qquad v_x(0,x_*)=-aH X\mu/6 .                    \tag{2}
\]
The rest density and proper particle density are smooth functions of \(v\) on the initial slice. The initial first metric variables are \(C^1\) in the same neighborhood since \(w\), and therefore \(y\), are \(C^1\). [Signed velocity and conformal initial data](https://github.com/the-omega-institute/trureturing-experiments/blob/ed47be01883cd577a6efa45a071cc2b530aff907/experiments/quantum-geometry/radiation-planar-areal-development/README.md)

## The contact in the curved development

Use the first-order marked conformal development with metric
\[
 ds^2=e^{2\alpha}(-d\tau^2+dx^2)+e^{2\beta}(e^{2\Gamma}dy^2+e^{-2\Gamma}dz^2).
\]
Write \(G=\alpha+2\beta\), \(\gamma=(1-v^2)^{-1/2}\) and \(D=e^G n\gamma\), where \(n\) is the proper particle density. Its conservation law is \(D_\tau+(vD)_x=0\). Initially \(e^G=V_0=a^3\), \(D=D_0>0\) is constant, and \(\alpha_\tau+2\beta_\tau=aHy\) on this flat-shape slice. This follows directly from \(\alpha_\tau=aH(y+2c)/3\) and \(\beta_\tau=aH(y-c)/3\). [Marked conformal development and conserved current](https://github.com/the-omega-institute/trureturing-experiments/blob/ccf55f39c340d243c8e70eab6ec5a6aab7d620ff/experiments/quantum-geometry/radiation-planar-marked-development/README.md) · [Conformal metric derivatives](https://github.com/the-omega-institute/trureturing-experiments/blob/ed47be01883cd577a6efa45a071cc2b530aff907/experiments/quantum-geometry/radiation-planar-areal-development/README.md)

Extend the local first-order \(C^1\) data with bounded derivatives, preserving a compact subluminal and nonvacuum range. The acoustic system is diagonal in its two Riemann invariants, and the first metric variables have constant-speed characteristic coordinates. Their sources are smooth algebraic functions of these variables. The local \(C^1\) characteristic construction applies to this diagonal system with sources. It solves transport equations with coefficients from the preceding iterate and uses a common short lifetime on which the first derivatives stay bounded. The material current is then a linear continuity equation in the resulting \(C^1\) velocity. Its characteristic solution is continuous in spacetime and differentiable along material paths. [One-dimensional classical characteristic theory](https://epubs.siam.org/doi/10.1137/1038063)

For agreement, let \(U=({\cal E},{\cal J})\) denote the acoustic conservative variables and use the entropy \(\eta(U)=-\rho^{3/4}\gamma\) with flux \(v\eta\). The effective entropy inequality of the marked solution is exactly its convex acoustic entropy inequality, since \(D e^{3\widehat\Sigma/4}=\rho^{3/4}\gamma\). Its source is \(\nabla\eta\cdot T=-(G_\tau+vG_x)\eta\), with \(T\) the acoustic source. To check strict convexity, use \(q=\log\rho\), \(j=\operatorname{artanh}v\), \(k=1/3\) and \(s=1/(1+k)\). With \(h=s\rho^{s-1}\gamma\), the acoustic entropy variables are \(h(-1,v)\). In \((dq,dj)\) the Hessian quadratic form is
\[
 h\rho\big((1-s)dq^2+2kv\,dq\,dj+(1+k)dj^2\big).
\]
The matrix determinant is \(k(1-kv^2)>0\). Thus the acoustic relative entropy against the classical state \(\bar U\) is equivalent to \(|U-\bar U|^2\) on the compact ranges under consideration. [Marked entropy inequality and source](https://github.com/the-omega-institute/trureturing-experiments/blob/ccf55f39c340d243c8e70eab6ec5a6aab7d620ff/experiments/quantum-geometry/radiation-planar-marked-development/README.md)

Add the quadratic energy of the difference of the first metric variables in their constant-speed characteristic coordinates. The relative acoustic flux is quadratic in \(U-\bar U\). The acoustic residual from testing with \(\nabla\eta(\bar U)\) consists of the classical-state derivative times the quadratic flux remainder and the relative source. For the latter the algebraic identity is
\[
  (\nabla\eta(U)-\nabla\eta(\bar U))\cdot (T-\bar T)
  +(\nabla\eta(U)-\nabla\eta(\bar U)-\nabla^2\eta(\bar U)(U-\bar U))
        \cdot\bar T .
\]
Both terms are bounded by the sum of the two relative energies by smoothness on the compact ranges. In the metric energy, constant-speed transport allows the quadratic chain rule along straight lines, and its relative source has the same bound. The total relative flux is bounded in modulus by a fixed multiple of the total relative energy. Integrating on a sufficiently fast inward cone with base in the common initial neighborhood and using Gronwall gives equality of the acoustic and first metric fields there. The metric potentials agree by time integration. On a smaller cone the weak \(D\) agrees with the characteristic solution because \(v\) is \(C^1\) and both solve the same linear continuity equation with the same initial \(D_0\). This argument applies to the periodic marked BV solution and is local to the opposite contact.

Along the classical fluid path from the contact, \(n\) has a continuous derivative given by the conserved current. At \(\tau=0,\ x=x_*\), the transport term involving \(v\) and \(\partial_\tau\log\gamma\) both vanish. Using (2) gives
\[
  \frac{1}{aH}\partial_\tau\log n(0,x_*)
    =\frac{X\mu}{6}-y_*
    =\frac{y_*}{2}\left(\sqrt{1+\tfrac23Xt_*(1+t_*)}-3\right)>0.
                                                                  \tag{3}
\]
For the last sign, \(27/5<y_*<11/2\), so \(Xt_*(1+t_*)>1800/121>12\). The same formula gives strict bounds \(81/100\) and \(77/80\) on either side of the rate in (3), as verified in the replay. The contact path \(x_c(\tau)\) is \(C^1\) with \(x_c(0)=x_*\), and for some \(c_0>0\) it satisfies \(n(\tau,x_c(\tau))\ge (D_0/V_0)(1+c_0\tau)\) on a short interval.

## A periodic volume obstruction

Let \(Z\) be the winding-one material label with \(Z(0,x)=x\). It satisfies \(Z_x=D/D_0\) and \(Z_\tau=-vD/D_0\). Near the classical contact path these equations have continuous coefficients. The material label on that path is \(Z_*=x_*\) at every time. Every positive-time graph \(\tau=f(Z)\) on the whole material circle reaches the contact path at \(Z_*\), independent of the graph's smoothness or reflection symmetry. Write \(x=x(\tau,Z)\), \(m=D_0/(e^G n\gamma)\). In this neighborhood \(x_\tau=v\) and \(x_Z=m\). On a spacelike Lipschitz graph the spatial volume density in \(dZ\,dy\,dz\) satisfies almost everywhere
\[
 V_{\rm graph}^2=e^{2G}\big(m^2+2mv f'-(1-v^2)(f')^2\big)
                    \le (D_0/n)^2.                               \tag{4}
\]
Maximizing the quadratic gives the last bound. At \((f(Z_*),Z_*)\) the continuous function \(D_0/n\) is strictly below \(V_0\). Continuity gives a whole graph interval of positive length with this property. If \(V_{\rm graph}\) equals a constant \(V\) almost everywhere, the same continuity and (4) give
\[
             V\le\frac{D_0}{n(f(Z_*),x_c(f(Z_*)))}
               \le\frac{V_0}{1+c_0 f(Z_*)}<V_0.
\]
This forbids a periodic foliation maintaining \(V_0\) or advancing to any \(V\ge V_0\). If a Lipschitz foliation with parameter \(s\) starts at \(f_0=0\) and has \(f_s(Z_*)\ge c_1 s\) with \(c_1>0\), the same inequality gives \(V_0-V(s)\ge c_2s\) for sufficiently small \(s\). For example, suppose its lapse is uniformly positive and its leaves stay uniformly spacelike near the contact label. The determinant of the longitudinal metric gives \(N=e^{\alpha+G}m\,\partial_s f_s/V_{\rm graph}\) there. The spacelike margin bounds \(V_{\rm graph}\) below and the other factors are bounded above, so \(\partial_s f_s\) has a positive lower bound almost everywhere in the contact neighborhood. Integrate in \(s\) and use continuity in \(Z\) to obtain the bound at \(Z_*\). The argument allows arbitrary changes of slope branch on the rest of the circle.

## Replay

The standard-library replay checks the pinned source digests and reruns the original strict corner certificate. It verifies the contact growth rate and the volume bound with exact rational inequalities. The proof above supplies the local weak–strong matching and the continuum obstruction.

~~~sh
python3 -B ch39-radiation-periodic-volume-growth.py
~~~
