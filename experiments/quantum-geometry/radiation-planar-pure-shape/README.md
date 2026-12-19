# Exact planar traces along pure shape and small momentum

Every smooth even periodic planar shape admits a unique strictly negative Lipschitz viscosity trace at zero trace-free momentum, at any positive reference scale and any finite amplitude. The same holds in a quantitative neighborhood of zero momentum, uniformly on bounded sets of shapes. In the four-standing canonical phase space this gives a continuous path of exact negative traces from the homogeneous state to each high-amplitude critical ray. The path can pass through data that force a reflection corner.

## A barrier from the exact pressure law

Write \(w=r-y\), where \(y=-\widehat T>0\) and
\[
 r=p-\tfrac32\int_0^\theta p u',\qquad
 S=\sqrt X e^{-u},\qquad
 V=p^2+S^2\left(\tfrac{21}{4}(u')^2-3u''\right).
\]
As usual \(u,p\) are smooth, even and periodic. Parity gives \(\int_0^{2\pi}pu'=0\), so \(r\) is periodic. The viscosity equation is
\[
 V+R(z_p)-(r-w)^2=0,\qquad
 z_p=S^2(w')^2/36,\qquad
 R(z_p)=12\ell-3\ell^{-2},\quad z_p=\ell^2-\ell^{-1},\quad\ell\ge1 .
\]
The constitutive law has a positive remainder above its linear speed bound:
\[
 R(z_p)-12\sqrt{z_p}\ge3\ell^{-2}\ge\frac{3}{1+z_p}.
\]
Indeed \(\sqrt{\ell^2-\ell^{-1}}\le\ell-\tfrac12\ell^{-2}\) by concavity of the square root, and \(\ell^2=z_p+\ell^{-1}\le z_p+1\). [Exact curved planar constraint](https://github.com/the-omega-institute/trureturing-experiments/pull/2407)

Set \(Y_0=\frac32 S|u'|\), and take
\[
 \overline y=p+Y_0+\varepsilon,\qquad \overline w=r-\overline y .
\]
For \(u'\ne0\) put \(d=\operatorname{sgn}(u')\). Differentiation gives
\[
 2S d\,Y_0'=3S^2(u''-(u')^2),\qquad
 2S d(-\overline w') = 3S^2(u''-(u')^2)+2pY_0 .
\]
It follows that \(V+2S d(-\overline w')-(p+Y_0)^2=0\). The exact supersolution residual is bounded below by
\[
 R(S^2(\overline w')^2/36)-12\sqrt{S^2(\overline w')^2/36}
                   -2\varepsilon(p+Y_0)-\varepsilon^2 .
\]
At a simple zero of \(u'\), the smooth part \(r-p\) has derivative zero and \(\overline w\) has a downward corner. Its left derivative is \(\frac32 S|u''|\) and its right derivative is the negative of that value. No smooth lower test exists there. At a zero with \(u''=0\), the derivative of \(|u'|\) exists and is zero, by differentiability of \(u'\) at the zero. This includes accumulation points of zeros. The derivative of \(\overline w\) is zero there, and for the only possible lower test derivative the residual is \(9-2\varepsilon p-\varepsilon^2\).

Fix upper bounds for \(\|u\|_{C^2}\) and \(\|p\|_\infty\) and a compact positive interval for \(X\). The squared slope \(S^2(\overline w')^2/36\) in the preceding calculation has a uniform upper bound \(Z_*\), since \(\overline w'\) contains \(p u'\) and \(Y_0'\). This bound requires no derivative bound on \(p\). We also have a uniform upper bound \(M_*\) on \(|p+Y_0|\). Choose \(0<\varepsilon\le1\) so small that \(2\varepsilon M_*+\varepsilon^2<3/(1+Z_*)\). Provided \(p+Y_0\ge-\varepsilon/2\), the barrier has \(\overline y\ge\varepsilon/2\) and is a viscosity supersolution. In particular it works for pure shape at every finite amplitude, and for all smooth momenta of supremum norm at most \(\varepsilon/2\) within the uniform bounds.

Use the proper extension of \(y^2\) below \(\varepsilon/2\). At each fixed input the pressure is coercive and constant lower and upper barriers exist because the extended nonlinearity is increasing onto the real line. The monotone periodic grid gives a Lipschitz solution of the extended equation. Comparison with \(\overline w\) gives \(w\le\overline w\) and hence \(y\ge\varepsilon/2\). The extension then agrees with the exact scalar equation. Comparison with a common proper extension below the minimum of any two positive magnitudes gives uniqueness. Reflection symmetry follows by uniqueness. On finite-dimensional compact neighborhoods within this admissible set the trace varies continuously in the uniform norm. The constant barriers and coercivity give a common Lipschitz bound on each such neighborhood, and the coefficient comparison uses that bound and the strict properness constant. [Periodic grid and coefficient comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/2407)

## Connection to the four-standing cones

Fix one normalized critical direction \((U,P)\) and a positive compact \(X\)-interval near the first threshold. From homogeneous data take the path \(u=bU,\ p=0\) up to any chosen finite \(b=b_*\). The barrier proves existence along this entire path, including a neighborhood of it in finite-mode coefficients. Choose \(b_*\) large enough for the uniform high-amplitude exact comparison on shape \(U\) and on the compact normalized momentum family \(\lambda P\), \(0\le\lambda\le1\). The large-amplitude comparison is uniform on this family. Its core and taper estimates use the same shape and have only momentum-dependent errors bounded by polynomials in \(b_*\) divided by exponentially growing factors. Its exterior curvature sign is independent of \(P\), and the \(p^2\) term is nonnegative. At \(u=b_*U\) vary \(p=b_*\lambda P\). This second path and a finite-mode neighborhood of it admit the exact periodic negative trace. At its far end one reaches the large-amplitude agreeing cone. Both trace families match on their overlap by uniqueness, so the entire path carries a continuous exact trace. The strict shape bounds and compactness give an open connected neighborhood containing the path and part of the cone on which the trace remains admissible. [Large-amplitude periodic trace](https://github.com/the-omega-institute/trureturing-experiments/blob/daaaff818a04c031dc319d10dfe0ab5f52a140e0/experiments/quantum-geometry/radiation-four-standing-periodic-trace/README.md)

For example, pure shape \(u=a\cos\theta\), \(p=0\), gives \(V(\pi)+9=9-3Xa e^{2a}\). When this is negative the unique even viscosity trace has a downward corner in \(w\), by the local reflection classification. At \(X=a=1\) the inequality follows from \(e^2>3\). Thus the pathwise existence statement reaches a reflection obstruction at strictly finite amplitude. [Reflection corner and lapse](https://github.com/the-omega-institute/trureturing-experiments/blob/6eac954e87377024386d1aba8e2e33e41fad3fa5/experiments/quantum-geometry/radiation-four-standing-weak-reflection/README.md)

## Replay

The standard-library replay checks the exact signed-slope cancellation, the lower constitutive margin and the two reflection cases. The periodic comparison proves existence and uniqueness.

`python3 ch39-radiation-planar-pure-shape.py`
