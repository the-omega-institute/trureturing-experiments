# Continuous null extension of the positive-area homogeneous radiation endpoint

The homogeneous material-area solution with a finite positive transverse-area singularity has a continuous nondegenerate Lorentzian extension in null coordinates. The radiation curvature still diverges. A null geodesic reaches a compact horizon in finite affine parameter, with a nonintegrable Ricci contraction whose second affine integral is finite.

## Proper-time expansion

Use the exact homogeneous branch with constants \(\lambda,C,M^2>0\),
\[
 R=K(a-a_c),\quad K=C\lambda,\quad a_c>0,\quad
 b_x=\lambda^{3/2}R^{3/2}a^{-1/2},
 \qquad d\tau/da=3M^2\lambda^{3/2}\sqrt{aR}.
\]
[Homogeneous solution](https://github.com/the-omega-institute/trureturing-experiments/blob/ff40ce3cbaeef7153561a975871872c611345a4d/experiments/quantum-geometry/radiation-homogeneous-areal-boundary/README.md)

The spatial metric is \(b_x^2 dx^2+a^2(dy^2+dz^2)\), with x periodic of length \(L_x>0\). Write \(s=a-a_c>0\) and \(T=\tau-\tau_c\). Taylor expansion of the positive square root and integration give
\[
 T=2M^2\lambda^{3/2}\sqrt{Ka_c}\ s^{3/2}(1+O(s)),\qquad
 b_x=\lambda^{3/2}K^{3/2}a_c^{-1/2}s^{3/2}(1+O(s)).
\]
It follows, with \(\nu=K/(2M^2a_c)>0\), that \(b_x=\nu T(1+O(T^{2/3}))\). The factors multiplying these leading powers are smooth functions of s on a neighborhood of zero.

Introduce conformal time \(\eta\) by \(d\eta=dT/b_x\). Then
\[
 \eta=\nu^{-1}\log T+\eta_0+O(T^{2/3}).
\]
More explicitly \(d\eta/da=3M^2a/R=3M^2(a_c+s)/(Ks)\). Choose its additive constant so
\[
 \eta=\frac{3M^2a_c}{K}\log s+\frac{3M^2}{K}s .
\]
This gives the exact positive coordinate
\[
                  r=e^{2\nu\eta}=s^3 e^{3s/a_c}.             \tag{1}
\]
The longitudinal conformal metric is \(b_x^2(-d\eta^2+dx^2)\).

## Null coordinates and continuous extension

Set \(\phi=x+\eta\) with period \(L_x\). The exact four-dimensional metric for \(r>0\) is
\[
 g=\frac{b_x^2}{r}\left(r\,d\phi^2-\nu^{-1}d\phi\,dr\right)
                         +a^2(dy^2+dz^2).                    \tag{2}
\]
Here the component \(g_{\phi r}\) is \(-b_x^2/(2\nu r)\). The coefficient
\[
             F(r)=b_x^2/r
               =\frac{\lambda^3K^3}{a_c+s}e^{-3s/a_c}
\]
tends to \(F_0=\lambda^3K^3/a_c>0\).

The function \(r^{1/3}=s e^{s/a_c}\) has a smooth inverse near s=0 by the inverse function theorem. Thus both \(F(r)\) and \(a(r)^2\) approach positive finite limits with corrections \(O(r^{1/3})\). Their first derivatives for r>0 are \(O(r^{-2/3})\). The longitudinal determinant is exactly \(-F(r)^2/(4\nu^2)\). The signature remains Lorentzian at r=0. A local continuous extension is obtained, for example, by taking \(F=F_0\) and \(a=a_c\) for r≤0 in (2).

The periodic longitudinal vector \(\partial_\phi\) is null at the extension surface, with closed null orbits. With the stated extension, it is timelike for r<0. This is a geometric property of this particular extension on the periodic quotient. It leaves the original positive-trace homogeneous chart, whose trace variable R vanishes at r=0.

## Differentiability and curvature

On the positive side, \(a^2=a_c^2+2a_cs+O(s^2)\) and (1) gives \(s=r^{1/3}+O(r^{2/3})\). Thus the transverse coefficients have a nonzero \(r^{1/3}\) leading correction. In the displayed extension chart the metric has local Hölder regularity of order \(1/3\) across r=0. It belongs locally to \(W^{1,p}\) for \(1\le p<3/2\), using the derivative bound and bounded coefficients on the other side. It fails to belong to \(W^{1,p}\) for \(p\ge3/2\) in that chart, since \(d(a^2)/dr\) is asymptotic to \((2a_c/3)r^{-2/3}\). These regularity statements refer to the explicit null coordinates.

The rest density of the radiation is \(m_*/(\lambda^2a^2R^2)\), with \(m_*>0\). In the comoving rest sector its covariant velocity is
\[
                    U^\flat=-d\tau=-b_x\,dr/(2\nu r).
\]
The radial metric coefficient vanishes exactly. Hence the perfect-fluid stress component is
\[
              T_{rr}=\frac43\rho\,\frac{b_x^2}{4\nu^2r^2}.
\]
Equation (1) gives \(\rho\asymp r^{-2/3}\), \(b_x^2\asymp r\), and
\[
                            T_{rr}\asymp r^{-5/3}.           \tag{3}
\]
Here \(\asymp\) means upper and lower positive constant bounds on the ratio near zero. In particular this component is not locally integrable across the surface, even though the invariant volume density of (2) tends to a strictly positive finite value. The classical radiation tensor cannot be extended as a locally integrable tensor agreeing with it on the positive side of this chart.

## Null affine approach

A curve with \(\phi,y,z\) fixed and r varying is a null geodesic after affine reparametrization. Indeed it is an integral curve of the radial null vector, and from (2) the only nonzero Christoffel component \(\Gamma^\mu_{rr}\) is \(\Gamma^r_{rr}=F'/F\). For an affine parameter \(\ell\) increasing with r, its equation is \(d^2r/d\ell^2+(F'/F)(dr/d\ell)^2=0\), hence \(d\ell/dr\) is a positive constant multiple of F. The affine parameter distance to the horizon, \(\ell-\ell_c\), is comparable to r and tends to zero. This curve has an endpoint in the extension chart.

Write k for its tangent, with \(dr/d\ell\) bounded above and below by positive constants. The trace-free radiation Einstein equation and (3) yield
\[
                   R_{\mu\nu}k^\mu k^\nu
                           \asymp(\ell-\ell_c)^{-5/3}.
\]
Its integral from the endpoint to a fixed positive affine reading diverges, while
\(\int_{\ell_c}^{\ell_1}(\ell-\ell_c)R_{\mu\nu}k^\mu k^\nu\,d\ell\)
is finite. The latter is the corresponding double-integral criterion for this Ricci contraction. The extension follows from the explicit homogeneous geometry and does not determine the operator evolution of geometric observables through the horizon.

## Transverse Jacobi fields at the null horizon

Choose the affine normalization \(d\ell/dr=F(r)\) and put \(\xi=\ell-\ell_c\). The exact formulas give

\[
 F(r(s))\,r'(s)=3F_0s^2,\qquad
 \xi=F_0s^3,\qquad
 a=a_c+F_0^{-1/3}\xi^{1/3}.
\]

In particular

\[
 \frac{d^2a}{d\ell^2}
 =-\frac29 F_0^{-1/3}\xi^{-5/3}.
\]

The unit transverse vectors \(e_y=a^{-1}\partial_y\) and \(e_z=a^{-1}\partial_z\) are parallel along the radial null curve. Their screen tidal matrix is \(-(a''/a)I_2\) in the curvature convention \(R_{\mu\nu}k^\mu k^\nu=-2a''/a\). This follows directly from the warped metric with flat transverse metric and base coordinates \((\phi,r)\). Equivalently, the transverse translations \(\partial_y,\partial_z\) are Killing Jacobi fields along the geodesic, with screen components \(a\).

The transverse scalar Jacobi equation is \(J''-(a''/a)J=0\), with the independent solutions

\[
 J_1(\xi)=a(\xi),\qquad
 J_2(\xi)=a(\xi)\int_0^\xi \frac{ds}{a(s)^2}.
\]

The second solution follows by reduction of order, since the Wronskian equals one. As \(\xi\downarrow0\), \(J_1\to a_c\) and \(J_2=\xi/a_c+O(\xi^{4/3})\). In particular every transverse Jacobi field has a finite limit at the endpoint. Its derivative is of order \(\xi^{-2/3}\) with nonzero leading coefficient when its \(J_1\) component is nonzero. The Jacobi area of two independent screen translations has strictly positive limiting area \(a_c^2\). This gives a concrete finite-deformation comparison for the divergent tidal contraction without imposing differentiability of the geometric extension at the horizon.

## Obstruction from distributional null focusing

In the affine coordinate \(\xi=F_0s^3\) the metric on the positive side is

\[
 g=-\nu^{-1}d\phi\,d\xi+
      \xi\frac{a_c}{a(\xi)}d\phi^2+
                  a(\xi)^2(dy^2+dz^2).
\]

The radial null coordinate is affine and the transverse area radius is \(a\). Suppose a continuous positive radius agrees with this \(a\) for \(\xi>0\) and is defined on an open affine interval containing zero. Requiring the distributional null focusing inequality \(a''\le0\) on that interval would make the radius concave there. Indeed convolution with a nonnegative smooth approximate identity gives smooth functions with nonpositive second derivative on interior intervals, and these functions converge locally uniformly to the continuous radius. Concave functions on open intervals are locally Lipschitz. But the positive-side formula gives

\[
 \frac{a(\xi)-a(0)}{\xi}=F_0^{-1/3}\xi^{-2/3}
                         \longrightarrow+\infty .
\]

Consequently no such extension can satisfy the distributional focusing inequality in the affine null gauge. There is also a direct obstruction to a nonnegative distributional continuation of the smooth null Ricci component itself. Every nonnegative distribution is a locally finite positive Radon measure. Its restriction to \(\xi>0\) would have density \(-2a''/a\), of order \(\xi^{-5/3}\). This gives infinite mass in any compact neighborhood of zero, violating local finiteness. Defining a distributional Ricci tensor for an arbitrary continuous metric would require additional assumptions. Here the obstruction applies to a continuation of this specified smooth component. In particular, a locally integrable nonnegative null Ricci source in the reduced focusing equation would imply this inequality. This obstruction concerns the positive plane-symmetric radius and that affine equation, independently of the continuous spacetime extension in (2).

## Replay

The companion verifies the pinned homogeneous solution, the exact coordinate identity, radial null metric, Ricci power estimates, and the transverse Jacobi solutions.

~~~sh
python3 -B ch39-radiation-positive-area-null-extension.py
~~~
