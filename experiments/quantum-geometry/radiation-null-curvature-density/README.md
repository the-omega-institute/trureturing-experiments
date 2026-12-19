# Divergence and counterterm ambiguity of the positive-area null Einstein density

The continuous affine null extension of the homogeneous radiation solution lies outside the standard square-integrable-connection class of metrics with distributional curvature. In its fixed plane-symmetric affine chart, the null Einstein component and its density have opposite divergent signs under any locally uniformly convergent smooth metric approximation of that form. An explicit family of smooth radii shows that subtracting the leading divergent density supported at the null surface leaves an arbitrary finite delta contribution.

## The specified extension and standard curvature class

Use the positive-area endpoint metric in the affine coordinate \(\xi\),
\[
 g=-\nu^{-1}d\phi\,d\xi+F(\xi)d\phi^2+
                        a(\xi)^2(dy^2+dz^2),
 \quad
 a=a_c+d\,\xi_+^{1/3},\qquad F=\frac{a_c\xi}{a}.
\]
Here \(a_c,d,\nu>0\) and \(\xi_+=\max(\xi,0)\). The three tangent coordinates have fixed periods. This is the extension with \(a=a_c,F=\xi\) on the negative side, used for distributional scalar matching. [Exact affine null geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/f34c632c6c6c10294cb977d96df10918b6a0cba4/experiments/quantum-geometry/radiation-positive-area-null-extension/README.md) · [Distributional scalar matching](https://github.com/the-omega-institute/trureturing-experiments/blob/d2596e049d97d60bfc062309906bf255b4363bb7/experiments/quantum-geometry/radiation-null-horizon-scalar-matching/README.md)

The metric determinant is \(-a^4/(4\nu^2)\). On a compact neighborhood of zero, the metric and its inverse are bounded and the determinant stays away from zero. The weak radius derivative is \(a'=d\xi^{-2/3}/3\) for \(\xi>0\), and zero for \(\xi<0\). Consequently the transverse coefficient \(g_{yy}=a^2\) has first weak derivative of size \(\xi^{-2/3}\). It belongs to \(W^{1,p}_{\rm loc}\) for \(1\le p<3/2\), but fails this condition for \(p\ge3/2\). The same local upper regularity applies to all the metric coefficients.

The regular metric class of Geroch and Traschen requires bounded metric and inverse coefficients and locally square-integrable first weak derivatives. LeFloch and Mardare give a coordinate-free version in Proposition 4.4 of their distributional curvature paper, where a locally \(H^1\), locally bounded, uniformly nondegenerate metric induces a locally \(L^2\) connection and distributional curvature. Their Theorems 3.5 and 4.6 establish distributional curvature stability in strong \(L^2\) connection and strong \(H^1\) metric convergence, with the stated inverse-metric assumption in Theorem 4.6. [Geroch–Traschen, Physical Review D 36, 1017](https://doi.org/10.1103/PhysRevD.36.1017) · [LeFloch–Mardare, arXiv:0712.0122](https://arxiv.org/abs/0712.0122)

The present continuous extension does not satisfy those curvature hypotheses. Indeed even the ordinary connection coefficient \(\Gamma^y_{\xi y}=a'/a\) fails local square integrability. The failure below of the smooth-curvature limit is a further explicit property in this particular affine-null chart.

## Exact null component for every smooth radius

Consider an arbitrary smooth positive radius \(a_\epsilon(\xi)>0\) and smooth \(F_\epsilon(\xi)\), and the smooth metric
\[
 g_\epsilon=-\nu^{-1}d\phi\,d\xi+F_\epsilon d\phi^2+
                         a_\epsilon^2(dy^2+dz^2).
\]
The following identities hold for every choice of these two functions. The inverse metric has \(g_\epsilon^{\xi\phi}=-2\nu\), \(g_\epsilon^{\xi\xi}=-4\nu^2F_\epsilon\), \(g_\epsilon^{\phi\phi}=0\), with inverse transverse coefficients \(a_\epsilon^{-2}\). Also every \(\Gamma^\mu_{\xi\xi}=0\), since \(g_{\xi\xi}=0\) and \(g_{\xi\mu}\) are constant. The matrix \((\Gamma^\mu_{\xi\alpha})_{\mu,\alpha}\) has diagonal entries \(0,0,a_\epsilon'/a_\epsilon,a_\epsilon'/a_\epsilon\) in the \((\phi,\xi,y,z)\) coordinates. Its only possible off-diagonal entry is \(\Gamma^\xi_{\xi\phi}=-\nu F_\epsilon'\).

Thus \(\Gamma^\mu_{\xi\mu}=2a_\epsilon'/a_\epsilon\), and \(\Gamma^\mu_{\xi\alpha}\Gamma^\alpha_{\xi\mu}=2(a_\epsilon'/a_\epsilon)^2\). The Ricci convention used in the predecessor is the one in which the null focusing term is
\[
    R_{\xi\xi}[g_\epsilon]
     =-\partial_\xi\Gamma^\mu_{\xi\mu}
                  -\Gamma^\mu_{\xi\alpha}\Gamma^\alpha_{\xi\mu}
     =-2a_\epsilon''/a_\epsilon .
\]
Since \(g_{\epsilon,\xi\xi}=0\), the Einstein component equals this Ricci component. Its density and the unweighted component have the exact decompositions
\[
 \begin{aligned}
 \sqrt{|\det g_\epsilon|}\,G_{\xi\xi}[g_\epsilon]
     &= -\frac{1}{2\nu}(a_\epsilon^2)''
                       +\frac1{\nu}(a_\epsilon')^2,\\
 G_{\xi\xi}[g_\epsilon]
     &= -2(\log a_\epsilon)''
                       -2(a_\epsilon'/a_\epsilon)^2 .
 \end{aligned}                                                    \tag{1}
\]
Both follow by differentiating the two displayed nonlinear functions of the radius. In particular the null density contains a positive first-derivative square in addition to the total derivative.

## Universal divergence within the smooth affine-null approximations

Suppose \(a_\epsilon\to a\) locally uniformly, with smooth \(a_\epsilon>0\). The inverse radii are then locally uniformly bounded near the null surface, and \(\log a_\epsilon\) and \(a_\epsilon^2\) converge locally uniformly to the respective functions of \(a\). Thus the total derivative terms in (1) have limits as distributions.

However, on every open interval \(I\) containing zero,
\[
                        \int_I |a_\epsilon'|^2\,d\xi
                                     \longrightarrow+\infty.   \tag{2}
\]
If a subsequence had bounded integrals, local uniform convergence would bound its \(L^2\) norms on any compact subinterval of \(I\) containing zero. Weak compactness of bounded sets in \(H^1\) would imply that the uniform limit on that subinterval belongs to \(H^1\). This contradicts the explicit weak derivative \(d\xi^{-2/3}/3\) of the limiting radius. The same argument applied to \(\log a_\epsilon\), which converges uniformly on compact subsets to \(\log a\), proves divergence of the integral of \((a_\epsilon'/a_\epsilon)^2\).

Let \(\varphi\) be any nonnegative smooth compactly supported test on a neighborhood of the null surface which is strictly positive there. Its product with each nonnegative square in (1) has divergent integral by (2), using a smaller interval where \(\varphi\) has a positive lower bound. For the tensor component tests in four dimensions, one may take a test depending only on \(\xi\) and integrate over the compact tangent torus. Its fixed torus coordinate volume is a common positive factor. We obtain
\[
 \begin{aligned}
 \left\langle \sqrt{|\det g_\epsilon|}\,
                G_{\xi\xi}[g_\epsilon],\varphi\right\rangle
                  &\longrightarrow+\infty,\\
 \left\langle G_{\xi\xi}[g_\epsilon],\varphi\right\rangle
                  &\longrightarrow-\infty .
 \end{aligned}                                                    \tag{3}
\]
These limits hold independently of the choice of the smooth \(F_\epsilon\). One may additionally impose \(F_\epsilon\to F\) locally uniformly, so that the entire metric and its inverse converge locally uniformly and remain nondegenerate. No unsubtracted distributional limit of the null Einstein density or component exists in this class of smooth geometry approximations.

The physical positive-side radiation obeys the smooth Einstein equation there. In particular \(R_{\xi\xi}=-2a''/a=4d\xi^{-5/3}/(9a)\) for \(\xi>0\). Its positive matter source and density have infinite mass in every neighborhood of the null surface. A nonnegative distribution is a locally finite positive measure. Therefore a nonnegative distributional matter source agreeing with this component or density on the positive side cannot extend it across zero. This agrees with the prior distributional focusing obstruction. The divergence in (3) additionally tests the metric's own nonlinear curvature under smoothing without assuming positivity of the approximating curvature.

## Finite part and a residual surface term

One can describe explicitly what a curvature-density subtraction would have to specify. Fix a smooth nonnegative function \(H(z)\) such that \(H(z)=0\) for \(z\le-1\) and \(H(z)=z^{1/3}\) for \(z\ge1\). For example interpolate using a smooth cutoff that vanishes for \(z\le1/4\) and equals one for \(z\ge3/4\), multiplied by \(z^{1/3}\) on \(z>0\). Let
\[
 \begin{aligned}
 a_\epsilon(\xi)&=a_c+d\epsilon^{1/3}H(\xi/\epsilon),\\
 F_\epsilon(\xi)&=a_c\xi/a_\epsilon(\xi),\qquad
 M_H=\int_{\mathbb R}H'(z)^2\,dz .
 \end{aligned}
\]
The last integral is finite and positive, since the only infinite tail is \(H'(z)^2=z^{-4/3}/9\) for \(z\ge1\). These smooth metrics are positive-radius, nondegenerate and agree with the target metric outside \([-\epsilon,\epsilon]\). They converge locally uniformly. For \(1\le p<3/2\) they also converge locally in \(W^{1,p}\): on the shrinking interval the derivative norms to power \(p\) are \(O(\epsilon^{1-2p/3})\), for the limiting profile and the smoothing. The coefficients \(F_\epsilon\) and transverse squares inherit this convergence from the positive radius bounds.

The derivative square is \(d^2\epsilon^{-4/3}H'(\xi/\epsilon)^2\). For every \(\varphi\in C_c^\infty(\mathbb R)\),
\[
 \left\langle (a_\epsilon')^2-
                       d^2\epsilon^{-1/3}M_H\delta_0,\varphi\right\rangle
    =d^2\epsilon^{-1/3}\int_{\mathbb R}
       H'(z)^2[\varphi(\epsilon z)-\varphi(0)]\,dz .
\]
On the bounded transition region \(|z|\le1\) this tends to zero, by the mean value estimate on the bracket, giving a factor \(\epsilon^{2/3}\). On \(z\ge1\), substitute \(\xi=\epsilon z\); the expression becomes
\[
               \frac{d^2}{9}\int_\epsilon^\infty
                       \xi^{-4/3}[\varphi(\xi)-\varphi(0)]d\xi .
\]
The integral converges absolutely at zero and infinity when its lower endpoint is replaced by zero. Denote the resulting finite-part distribution by
\[
          \left\langle D,\varphi\right\rangle
                   =\int_0^\infty
                        \xi^{-4/3}[\varphi(\xi)-\varphi(0)]\,d\xi .
\]
This fixes a particular subtraction convention. Formula (1) gives
\[
 \sqrt{|\det g_\epsilon|}G_{\xi\xi}[g_\epsilon]
       -\frac{d^2M_H}{\nu\epsilon^{1/3}}\delta_0
      \ \longrightarrow\
                  -\frac1{2\nu}(a^2)''
                          +\frac{d^2}{9\nu}D
                        \quad\text{in distributions}.            \tag{4}
\]
The finite part has the correct classical density on \(\xi>0\).

Now fix a smooth real function \(r(z)\) supported strictly inside \((1,2)\) with \(\int H' r'\,dz\ne0\). A nonnegative nonzero bump has this property because \(H''(z)=-2z^{-5/3}/9<0\) there, and integration by parts gives \(\int H' r'=-\int H'' r>0\). For each fixed real parameter \(\lambda\) choose instead
\[
        a_{\epsilon,\lambda}(\xi)=a_\epsilon(\xi)
                               +\lambda\epsilon^{2/3}r(\xi/\epsilon),
                  \qquad F_{\epsilon,\lambda}=a_c\xi/a_{\epsilon,\lambda}.
\]
This agrees with the target metric outside \([-2\epsilon,2\epsilon]\), stays positive-radius for all sufficiently small \(\epsilon\), and has the same local uniform and \(W^{1,p<3/2}\) limit. The derivative square differs by
\[
 (a_{\epsilon,\lambda}')^2-(a_\epsilon')^2
   =2d\lambda\epsilon^{-1}H'(\xi/\epsilon)r'(\xi/\epsilon)
                 +\lambda^2\epsilon^{-2/3}r'(\xi/\epsilon)^2 .
\]
The first term converges to \(2d\lambda(\int H'r')\delta_0\) in distributions by a change of variable and compact support. The second vanishes in \(L^1\) by the factor \(\epsilon^{1/3}\) after integration. Also the total derivative in the density of (1) has the same limit as in (4), by the uniform radius convergence. It follows that the same leading divergent counterterm in (4), with exactly the same \(M_H\), leaves the limit
\[
       -\frac1{2\nu}(a^2)''
       +\frac{d^2}{9\nu}D
       +\frac{2d\lambda}{\nu}
                       \left(\int_{\mathbb R} H' r'\,dz\right)\delta_0 .
                                                                    \tag{5}
\]
Varying \(\lambda\) produces every real coefficient of the last surface measure. Thus a leading-divergence subtraction, even with fixed \(H\), exterior metric and affine-null normalization, is insufficient to select the finite null Einstein density. The example selects a family of finite-part distributions in that fixed chart. Additional assumptions on the smoothing, subtraction or matter source are required to choose one.

These conclusions concern the explicit homogeneous extension and its specified smooth plane-symmetric regularizations. They establish failure of the standard curvature regularity, the absence of an unsubtracted distributional curvature density limit in this class, and a concrete finite counterterm ambiguity. The earlier scalar transmission theorem uses a linear conservative current on the fixed continuous metric and does not supply the nonlinear distributional Einstein–Euler equations. [Scalar current matching](https://github.com/the-omega-institute/trureturing-experiments/blob/d2596e049d97d60bfc062309906bf255b4363bb7/experiments/quantum-geometry/radiation-null-horizon-scalar-matching/README.md)

## Replay

The companion checks the pinned geometry and scalar matching sources, the Ricci and density formulas on smooth radii, and the explicit finite-part identity for a family of smooth transition profiles. It tests the leading divergence and the finite delta ambiguity under a subleading radius perturbation. The approximation theorem (2)–(3) follows from the weak compactness argument. The numerical diagnostic pairs the derivative-square contribution to the density with the exponentially decaying function \(e^{-\xi}\) on its positive support. For \(d=0.7,\nu=1.3\), the pairing grows from 4.8442 at \(\epsilon=10^{-2}\) to 108.2948 at \(\epsilon=10^{-6}\). Subtracting the specified divergent coefficient gives a finite-part error below \(4.36\times10^{-5}\) at the latter scale. The replay checks the explicit remainder bound for both positive and negative finite shifts.

Run with Python 3 and mpmath installed. From the experiment directory:

```sh
python3 ch39-radiation-null-curvature-density.py
```

For a detached copy of the experiment, pass `--sources` with the path to `experiments/quantum-geometry` containing both pinned source files.
