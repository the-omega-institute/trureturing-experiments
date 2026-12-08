# Standing tensor radiation sources homogeneous shear

Use the regular pure marked ADM radiation model on the \(2\pi\)-periodic coordinate three-torus. Keep the material density positive and constant, choose the homogeneous volume as clock, and use the expanding trace branch. Fix an instantaneous volume \(V=a^3\) and Hubble rate \(h>0\) at the reference. Here \(M=M_P\), \({\cal V}=(2\pi)^3\), \(T=\gamma_{ij}\pi^{ij}\), and \(T_0=-3M^2 Vh\). The conformal Hamiltonian is \(-2ah\int T\). [Regular trace graph](https://github.com/the-omega-institute/trureturing-experiments/blob/46c185e1d2ea161d5168364429c26a82e7739e17/experiments/quantum-geometry/classical-trace-graph/README.md) · [Fourth-degree marked Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md)

Let \(D=\operatorname{diag}(-2,1,1)\), \(Q=\operatorname{diag}(0,1,-1)\), and take the exact logarithmic shape and canonical momentum on one slice to be
\[
 S(x)=\beta D+\varepsilon f(x^1)Q,\qquad P=0 ,
\]
where \(f\) is a nonconstant smooth even periodic function of one variable. The homogeneous trace-free coordinate is \(\beta\) and the wave is transverse and trace-free relative to its spatial axis. The tensors commute, so the exact induced metric is diagonal:
\[
 \gamma=a^2\operatorname{diag}\!\bigl(e^{-2\beta},
                      e^{\beta+\varepsilon f(x^1)},e^{\beta-\varepsilon f(x^1)}\bigr).
\]
It has homogeneous coordinate volume density \(a^3\) and sits in the fixed scalar and tensor configuration section with vanishing vector shape. Since \(P=0\), the mixed trace-free momentum is zero. The spatial momentum row is \(C_{\mathrm{grav}}=-(2/3)dT\). The material circulation \(C_{\mathrm{grav}}/D_0\) is exact, including its periods, and no vector momentum correction is needed on this family. [Canonical circulation condition](https://github.com/the-omega-institute/trureturing-experiments/pull/2253)

## The exact curvature and small-amplitude trace

For a diagonal warped metric \(A^2 dx^2+B(x)^2dy^2+C(x)^2dz^2\) with \(A\) constant, the coordinate scalar curvature is
\[
 R=-2A^{-2}\left(\frac{B''}{B}+\frac{C''}{C}+\frac{B'C'}{BC}\right).
\]
Here \(B'/B=\varepsilon f'/2=-C'/C\). Consequently
\[
 R=-\frac{e^{2\beta}\varepsilon^2}{2a^2}(f')^2 .
\]
The pressure involves \(S_{\mathrm{mom}}=(4/9)a^{-2}e^{2\beta}(T')^2\). Indeed the small trace solution depends only on \(x^1\) by uniqueness and invariance under translations in the other two directions. At \(\varepsilon=0\) it is the constant \(T_0\) for every small \(\beta\). The regular trace equation is
\[
 -\frac{T^2}{3M^2V}-\frac{M^2V}{2}R
       +{\cal E}(S_{\mathrm{mom}})=0,\qquad {\cal E}(0)=3M^2 Vh^2.
\]
Its derivative in \(T\) at the reference is \(2h\), and the derivative in \(dT\) vanishes. The equation and its unique small branch are even in \(\varepsilon\). The leading trace response is
\[
 T=T_0+\varepsilon^2 T_2+O(\varepsilon^4),\qquad
 T_2=-\frac{M^2V}{8ha^2}e^{2\beta}(f')^2 .
\]

To control the derivative with respect to \(\beta\), the characteristic graph construction can be made jointly differentiable in the two small parameters. Write the local root as \(u=F(x,p;\beta,\varepsilon)\), where \(u=T-T_0\) and \(p=du\). In the characteristic equations \(\dot x=-F_p,\ \dot p=F_x-p\), use \(\beta,\varepsilon\) as passive base variables with zero velocity. Introduce dimensionless periodic labels for the two parameters, and express each physical parameter as a small fixed scale times a smooth periodic function equal to the local coordinate near the origin. The extended characteristic vector field is arbitrarily close in any fixed required finite \(C^m\) norm to the reference one as this scale tends to zero. The local rescaling is invertible at every positive scale. The reference graph over the enlarged compact base is normally attracting with unit rate and the reference tangent flow is the identity. The same normal-hyperbolicity argument yields a joint finite-\(C^m\) invariant graph. For each parameter value, the original trace reconstruction and uniqueness then identify that graph with the small solution. Choosing \(m\ge5\) justifies the expansion and the \(O(\varepsilon^4)\) remainder after one \(\beta\) derivative. [Characteristic trace construction](https://github.com/the-omega-institute/trureturing-experiments/blob/46c185e1d2ea161d5168364429c26a82e7739e17/experiments/quantum-geometry/classical-trace-graph/README.md)

## The homogeneous momentum source

The conformal Hamiltonian contains
\[
 H_\eta(\beta,\varepsilon,0)
  = -2ah\,{\cal V}T_0
      +\frac{M^2a^2}{4}\,e^{2\beta}\varepsilon^2
                     \int_{\mathbb T^3}(f')^2\,d^3x
      +O(\varepsilon^4).
\]
The momentum paired with \(\beta\) is \(\Pi_\beta=\int P:D\) on this direction, by the logarithmic canonical one-form. The other homogeneous shear coordinates can be held fixed in a linear basis containing \(D\). In a smooth Hamiltonian development through these data,
\[
 \left.\frac{d\Pi_\beta}{d\eta}\right|_{\beta=0,\,P=0}
 =-\frac{M^2a^2}{2}\varepsilon^2\int_{\mathbb T^3}(f')^2\,d^3x+O(\varepsilon^4).
\]
This is strictly negative for all sufficiently small nonzero \(\varepsilon\). The same force is obtained on the zero-circulation quotient section because variation in this constant shape direction preserves the exact circulation condition throughout the displayed family. The zero-homogeneous-shear submanifold therefore fails the classical dynamical tangency test even with a single standing transverse tensor and vanishing initial shape momentum. An interacting quantization coupling the homogeneous shear sector to the nonzero modes remains open.

## Replay

    python3 -B ch39-marked-radiation-homogeneous-shear.py

The standalone replay independently contracts the diagonal metric's Christoffel symbols and verifies the curvature formula at finite amplitudes. It computes the exact mean trace coefficients for \(f=\cos x^1\) at unit background and checks the residual at successive amplitudes with the unexpanded radiation energy. In these units the mean conformal Hamiltonian coefficients at \(\beta=0\) are \(1/8\) at quadratic order and \(-7/4608\) at quartic order. Their \(\beta\) derivatives are \(1/4\) and \(-1/192\), respectively.
