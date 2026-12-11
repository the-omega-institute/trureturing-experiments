# Exact trace cancellation and contracted Bianchi obstruction at the affine null endpoint

The continuous positive-area null extension has a vanishing scalar curvature density in a natural family of smooth approximations, although its null Einstein component density diverges. The full component calculation also determines which of its other component densities converge in the controlled smoothings. A pure delta subtraction of the divergent null density violates the contracted Bianchi identity at the regularized metric. We derive the conservation restriction on general transverse-isotropic trace-free surface counterterms in that setting.

## The smooth normalized ansatz

Use the fixed affine coordinates \((\phi,\xi,y,z)\) and constants \(a_c,d,\nu>0\) of the positive-area endpoint. For any smooth positive function \(a(\xi)\), consider
\[
 g=-\nu^{-1}d\phi\,d\xi+F\,d\phi^2+a^2(dy^2+dz^2),
 \qquad F=\frac{a_c\xi}{a} .
\]
The limiting radius is \(a_*(\xi)=a_c+d\xi_+^{1/3}\). The tangent coordinates are periodic. The determinant and inverse normal block are
\[
 \sqrt{|g|}=\frac{a^2}{2\nu},\qquad
 (g^{ij})_{i,j=\phi,\xi}=
  \begin{pmatrix}0&-2\nu\\-2\nu&-4\nu^2F\end{pmatrix}.
\]
We use the curvature convention of the exact endpoint construction. Smooth radius approximations that converge locally uniformly to \(a_*\) retain a uniformly nondegenerate metric on compact sets. The null density divergence and explicit finite delta ambiguity for this family were proved in the preceding experiment. [Positive-area null extension](https://github.com/the-omega-institute/trureturing-experiments/blob/f34c632c6c6c10294cb977d96df10918b6a0cba4/experiments/quantum-geometry/radiation-positive-area-null-extension/README.md) · [Null Einstein density](https://github.com/the-omega-institute/trureturing-experiments/blob/9317ecbdb1878d4d35ff6ffbb31afad2a4c07222/experiments/quantum-geometry/radiation-null-curvature-density/README.md)

Write \(h=-\nu^{-1}d\phi\,d\xi+F\,d\phi^2\) for the base Lorentzian metric and use primes for \(\xi\) derivatives. The base Christoffel symbols that can be nonzero are
\[
 \Gamma^\phi_{\phi\phi}=\nu F',\quad
 \Gamma^\xi_{\phi\phi}=2\nu^2 FF',\quad
 \Gamma^\xi_{\xi\phi}=\Gamma^\xi_{\phi\xi}=-\nu F'.
\]
Direct contraction gives \(R[h]=4\nu^2F''\). For the radius function,
\[
 |\nabla^ha|_h^2=-4\nu^2F(a')^2,\qquad
 \Delta_h a=-4\nu^2(Fa')'.
\]
The curvature of the full metric follows from the connection rows
\(\Gamma^i_{ab}=-a(\nabla^h a)^i\delta_{ab}\) and
\(\Gamma^a_{ib}=a^{-1}(\partial_i a)\delta^a_b\), where \(i,j\) are base indices and \(a,b\) here denote transverse indices. They give
\[
 \begin{aligned}
  R_{ij}[g]&=\tfrac12R[h]h_{ij}-2a^{-1}(\nabla^h)^2_{ij}a,\\
  R_{ab}[g]&=-(a\Delta_h a+|\nabla^h a|_h^2)\delta_{ab},\\
  R[g]&=R[h]-4a^{-1}\Delta_h a-2a^{-2}|\nabla^h a|_h^2 .
 \end{aligned}
\]
In these formulas the radius is the scalar \(a(\xi)\). In particular the scalar curvature density is
\[
 \sqrt{|g|}R[g]=2\nu a^2F''+8\nu a(Fa')'+4\nu F(a')^2.
\]
Substitute the exact normalized relation for \(F\). Its derivatives are
\[
 F'=\frac{a_c}{a}-\frac{a_c\xi a'}{a^2},\qquad
 F''=-\frac{2a_ca'}{a^2}-\frac{a_c\xi a''}{a^2}
                   +\frac{2a_c\xi(a')^2}{a^3}.
\]
The first-derivative squares cancel and the result is an exact total derivative:
\[
 \boxed{\sqrt{|g|}R[g]=2\nu a_c(2a'+3\xi a'')
                      =2\nu a_c(3\xi a'-a)'.}                 \tag{1}
\]

## Scalar curvature limit and reduced action

For every sequence of smooth positive radii \(a_\epsilon\to a_*\) locally uniformly, (1) converges distributionally by continuity of multiplication by \(\xi\) and differentiation on distributions. The distributional identity \(\xi a_*'=d\xi_+^{1/3}/3\) yields \(3\xi a_*'-a_*=-a_c\). Hence the scalar curvature density tends to zero. This uses uniform radius convergence alone in the normalized metric ansatz. No unrestricted inference about the product of a limiting inverse metric and a limiting Ricci distribution is required.

The same identity shows that the Einstein–Hilbert action restricted to this ansatz on a finite \(\xi\) interval is a boundary expression. Per unit tangent coordinate volume, the integral of \(\sqrt{|g|}R\) equals \(2\nu a_c[3\xi a'-a]\) at the two endpoints. Its first variation under smooth compactly supported radius variations vanishes identically, regardless of the null component of Einstein's equation. This restricted action therefore does not impose the null equation. It is possible to lose a field equation by imposing this particular metric relation before taking the variation.

For comparison, the unweighted null Einstein component is \(G_{\xi\xi}=-2a''/a\). For any real \(s\ne0\), an elementary chain rule gives
\[
 a^s G_{\xi\xi}=-\frac{2}{s}(a^s)''+2(s-1)a^{s-2}(a')^2 .       \tag{2}
\]
Under locally uniform positive radius approximations, the first term converges as a distribution. On compact neighborhoods of the surface the weight \(a^{s-2}\) is uniformly bounded above and below by positive constants. The integral of the derivative square diverges there by the weak \(H^1\) compactness argument of the predecessor. Thus only \(s=1\) has a convergent null weighted component among these powers. The case \(s=0\) is the logarithmic decomposition in the predecessor and also diverges. The convergent \(aG_{\xi\xi}=-2a''\) cannot be read as a locally finite nonnegative null matter source, because its restriction to \(\xi>0\) already has infinite mass near zero.

## The full smooth Einstein density

Set \(D_{\mu\nu}=\sqrt{|g|}G_{\mu\nu}\). The same contraction formulas give the only possibly nonzero components
\[
 \boxed{\begin{aligned}
 D_{\xi\xi}&=-aa''/\nu,\\
 D_{\phi\xi}=D_{\xi\phi}&=a_c(a'+2\xi a''),\\
 D_{\phi\phi}&=-2\nu F D_{\phi\xi},\\
 D_{yy}=D_{zz}&=-\nu a_c\xi a^2 a'' .
 \end{aligned}}                                                   \tag{3}
\]
For example the base Einstein block follows by substituting
\[
 G_{ij}=-2a^{-1}(\nabla^h)^2_{ij}a+
       h_{ij}\left(2a^{-1}\Delta_ha+a^{-2}|\nabla^h a|^2_h\right),
\]
and the transverse block from \(G_{yy}=a\Delta_ha-a^2R[h]/2\). All equations (1)–(3) are identities of smooth functions.

Use the controlled approximations from the predecessor,
\[
 a_{\epsilon,\lambda}=a_c+d\epsilon^{1/3}H(\xi/\epsilon)
                             +\lambda\epsilon^{2/3}r(\xi/\epsilon),
\]
with the same smooth profile \(H\), bump \(r\) and fixed \(\lambda\in\mathbb R\). On \(|\xi|\le2\epsilon\), the radii and inverse radii are bounded, \(a'=O(\epsilon^{-2/3})\), \(a''=O(\epsilon^{-5/3})\), and \(F=O(\epsilon)\). The other three rows of (3) are bounded respectively by \(C\epsilon^{-2/3},C\epsilon^{1/3},C\epsilon^{-2/3}\) there. Their layer integrals vanish. Their classical limiting expressions off zero are locally integrable (with worst size \(O(\xi_+^{-2/3})\)) and the approximants coincide with them off this layer. Consequently all these densities converge in \(L^1_{\rm loc}\), with the same limits for every \(\lambda\). The earlier finite-part subtraction of \(D_{\xi\xi}\) leaves arbitrary finite delta coefficient. This proves an ambiguity of the full covariant tensor density precisely in the \(d\xi\otimes d\xi\) component within this smoothing family. The scalar trace computation (1), including its vanishing limit, cannot detect that coefficient, since \(g^{\xi\xi}(0)=0\) for every smooth metric in the family.

## The contracted Bianchi identity of the smooth metrics

For a smooth metric, any symmetric covariant tensor density \(D\) associated to a divergence-free tensor satisfies
\[
 \partial_\mu(g^{\mu\alpha}D_{\alpha\nu})
                 =\frac12\partial_\nu g_{\alpha\beta}
                          g^{\alpha\gamma}g^{\beta\delta}D_{\gamma\delta} .
                                                                  \tag{4}
\]
This is the usual divergence equation obtained from metric compatibility, and uses the density factor to absorb the trace of the Christoffel symbols. All coefficients are smooth, so the same equation makes sense when \(D\) is a tensor distribution density at a fixed smooth metric. Substituting (3) gives
\[
 g^{\xi\alpha}D_{\alpha\xi}=-2\nu a_c a',\qquad
 \partial_\xi(g^{\xi\alpha}D_{\alpha\xi})=-2\nu a_c a'' .
\]
The right side of (4) for \(\nu\) as an index equal to \(\xi\) is
\[
 2\nu^2F'D_{\xi\xi}+\frac{2a'}{a^3}D_{yy}
  =-2\nu a_c a''+2\nu a_c\frac{\xi a'a''}{a}
                         -2\nu a_c\frac{\xi a'a''}{a} .         \tag{5}
\]
This exact cancellation persists distributionally if evaluated as the sum on the original smooth metrics before taking their limit. The limiting products of rough coefficients with separately renormalized distributions need additional definitions. Equation (5) does not require any such products.

Now fix any one of these smooth normalized metrics and modify \(D\) by a surface counterterm \(S_{ij}\delta_0\), with \(S\) a real symmetric constant matrix in the given coordinates. The tangent translation invariance and smooth coefficient multiplication give
\[
 \partial_\mu(g^{\mu\alpha}S_{\alpha j}\delta_0)
                      =-2\nu S_{\phi j}\delta'_0 .
\]
The right side of (4) for this counterterm is a delta distribution with no differentiated delta. Conservation therefore requires \(S_{\phi j}=0\) for all \(j\). For this restriction, the remaining right side vanishes except possibly for \(j=\xi\), whose coefficient equals
\[
   2\nu^2 F'(0)S_{\xi\xi}
           +\frac{a'(0)}{a(0)^3}(S_{yy}+S_{zz}) .                 \tag{6}
\]
In fact (6) being zero is also sufficient for (4) after the \(\phi\) row restriction. Here \(F'(0)=a_c/a(0)>0\). The smooth trace of the counterterm, after the \(\phi\) row restriction, equals \((S_{yy}+S_{zz})a(0)^{-2}\delta_0\). If the counterterm is trace-free, conservation forces \(S_{\xi\xi}=0\). If it is also invariant under transverse rotations of the two component indices (so the transverse block is scalar and the mixed transverse entries vanish), all components of \(S\) vanish. The assumption on rotation invariance is an algebraic restriction appropriate to the isotropic transverse metric. No global rotation action on the periodic tangent coordinates is needed.

In particular a subtraction of just the null Einstein density term \(c_\epsilon\delta_0 d\xi\otimes d\xi\), with \(c_\epsilon=d^2M_H/(\nu\epsilon^{1/3})>0\) from the predecessor, maintains the trace at each fixed smooth metric. Its conservation defect in (4), defined as left side minus right side, equals \(+2\nu^2 F_\epsilon'(0)c_\epsilon\delta_0\) in the \(\xi\) equation. This has divergent magnitude for the indicated smoothing. A finite nonzero alternative null delta coefficient has a nonzero defect at fixed smooth metric as well. This calculation tests a pure delta subtraction without altering the original smooth metric or introducing other counterterms. A broader nonlinear prescription for products or new matter on the surface would be needed to formulate and solve limiting conservation equations.

## Replay

The companion is a standard-library exact-rational diagnostic. It verifies the pinned predecessor source, uses direct coordinate Christoffel contraction on representative rational radius jets, and checks (1), (3), (5), (6) and the derivative-of-delta conservation restriction. Run from this directory with Python 3:

```sh
python3 ch39-radiation-null-trace-bianchi.py
```

For a detached replay, pass `--sources` with the directory containing the pinned predecessor experiment. The distributional limiting claims use the estimates and identities above.
