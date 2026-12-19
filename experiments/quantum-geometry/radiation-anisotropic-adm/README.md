# Anisotropic rest Hessian obstruction from smooth periodic ADM data

The local fluid-rest Gram equation is \(A^{\mathsf T}A=G\), \(A-A^{\mathsf T}=S\). The necessary sharp plane inequality from [the anisotropic Gram result](https://github.com/the-omega-institute/trureturing-experiments/pull/2423) is

\[
 |u^{\mathsf T}Sv|\le\operatorname{tr}\sqrt{(u,v)^{\mathsf T}G(u,v)}
\]

for every orthonormal pair \(u,v\). We construct actual smooth marked ADM radiation data for which the coarse operator-norm bound and every spectral-plane bound pass strictly, yet a rotated plane excludes a trace Hessian.

## Periodic momentum

Use the flat three-torus, constant positive volume and homogeneous radiation density in normalized units \(M=a=h=1\). Let \(D_i=e_ie_i^{\mathsf T}-I/3\). Prescribe the normalized trace-free mixed momentum

\[
 j=\frac{J}{\Pi_*}=2(\cos y-1)D_2+\frac54(\cos z-1)D_3
 -\frac{15}8\sin x\sin y(D_1-D_2)
 +\frac{15}8\sin x\sin z(D_1-D_3).
\]

It is diagonal, symmetric, trace-free, smooth, periodic and inversion-even. The full shifted exact trace equation is

\[
 t^2=V+R((B-\nabla t)^{\mathsf T}Q(B-\nabla t)),\qquad
 Q=I/36,\quad B=-3\operatorname{div}j,\quad V=6\operatorname{tr}(j^2),
 \quad R(0)=9,\quad R'(0)=6.
\]

In particular \(V+9\ge9\) everywhere and the positive-margin three-dimensional viscosity theorem gives a unique negative periodic Lipschitz trace. The equation and this unique solution are invariant under simultaneous spatial inversion, with \(B\) odd and \(V\) even. If the trace were \(C^2\) near the origin, the fluid would be at rest there, with \(\nabla t=B=0\) and \(t=-3\). This marked chart permits circulation.

At the origin, \(j=0\), \(Dj=0\); consequently \(D^2V=0\). Since the momentum is diagonal, \((DB)_{ij}=-3\partial_i\partial_j j_{ii}\). The four terms in \(j\) give respectively the nonzero entries \((DB)_{22}=4\), \((DB)_{33}=5/2\), \((DB)_{12}=45/8, (DB)_{21}=-45/8\), and \((DB)_{13}=-45/8, (DB)_{31}=45/8\). Thus

\[
 DB=\begin{pmatrix}0&45/8&-45/8\\-45/8&4&0\\45/8&0&5/2\end{pmatrix}.
\]

By the [completed-square Hessian formula](https://github.com/the-omega-institute/trureturing-experiments/blob/b987f1a5e4a4cb72af4bc21135afd0ba14d99138/experiments/quantum-geometry/radiation-rest-hessian/README.md), at this rest point

\[
 G=I/16-\operatorname{sym}(DB)/72
  =\operatorname{diag}(1/16,1/144,1/36),
 \qquad
 S=(DB-DB^{\mathsf T})/36
 =\begin{pmatrix}0&5/16&-5/16\\-5/16&0&0\\5/16&0&0\end{pmatrix}.
\]

## All eigenplane tests pass

The Gram matrix is strictly positive with three distinct eigenvalues. Its square-root eigenvalues are \((1/4,1/12,1/6)\). The coarse skew norm bound is strict since

\[
 \|S\|_{\mathrm{op}}^2=25/128<1/4=4\lambda_{\max}(G).
\]

All coordinate spectral-plane checks hold strictly:

\[
 |S_{12}|=5/16<1/3,\quad |S_{13}|=5/16<5/12,\quad |S_{23}|=0<1/4.
\]

However take the rational orthonormal pair \(u=e_1, v=(3e_2-4e_3)/5\). Then

\[
 |u^{\mathsf T}Sv|=7/16>5/12
 \ge\sqrt{u^{\mathsf T}Gu}+\sqrt{v^{\mathsf T}Gv}.
\]

The final bound uses \(v^{\mathsf T}Gv\le1/36\). It already rules out the Gram equation by the two column norm bounds, and it also bounds the sharp trace-square-root support on this plane (the Gram compression is diagonal). A \(C^2\) negative trace is therefore impossible near this inversion-fixed point, despite smooth data, a positive exact-constraint margin, and every spectral-plane test passing. The counterexample is on a single prescribed slice. It gives no construction of a time-evolving weak spacetime.

## Replay

Run the standard-library script:

```sh
python3 ch39-radiation-anisotropic-adm.py
```

It calculates the trigonometric jets at the origin through their analytic second derivatives, forms the matrices \(DB,G,S\), verifies all three strict spectral tests and proves the rotated-plane violation with exact rational arithmetic.
