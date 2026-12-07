# A causal Hessian in material coordinates

In the retuned reference model, the clock and rods define an algebraic gauge on an oriented patch with nonsingular reference Jacobian. The local action in this gauge has advanced and retarded inverses on compact sources. Each inverse is obtained by lifting the source to the covariant equations and then returning to material coordinates by a local change of perturbation variables. [Retuned Cauchy evolution](https://github.com/the-omega-institute/trureturing-experiments/pull/1583) · [Relational Peierls sources](https://github.com/the-omega-institute/trureturing-experiments/pull/1585) · [Research issue #1590](https://github.com/the-omega-institute/trureturing-experiments/issues/1590)

## Material-coordinate action

Let \(Y=(T,X^1,X^2,X^3)\) be an oriented coordinate map on a patch, and write \(x(y)=Y^{-1}(y)\). Pull the metric, future timelike æther and matter to the material target:
\[
 \bar g_{AB}(y)=\partial_Ax^\mu\,\partial_Bx^\nu g_{\mu\nu}(x(y)),
 \qquad
 \bar u^A(y)=\partial_\mu Y^A(x(y))u^\mu(x(y)),
 \qquad
 \bar\Phi(y)=\Phi(x(y)).
\]
Near the supplied flat reference state \(\bar g_{00}<0\) and \(\bar u^0>0\). Solve \(\bar g_{AB}\bar u^A\bar u^B=-1\) for the future branch of \(\bar u^0\). The derivative of the norm equation in that component is \(2\bar g_{0A}\bar u^A\ne0\) on the chosen neighborhood, so the solution is local and smooth. The independent material-gauge variables are \((\bar g_{AB},\bar u^i,\bar\Phi)\) with the multiplier eliminated.

Define the gauge action by substituting \(Y^A=y^A\) and the smooth unit branch into the covariant action in the target chart. This is a local differential action in the independent fields. To see equivalence of Euler equations, first vary the unit-constrained action in the independent fields. The equation for the normal variation of \(u\) uniquely sets the multiplier, while the tangent variations give the projected æther equation and the metric equation with that multiplier. In particular, if the norm constraint is \(C=0\), differentiating the solved component gives \(\partial_q u^0=-C_q/C_{u^0}\) for each independent field \(q\). The chain rule supplies exactly the multiplier term in the metric variation. In the diffeomorphism identity, vanishing of the metric, æther, multiplier and matter equations leaves the four reference Euler covectors multiplied by \(dY\). Invertibility of \(dY\) gives the reference equations as well. This argument also works in the presence of a gauge-invariant lifted source. [Covariant constrained phase-space setting](https://arxiv.org/abs/1402.1282)

## Lift of an arbitrary compact material source

Let \(j=(j_g^{AB},j_{u,i},j_\Phi)\) be smooth and compactly supported in the target chart. Its full lift is the functional
\[
 B_j=\int \bigl[j_g^{AB}(y)\bar g_{AB}(y)
                     +j_{u,i}(y)\bar u^i(y)+j_\Phi(y)\bar\Phi(y)\bigr]\,d^4y .
\]
It is invariant under spacetime diffeomorphisms acting on all fields, because it pairs the fixed material test with the pullback and pushforward fields. Writing the integral over the original spacetime gives an expression local in the fields and \(dY\). Its first variation has compact support in the preimage of the support of \(j\), including terms with derivatives of \(j\) after integration by parts.

For a general field variation set \(\zeta=(dY)^{-1}\delta Y\). The infinitesimal changes of the material tensor fields are the pullback of the original variations minus their Lie derivatives along \(\zeta\), with the vector pushed forward. In particular a pure infinitesimal gauge variation has \(\zeta=\xi\) and gives zero. On the material-gauge variations \(\delta Y=0\) the first variation of \(B_j\) is precisely \(j\) paired with the independent fields. The lift therefore supplies the covariant Ward-compatible source for every compact material test, including the metric and spatial æther components.

## Response and inverse identities

Use a smooth constrained background on a common causal slab near the retuned reference state. The material time conormal is timelike on a sufficiently small state neighborhood of the flat reference state. For the compact source and output tests assume their causal regions are contained in the slab and the required advanced–retarded intersections are compactly contained in the chart. Solve the lifted linearized problem with zero data on the initial or final end slice. The sourced Ward identity makes the full subsidiary system homogeneous. The first-order estimate gives metric-retarded or metric-advanced support in the original chart. The response can be normalized by perturbing the action with \(-\epsilon B_j\), to put \(+j\) on the right in the material gauge.

For either response set \(\xi=-(dY)^{-1}\delta Y\). Its infinitesimal diffeomorphism puts the perturbation into \(\delta Y=0\) and preserves the one-sided support because the map and the tensor Lie derivatives are local. There is no residual infinitesimal diffeomorphism preserving \(\delta Y=0\). The resulting response, expressed in target coordinates, solves the Hessian of the material action with source \(j\). Write \(H_{\rm mat}\) for that Hessian and \(G_{\rm mat}^\pm\) for the two solution maps on such compact sources. Then
\[
 H_{\rm mat}G_{\rm mat}^\pm j=j,\qquad
 G_{\rm mat}^\pm H_{\rm mat}q=q
\]
for smooth compact independent test perturbations \(q\) with the same localization conditions. The first equality is the forced Euler equation. For the second, both \(q\) and the reconstructed response have the same source and zero data on the matching end slice. A homogeneous solution in material gauge with such data can be brought to the fixed tetrad gauge by time transport, retaining zero data, so uniqueness gives a pure diffeomorphism difference. The material gauge sets that difference to zero.

Formal Hessian symmetry gives reciprocity on compact advanced–retarded intersections. In material coordinates the cone is that of the pulled-back metric \(\bar g\). The construction provides a classical causal inverse of a local gauge action. A perturbative interacting quantum algebra still requires a renormalized construction.

~~~sh
python3 ch39-aether-material-gauge.py
~~~
