# Classical Taub recoil of a marked material reference

On the homogeneous marked positive-pressure torus, every smooth linear physical Cauchy tangent extends to exact data when the three constant material relabeling charges may vary. The marked medium carries the opposite of the centered quadratic translation charge. Fixing those three relabeling charges to zero restores the translation Taub criterion, even with nonconstant material charges allowed. Both results keep the material winding and total particle number fixed. [Research issue #1866](https://github.com/the-omega-institute/trureturing-experiments/issues/1866)

## Exact mean shift row

Use a compact periodic Gaussian slice of the expanding aligned reference, with positive density, homogeneous metric and curvature, comoving fluid, and background labels \(\bar Z^A=x^A\). The fixed material form is \(D_0\,dZ^1\wedge dZ^2\wedge dZ^3\). Write \(Z=x+\pi\) in the degree-one marked chart, where \(\pi\) is an ordinary periodic displacement. Let \(\Pi_A\) be the canonical label momentum density, with \(\bar\Pi_A=0\), and let \((q,p)\) denote the retained geometric and mediator canonical data. The metric, æther and mediator backgrounds and their momenta are spatially constant. Take coordinate Haar means and the fixed momentum-row normalization \(1/(m\bar v)\), with \(m=M_P^2\) and \(\bar v=\sqrt{\det\bar\gamma}\). [Material action and charge](https://github.com/the-omega-institute/trureturing-experiments/tree/019029860e400d18ae8fbcc5d50592b11d6d9632/experiments/quantum-geometry/material-action) · [Zero-relabeling-charge Taub criterion](https://github.com/the-omega-institute/trureturing-experiments/tree/2d344eb90e85f22902de8cbdb401864ee5891888/experiments/quantum-geometry/reduced-taub)

For a constant spatial vector \(b\), the full periodic shift row gives the translation generator \(J_b\), up to its fixed factor and sign. Decompose it exactly as
\[
 \begin{split}
 J_b&=\int \left(p\cdot\partial_b q+\Pi_A\,\partial_b Z^A\right)d^3x
    =Q_b+J_{{\rm c},b},\\
 Q_b&=\int \Pi_A b^A\,d^3x,\qquad
 J_{{\rm c},b}=\int\left((p-\bar p)\cdot\partial_b(q-\bar q)
                         +\Pi_A\,\partial_b\pi^A\right)d^3x .
 \end{split}
\]
Here \(Q_b\) is the conserved material relabeling charge for a constant target vector. The generator \(J_{{\rm c},b}\) belongs to the simultaneous spatial translation and opposite material translation. On the labels this action is \(Z(x)\mapsto Z(x+b)-b\). It fixes the marked background and translates its periodic perturbations. The equality uses constant background densities and the vanishing integral of a periodic derivative. In particular, shifting \(\Pi\) by a constant covector \(c\) shifts \(J_b\) by exactly \(\operatorname{Vol}_{\rm coord}\,c_A b^A\). The centered generator does not depend on the constant part of \(\Pi\).

## Unrestricted constant material charges

Choose the raw geometry and canonical label variables \((Z,\Pi)\) in the Gaussian initial chart. At fixed positive density the material velocity Hessian is strictly positive and its local inverse is analytic. The number density is positive and the current timelike on a neighborhood of the comoving data. The winding degree and fixed material form give the exact total particle number throughout the chart. As in the curved projected constraints, use \(H^r\) configurations, \(H^{r-1}\) velocities or momenta, and \(H^{r-2}\) normal rows, for integer \(r\ge5\).

The projected geometric corrections vary the conformal scalar, trace-free longitudinal curvature and mean curvature, at fixed \(Z,\Pi\) along the correction columns. At the background the fixed number density satisfies \(n=D_0/v\). The normalized lapse row has matter term \(-2\rho_{\rm f}/m\), whose conformal variation under \(e^{2\psi}\gamma\) is \(6(1+w)\bar\rho_{\rm f}\psi/m\). The scalar Schur denominator for the projected inverse in the preceding acoustic calculation therefore remains valid. The mean lapse derivative is \(2(2/3+c_2)K>0\). The material term \(-\Pi_A\partial_i Z^A/(m\bar v)\) in the shift row is unchanged along the geometric columns.

Permit one further correction \(\Pi\mapsto\Pi+c\) with \(c\) constant. At the comoving background the fluid normal energy at fixed number is even in the spatial velocity and therefore has zero first variation in \(\Pi\). The derivative of \(\mathsf M_i\) in the new correction is the constant covector \(-c_i/(m\bar v)\). It changes the three mean shift rows independently and has zero linear contribution to the projected rows. The geometric correction has no linear effect on the mean shift rows because its geometric translation generator is quadratic and the background label momentum is zero. The full derivative in these correction variables is an isomorphism. Away from the background the term \(c_A\partial_i\pi^A\) can couple the projected rows to the new correction. The full analytic implicit function theorem includes that term.

At any smooth linear constrained seed \(v\), the full corrected data curve has tangent \(v\), since its correction derivative is zero on the constraint kernel. Equivariance of the correction under simultaneous translations provides smoothness in all spatial Sobolev orders on a common small parameter interval. The pressure-supported local evolution gives the corresponding exact developments. On every such curve the exact shift constraint gives \(Q_b=-J_{{\rm c},b}\). If \(a\) parametrizes a smooth centered curve with derivative \(v\), this means
\[
 Q_b(a)=-a^2J_{{\rm c},b}^{(2)}(v)+O(a^3),
\]
where \(J_{{\rm c},b}^{(2)}(v)\) is the centered canonical quadratic expression on the tangent. Thus the material mean momentum needed for recoil is fixed at quadratic order by the perturbation. [Pressure-supported exact evolution](https://github.com/the-omega-institute/trureturing-experiments/tree/4d85ed0de57fc81dbe33f2492a5cf15106edd6db/experiments/quantum-geometry/pressure-reference)

## Fixing the three constant charges

Now keep only the three constant charges \(Q_{e_i}\) at zero. The projected geometric inverse still applies on the subspace \(\int\Pi\,d^3x=0\). The linearized mean shift already imposes \(\int\delta\Pi\,d^3x=0\) on every marked physical tangent. Fixing the exact charges adds the second-order obstruction \(J_{{\rm c},b}^{(2)}(v)=0\) for all \(b\). This follows by differentiating the exact identity on a curve in the constrained set.

For the converse, the simultaneous translation action preserves the linear constraint kernel and its gauge radical. In canonical sign convention \(J_{{\rm c},b}^{(2)}(v)=\Omega(\partial_b v,v)/2\), so the quadratic charge descends to the physical quotient. The translation-equivariant marked Fourier reduction gives canonical representatives in the linear constraint kernel. It retains all nonzero transverse material pairs. The homogeneous constant label momenta vanish by the linear shift constraints and the constant label positions are spatial gauge directions. Fixing \(Q=0\) has no further effect on those linear pairs. [Marked Fourier reduction](https://github.com/the-omega-institute/trureturing-experiments/tree/a70baefe0b440fda1851d62bd2cff0981e5fc270/experiments/quantum-geometry/marked-horizontal-state)

For a physical tangent \(v\), let \(S=\{b:\partial_bv=0\}\) under simultaneous translations. Restrict the lifted seeds to the \(S\)-fixed Fourier modes. These have nondegenerate reduced symplectic form and the projected exact inverse preserves the same symmetry. Therefore \(J_{{\rm c},b}=0\) automatically for \(b\in S\). The derivative of the divided residual \(a^{-2}J_{{\rm c},b}\) with respect to seed directions at \(a=0\) is \(\Omega(\partial_bv,\cdot)\). It has full rank on the annihilator of \(S\), since those translation vectors are independent and the reduced form is nondegenerate. The finite-dimensional implicit function theorem sets the remaining charges to zero and changes the exact data only from order \(a^2\). It preserves the fixed constant charges. Thus at fixed \(Q=0\) the centered three-charge condition is again necessary and sufficient. Nonconstant relabeling charges are allowed in this construction. [Vacuum stabilizer argument](https://github.com/the-omega-institute/trureturing-experiments/tree/e8184f987e48f6d0d80c40b71b7c70778028a68a/experiments/quantum-geometry/curved-translation-taub)

## Sign and winding fixtures

Use normalized Haar charge per coordinate volume. Take the smooth transverse mediator tangent \(q_X=e_x\cos z\), \(p_X=e_x\sin z\), with other positions and all label variations zero. It solves the linear normal rows. In the raw velocity chart the æther velocity cancels the acceleration term in the canonical æther momentum. Its centered \(z\)-charge is \(-1/2\), so it extends in the unrestricted model with \(Q_z/\operatorname{Vol}_{\rm coord}=+a^2/2+O(a^3)\). It cannot extend at fixed \(Q=0\).

The exact winding contribution can also be checked with \(Z^1=x^1+\epsilon\sin z\), with the other labels unchanged, and \(\Pi_1=p_0\cos z\). The normalized centered \(z\)-charge is \(\epsilon p_0/2\). Adding the constant \(\Pi_3=-\epsilon p_0/2\) cancels it exactly in the mean shift generator. This fixture tests the generator identity, while the implicit function argument solves the local constraints.

The result concerns classical linearization stability and exact recoil through matter stresses. Quantization of the nonlinear momentum constraints and of the recoil relation remains open.

## Replay

Run the standard-library exact checks.

~~~sh
python3 -B ch39-marked-taub-recoil.py
~~~
