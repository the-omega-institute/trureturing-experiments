# Exact periodic initial data tangent to curved standing modes

The aligned LRS æther vacuum admits exact small periodic initial data tangent to axial transverse-traceless velocity profiles. The same pointwise construction works in any lattice direction when the transverse velocity is orthogonal to the background curvature in the reduced kinetic form. It also permits a transverse mediator velocity at zero initial mediator field. The momentum constraints hold pointwise, and a scalar algebraic root solves the normal lapse constraint. [Curved LRS reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state/README.md)

## Initial fields and normal equations

Fix an interior proper-time slice \(s=s_0>0\) with spatial metric \(\bar\gamma=\operatorname{diag}(s_0^{-1},s_0^{-1},s_0^4)\). In its constant orthonormal coframe the background extrinsic curvature is \(\bar K=K\operatorname{diag}(-1/2,-1/2,2)\), where \(K=\varepsilon/s_0\ne0\). Use \(m=M_P^2\), \(c_{13}=0\), \(c_2=7/2\), and \(\lambda=1+c_2=9/2\). For a symmetric extrinsic curvature matrix \(U\), put
\[
Q(U)=|U|^2-\lambda(\operatorname{tr}U)^2,
\qquad B_Q(U,V)=U:V-\lambda\operatorname{tr}U\operatorname{tr}V .
\]
Here the extrinsic curvature convention is \(U=(\dot\gamma-\mathcal L_B\gamma)/(2N)\) with lapse \(N\) and shift \(B\). The exact background has \(Q(\bar K)=0\).

Take the spatial metric to be \(\bar\gamma\) and set the covariant spatial æther tilt \(w_i\), the spatial mediator \(X_i\), and \(\dot w_i\) to zero on the entire slice. Use \(N=1,B=0\) there. Optionally prescribe a tangential mediator velocity \(V_i=\dot X_i\). The normalization and orthogonality formulas of the curved reduction recover the time components and their compatible first jets. In the lapse and shift variations one holds the retained spatial fields and coordinate velocities fixed.

In these initial data the expansion is the trace of the ADM extrinsic curvature for arbitrary \(N,B\). The acceleration is \(d_{\rm sp}\log N\), whose square has zero first variation at \(N=1\). The spatial twist vanishes, and \(X=0\) makes the acceleration mixing vanish in the lapse and shift rows. The spatial derivative and mass terms of the mediator also vanish. The projected electric one-form has spatial components \(V_i/N\). Its norm is computed by \(\gamma^{ij}\), since it is tangent to the unit normal. Thus the mediator electric ADM density at these fixed spatial jets is \(\sqrt\gamma\,|V|^2/(2N)\). Its lapse variation is negative and it is independent of the shift.

Writing \(\mathcal H\) for \(2/(m\sqrt\gamma)\) times the lapse Euler derivative gives
\[
\mathcal H=R^{(3)}-Q(U)-|V|^2/m .
\]
The gravitational part follows by differentiating \(NQ((\dot\gamma-\mathcal L_B\gamma)/(2N))\). The spatial metric on the slice is flat, so the normal lapse equation requires \(Q(U)=-|V|^2/m\).

For the shift row, varying \(U\) by \(-\mathcal L_{\delta B}\gamma/(2N)\) and integrating over the torus gives \(m\sqrt\gamma\,\nabla_i S^{ij}\), with \(S=U-\lambda(\operatorname{tr}U)I\) in the orthonormal coframe. Equivalently the canonical spatial diffeomorphism generator on a vector field \(b\) is
\[
 \int \left[\pi^{ij}\mathcal L_b\gamma_{ij}
          +p_w^i\mathcal L_b w_i+p_X^i\mathcal L_b X_i\right]
 =-m\int \sqrt\gamma\,b_j\nabla_i S^{ij},
 \qquad
 \pi^{ij}=\tfrac12 m\sqrt\gamma\,S^{ij}.
\]
The Lie derivatives of the zero spatial matter fields vanish, including when \(p_X\) is nonzero. All quantities here use the full nonlinear initial jets in this restricted ansatz. The matter evolution equations determine subsequent normal derivatives under the Cauchy evolution.

## Axial profiles

Let \(H(z)\) be any smooth real symmetric matrix valued in the horizontal trace-free plane, so \(He_z=0\) and \(\operatorname{tr}H=0\). This includes any superposition of axial Fourier profiles and both horizontal tensor polarizations. Let \(V(z)\) be a smooth horizontal covector, and \(H,V\) small. Define
\[
 D=\operatorname{diag}(1,1,-18/7),\qquad
 U(z)=\bar K+H(z)+d(z)D .
\]
The \(z\) column of \(D-\lambda(\operatorname{tr}D)I\) is zero, as is that of \(H\). Thus \(S e_z\) is constant and all momentum equations hold. Direct evaluation gives
\[
Q(D)=50/7,\quad B_Q(\bar K,D)=-25K/7,\quad
B_Q(\bar K,H)=B_Q(D,H)=0.
\]
Putting \(F_0(z)=|H(z)|^2+|V(z)|^2/m\), the constraint and its small root are
\[
\tfrac{50}{7}d(d-K)+F_0=0,\qquad
 d=\tfrac12\!\left(K-\operatorname{sgn}(K)\sqrt{K^2-\tfrac{14}{25}F_0}\right)
   =\tfrac{7}{50K}F_0+O(F_0^2).
\]
The formula is smooth whenever \(\sup F_0<25K^2/14\). For prescribed profiles scaled by amplitude \(a\), \(d=O(a^2)\) in every smooth norm. The first variation of the metric is zero on the slice and its extrinsic curvature variation is \(H/a\). A cosine mode therefore gives the initial data of a standing axial tensor wave in the linear theory. Setting \(H=0\) instead gives initial data for a transverse standing mediator velocity, including its subsequent linear mixing with æther modes. [Axial tensor equation](https://github.com/the-omega-institute/trureturing-experiments/pull/1749)

For \(H=a\,\operatorname{diag}(1,-1,0)\cos(\kappa z)\) and \(V=0\), \(F_0=a^2(1+\cos(2\kappa z))\). The leading correction has a mean and a second harmonic, both at order \(a^2\). The exact root can generate higher even harmonics. The trace correction \(\operatorname{tr}(dD)=-4d/7\) adjusts the mean expansion as well. At \(d=0\) the normal lapse derivative in this direction is \(-2B_Q(\bar K,D)=50K/7\). At the flat vacuum \(K=0\), this derivative vanishes and the earlier standing construction uses a separate quadratic volume balance. [Flat periodic standing data](https://github.com/the-omega-institute/trureturing-experiments/pull/1732)

## Oblique profiles in one lattice phase

Choose a nonzero reciprocal lattice covector \(k\), let \(e=k^\sharp/|k|_{\bar\gamma}\) in the orthonormal slice chart, and write all profiles as periodic functions of \(\varphi=k\cdot x\). Let \(P_e=I-ee^{\mathsf T}\) and \(K_T=P_e\bar K P_e\). For symmetric matrices \(F=P_eFP_e\) define their completion and transverse form by
\[
 C_e(F)=F-\frac{\lambda}{c_2}\operatorname{tr}(F)ee^{\mathsf T},\qquad
 G_0(F,G)=F:G+\frac{\lambda}{c_2}\operatorname{tr}(F)\operatorname{tr}(G).
\]
Direct contraction gives
\[
 C_e(F)e=\lambda\operatorname{tr}(C_e(F))e,\quad
 B_Q(C_e(F),C_e(G))=G_0(F,G),\quad
 B_Q(\bar K,C_e(F))=G_0(K_T,F).
\]
The first relation makes every correction \(C_e(F(\varphi))\) give zero momentum divergence, since its derivative is along \(e\).

Put \(D_e=C_e(K_T)\), \(A=G_0(K_T,K_T)>0\), and \(B=G_0(K_T,F)\). Positivity follows from the exact LRS expression \(A=(25K^2/14)(4-11e_z^2+8e_z^4)\ge25K^2/64\). With \(J=G_0(F,F)+|V|^2/m\), use
\[
 U=\bar K+C_e(F)+\theta D_e,\qquad
 \theta=-1-B/A+\sqrt{1+(B/A)^2-J/A}.
\]
Expanding \(Q(U)+|V|^2/m\) gives \(A\theta^2+2(A+B)\theta+2B+J\), so the displayed root solves the lapse constraint exactly near zero. Small smooth profiles give smooth periodic data. Their first curvature variation is the completion of \(F-(B/A)K_T\) at first order. In particular when \(B=0\) pointwise, \(\theta=-J/(2A)+O(J^2)\) and the prescribed first variation \(C_e(F)\) is retained.

A pure transverse-traceless \(F\) satisfies this orthogonality when \(K_T:F=0\). Both tensor polarizations satisfy it on the axial line because \(K_T\) is a scalar there. In any direction the orthogonal complement of the trace-free part of \(K_T\) in the two-dimensional tensor plane contains at least one polarization. Taking an even profile in \(\varphi\) gives opposite lattice momenta with equal phase weights. In the oblique case this specifies a tensor velocity on the initial slice. The full curved linear evolution need not stay in a pure tensor polarization at subsequent times. The root holds for profiles of one phase, including arbitrarily many harmonics of that phase. Within this fixed spatial metric and aligned æther ansatz, the first-order momentum equation forces each nonconstant velocity mode to have the form \(C_e(F)\). The linear lapse equation then gives \(G_0(K_T,F)=0\). The mean mode has its own algebraic lapse row and does not satisfy the same nonzero-momentum restriction.

## Local developments and replay

For local development take \(c_{14}=1\), \(c_1=-c_3=1/4\), \(c_4=3/4\), and one mediator with \(c_X^2=1/4\), \(M>0\), and finite real \(\beta\). The reduced principal speeds at the aligned zero-mediator solution are \(1,\sqrt7/5,1/2\). The physical slice is spacelike for the metric and the separated auxiliary cones. The exact small data above are smooth and near that aligned configuration, with zero mediator value initially. Choose the initial lapse and shift velocities to satisfy the separated harmonic gauge by the invertible temporal gauge matrix. The solved normal rows supply compatibility for gauge propagation. The local Cauchy theorem then gives an exact solution on a short interval in its admissible neighborhood. Differentiating this family in a fixed gauge, or applying the linearized energy estimate to its difference quotients in a lower Sobolev norm, gives the indicated linearized standing initial data as its tangent. [Finite mediator local Cauchy and metric-domain theorem](https://github.com/the-omega-institute/trureturing-experiments/pull/1709)

The standard-library rational replay checks the exact lapse and momentum signs through their coefficients, an axial fixture with mediator velocity, an oblique fixture with a nonzero tensor correction, and the mean and second harmonic of the leading axial correction. The all-angle and smooth-family conclusions follow from the equations above.

~~~sh
python3 -B ch39-curved-standing-data.py
~~~
