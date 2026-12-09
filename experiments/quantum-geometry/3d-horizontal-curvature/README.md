# A local horizontal-curl channel in three spatial dimensions

The marked LRS background has gauge-invariant metric and material readings on unrestricted three-dimensional tests. Their horizontal curls single out one linear tensor–material polarization through spatial differentiation. An electric reading obeys a sourced metric wave equation, and the full set of horizontal-curl readings has metric-causal linear commutators. They vanish at zero horizontal momentum, where other physical degrees of freedom can remain. [Research issue #1948](https://github.com/the-omega-institute/trureturing-experiments/issues/1948) · [Planar odd reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/1939) · [Planar linear bracket](https://github.com/the-omega-institute/trureturing-experiments/pull/1943)

## Spatially differential gauge invariants

Use the aligned positive-density \(c_{13}=0\) model with zero background mediator on the three-torus. Put \(Y=\gamma_{xx}=\gamma_{yy}\), \(I_h=1/Y\), \(I_z=\gamma^{zz}\), \(\kappa=mvY/2\), \(K_h=\kappa I_h\), \(K_z=\kappa I_z\), \(M=\kappa I_h I_z\), and \(f=D_0\mathfrak hY\). The horizontal divergence, Laplacian \(\Delta_h=\partial_x^2+\partial_y^2\), and curl \(\operatorname{curl}_h u=\partial_x u_y-\partial_y u_x\) use coordinate components. The physical weights appear in \(I_h,I_z\).

For \(A,B\in\{x,y\}\), define \(a_{AB}=h_{AB}/Y\), \(a_{zB}=h_{zB}/Y\), and let \(B^A\) be the contravariant horizontal shift. Write \(q^A=\delta Z^A\) and \(p_A=\delta\Pi_A\). The curl potentials and material curls are
\[
 H=\partial_A\operatorname{curl}_h(a_{A\cdot}),\qquad
 Z=\operatorname{curl}_h(a_{z\cdot}),\qquad
 S=\operatorname{curl}_h B,\qquad
 q_3=\operatorname{curl}_h q,\qquad p_3=\operatorname{curl}_h p .
\]
Under a linear spatial gauge transformation let \(\zeta=\operatorname{curl}_h\xi_h\). Then \(H,Z,S,q_3\) change by \(\Delta_h\zeta,\partial_z\zeta,\dot\zeta,\zeta\), respectively. The horizontal trace contribution from changing the time slice is annihilated by curl-divergence. The vertical coordinate term in \(Z\) and the changes of \(S,p_3\)'s horizontal inputs from the time gauge are gradients and their curls vanish. Thus the following fields are gauge invariant,
\[
 \begin{aligned}
 H_b&=H-\Delta_h q_3,& Z_b&=Z-\partial_z q_3,\\
 F_3&=\partial_z H-\Delta_h Z=\partial_z H_b-\Delta_h Z_b,\\
 U&=K_h(\dot H-\Delta_h S),&
 W&=K_z(\dot Z-\partial_z S),&
 p_3&=\operatorname{curl}_h p .
 \end{aligned}
\]
All are differential in space and all vanish when \(k_x=k_y=0\).

## Equivalence of symbols and the local wave

For each nonzero horizontal covector \((k_x,k_y)\), take the horizontal unit vectors \(n=(k_x,k_y)/|(k_x,k_y)|\) and \(e=Jn\), where \(J\) is the positive quarter turn. Keep the frame fixed for its conjugate pair \(k,-k\). Write \(k_n=k\cdot n\), with its signed value on each of these two modes. The homogeneous LRS coefficients, the æther action and the comoving material Hessian are invariant under horizontal orthogonal changes of frame with the material indices transformed together. Reflect \(e\) at fixed \(n,z\); the contractions above read the odd sector. This is a change of basis of a Fourier symbol on the given torus. Each mode is independent of the \(e\) coordinate in that basis, so the planar odd equations apply. The independent æther and mediator pair does not enter the tensor–material rows.

In the rotated frame let \(F=\partial_z a_n-\partial_n a_z\), \(D_n,D_z\) and \(p\) be its planar odd variables, with \(a_n=h_{ne}/Y\), \(a_z=h_{ze}/Y\). Then
\[
 H_b=(ik_n)^2 b_n,\quad Z_b=ik_n b_z,\quad
 F_3=(ik_n)^2 F,\quad U=(ik_n)^2D_n,\quad W=ik_n D_z,\quad p_3=ik_n p .
\]
The planar Gauss and two evolution rows therefore give the local three-dimensional system
\[
 \begin{aligned}
 U+\partial_z W&=p_3,& \dot p_3&=0,\\
 \dot U&=M\partial_z F_3,& \dot W&=-M F_3,\\
 \dot F_3&=K_h^{-1}\partial_z U-K_z^{-1}\Delta_h W,\\
 \dot H_b&=K_h^{-1}U-f^{-1}\Delta_h p_3,&
 \dot Z_b&=K_z^{-1}W-f^{-1}\partial_z p_3 .
 \end{aligned}
\]
These equations also hold at zero horizontal momentum, where each field vanishes. With \(P_3=-I_h\Delta_h-I_z\partial_z^2\) and \(\Lambda=\dot M/M\), eliminate \(F_3,U\) to obtain
\[
 \ddot W-\Lambda\dot W+P_3W=-I_z\partial_zp_3 .
\]
The principal wave symbol is \(I_h(k_x^2+k_y^2)+I_z k_z^2-\omega^2\), the full background metric symbol. With nonzero horizontal momentum the first-order system retains the corresponding odd tensor and material modes. The inverse map to the rotated fields divides by powers of \(k_n\) and so has only a modal meaning. Other polarizations and the physical modes at zero horizontal momentum are outside this set of readouts.

## Full three-dimensional linear support

In the rotated sector the reduced canonical pairs are \((b_n,D_n),(b_z,D_z)\), with \(p=\partial_n D_n+\partial_z D_z\). The Fourier signs yield equal-time kernels on the original torus,
\[
 \{H_b(w),U(w')\}=\Delta_h^2\delta(w-w'),\qquad
 \{Z_b(w),W(w')\}=-\Delta_h\delta(w-w'),\qquad
 \{F_3(w),W(w')\}=\Delta_h^2\delta(w-w').
\]
The cross electric pairings \(\{H_b,W\},\{Z_b,U\}\) are zero, as are the position–position and momentum–momentum pairings. All other kernels in these fields follow by differentiation and Gauss. For example, \(p_3\) commutes with \(F_3,W\), and \(\{W,\dot W\}=M\Delta_h^2\delta\). The delta is the full three-dimensional periodic delta. The derivative factors already make its Fourier symbol vanish at zero horizontal momentum.

The material strain and vorticity in this channel may be taken as
\[
 A_3=I_h H_b+I_z\partial_z Z_b,\qquad V_3=-p_3/D_0 .
\]
These coincide with the planar \(A,V\) at \(k_y=0\), and their equal-time bracket is \(D_0^{-1}\Delta_h P_3\delta\). The local wave for \(W\), with its stationary local source, propagates within the full metric cone. The other variables use derivatives and local time integrals of \(W,p_3\) and initial data. The equal-time differential brackets therefore give an unequal-time metric-causal linear algebra on arbitrary three-dimensional test supports, with no angular or axial spectral projection on the observables. Linear CCR gives vanishing commutators at metric-spacelike separation for the same readings. The complete linear algebra with all sectors and nonlinear products remain open in this construction.

## Replay

The standard-library replay uses rational horizontal rotations. It evaluates the curl of metric fixtures with both odd and even components, checks the full wave and Gauss rows against the rotated equations, and checks the local bracket symbols.

~~~sh
python3 -B ch39-3d-horizontal-curvature.py
~~~
