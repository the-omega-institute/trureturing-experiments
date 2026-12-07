# The saturated cancellation is lost on nearby strained solutions

The transverse kinetic degeneracy of the constant-coefficient saturated rod–acceleration coupling depends on unit projected rod strain. The same full field equations have homogeneous solutions arbitrarily close to that flat configuration. An isotropically compressed rod configuration on such a solution has a negative physical transverse kinetic direction at every nonzero spatial wave number. [Flat saturated fixture](https://github.com/the-omega-institute/trureturing-experiments/pull/1620) · [Research issue #1623](https://github.com/the-omega-institute/trureturing-experiments/issues/1623)

## Covariant completion at finite strain

Let $a_\mu=w^\nu\nabla_\nu w_\mu$ and let $R^I_\mu=(\delta_\mu^\nu+w_\mu w^\nu)\partial_\nu X^I$ be the three projected rod gradients. Write $m=M_P^2$, $\Delta=c_{14}>0$, $\eta>0$ and $\gamma^2=\eta m\Delta$. Completing the rod-time square gives
$$
 \frac{\eta}{2}\sum_I\left(Z_I+\frac{\gamma}{\eta}a^\mu R^I_\mu\right)^2
 +\frac{m\Delta}{2}
   \left(a_\mu a^\mu-\sum_I(a^\mu R^I_\mu)^2\right).
$$
The projection is exact since the acceleration is orthogonal to $w$. On an orthonormal comoving FLRW slice with scale factor $b$ and $X^I=x^I$, the rod gradients are $R^I_j=b^{-1}\delta^I_j$. The remaining acceleration coefficient is $m\Delta(1-b^{-2})$. It vanishes at unit strain and is negative at every $b<1$.

## Nearby solutions of the same action

Keep $c_{13}=0$ and the positive homogeneous coefficient $D=1+3c_2/2$, for example $c_2=-1/2$. Take the aligned unit æther, the future clock $T=t$ at zero charge, the comoving rods and the matter doublet zero. On this ansatz both the rod-time residual $Z_I$ and the æther acceleration vanish. The acceleration coupling and its first variation vanish there as well. The homogeneous constraint is therefore
$$
 3mD H^2=\frac{3\eta a}{8}(b^{-2}-1)^2 .
$$
For $b_0<1$ the expanding branch is exact in proper time,
$$
 C=\sqrt{\frac{\eta a}{8mD}},\qquad
 b(t)^2=1-(1-b_0^2)e^{-2Ct},\qquad H=C(b^{-2}-1).
$$
The rod equations hold by aligned homogeneity and the æther equation fixes the unit-norm multiplier. The spatial equation follows directly from $\dot H=-2C^2b^{-2}(b^{-2}-1)$ and the rod enthalpy $\rho_R+p_R=(\eta a/2)b^{-2}(b^{-2}-1)$. Thus these background positions and velocities solve the same equations and approach the flat data as $b_0\uparrow1$. [Aligned expansion coefficient](https://arxiv.org/abs/gr-qc/0509083)

## Transverse kinetic test

At a fixed time on the expanding solution, use an orthonormal frame and the transverse spatial-vector gauge. Denote the amplitudes of one polarization by $W$ for the covariant æther, $S$ for the orthonormal shift, and $\chi$ for the rod. With $R=1/b$, the linear rod-time residual is $\dot\chi+R(W-S)$ and the acceleration is $\dot W+HW$. The Einstein extrinsic curvature in this gauge adds exactly $m\kappa^2S^2/4$ for physical wave number $\kappa>0$. At $c_{13}=0$, the æther shear term vanishes, and its twist term depends only on spatial derivatives of $W$. In the term quadratic in æther expansion, the pairing of the homogeneous expansion with the second-order variation can be integrated by parts with its time-dependent coefficient. The remaining term uses the nondifferentiated second-order $w^0$.

For the rod strain, write $B_{IJ}$ as the spatial gradient product minus $U_IU_J$ plus $Z_I Z_J$, where $U_I=\dot\chi-RS$ in the transverse polarization. Since $Z_I=U_I+RW$ at linear order, the two contributions quadratic in $U_I$ cancel. The remaining terms are linear in velocities or in the shift with a field-position factor. Thus the complete velocity and auxiliary Hessian per physical volume is represented by
$$
 \frac{m\kappa^2 S^2}{4}
 +\frac{\eta}{2}(\dot\chi+(\gamma/\eta)R\dot W-RS)^2
 +\frac{m\Delta}{2}(1-R^2)\dot W^2 .
$$
The shift Hessian is $m\kappa^2/2+\eta R^2>0$. Eliminating it replaces $\eta$ in the middle square by $r_b=\eta(m\kappa^2/2)/(m\kappa^2/2+\eta R^2)>0$. The reduced determinant per physical volume is $r_b m\Delta(1-R^2)<0$ at every nonzero wave number for $b<1$. The two-dimensional velocity form is regular. The negative direction gives an instantaneous negative kinetic energy in the Hamiltonian on these time-dependent solutions.

For $m=\eta=\Delta=\gamma=1$, $c_2=-1/2$ and $a=1/2$, the exact slice at $b_0=9/10$ has $H=19/162$. At physical wave number one the reduced kinetic determinant per physical volume is $-19/281$. The rational replay also tests slices closer to $b=1$. Local replacement of the Euclidean contraction by the inverse rod Gram matrix could maintain the square cancellation on every full-rank background. Around the original flat configuration that replacement has the same quadratic action and the same vorticity locality obstruction.

~~~sh
python3 ch39-aether-strained-acceleration.py
~~~
