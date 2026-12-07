# Clock–expansion mixing preserves the scalar obstruction

A shift-symmetric material action can couple its first gradients to the expansion of the normalized æther. Around the stress-free flat reference vacuum, the same coefficient controls the homogeneous fixed-clock-charge Routhian and the reduced scalar kinetic inertia. A positive homogeneous coefficient gives a negative physical scalar kinetic direction at sufficiently small nonzero wave number. [First-gradient obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/1581) · [Homogeneous reference model](https://github.com/the-omega-institute/trureturing-experiments/pull/1616) · [Research issue #1617](https://github.com/the-omega-institute/trureturing-experiments/issues/1617)

## Reference action and effective coefficient

Let the reference Lagrangian per physical volume be a smooth function $F(Z_A,B_{AB},\Theta)$ with $\Theta=\nabla_\mu w^\mu$ for the normalized timelike æther $w$. Here $Z_A=w^\mu\partial_\mu Y^A$ and $B_{AB}=(g^{\mu\nu}+w^\mu w^\nu)\partial_\mu Y^A\partial_\nu Y^B$ for a clock and three rods. Assume internal shifts and joint spatial rod rotations, and a stress-free Minkowski background with $Y=x$ and $w=\partial_t$. Use $M_P^2>0$, $c_{13}<1$, and $\Delta=c_{14}>0$.

As in the first-gradient model, subtract the background value times the exact material volume form. This sets the stress-related first derivatives to zero and preserves the time-residual Hessian. Subtract the constant coefficient of $\Theta$ as a divergence. At the reference state write $h_0=F_{Z_0Z_0}>0$, $h_R$ for the positive isotropic rod time Hessian, $\sigma=F_{Z_0\Theta}$ and $\xi=F_{\Theta\Theta}$. Rotations exclude a term $Z_I\Theta$ linear in a rod time residual. The terms with one factor of spatial strain contribute position-dependent terms. Define
$$
 c_{2,\mathrm{eff}}=c_2+\frac{\sigma^2/h_0-\xi}{M_P^2},
 \qquad D_{\mathrm{eff}}=1+\frac{c_{13}+3c_{2,\mathrm{eff}}}{2}.
$$

On the homogeneous aligned ansatz, the clock charge per comoving volume is $Q=b^3F_{Z_0}$. At fixed $b,Q$ and near the flat state, $h_0>0$ permits one to solve for $Z_0$ as a function of $\Theta$. The expansion Hessian of the Routhian $F-(Q/b^3)Z_0$ is $\xi-\sigma^2/h_0$. A term linear in $\Theta=3\dot b/(Nb)$ with a coefficient depending on $b,Q$ is a time boundary term at fixed charge. Adding the gravitational action therefore gives the quadratic scale-factor kinetic coefficient $-3M_P^2D_{\mathrm{eff}}$ multiplying $Nb^3H^2$, with $H=\dot b/(Nb)$. The reference volume subtraction only shifts the zero of $Q$. [Expansion coupling in æther cosmology](https://arxiv.org/abs/1309.4778)

## Lapse and shift reduction at nonzero wave number

Take a real scalar Fourier mode at $k>0$. Fix the spatial shear and the longitudinal covariant æther perturbation to zero. The linear æther is the slice normal. In terms of $v=\dot\zeta$ and the shift amplitude $S$,
$$
 K_{ij}=\operatorname{diag}(v,v,v-kS),\qquad K=3v-kS .
$$
The lapse $n$ and shift remain auxiliary. The æther expansion $\Theta$ has linear value $K$, and the clock and rod residuals are $\dot\theta-n$ and $\dot\chi-S$. The spatial-strain variations are independent of velocities and auxiliaries at this order. Completing the clock square adds $\sigma K/h_0$ to its residual and changes the trace coefficient to $c_{2,\mathrm{eff}}$.

Set $A=1-c_{13}>0$ and $B=1+c_{2,\mathrm{eff}}$. A triangular change of variables with unit absolute Jacobian uses independent $(v,S)$, $n$, the completed clock residual, and the rod residual. At fixed field positions the Hessian is then a direct sum of the three positive coefficients $M_P^2\Delta k^2,h_0,h_R$ and the gravity block
$$
 M_P^2
 \begin{pmatrix}
 3(A-3B)&(-A+3B)k\\
 (-A+3B)k&(A-B)k^2
 \end{pmatrix}.
$$
Its determinant is $2A(A-3B)M_P^4k^2=-4A D_{\mathrm{eff}}M_P^4k^2$. In the original lapse and shift variables, the auxiliary Hessian tends to $\operatorname{diag}(h_0,h_R)$ as $k\to0$, so it is positive at sufficiently small $k>0$. The Schur complement has the inertia of the full augmented form with these two positive auxiliary directions removed. Consequently $D_{\mathrm{eff}}>0$ gives exactly one negative scalar kinetic direction and an invertible reduced kinetic Hessian throughout a small nonzero band.

When $D_{\mathrm{eff}}<0$, the gravity block and the full augmented form are positive at every $k>0$. This gives positive reduced scalar kinetic energy there. At $D_{\mathrm{eff}}=0$ the gravity block has one null direction. The lapse and shift block is still positive, since a null vector of the augmented form has $n=S=0$. The reduced Hessian then has a null direction at every $k>0$. The kinetic signs are independent of the potential and terms linear in velocity. Stability of those remaining sectors and effects beyond expansion-only derivative couplings are open.

The rational replay forms the original augmented Hessian before completing the square, checks its exact determinant, and compares three signs of $D_{\mathrm{eff}}$ at nonzero momenta. It includes nonzero clock–expansion mixing and nonzero $c_{13}$.

~~~sh
python3 ch39-aether-expansion-mixing.py
~~~
