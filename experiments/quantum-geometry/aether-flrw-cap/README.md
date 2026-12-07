# A homogeneous density bound for the retuned material-reference model

For the retuned spatially flat Einstein–æther branch with the first-gradient clock and rods, real homogeneous evolution with a future clock requires the positive matter density to lie below half the reference weight. The bound is sharp through local bounce solutions with the original homogeneous matter doublet. Turning off the reference weight at fixed Planck scale forces both the homogeneous matter density and the Hubble rate to vanish. [Retuned flat branch](https://github.com/the-omega-institute/trureturing-experiments/pull/1579) · [Material reference action](https://github.com/the-omega-institute/trureturing-experiments/pull/1575) · [Research issue #1614](https://github.com/the-omega-institute/trureturing-experiments/issues/1614)

## Clock charge and lapse constraint

Use the spatially flat aligned ansatz
$$
 ds^2=-N^2\,dt^2+b^2\,d\mathbf x^2,\qquad
 w=N^{-1}\partial_t,\qquad T=T(t),\qquad X^I=x^I .
$$
Let $\tau=\dot T/N>0$, $H=\dot b/(Nb)$, and $M_P^2=1/(8\pi G)>0$. Homogeneity and isotropy include the compensating shifts and rotations of the three rod labels. Their time currents vanish and their spatial currents are independent of $\mathbf x$, so their field equations hold. All spatial components of the æther equation vanish by isotropy. The component parallel to $w$ determines the unit-norm multiplier. The homogeneous matter doublet has its usual positive time kinetic energy and mass potential, since its spatial gradients vanish.

Write $D=1+(c_{13}+3c_2)/2$. The gravitational scale-factor kinetic action per comoving volume is $-3M_P^2D\,b\dot b^2/N$ after removing the Einstein boundary term. The aligned æther adds the contribution from the isotropic expansion; its acceleration, shear and vorticity vanish. The flat retune $c_{13}=0$, $c_2=-2$ gives $D=-2$. [Foster and Jacobson, equations 13–14](https://arxiv.org/abs/gr-qc/0509083)

The homogeneous reference Lagrangian per physical volume is $\eta(\tau-1)^2/2-\rho_R(b)$, where
$$
 \rho_R(b)=\frac{3\eta a}{8}(b^{-2}-1)^2 .
$$
Varying $T$ gives the conserved charge $Q=\eta b^3(\tau-1)$. Varying the lapse at fixed $\dot T$ gives the clock density. The spatial variation gives its pressure.
$$
 \rho_T=\frac{\eta}{2}(\tau^2-1)=\frac{Q}{b^3}+\frac{Q^2}{2\eta b^6},
 \qquad
 p_T=\frac{\eta}{2}(\tau-1)^2 .
$$
The rod pressure is $p_R=-\rho_R+(\eta a/2)b^{-2}(b^{-2}-1)$. In particular, both rod stresses vanish at $b=1$. The lapse constraint reads $3M_P^2D H^2=\rho_m+\rho_T+\rho_R$ with nonnegative matter density $\rho_m$. Hence every solution on the future-clock branch satisfies
$$
 \rho_m+6M_P^2H^2+\rho_R
   =\frac{\eta}{2}(1-\tau^2)<\frac{\eta}{2}.
$$
A nonvacuum solution has $0<\tau<1$ and $-\eta b^3<Q<0$. At zero charge the same equation forces $H=0$, $\rho_m=0$, and $b=1$ for $a>0$. With $\mu_T^2=\eta a/M_P^2$ from the original flat state, the homogeneous density bound is $\rho_m<M_P^2\mu_T^2/(2a)$ and the expansion bound is $H^2<\mu_T^2/(12a)$.

## Sharpness through a local solution

Set $b(0)=1$ and $H(0)=0$. Choose $0<\rho_0<\eta/2$ and take $\tau(0)=\sqrt{1-2\rho_0/\eta}$. For the original matter doublet take $\Phi(0)=0$ and $|\dot\Phi(0)|^2=2\rho_0$ in proper time. Its initial pressure equals $\rho_0$. The lapse constraint holds with the resulting clock charge. The spatial field equation gives at the initial point
$$
 \dot H(0)=\frac{\rho_0+\eta(\tau(0)-1)^2/2}{4M_P^2}>0 .
$$
The homogeneous evolution equations are smooth for $b>0$. The evolution of the scale factor, the spatial equation and the clock and matter equations have a local solution through these data. Conservation of the total perfect-fluid form of the stress propagates the lapse constraint directly through $H=0$. The clock remains future on a neighborhood of the bounce. This realizes every $\rho_0$ below the bound and proves the sharp strict supremum.

For a separately conserved homogeneous dust source with initial density $\rho_0$ the same data yield a bounce with $\dot H(0)=p_T(0)/(4M_P^2)$. In this dust example the total density for $b\ge1$ is
$$
 \rho_{\rm tot}=B(b^{-6}-b^{-3})+A(b^{-2}-1)^2,\qquad
 B=Q^2/(2\eta),\quad A=3\eta a/8 .
$$
Above the bounce it is negative until a unique later turning scale. The ratio $(b-1)b^2(b+1)^2/(b^2+b+1)$ grows strictly from zero to infinity. Indeed $b^2(b+1)^2/(b^2+b+1)=b^2+b^3/(b^2+b+1)$, and both summands increase. This gives a simple upper turning point at ratio $B/A$, with positive total-density derivative there and $\dot H<0$. The lower turning scale $b=1$ and this upper endpoint have distinct local evolutions. Inhomogeneous stability of such backgrounds and other reference couplings remain open.

The rational replay evaluates both initial derivatives for $\eta=M_P^2=1$, $Q=-3/4$, and $\rho_0=15/32$. It also brackets the upper turning scale of the dust example.

~~~sh
python3 ch39-aether-flrw-cap.py
~~~
