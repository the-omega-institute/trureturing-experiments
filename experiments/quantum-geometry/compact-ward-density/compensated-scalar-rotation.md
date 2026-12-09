# A causal pointer for the paired Ward tide

Start with the [radial scalar collision](radial-scalar-ward-packet.md). Its two null profile coordinates are $p=t-r\in[2,3]$ and $q=t+r\in[6,7]$. Use a common target doublet $v=(0,\Phi_f)$ for each channel. A finite-energy pointer carries the prepared angle, and the curvature interaction uses a fixed internal analyzer.

## Pointer and compensation

Let $h$ be smooth with support in $[7/4,13/4]$ and equal to one on $[2,3]$. The pointer doublet for an angle $|\theta|\le A=\pi/2$ is $P=(\theta,\sqrt{A^2-\theta^2})\Phi_h$, where $\Phi_h=(h(t-r)-h(t+r))/r$. On the writing slice $t_0=5/2$, both pointer Cauchy data vanish for $r>3/4$. Finite propagation confines the future signal to $r\le t-7/4$. Every event in the collision has $p\ge2$, which puts it inside the causal future of that ball with a null-coordinate margin of at least $1/4$. The model specifies local conditioned data on a ball. Writing the data requires a measurement interaction in its causal past. [Local probe instruments](https://arxiv.org/abs/1810.06512)

Use the free matter clock $T$ and rods $X^i$ of the radial collision. Set $\alpha=\eta(T)\rho(X)P_1$. Here $\eta$ is zero for $T\le3$ and one for $T\ge7/2$. Take $\rho(X)=|X|$ on the collision shell and extend it smoothly over $X=0$. The compact clock data can be chosen with $T(0)=0$ and $0\le\dot T(0)\le1$. The spherical mean formula then gives $0\le T(t,\mathbf x)\le t$ at $t\ge0$. Thus the gate is off everywhere on $t_0$. In the collision, $T=t$, $\rho(X)=r$ and $\Phi_h=1/r$, so $\alpha=\theta$ exactly.

For the fixed antisymmetric generator $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$, write $\Psi=e^{\alpha J}v$ and use the covariant kinetic derivative

$$
D_\mu\Psi=\nabla_\mu\Psi-J\Psi\,\nabla_\mu\alpha .
$$

The chain rule gives $D_\mu\Psi=e^{\alpha J}\nabla_\mu v$. Consequently the scalar kinetic Lagrangian of $\Psi$ equals the free $v$ kinetic Lagrangian for every metric, with exact equality of their Hilbert stress tensors. This includes the interval in which $\alpha$ changes. The pointer term is a sum of ordinary free kinetic terms and its tensor equals $A^2T[\Phi_h]$, independent of the angle. The clock, rods and second collision field are common. Written in the variables $v,P,T,X^i$, the kinetic equations at $G=0$ are the free wave equations. The curvature interaction has zero matter variation on the flat background. [Free matter frame and stress variation](radial-scalar-ward-packet.md#prepared-wave-fields-and-common-stress)

## Curvature observable and control

Use the previous local Ward curvature interaction with the coefficient $W_{\rm fixed}=\Psi_1\Phi_g$. Its metric variation gives the spatial Ward stress, with zero contribution to the flat energy density, current and trace. A fixed analyzer gives

$$
W_{\rm fixed}=\sin(\theta)\,\Phi_f\Phi_g
$$

on the overlap. This equality is global because the product vanishes outside the overlap. In the variables $v,P,T,X^i$ the same curvature interaction contains the explicit factor $e_1^{\mathsf T}e^{\alpha J}v$, so the pointer still controls the physical source. A second model run uses the analyzer $e^{\alpha J}e_1$ in the curvature term. That contraction is $e_1^{\mathsf T}v=0$ everywhere and the Ward tide vanishes.

For the paired spatial axes, choosing $\theta_i=\arcsin m_i$ gives the previously calibrated finite-radius tide vector multiplied channel by channel by $m_i$. An angle such as $\theta=\arcsin(3/5)$ predicts $3/5$ of the unit reference tide at each reception phase. The leading response uses fixed conditioned pointer data, the common retarded boundary condition and the prescribed curvature coupling. The local measurement dynamics that writes those data and the nonlinear backreaction are separate open problems. [Calibrated radial response](radial-scalar-ward-packet.md#exterior-tide-at-finite-radius)

Run `python3 ch39-compensated-scalar-rotation.py` from this directory. The replay compares ordinary and compensated spacetime jets with exact rational arithmetic and uses the radial certificate at both pulse phases for five amplitudes.
