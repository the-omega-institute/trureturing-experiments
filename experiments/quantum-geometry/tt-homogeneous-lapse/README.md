# A transverse-traceless metric cubic in the homogeneous lapse equation

The Einstein–Hilbert action gives a positive homogeneous \(h_{00}\) derivative for a transverse-traceless wave at fixed coordinate time. The staggered periodic action below reproduces that derivative with a pure metric cubic and retains an exact finite-box symmetry. Its metric and scalar wave terms have the same sign in the homogeneous lapse equation. [Research issue #1478](https://github.com/the-omega-institute/trureturing-experiments/issues/1478) · [Exact Ward action](../strict-exact-action/README.md)

## Continuum lapse variation

Use signature \((-+++)\), \(G>0\), zero shift, and spatial slices \(T^3\). Set \(g_{00}=-1+\lambda\) and \(N=\sqrt{1-\lambda}\). Hold the coordinate-time interval and the spatial metric perturbation fixed when varying \(\lambda\). In the ADM bulk action the kinetic term is \(N\sqrt{\gamma}(K_{ij}K^{ij}-K^2)/(16\pi G)\) with \(K_{ij}=\dot\gamma_{ij}/(2N)\). For a transverse-traceless perturbation \(u_{ij}\), the first-order trace of \(K\) vanishes. The quadratic spatial integral of \(\sqrt{\gamma}\,{}^{(3)}R\) is \(-\tfrac14\int|\nabla u|^2\,d^3x\), by spatial integration by parts. The TT quadratic is therefore
\[
 S_{\rm TT}^{(2)}(\lambda,u)
  =\frac1{64\pi G}\int
    \bigl(N^{-1}|\dot u|^2-N|\nabla u|^2\bigr)\,dt\,d^3x .
\]
The tensor norms sum over both indices. Both terms give a positive coefficient in the derivative at \(\lambda=0\),
\[
 \partial_\lambda S_{\rm TT}^{(2)}(0,u)
  =\frac1{128\pi G}\int
    \bigl(|\dot u|^2+|\nabla u|^2\bigr)\,dt\,d^3x .
\]
For the canonical scalar the expression before variation is \(\tfrac12\int(N^{-1}\dot\phi^2-N|\nabla\phi|^2-Nm^2\phi^2)\,dt\,d^3x\). Its lapse derivative is \(\tfrac14\int(\dot\phi^2+|\nabla\phi|^2+m^2\phi^2)\,dt\,d^3x\). This equals half the integrated positive scalar energy. [ADM tensor quadratic, Eq. (A10)](https://arxiv.org/pdf/1405.0358#page=17)

The time-translation Taub constraint on compact Cauchy slices requires the corresponding quadratic charge to vanish for integrable perturbations. In the ADM convention above the integrated \(h_{00}\) derivative differs from the Hamiltonian constraint variation by \(dN/d\lambda=-1/2\), shared by the metric and scalar. Their two radiative contributions cannot cancel each other. There is an opposite-sign continuum contribution from a homogeneous trace velocity. On open time the perturbation \(h_{ij}=2Ht\,\delta_{ij}\) solves the linearized equations, has zero spatial curvature, and gives \(K_{ij}^{(1)}=(H/N)\delta_{ij}\) and \(K^{(1)}=3H/N\). Its quadratic action is \(-6H^2/(16\pi G N)\) per coordinate spacetime volume and its lapse derivative is \(-3H^2/(16\pi G)\). This can balance the integrated wave term in the time-translation constraint. A standing wave has zero net spatial momentum. The time charge alone supplies one condition on the second-order data. A nonzero affine trace velocity is unavailable in periodic time, where every homogeneous, spatially constant free tensor mode is also constant in time in its physical components. [Moncrief, compact-Cauchy quadratic constraints](https://doi.org/10.1063/1.522814) · [Brill and Deser, closed flat spaces](https://doi.org/10.1007/BF01645610)

## The staggered cubic

Use the periodic staggered metric \(h=\pi e\), counting-average pairings, spacings \(a_0=\tau,a_1,a_2,a_3\), and \(C=\sum_{j=1}^3(\tau/a_j)^2<1\). Write \(\lambda=\overline{h_{00}}\). Define a spatial TT projection \(\Pi_{\rm TT}\) separately at each time slice, with value zero on the homogeneous spatial mode. In physical-position Fourier coefficients for a spatial angle \(\theta\ne0\), let \(s_j=2\sin(\theta_j/2)/a_j\) and \(P_s=I-ss^{\mathsf T}/|s|^2\). Then
\[
 \Pi_{\rm TT}h=P_s h P_s-\tfrac12P_s\operatorname{tr}(P_s h).
\]
The edge label \(\xi_j\) is located at a \(j\)-edge midpoint. The same half-step difference on that edge grid places \(\delta_i\xi_j\) on the \(ij\) component grid. Its Fourier symbol is \(i s_i\); the symmetric gauge shift is \(i(s_i\widehat\xi_j+s_j\widehat\xi_i)\) and the displayed projection annihilates it. A change of angle representative by \(2\pi\) flips the sign of the corresponding \(s_j\) and of the corresponding half-step Fourier factors. The projection transforms with these same coordinate signs, so it preserves the reality condition including spatial Nyquist angles. The mean of \(\delta_0\xi_0\) is zero by periodicity, hence \(\lambda\) is invariant as well. [Staggered Ward placements](../offshell-staggered-ward/README.md) · [Staggered TT projection](../staggered-tt-quantum/README.md)

Define the pure metric cubic \(J\) by
\[
 J(e)=\frac{\lambda}{128\pi G}
       \left(\|\delta_0\Pi_{\rm TT}h\|_2^2+
       \sum_{j=1}^3\|\delta_j\Pi_{\rm TT}h\|_2^2\right).
\]
Each midpoint difference is squared and averaged on its output component grid. The cubic is invariant under \(e\mapsto e+L\xi\) for the linear coframe displacement \(L\). Its derivative in a unit homogeneous \(h_{00}\) variation is the positive TT form, even at zero scalar. The midpoint differences converge to the corresponding physical derivatives at fixed continuum modes under refinement. The mean and TT projection make \(J\) nonlocal on the box.

## Exact finite-box action and sign on the free shell

In the existing coframe normal form split \(e=q+Lv\), where \(q\) is orthogonal to the linear gauge image and \(v\) is a mean-zero label. The reduced fields \(u=(q,\psi)\) use the dressed scalar \(\psi\). Let \(P\) project onto the kernel of the reduced quadratic Hessian \(\mathscr H\) and \(Q=I-P\). Replace its first-order cubic by \(S_1=S_{\rm Ward}+J\). The added cubic is independent of \(v\) and \(\psi\) under this decomposition and preserves the first-order Ward identity. The strict massless triad exclusion makes the reduced free-shell scalar Ward cubic invariant under constant-label scalar rotations. In the positive-mass case at \(C+(\tau m/2)^2<1\), the equal-mass exclusion gives the same invariance. The rotations fix the coframe, so \(I(u)=S_1(Pu)\) is invariant with the new term. [Strict periodic normal form](../strict-exact-action/README.md) · [Massive cubic exclusion](../staggered-massive-cubic/README.md)

The normal change of reduced fields is
\[
 y=u+\kappa\mathscr H^+\int_0^1\nabla S_1(Pu+tQu)\,dt .
\]
Here \(\mathscr H^+\) is the complementary inverse extended by zero on the free kernel. The quadratic correction is locally invertible as a change of coordinates near zero. Its first-order contribution to \(S_0\) is \(S_1-I\) by the fundamental theorem of calculus and self-adjointness. With the scalar gauge dressing, \(S_0(y)+\kappa I(y)\) pulls back to an exact action with the designated cubic. The exact additive gauge action shifts \(v\) by the mean-zero part of the label and rotates the scalar in \(y\) by its constant part. The reduced coframe is fixed by this latter transformation. The chart and inversion are for a fixed periodic box.

At nonzero real \(\kappa\), criticality first gives \(Qy=0\) and \(dI(y)=0\), since \(\nabla I\) lies in the kernel of \(\mathscr H\). The independent homogeneous \(h_{00}\) direction belongs to this kernel. Its action derivative on the joint free shell is
\[
 \kappa\left[
    \frac1{128\pi G}
       \left(\|\delta_0\Pi_{\rm TT}h\|_2^2+
                  \sum_j\|\delta_j\Pi_{\rm TT}h\|_2^2\right)
      +\frac12\overline{T'_{00}[\phi]}
 \right].
\]
The TT contribution is strictly positive for every nonzero projected tensor, since \(\Pi_{\rm TT}\) has only nonzero spatial modes. Relative to a null TT mode its spatial and temporal derivative squared norms agree exactly. The scalar Euler improvement vanishes on shell and the remaining mean is \(\sum_\theta|\widehat\phi(\theta)|^2\sin^2(\theta_0)/\tau^2\). This vanishes only for constant massless scalars at strict CFL, and only for zero scalar at positive mass and strict massive CFL. The lapse equation therefore excludes every nonzero TT wave and every scalar with positive free energy, for either sign of the common \(\kappa\). The construction tests one homogeneous metric coupling. Other Einstein–Hilbert cubic components and open-time nonlinear metric dynamics remain open. [Scalar mean energy](../strict-lapse-obstruction/README.md) · [Massive scalar mean energy](../massive-lapse/README.md)

## Exact replay

On periods \((6,2,2,1)\), with spacings \((1,2,4,4)\), use \(f(n,x)=\cos(\pi n/3)(-1)^x\), \(h_{22}=-h_{33}=f\), and \(\phi=f\). These fields are free, and the tensor is TT. The temporal and total spatial tensor derivative squared norms both equal one, and the scalar improved energy is \(3/8\). In units \(16\pi G=1\) the two lapse derivatives are \(1/4\) and \(3/16\), for a total \(7/16\) before multiplication by \(\kappa\). The code also checks the staggered gauge shift at a two-axis spatial Nyquist mode and evaluates the continuum trace coefficient. With the same units a continuum standing TT wave of unit coordinate frequency and amplitude two in each of its two opposite diagonal entries has lapse derivative \(1/2\) per spatial volume. A spatially constant massless scalar with unit velocity adds \(1/4\), and a homogeneous trace velocity \(H=1/2\) gives \(-3/4\). This comparison uses open coordinate time.

~~~sh
python3 experiments/quantum-geometry/tt-homogeneous-lapse/ch39-tt-homogeneous-lapse.py
~~~
