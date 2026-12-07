# Physical characteristic speeds of the modified mediator action near the vacuum

The projected exterior and divergence action retains the metric tensor principal polarizations at finite background mediator values. We compute the remaining principal modes near the vacuum, with the lapse and both shift sectors eliminated. A strict gap between their bare speeds and the metric speed permits a uniform small-background result in all spatial directions. [Modified kinetic action](https://github.com/the-omega-institute/trureturing-experiments/pull/1699) · [Research issue #1700](https://github.com/the-omega-institute/trureturing-experiments/issues/1700)

Use \(c_{13}=0\), \(0<\alpha=c_{14}<2\), \(c_2>0\), and finitely many modified polar mediators. Assume that their bare speeds \(c_j\) and the scalar and vector bare speeds \(c_S,c_A\) are all strictly between zero and one. In the frozen orthonormal æther frame let \(x_j\) denote the spatial background covector of field \(j\). The amplitudes may point in different directions. The masses and acceleration couplings contribute no second-order principal terms. We work at the frozen principal symbol of the second-order equations.

## Lapse and shift reduction

Take a nonzero real spatial covector \(\mathbf k=K n\), \(|n|=1\). Let \(B_i=h_{0i}\) be the shift, \(a_i=\delta u_i\) the covariant æther perturbation, \(y_j=\delta X_{j,i}\) the spatial mediator perturbation and \(\psi\) the spatial metric scalar. Use scalar æther time gauge \(a_L=0\) and spatial metric gauge \(h_{ij}=2\psi\delta_{ij}+h^{TT}_{ij}\). For \(K>0\) the time coordinate variation changes \(a_L\) by a spatial derivative, and the three spatial coordinate directions remove the scalar shear and vector pieces of the spatial metric. The lapse and both shifts are retained when varying the quadratic principal action. The linearized diffeomorphism identity relates the equations of the four gauge-fixed variables to the varied equations.

The unit constraint and mediator orthogonality give
\[
\delta u^i=a_i-B_i,\qquad
\delta X_{j,0}=-(a-B)\cdot x_j .
\]
Write \(\zeta_{T}=iK B_T\), \(\zeta_L=iK B_L\), \(x_{j,n}=n\cdot x_j\). In this gauge the principal longitudinal electric derivative and the projected divergence are
\[
E_{j,L}^{(1)}=\dot y_{j,L}+iK x_{j,T}\cdot a_T
       -x_{j,T}\cdot\zeta_T-x_{j,n}\zeta_L,\qquad
\Theta_j^{(1)}=iK(y_{j,L}+x_{j,n}\psi).
\]
The transverse electric derivatives are \(\dot y_{j,T}\) and the magnetic terms are the usual spatial curls. For the divergence, the trace of the spatial Christoffel variation is \(-\partial_i\psi\) in the trace sector. The pure tensor perturbation drops out of all these expressions. In particular the mediator corrections enter the shift equations but leave the lapse equation homogeneous in the same background variables as at the vacuum. Eliminating the lapse gives the usual scalar gradient term.

Let \(\lambda=(2+3c_2)/c_2\) and \(\mathcal K=2\lambda\). Before the mediator correction the shifted metric auxiliaries have Lagrangian squares
\[
\frac{M_P^2}{4}|\zeta_T|^2-
\frac{M_P^2c_2}{2}|\zeta_L-\lambda\dot\psi|^2 .
\]
This follows from the Einstein kinetic shift term and the æther expansion term at \(c_{13}=0\). Add the differences between the displayed mediator electric and divergence squares and their zero-background values. The shift Hessian is the vacuum matrix with eigenvalues \(M_P^2/2,M_P^2/2,-M_P^2c_2\), plus a positive matrix of norm bounded by \(\sum_j |x_j|^2\). It remains invertible uniformly for sufficiently small amplitudes. With \(K\) absorbed in \(\zeta_T,\zeta_L\), eliminating these auxiliaries is a smooth matrix operation depending on the field values and direction, without a remaining dependence on the magnitude of the covector.

## A uniform characteristic gap

Normalize the physical coordinates by \(\Psi=M_P\sqrt{\mathcal K}\psi\), \(A_T=M_P\sqrt\alpha\,a_T\), and the canonical mediator components. In all non-tensor coordinates \(q\), the reduced principal Lagrangian per spatial Fourier mode then has the form
\[
\tfrac12\left(\dot q^\dagger M\dot q+
2K\operatorname{Re}(\dot q^\dagger Lq)-K^2q^\dagger Vq\right).
\]
At \(x_j=0\), \(M=I,\ L=0\), and \(V=V_0\) is diagonal with the bare squared speeds. The matrices are continuous in the background amplitudes, uniformly in direction by compactness of the direction sphere. One may use local orthonormal transverse frames, since the bounds are invariant under unitary changes of those frames. For sufficiently small amplitudes \(M\) and \(V\) are uniformly positive.

The first-order Fourier generator in \((Kq,\dot q)\) is skew-adjoint for the positive Hermitian form with matrix \(\operatorname{diag}(V,M)\). Indeed the mixed derivative appears in the equation as \(K(L-L^\dagger)\dot q\) and cancels in the energy derivative. The frozen physical frequencies are real and the positive symmetrizer has uniform upper and lower bounds in direction. For a real characteristic speed \(s\), the non-tensor principal pencil is
\[
V-s^2 M-is(L-L^\dagger).
\]
Put \(c_*=\max(\{c_A,c_S\}\cup\{c_j\})<1\). Take \(\epsilon>0\) so that \(3\epsilon<1-c_*^2\), and restrict the amplitudes until
\(\|M-I\|,\ \|V-V_0\|,\ \|L-L^\dagger\|\le\epsilon\). For \(|s|\ge1\) the pencil is bounded above by
\[
\left[c_*^2+\epsilon-(1-\epsilon)s^2+\epsilon|s|\right]I
\le [c_*^2-1+3\epsilon]I<0 .
\]
For the interval \(r\le|s|\le1\), choose \(r<1\) with \(r^2>(c_*^2+2\epsilon)/(1-\epsilon)\). The same estimate is then at most \([c_*^2+2\epsilon-(1-\epsilon)r^2]I<0\). Thus the non-tensor physical characteristic speeds have a uniform strict margin below the metric speed. The two tensor principal polarizations decouple exactly and have metric speed one for these backgrounds. The argument yields a uniform cone bound over all directions at sufficiently small field values. Construction of a nonlinear hyperbolic reduction and the full interacting observables remain open.

## Replay

The exact rational replay eliminates both shifts in an oblique small-background fixture with one mediator. It builds the reduced kinetic, gradient and antisymmetric velocity matrices, bounds their norms, and checks the strict characteristic gap certificate.

```text
python3 ch39-modified-mediator-small-background-cones.py
```
