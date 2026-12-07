# Uniform principal energy for a continuum of modified mediators

Let the species measure be positive and sigma-finite, with measurable bare speeds in \(0<c_-\le c(\sigma)\le c_+<1\). Use the Einstein–æther parameters and the modified electric, curl and divergence action of the finite calculation. Assume its scalar and vector bare speeds are strictly between zero and one. Take a frozen orthonormal æther frame and a mediator background \(x\in L^2(\mu;\mathbb R^3)\). If its norm is sufficiently small, the continuum reduced physical symbol has a uniformly positive conserved energy, exactly metric tensor branches, and a strict submetric spectral bound on every other physical mode. The estimate includes continuous spectrum and holds with the same constants for finite species measures obeying the hypotheses. [Finite-mediator principal calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1702) · [Research issue #1712](https://github.com/the-omega-institute/trureturing-experiments/issues/1712)

## The shift still has three components

Let \(n\) be a unit spatial covector and \(K>0\). In the spatial gauge of the finite calculation use the normalized non-tensor phase coordinates \(q=(\Psi,A_T,y)\) on
\[
\mathcal H=\mathbb C\oplus n^\perp_{\mathbb C}\oplus L^2(\mu;\mathbb C^3).
\]
Write \(\psi=\Psi/(M_P\sqrt{\mathcal K})\), \(a_T=A_T/(M_P\sqrt{\alpha})\), \(\lambda=(2+3c_2)/c_2\), and \(\mathcal K=2\lambda\). Use rescaled shifts \(r_T=\zeta_T\), \(r_L=\zeta_L-\lambda\dot\psi\). Their vacuum Hessian is
\[
D=\operatorname{diag}(M_P^2/2,M_P^2/2,-M_P^2c_2).
\]
Denote \(\rho=\|x\|_{L^2}\), \(d_0=\min(M_P^2/2,M_P^2c_2)>0\), and define \(Jr=x_T\cdot r_T+x_n r_L\), a map from \(\mathbb C^3\) to scalar \(L^2(\mu)\). Its norm is bounded by \(\rho\).

The longitudinal electric block is \(F-Jr\), with
\[
F=\dot y_L+iK x_T\cdot a_T-\lambda x_n\dot\psi .
\]
The modified divergence is \(iG\), with \(G=K(y_L+x_n\psi)\). The transverse electric derivatives and the magnetic parts retain their vacuum forms. The lapse equation and the tensor block are the same as in the finite reduction, because the pointwise electric and divergence expressions have no lapse or tensor variation in this gauge. Integration over species preserves those zero couplings.

The shift enters the physical Lagrangian through
\[
\tfrac12\langle r,Dr\rangle+\tfrac12\|F-Jr\|^2 .
\]
Its Hessian \(D+J^\dagger J\) is invertible when \(\rho^2<d_0\), with inverse norm at most \((d_0-\rho^2)^{-1}\). Eliminating this finite block yields the quadratic form \(\langle F,W F\rangle/2\), where
\[
W=I-J(D+J^\dagger J)^{-1}J^\dagger,\qquad
\|W-I\|\le\frac{\rho^2}{d_0-\rho^2}.
\]
This is an exact elimination on the Hilbert space. The possible indefinite sign of \(D\) does not change the inverse perturbation bound.

## Bounds on the entire physical spectrum

Use \(v=(\dot q,Kq)\). Let \(F_0=\dot y_L\) and \(G_0=Ky_L\), viewed as operators of \(v\), with norms at most one. With
\[
u=\left(\frac{1}{M_P\sqrt{\alpha}}+
         \frac{\lambda}{M_P\sqrt{\mathcal K}}\right)\rho,\qquad
b=\frac{\rho}{M_P\sqrt{\mathcal K}},
\]
we have \(\|F-F_0\|\le u\) and \(\|G-G_0\|\le b\). The difference from the vacuum Lagrangian has quadratic-form Hessian \(F^\dagger W F-F_0^\dagger F_0-G^\dagger c^2 G+G_0^\dagger c^2G_0\), where \(c^2\) acts by multiplication. Its norm is at most
\[
\eta=(2u+u^2)+\frac{\rho^2}{d_0-\rho^2}(1+u)^2+c_+^2(2b+b^2).
\]
Indeed expand the two vacuum differences using \(F-F_0\) and \(G-G_0\), then bound the extra \((W-I)\) term by the preceding Schur estimate. All bounds are uniform in \(n\) and depend on no discretization dimension.

In the non-tensor reduced Lagrangian denote the kinetic, mixed and stiffness blocks by \(M,L,V\), with the same sign as in the finite model. The three block estimates are \(\|M-I\|,\|V-V_0\|,\|L\|\le\eta\). The multiplication part of \(V_0\) is \(c(\sigma)^2\), and its remaining eigenvalues are the scalar and vector bare speeds squared. Thus \(M,V\) are uniformly positive for small \(\rho\). On the phase variables \((Kq,\dot q)\) the normalized bounded generator is skew-adjoint in the Hilbert norm with block weights \(V,M\). Conjugation by the positive square root of that norm makes the generator skew-adjoint in the original Hilbert space. Its spectrum is therefore imaginary, with no eigenbasis assumption.

For a candidate real speed \(s\), take the Fourier convention in which the pencil is \(V-s^2M-is(L-L^\dagger)\). Invertibility of this pencil is equivalent to resolvent invertibility of the normalized companion at the corresponding imaginary frequency, by eliminating the velocity component. Let \(c_*=\max(c_+,c_A,c_S)\), and choose \(c_*<s_*<1\). For \(|s|\ge s_*\) the pencil is bounded above by
\[
\bigl[c_*^2+\eta-(1-\eta)s^2+2\eta|s|\bigr]I .
\]
For small enough \(\rho\), the scalar bracket is decreasing as a function of \(|s|\ge s_*\) and strictly negative at \(s_*\). For example it suffices to impose \(\eta<s_* /(1+s_*)\) and \(\eta<(s_*^2-c_*^2)/(1+s_*)^2\). A bounded self-adjoint operator with this strictly negative upper bound is invertible. This excludes both point and continuous spectrum at and beyond \(s_*\). Positivity of \(V\) and the same pencil near \(s=0\) also give a uniform nonzero-speed gap for the companion. The decoupled tensor block retains exactly the two metric polarizations.

## The essential spectrum

The corrections to the vacuum Hessian all have finite rank. The maps \(F-F_0\) and \(G-G_0\) have finite-dimensional domains of dependence in \((\dot q,Kq)\), and \(W-I\) factors through the three shifts. Since \(M^{-1}-I=-M^{-1}(M-I)\), the corresponding generator is a finite-rank perturbation of the vacuum generator. Invariance of Fredholm essential spectrum under finite-rank perturbations shows that the continuum essential speeds are exactly those of the bare multiplication operator, taken with both signs. For \(s\in\mathbb R\), this means that \(L^2(\mu|_{\{|c-|s||<\epsilon\}})\) is infinite dimensional for every \(\epsilon>0\). Indeed these are the local spectral subspaces of the vacuum multiplication part. Discrete species of finite multiplicity can contribute isolated eigenvalues outside that essential set. For an atomless species measure the set is the positive and negative essential range of \(c\). The two transverse mediator polarizations themselves keep exact multiplication by \(c(\sigma)^2\) in the stiffness, since the shift and divergence corrections only use the longitudinal mediator amplitude.

These are frozen physical principal results for square-integrable mediator backgrounds. The estimates do not involve the mass or acceleration terms, which have lower derivative order. A nonlinear Cauchy theory for the continuum and recovery of the original matter spectrum remain open.

## Replay

The exact rational replay checks the finite shift elimination and the dimension-independent estimates with progressively refined dyadic quadrature and oblique polarization. The operator proof applies to the Hilbert continuum.

```text
python3 ch39-continuous-mediator-principal.py
```
