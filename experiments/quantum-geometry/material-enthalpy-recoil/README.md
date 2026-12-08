# Enthalpy energy of the marked material recoil

The homogeneous label drift in the marked pressure action has a positive recoil energy whose quadratic coefficient is the inverse of the total enthalpy, with the spatial metric used to take the norm of the charge. On a prescribed isotropic radiation background the entire excess energy of this drift redshifts as \(a^{-1}\). The compact quantum recoil reduction consequently gives a self-adjoint momentum multiplier with exact conformal-time evolution for this homogeneous material contribution. [Research issue #1993](https://github.com/the-omega-institute/trureturing-experiments/issues/1993) · [Classical marked recoil](https://github.com/the-omega-institute/trureturing-experiments/pull/1869) · [Compact quantum recoil](https://github.com/the-omega-institute/trureturing-experiments/pull/1992)

## Fixed-slice material Hamiltonian

Use a prescribed proper-time, zero-shift isotropic metric \(-dt^2+a(t)^2dx^2\) with coordinate volume \(V\), and take \(Z^A(x,t)=x^A+X^A(t)\) in the identity-winding chart. The material volume form is \(D_0dZ^1\wedge dZ^2\wedge dZ^3\). Its current has coordinate velocity \(-\dot X\) and slice number density \(D_0/a^3\). With \(s=a^2|\dot X|^2<1\), the rest particle density is \((D_0/a^3)\sqrt{1-s}\). For rest energy density \(\rho(n)=C n^{1+w}\), the material action in this homogeneous configuration has Lagrangian

\[
 L=-M_0(1-s)^{(1+w)/2},\qquad
 M_0=V C D_0^{1+w}a^{-3w}.
\]

The canonical charge is the total \(Q=\partial L/\partial\dot X\) with the same volume normalization as the compact reduction. Its sign reflects the label velocity. The Legendre transform yields

\[
 Q_i=(1+w)M_0(1-s)^{(w-1)/2}a^2\dot X_i,
 \qquad H=M_0(1+ws)(1-s)^{(w-1)/2}.
\]

The integrated fluid stress has the same energy. The slice energy density is \((\rho+w\rho)/(1-s)-w\rho\), so multiplying by \(Va^3\) reproduces \(H\). For physical speed \(v=\sqrt s\), the physical momentum magnitude \(p=|Q|/a\) is \((1+w)M_0 v(1-v^2)^{(w-1)/2}\). Its derivative has the sign of \(1-wv^2\). For \(0\le w<1\) it grows strictly from zero to infinity. Thus the Legendre transform is defined at all finite charges, and \(dH/dp=v<1\). [Comoving-coordinate perfect fluid action](https://arxiv.org/abs/1107.0731) · [Material-label action in the marked model](https://github.com/the-omega-institute/trureturing-experiments/tree/019029860e400d18ae8fbcc5d50592b11d6d9632/experiments/quantum-geometry/material-action)

For small \(|Q|\) at fixed \(a>0\),

\[
 H-M_0=\frac{|Q|^2}{2a^2(1+w)M_0}+O(|Q|^4).
\]

The product \((1+w)M_0\) is the integrated background enthalpy. On an exact constrained curve whose mean recoil is \(Q(\epsilon)=-\epsilon^2 P_c^{(2)}+O(\epsilon^3)\), this pure charge term contributes

\[
 \epsilon^4\frac{|P_c^{(2)}|^2}{2a^2(1+w)M_0}+O(\epsilon^5).
\]

The homogeneous calculation determines a coefficient of the matter Hamiltonian at the isotropic background. An isolated nonzero homogeneous tilt would need a compensating centered momentum to satisfy the mean shift equation. Mixed charge and inhomogeneous terms and the gravitational constraints also contribute to the full fourth-order energy and remain to be computed.

## Radiation redshift and the compact-row operator

At \(w=1/3\), set \(M_*=V C D_0^{4/3}\), so \(M_0=M_*/a\). The charge relation for \(s\) now has no scale factor,

\[
 \frac{9|Q|^2}{16M_*^2}=s(1-s)^{-2/3},\qquad
 H-M_0=a^{-1}\mathcal E(Q),\qquad
 \mathcal E(Q)=M_*\bigl[(1+s(Q)/3)(1-s(Q))^{-1/3}-1\bigr].
\]

The function is even, nonnegative and increasing in the charge magnitude. It obeys \(\mathcal E'(r)=\sqrt{s(r)}<1\) for \(r=|Q|>0\), grows as \(r\) at large \(r\), and expands at zero as

\[
 \mathcal E(Q)=\frac{3|Q|^2}{8M_*}-\frac{9|Q|^4}{256M_*^3}+O(|Q|^6).
\]

On the physical space of the compact recoil row, \(Q=-P\) and the joint momentum spectrum is integral in the \(2\pi\)-periodic, \(\hbar=1\) convention. Joint spectral calculus gives the self-adjoint multiplier \(a(t)^{-1}\mathcal E(P)\), using the domain of \(\mathcal E(P)\) throughout the prescribed interval. Since all these operators are functions of the same joint spectrum, this term evolves exactly by

\[
 U(t,t_0)=\exp[-i(\eta(t)-\eta(t_0))\mathcal E(P)],
 \qquad \eta(t)=\int^t\frac{du}{a(u)}.
\]

For the exact expanding radiation background \(a=\sqrt t\), the phase interval is \(2(\sqrt t-\sqrt{t_0})\). This gives the quantum evolution of the calculated homogeneous term on the prescribed geometry. The reference backreaction and the full quantum Hamiltonian constraint remain open.

## Replay

```sh
python3 -B ch39-material-enthalpy-recoil.py
```

The rational replay uses \(r=(1-s)^{1/3}\) as a parameter for the radiation branch. It checks the exact Legendre transform against the stress energy, subluminal momentum derivative, quadratic and quartic coefficients, and exact scale-factor cancellation. It also follows the relative phase of two charge sectors through a conformal-time interval.
