# Mixed material recoil energy on a marked slice

The pure homogeneous charge term in the material Hamiltonian is positive. On a fixed Gaussian slice, its mixed term with an inhomogeneous label and momentum can make the total material energy change from adding the compensating mean charge negative. The leading change is fourth order on a constrained curve with quadratic recoil. An explicit transverse shear gives a negative coefficient. [Research issue #1996](https://github.com/the-omega-institute/trureturing-experiments/issues/1996) · [Homogeneous enthalpy contribution](https://github.com/the-omega-institute/trureturing-experiments/pull/1995) · [Exact mean shift row](https://github.com/the-omega-institute/trureturing-experiments/pull/1869)

## Local kinetic tensor and the fourth-order difference

Use proper normal time on one slice, with prescribed spatial metric \(\gamma\) and identity-winding labels \(Z=x+\pi\). Write \(F^A{}_i=\partial_i Z^A\), with positive determinant. The normal-frame slice number density is \(D_0\det F/\sqrt{\det\gamma}\). Set

\[
 m_0=C D_0^{1+w}(\det F)^{1+w}(\sqrt{\det\gamma})^{-w},
 \quad A=\frac{F\gamma^{-1}F^\top}{(1+w)m_0}.
\]

In the local Legendre transform for the material Hamiltonian density, the velocity is \(-F^{-1}\dot Z\), the label kinetic metric is \(F^{-\top}\gamma F^{-1}\), and \(A\) is the inverse of the quadratic enthalpy Hessian. Near \(\Pi=0\) the density is \(m_0+\frac12\Pi^\top A\Pi+O(|\Pi|^4)\). The remainder is even and its momentum derivative is \(O(|\Pi|^3)\) uniformly in a smooth neighborhood of the comoving reference.

Fix the spatial labels and metric while comparing two momenta. Write \(\Pi=\widetilde\Pi+Q/V\), with coordinate volume \(V\) and \(\int\widetilde\Pi=0\). Suppose a smooth family has \(\widetilde\Pi=\epsilon p+O(\epsilon^2)\), \(Q=\epsilon^2Q_2+O(\epsilon^3)\), and \(A=A_0+\epsilon\delta A+O(\epsilon^2)\) with constant \(A_0\). The difference in the spatially integrated material normal energies is

\[
 \begin{split}
 H_{\rm mat}(\widetilde\Pi+Q/V)-H_{\rm mat}(\widetilde\Pi)
 =\epsilon^4\left( Q_2^\top\langle\delta A\,p\rangle
       +\frac{1}{2V}Q_2^\top A_0Q_2\right)+O(\epsilon^5).
 \end{split}
\]

Here \(\langle\cdot\rangle\) denotes the coordinate mean. The constant part of the mixed coefficient integrates to zero by the exact mean-free condition. The change in the fourth-order velocity remainder begins at fifth order because it is tested against \(Q/V=O(\epsilon^2)\). On an exact solution of the mean shift row, \(Q_2=-P_c^{(2)}\), which includes all centered translation contributions of the initial tangent. The comparison uses the same labels and geometry in both evaluations of the material Hamiltonian. It determines a matter contribution and leaves the full gravitational fourth-order energy open.

## A transverse mean-charge fixture

At a homogeneous isotropic spatial metric \(a^2I\), take \(\pi^2=\epsilon\cos x^1\), all other displacements zero, and \(\widetilde\Pi_2=\epsilon\sin x^1\), with other components zero. Use coordinate period \(2\pi\). The spatial label map has determinant one exactly. With centered geometric and mediator translation charges set to zero for this fixture, the mean matter charge in the first direction is \(-V\epsilon^2/2\). The compensating total reference charge is \(Q=V\epsilon^2 e_1/2\). Write \(A_0=a_0 I\) for \(a_0=[a^2(1+w)m_0]^{-1}\). Then \(\delta A^{12}=-a_0\sin x^1\), so the two terms in the fourth-order coefficient are \(-a_0V/4\) and \(+a_0V/8\). Their sum is \(-a_0V/8\).

The sign also follows directly from the pointwise normal momentum. At fixed spatial metric and determinant one the quadratic energy density is \(a_0|F^\top\Pi|^2/2\). The first component of \(F^\top\widetilde\Pi\) is \(-\epsilon^2\sin^2 x^1\). The shift adds its opposite mean \(+\epsilon^2/2\), because \(F^\top e_1=e_1\). Thus the squared component loses exactly the square of its spatial mean upon integration. The longitudinal squared momentum controls higher constitutive terms, whose difference begins beyond the displayed coefficient.

## Signs on actual linear constraint tangents

The transverse fixture is also the leading material datum of a smooth exact constrained curve. In the canonical Gaussian slice chart choose the metric perturbation to vanish and set the only first-order metric momentum-density entries to \(\delta\pi_\gamma^{12}=\delta\pi_\gamma^{21}=-\cos x^1/(2a^2)\). The canonical shift row contains

\[
 -2\gamma_{ij}\nabla_k\pi_\gamma^{jk}+\Pi_A\partial_i Z^A
\]

with the æther and mediator canonical terms. At the aligned comoving background those terms have zero variation for vanishing covariant æther and mediator tangents. The metric term cancels \(\delta\Pi_2=\sin x^1\) in direction two, and the other linear shift rows vanish. The linear lapse row also vanishes. The spatial metric and slice number density have zero variation, the off-diagonal momentum is trace-free in the isotropic background, and the material normal energy has zero momentum derivative at rest. The æther unit constraint is incorporated in the covariant spatial chart. Thus these data belong to the linear constraint kernel. The unrestricted mean-charge construction integrates them to exact data. Its correction starts at second order. Since the geometric positions vanish to first order, the centered geometric translation momentum contributes zero to \(P_c^{(2)}\); the material value stays \(-Ve_1/2\). The order-four result therefore survives on the corresponding exact initial-data curve. [Marked extension from the linear kernel](https://github.com/the-omega-institute/trureturing-experiments/tree/f7ec487f742a777d9cbdb833de61746d37c90a87/experiments/quantum-geometry/marked-taub-recoil)

The same comparison has a positive coefficient on the transverse mediator tangent of the marked extension. There \(p=0\) in the material sector and \(P_c^{(2)}\ne0\), so only the positive pure charge term survives at fourth order. The sign of the material energy change therefore depends on the centered tangent. Both evaluations keep the same metric and labels, and the mean-free comparison datum can fail the shift equation. The full nonlinear gravitational energy includes further terms.

## Replay

```sh
python3 -B ch39-mixed-recoil-energy.py
```

The exact replay uses the constant, second and fourth trigonometric moments to compute the two charge terms and the equivalent squared-momentum difference for the transverse fixture. It also checks the quartic coefficient for several shear profiles and enthalpy normalizations.
