# Quantum vorticity on a gravitating marked reference

For the homogeneous positive-pressure Einstein–æther–mediator branch, a material strain and a transported vorticity component are compact diffeomorphism-invariant linear observables. Their Peierls bracket grows as the square of the spatial mode number. In every positive state of the joint marked algebra with distributional two-point functions, this forces singular vorticity at zero temporal frequency. The obstruction applies to quantum perturbations of the coupled equations, with gravity and the other fields included in the Peierls operator. [Research issue #1850](https://github.com/the-omega-institute/trureturing-experiments/issues/1850)

## The comoving homogeneous development

Take constant normal-energy profile \(\mu>0\) and zero coordinate momentum in the pressure-supported constraint construction. The translation-equivariant projected inverse leaves only the homogeneous trace correction. In the ensuing Euler development the translation and coordinate reflection symmetries preserve homogeneity, a diagonal spatial metric and zero spatial components of both fluid and æther velocities. One can apply these reflections to the Euler system before introducing the oriented material form. In proper time with zero shift on a short slab \(I\times\mathbb T^3\), use
\[
 \bar U=\bar u=\partial_t,\quad \bar Z^i=x^i,\quad
 \bar \gamma=\operatorname{diag}(\bar\gamma_{11}(t),\bar\gamma_{22}(t),\bar\gamma_{33}(t)).
\]
The two velocities coincide here because homogeneity and the three reflections forbid a spatial part for either field. Number conservation gives a constant positive coordinate number density \(D_0=\sqrt{\det\bar\gamma}\,\bar n\). Use the fixed material form \(\omega=D_0\,dZ^1\wedge dZ^2\wedge dZ^3\). The canonical label momentum vanishes in the background. As at the vacuum limit, the æther expansion \(\vartheta=\nabla_\mu u^\mu\) has nonzero proper-time derivative after restricting to a sufficiently small positive matter amplitude and short slab. Then \((\vartheta,Z)\) is a relational chart with circle-valued spatial coordinates. [Exact pressure-supported development](https://github.com/the-omega-institute/trureturing-experiments/tree/4d85ed0de57fc81dbe33f2492a5cf15106edd6db/experiments/quantum-geometry/pressure-reference) · [Material label action](https://github.com/the-omega-institute/trureturing-experiments/tree/019029860e400d18ae8fbcc5d50592b11d6d9632/experiments/quantum-geometry/material-action)

## The compact source for a material charge

Let \(\eta\) be a smooth divergence-free vector field on the material torus. Write \(V_\eta\) for its linearized solution, whose only component is \(\delta Z=\eta(\bar Z)\). Its exact finite flow preserves the material form and all geometric fields. The Noether charge \(Q_\eta(t)=\int_{\mathbb T^3}\Pi_A\eta^A(Z)\,d^3x\) is the slice flux of the conserved relabeling current. Its first variation is invariant under linear spacetime diffeomorphisms and is independent of the slice on solutions. The material markings are retained in the observables.

For a smooth time step \(\chi\) equal to zero in the early part of the slab and one in the late part, define the compact source
\[
 f_\eta=\delta\int_I \chi'(t)Q_\eta(t)\,dt .
\]
The variation of the material action along \(\delta Z=\chi(t)\eta(Z)\) is exactly \(\int_I\chi'Q_\eta\). Its term proportional to \(\chi\) vanishes by pointwise invariance under volume-preserving relabeling. Differentiation at the exact solution against compact test variations gives \(f_\eta=P(\chi V_\eta)\), where \(P\) is the full Euler Hessian acting on metric, æther, mediator and label perturbations. Indeed the term from differentiating the field-dependent generator is a first variation on compactly supported fields at an exact solution. The source is a smooth compact density with \(R^\dagger f_\eta=0\) by the linear Ward identity \(R^\dagger P=0\). Also \(PV_\eta=0\). The one-sided responses \(\chi V_\eta\) and \((\chi-1)V_\eta\) solve the same sourced ungauged equation. The retarded and advanced gauge fixes with zero data identify them with the corresponding Peierls responses modulo diffeomorphisms. Thus the retarded-minus-advanced operator obeys \(E f_\eta=V_\eta\) modulo gauge. In particular \(\{A,\delta Q_\eta\}=\delta A(V_\eta)\) for any compact invariant linear observable \(\delta A\), using this convention for the Peierls sign. [Causal Peierls construction](https://github.com/the-omega-institute/trureturing-experiments/tree/50aac1a5e85fa110131b30709f4c900ce8591e2d/experiments/quantum-geometry/pressure-peierls)

## The strain and vorticity bracket

The material strain has components \(B^{AB}=g^{-1}(dZ^A,dZ^B)\). The background has \(\bar B^{12}=0\) throughout the slab. Use real normalized spatial tests \(s_n=N\sin(nx^1)\) and \(e_n=N\cos(nx^1)\) for positive integers \(n\), with \(N\) chosen in coordinate \(L^2(\mathbb T^3,d^3x)\). A linearly invariant readout \(A_n\) of \(B^{12}\) is obtained by smearing in the relational chart against the mode in \(Z^1\) and a fixed clock bump. Choose the signed pullback of the clock-density bump to be \(H(t)\,dt\), with \(H\ge0\) smooth, compactly supported and of unit integral. This choice accounts for either orientation of the clock. At first order only the strain varies in the integral because the background off-diagonal component vanishes. Take \(\eta_n=N\cos(nZ^1)\partial_{Z^2}\). Its variation of the strain is \(-n\bar\gamma^{11}(t)s_n(x)\), so
\[
 \{A_n,\delta Q_{\eta_n}\}=-n b_*,
 \qquad b_*=\int_I H(t)\bar\gamma^{11}(t)\,dt>0.
\]

Let \(h=\rho'(n_{\rm f})\) be the specific enthalpy, with \(n_{\rm f}\) the number density. Define the two-form \(\Omega=d(hU^\flat)\). The barotropic Euler equation gives \(\iota_U\Omega=0\), and \(d\Omega=0\) by definition. The background has \(\bar\Omega=0\) since \(\bar h\) depends only on proper time. Consequently \(\delta\Omega\) is invariant under linearized spacetime diffeomorphisms and satisfies
\[
 \iota_{\bar U}\delta\Omega=0,\qquad d\delta\Omega=0,\qquad
 \mathcal L_{\bar U}\delta\Omega=0 .
\]
In particular the spatial components are static. One can read \(\delta\Omega_{12}\) by pulling back \(\Omega\) to the material chart and varying at the background, with compact time smearings. The variation of the chart drops out since \(\bar\Omega=0\).

The covariant momentum identity is \(\Pi_A\partial_i Z^A=-\mathcal D h U_i\), where \(\mathcal D=\sqrt{-g}\,n_{\rm f}U^0\). The identity follows in a unit-lapse, zero-shift frame from the material Legendre map. With lapse \(L\) and shift \(B^i\), the normal relative velocity is \((b^i+B^i)/L\), for coordinate drift \(b^i\), and differentiating the Lagrangian with respect to \(b^i\) cancels its factor of \(L\). This yields the same identity for any lapse and shift. Linearizing at zero background covariant spatial velocity gives \(\delta\Pi_i=-D_0\delta(hU_i)\). Therefore
\[
 W_n=\delta\Omega_{12}(s_n)=\frac{n}{D_0}\delta Q_{\eta_n},
 \qquad \{A_n,W_n\}=-\frac{b_*}{D_0}n^2 .
\]
Here \(\delta\Omega_{12}(s_n)\) uses any unit-integral compact time weight, by staticity. The sign follows by integrating \(\partial_1\delta(hU_2)\) against \(s_n\). For a general real spatial smear \(f\), integration by parts gives \(\delta\Omega_{12}(f)=\delta Q_\eta\) with \(\eta=(-\partial_2 f,\partial_1 f,0)/D_0\) in the material coordinates. All these charges have zero mutual linear brackets. The relabeling variation of the canonical momentum is linear in the background momentum, which vanishes, and hence \(\delta Q_\eta(V_\zeta)=0\) for any two generators.

## The obstruction for distributional states

Suppose the joint marked linear algebra is quantized with the Peierls commutator in units \(\hbar=1\). Take any positive state \(\varpi\) with ordinary distributional two-point kernels for strain and vorticity. On real smears the CCR and Cauchy–Schwarz yield
\[
 \varpi(A_n^2)\varpi(W_n^2)\ge\frac{b_*^2}{4D_0^2}n^4 .
\]
The compact time test is fixed. Distributional continuity of the strain covariance on the compact support gives \(\varpi(A_n^2)\le C(1+n)^M\) for some \(C>0\) and integer \(M\ge0\). Thus the vorticity covariance has smeared diagonal values bounded below by \(b_*^2 n^4/(4D_0^2 C(1+n)^M)\). Smoothness of the spatial kernel would make these Fourier pairings rapidly decreasing.

The vorticity covariance is constant in both time variables by Kelvin transport, and real on real test pairs by mutual commutation. Its nonempty wavefront has zero temporal covectors and is invariant under simultaneous reversal. The joint projections tested by \(s_n\otimes s_n\) include only four joint rays \((\pm dx^1,\pm dx^1)\). If every such ray were absent from the spatial wavefront over the compact torus product, localization and a finite partition of unity would give rapid Fourier decay on all four rays. Hence there is a wavefront point with both legs spatial and nonzero. In addition the kernel cannot be smooth on every patch squared of a cover of the spatial torus. If it were, each localized variance for \(\phi_j s_n\) from a fixed subordinate partition would decay rapidly. Positivity would bound all cross terms by Cauchy–Schwarz and force rapid decay of the full variance.

This excludes a two-point positive-frequency condition whose first cone and its negative meet only at zero, including the propagating metric and acoustic Hadamard relations. A spectrum condition allowing both signs at zero temporal frequency is an open possibility for the marked linear algebra. A state on a relabeling-invariant algebra obtained by restricting the charge and quotienting requires a separate construction. A fixed geometry already exhibits zero-frequency shear in the perfect-fluid action. The two observables here are intrinsic to the coupled gravitating development. [Perfect-fluid transverse modes](https://arxiv.org/abs/1011.6396) · [Fixed-geometry reference test](https://github.com/the-omega-institute/trureturing-experiments/tree/e81981c3240932968763baa2e67e586e2bfaabe0/experiments/quantum-geometry/vortical-reference)

## Replay

Run the standard-library script with Python 3.

    python3 -B ch39-gravitating-vorticity.py

The exact rational fixture checks the normalized strain sign, the Kelvin-to-charge sign, the quadratic bracket scaling and an uncertainty-saturating mode sequence. The coupled equations and the distributional argument supply the full obstruction.
