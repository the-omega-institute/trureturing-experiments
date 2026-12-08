# Distinct compatible Wick windows at zero shear

On an expanding isotropic radiation solution of the marked model, two distinct smooth nonnegative time profiles can have a common regular pure quasifree state for their combined curvature–strain Wick operators. The profiles are spatially uniform, and five matched moments on the radiation solution suffice. The two cutoff sequences converge on the finite-particle, finite-mode domain, and each limiting operator is essentially self-adjoint there. [Research issue #1968](https://github.com/the-omega-institute/trureturing-experiments/issues/1968) · [Connected nonzero-shear classification](https://github.com/the-omega-institute/trureturing-experiments/pull/1967)

## Exact material moments on the isotropic solution

Use an aligned comoving Einstein–æther–mediator reference with \(c_{13}=0\), zero background mediator, and positive radiation density \(p_{\mathrm f}=\rho_{\mathrm f}/3\). Set \(m=M_P^2\) and \(a(t)=\sqrt t\) for \(t>0\) in homogeneous proper time. In this isotropic restriction the ADM kinetic term with the æther expansion term is \(-3m(1+3c_2/2)vH^2\) after setting the lapse to one, where \(v=a^3\) and \(H=\dot a/a\). Lapse variation gives \(3m(1+3c_2/2)H^2=\rho_{\mathrm f}\). The density \(\rho_{\mathrm f}=3m(1+3c_2/2)/(4t^2)\) satisfies this equation and radiation continuity. The homogeneous spatial equation follows by differentiating the constraint using continuity on the expanding branch. The aligned acceleration and twist vanish, the æther expansion has no spatial gradient, and the mediator source vanishes. The time component of the æther equation determines its unit constraint multiplier. Thus this is an isotropic branch of the marked model when \(1+3c_2/2>0\). Work on a compact interior slab.

Let \(I=I_h=I_z=a^{-2}\), \(r=IK^2\), \(\kappa=mv a^2/2\), \(\lambda=|k_h|\) and \(K=|k|\). The planar odd curvature \(F\) has no material source when the shear vanishes. The strain uses the displacement \(q\), and its shift law has no radiative term. For nonzero horizontal wave number the exact separated fields are
\[
 F_3=-\lambda^2 F,\qquad A_3=\lambda r q,\qquad
 q(t)=Q+\bigl(\theta(t)+K^{-2}\chi(t)\bigr)p ,
 \qquad \dot\theta=f^{-1},\quad \dot\chi=(\kappa I)^{-1}.
\]
Both antiderivatives vanish at the reference epoch \(t_0\). Here \(f=D_0\mathfrak h a^2=f_0 a\) for a positive constant \(f_0\), because the conserved coordinate density is \(D_0=a^3\bar n\) and \(\mathfrak h\) is proportional to \(\bar n^{1/3}\). Also \(\kappa I=(m/2)a^3\). Hence \(\theta\) is affine in \(\sqrt t\) and \(\chi\) is affine in \(1/\sqrt t\). [Exact marked shift law](https://github.com/the-omega-institute/trureturing-experiments/pull/1939) · [Three-dimensional readings](https://github.com/the-omega-institute/trureturing-experiments/pull/1949)

For a real time profile \(h\) uniform in space, the material mode matrix of the integrated square is \(\lambda^2 K^4\) times
\[
 \int h I^2
 \begin{pmatrix}1&\theta+K^{-2}\chi\\\theta+K^{-2}\chi&(\theta+K^{-2}\chi)^2\end{pmatrix}.
\]
The six moments of \(I^2\) times \(1,\theta,\chi,\theta^2,\theta\chi,\chi^2\) determine every such matrix. On the exact radiation solution the six time functions lie in the five-dimensional span of \(I^2 t^{j/2}\) for \(j=-2,-1,0,1,2\). Choose six disjoint smooth bumps in a region where a baseline test is positive, take a nonzero linear relation among their five weighted moment vectors, and add and subtract a sufficiently small multiple of the resulting signed perturbation. This gives two distinct nonnegative profiles with overlapping support and exactly the same material matrices at every \(K\). The matrices without their scalar \(\lambda^2K^4\) are uniformly positive and bounded because \(\theta+K^{-2}\chi\) is strictly increasing. They have a continuous positive limit as \(K\to\infty\). Choose their common pure oscillator ground state in each material pair. On every such mode the centered material part consists only of number-preserving terms for both profiles.

## A common state and self-adjoint operators

On this radiation background the homogeneous curvature equation can be solved exactly. Here \(\mu=(m/2)a^3/K^2\), so \(F''+3HF'+K^2a^{-2}F=0\) in proper time. In conformal time \(\eta=2\sqrt t\), the variable \(aF\) satisfies
\[
 \partial_\eta^2(aF)+\bigl(K^2-a_{\eta\eta}/a\bigr)(aF)=0 .
\]
Since \(a=\eta/2\), its positive-frequency normalized mode is \(F_k=\sqrt{K/m}\,a^{-1}e^{-iK\eta}\), with \(\mu(F_k\overline{\dot F_k}-\dot F_k\overline{F_k})=i\). Choose these pure radiation modes independently of the material pairs. Their polynomial bounds and those of the material covariance give a regular pure state, with unused physical modes in regular decoupled pure states.

The spatially uniform test makes the number-preserving matrix diagonal in momentum and independent between material and radiation. Its entries are \(O(K^6)\) for material and \(O(K^5)\) for radiation. The only pair-creation matrix is radiative and joins opposite momenta. For each test its diagonal pair coefficient is proportional to \(\lambda^4K\int h(t)a(t)^{-2}e^{2iK\eta(t)}\,dt\). In conformal time the coefficient of the exponential is a smooth compactly supported function. Its Fourier transform decays faster than every power. Thirteen time integrations by parts already give \(O(K^{-8})\) for the pair entry and \(O(K^{-2})\) after multiplication by the sum of weights \(\langle k\rangle^6\) on its indices. Both pair kernels are Hilbert–Schmidt on the three-dimensional lattice.

Let \(E=1+d\Gamma(\langle k\rangle^6)\) on Fock space. The diagonal number terms are \(E\)-bounded and commute with \(E\). The ordinary and energy-weighted pair bounds give the \(E\)-relative norm estimate and the \(E\)-bounded commutator form on its finite-particle, finite-mode core. Nelson's theorem gives essential self-adjointness of each centered quadratic there. The cutoffs converge in norm on core vectors by Hilbert–Schmidt convergence of the pair kernel and finite-column convergence of the number part. The self-adjoint cutoffs converge in strong resolvent sense to the closures. Purely vertical modes have zero horizontal readings, so they contribute zero. The two test profiles use a common state and a common core. Their mutual commutation and more general spatial supports remain open. [Nelson commutator theorem](https://link.springer.com/article/10.1007/s00220-025-05282-w)

## Replay

The rational control constructs two different positive mixtures of translated polynomial bumps in \(\sqrt t\). A fifth finite difference matches the needed five moment weights exactly. The replay also checks the normalized material matrices and the exact conformal oscillator and its Wronskian. Smooth profiles on the radiation background follow from the bump argument above.

~~~sh
python3 -B ch39-3d-window-isotropic.py
~~~
