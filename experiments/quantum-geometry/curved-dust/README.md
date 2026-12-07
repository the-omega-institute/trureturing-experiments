# Gravitating dust reference data on the curved LRS torus

A positive dust reference with smooth prescribed coordinate mass and momentum has nearby exact periodic constraint data on the expanding LRS slice. A finite linear response in the dust amplitude is possible exactly when the mean canonical dust current is zero. A nonzero mean current forces a square-root-size change of the vacuum canonical data. A compensating mediator wave attains this scale. [Research issue #1829](https://github.com/the-omega-institute/trureturing-experiments/issues/1829)

## The dust source in the normal constraints

Fix a proper-time slice of the same aligned LRS Einstein–æther–mediator background, with \(\bar\gamma=\operatorname{diag}(s^{-1},s^{-1},s^4)\), \(s>0\), spatial periods \(2\pi\), and \(K=\varepsilon/s>0\). Work in the Gaussian initial chart, with \(m=M_P^2\), \(c_{13}=0\) and \(c_2=7/2\). The mixed background curvature has eigenvalues \(K(-1/2,-1/2,2)\). Use the constrained jet Sobolev regularity \(H^r\) in configurations and \(H^{r-1}\) in canonical momenta, for integer \(r\ge5\). [Projected LRS constraint inverse](https://github.com/the-omega-institute/trureturing-experiments/tree/71c11fc53dd9966cd1eee15572de78302ad3644d/experiments/quantum-geometry/curved-inversion-ift)

Prescribe Brown–Kuchař dust labels \(T=0\) and degree-one circle labels \(Z^i=x^i\bmod 2\pi\) on the slice. The dust action uses the global differentials of these label coordinates. Let \(\mu(x)>0\) be a smooth coordinate mass density and let \(r_i(x)\) be a smooth covector profile. For amplitude \(a>0\), set \(P=a\mu\) and \(P_i=a\mu r_i\) in the canonical chart. The dust contributions to the Hamiltonian and momentum constraint densities are
\[
 \mathcal E=a\mu\sqrt{1+\gamma^{ij}r_i r_j},\qquad
 \mathcal J_i=P\partial_i T+P_j\partial_i Z^j=a\mu r_i.
\]
The dust spacetime velocity has spatial covector \(U^{\rm dust}_i=-r_i\) and future normal factor \(\sqrt{1+\gamma^{ij}r_i r_j}\). The positive proper density is \(a\mu/(\sqrt{\det\gamma}\sqrt{1+\gamma^{ij}r_i r_j})\). The square-root formulas follow by eliminating the mass multiplier in the dust action on the positive branch. In particular the energy density splits into \(a\mu\) plus the kinetic term \(a\mu(\sqrt{1+\gamma^{ij}r_i r_j}-1)\). There are no metric derivatives in the dust action. [Brown and Kuchař, equations (3.14), (3.18), and (3.19)](https://arxiv.org/pdf/gr-qc/9409001#page=14)

In the normalized Euler rows of the LRS construction, the dust terms are \(-2\mathcal E/(m\sqrt{\det\gamma})\) and \(-\mathcal J_i/(m\sqrt{\det\bar\gamma})\). These expressions extend analytically in a signed amplitude near zero, with \(\mu,r\) fixed. We use that extension for the implicit function argument and take the physical branch \(a>0\). The added sources are zero at \(a=0\), so the derivative with respect to the conformal, longitudinal and trace corrections at the background is the same projected inverse as in vacuum. The correction variables remain in the \(H^r\) conformal and longitudinal spaces of zero coordinate mean and the homogeneous trace coordinate \(\tau\).

## Balanced current and the expansion cost

First set the æther tilt, mediator, and their velocities identically to zero. Take
\[
 \gamma=e^{2\phi}\bar\gamma,\qquad
 U=e^{2\phi}\bar K_{\rm cov}+\mathbb L_\gamma W+\tfrac{\tau}{3}\gamma
\]
for the geometric extrinsic curvature. The superscript in \(U^{\rm dust}\) distinguishes the dust velocity from this curvature tensor. Here \(\operatorname{tr}_\gamma U=K+\tau\) at every spatial point, since the longitudinal operator \(\mathbb L_\gamma\) is trace-free. The analytic implicit function theorem solves the full lapse row and the mean-zero part of the momentum row for all sufficiently small \(a\). Its target uses coordinate means when projecting the momentum density.

For a constant translation \(b\), the remaining geometrical translation generator is \(\int\pi^{ij}\partial_b\gamma_{ij}\,d^3x\). The canonical gravitational momentum satisfies
\[
 \pi^{ij}\gamma_{ij}
 =\frac m2\sqrt{\det\gamma}\,(1-3\lambda)\,(K+\tau),
 \qquad \lambda=1+c_2.
\]
Since \(\partial_b\gamma=2\gamma\partial_b\phi\), its generator is proportional to \(\int e^{3\phi}\partial_b\phi=0\) by periodicity. The æther and mediator spatial configurations are zero and give no generator. The exact remaining constraints therefore hold on this family precisely when the mean dust current vanishes, or
\[
    D_i=\int_{\mathbb T^3}\mu r_i\,d^3x=0
    \quad\text{for all }i.
\]
This identity allows inhomogeneous profiles without any inversion symmetry. Smoothness of the corrected data follows by translation-equivariance of the projected inverse. Translate \(\mu,r\) as prescribed source profiles, differentiate their smooth orbit in the fixed Sobolev parameter space, and use uniqueness to identify the resulting orbit with translates of the correction. Differentiation gives all spatial Sobolev orders on the same small amplitude interval. [Exact fixed-density translation generator](https://github.com/the-omega-institute/trureturing-experiments/tree/e8184f987e48f6d0d80c40b71b7c70778028a68a/experiments/quantum-geometry/curved-translation-taub)

The trace derivative follows from the mean lapse row. Its vacuum derivative is \(25K\tau'/3\), since both nonzero-mode correction terms integrate to zero. The dust source then gives
\[
 \tau'(0)=\frac{6}{25mK\,\operatorname{Vol}_{\bar\gamma}}
              \int_{\mathbb T^3}\mu\sqrt{1+|r|_{\bar\gamma}^2}\,d^3x.
\]
Comparing to the balanced static profile with the same \(\mu\) gives the corresponding integral of the kinetic term. This derivative uses the specified conformal chart with its fixed homogeneous shear seed.

## Unbalanced current requires square-root-size response

Now allow all geometric, æther and mediator variables to vary in the regular canonical chart. Their homogeneous vacuum values \((\bar q,\bar p)\) are spatially constant. The generator for every constant \(b\) is exactly \(\int (p-\bar p)\cdot\partial_b(q-\bar q)\,d^3x\). For exact constraints with the same dust profile it equals \(-a\,b^iD_i\). If \(D\ne0\), choose a fixed \(b\) with \(b\cdot D\ne0\). Cauchy–Schwarz bounds the vacuum generator by a constant times \(\|p-\bar p\|_{H^{r-1}}\|q-\bar q\|_{H^r}\). Consequently the sum of the two displacement norms is at least \(c\sqrt a\) for some \(c>0\). This excludes a \(C^1\) response in \(a\) through the homogeneous vacuum in the prescribed chart.

The lower scale is attained. Write \(a=b_0^2\) and use the vacuum constrained linear seed space at the same slice. Write \(\Omega_{\rm coord}=(2\pi)^3\) for the coordinate volume, and take covectors \(e_{j,\perp}\) along a coordinate axis distinct from \(j\), paired with the corresponding coordinate vector for the canonical momentum. In the mediator configuration and momentum slots use
\[
 X_1=\sum_{j=1}^3 e_{j,\perp}\cos x^j,\qquad
 p_{X,1}=\sum_{j=1}^3 \frac{2D_j}{\Omega_{\rm coord}}\,
              e_{j,\perp}^{\sharp_{\rm coord}}\sin x^j .
\]
All other canonical variations are zero. These canonical jets are in the linear constraint kernel. The mediator waves are transverse, the mediator vanishes on the background, and the acceleration cross term is absorbed by taking zero canonical æther momentum as in the curved translation Taub construction. The quadratic vacuum charge in direction \(i\) is exactly \(-D_i\). Choose three more tangent directions \(w_j\) with zero configuration and mediator momentum \(\partial_jX_1\) raised with the fixed coordinate pairing. They are also transverse constrained jets. The derivative of the vacuum quadratic charges in these directions is the matrix with entries
\[
 \int_{\mathbb T^3}
       (\partial_jX_1)^{\sharp_{\rm coord}}\cdot\partial_i X_1\,d^3x
   =\tfrac12\Omega_{\rm coord}\delta_{ij}.
\]

Convert the seed \(b_0(v+\sum z_j w_j)\) to raw linear velocities in the Gaussian chart and solve the projected equations with dust amplitude \(b_0^2\) by the same analytic implicit function theorem. The differential of the correction with respect to \(b_0\) at zero vanishes since the seed is linearly constrained and the dust first derivative is zero. Thus the centered canonical data have the form \(b_0 V(b_0,z)\), with \(V\) analytic and \(V(0,z)=v+\sum z_jw_j\). The divided residual equations are exactly
\[
 J_{2,i}(V(b_0,z))+D_i=0.
\]
They vanish at \(b_0=z=0\) and have the invertible derivative just computed. The finite-dimensional implicit function theorem gives \(z(b_0)=O(b_0)\) and an exact family with \(q-\bar q,p-\bar p=O(b_0)\). For smooth profiles the projected correction is smooth in space by the same translation argument, applied to the vacuum seeds and the dust source parameters before solving the finite-dimensional equations. The exact vacuum charge cancels the dust current for every small positive \(a\), proving the sharp response scale.

This constructs constrained initial data with a gravitating material reference. It leaves the coupled evolution estimates and the quantum relational dynamics open.

## Replay

At \(s=K=m=1\), take \(\mu=1+\frac14\sin(4z)+\frac18\cos(3x)>0\) and \(r=\frac34(\cos z,\sin z,0)\). The rest mass profile is strictly positive and the normal Lorentz factor is \(5/4\). The mean current is zero by Fourier orthogonality, even though the polar covector is nonzero at every candidate inversion center. With coordinate means, the trace derivatives with moving and static dust are \(3/10\) and \(6/25\). The first axial harmonic gives a pure transverse longitudinal correction \(W_\perp=-r\) in that mode. The conformal coefficients at \(\cos(3x)\) and \(\sin(4z)\) are \(5/676\) and \(5/712\).

For an unbalanced fixture use the same \(\mu\) and the constant covector \(r=(0,3/4,0)\). Its normalized current is \((0,3/4,0)\). The replay checks the opposite quadratic mediator charge, the three finite-dimensional derivatives and the different scaling powers of the current and vacuum charge.

    python3 -B ch39-curved-dust.py
