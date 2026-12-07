# A gravitating pressure-supported material reference

The curved LRS Einstein–æther–mediator model admits exact periodic initial data with a moving positive barotropic reference and a common-time local classical development. The fluid has pressure \(p=w\rho\), with \(0<w<1\) fixed. Its acoustic and transport modes have a positive first-order energy, including where a fluid speed coincides with a geometric wave speed. Proper time and material labels give a local reference chart along the developed flow. [Research issue #1836](https://github.com/the-omega-institute/trureturing-experiments/issues/1836)

## Prescribing normal energy and current

Use the aligned expanding curved LRS slice and the fixed-density momentum convention of the projected constraint construction. Let \(a>0\) be the matter amplitude, let \(\mu>0\) be a smooth coordinate normal-energy profile, and let \(j_i\) be a smooth coordinate covector density with \(\int j_i\,d^3 x=0\). Assume \(|j|_{\bar\gamma}/\mu<1\) with a positive uniform margin. Prescribe the densities \(\mathcal E=a\mu\) and \(\mathcal J_i=aj_i\). The canonical \(\mathcal J\) is minus the Eulerian spatial momentum density. In terms of a physical velocity covector \(b_i\), its length \(\beta=|b|_\gamma<1\), and \(\Gamma=(1-\beta^2)^{-1/2}\), the perfect-fluid formulas are
\[
 \mathcal E=\sqrt{\det\gamma}\big((1+w)\rho\Gamma^2-w\rho\big),\qquad
 \mathcal J_i=-\sqrt{\det\gamma}\,(1+w)\rho\Gamma^2 b_i .
\]
Thus \(q=|j|_\gamma/\mu=(1+w)\beta/(1+w\beta^2)\). The right side is strictly increasing from zero to one on \(0\le\beta<1\). A smooth inverse including \(j=0\) is
\[
 b_i=-\frac{2}{1+w+\sqrt{(1+w)^2-4wq^2}}\frac{j_i}{\mu},\qquad
 \frac{\rho}{a}=\frac{\mu}{\sqrt{\det\gamma}}
                  \frac{1-\beta^2}{1+w\beta^2}.
\]
The margin on \(q\) persists in a neighborhood of the background metric. In this neighborhood the normalized density is smooth and strictly positive and the velocity is uniformly timelike for fixed profiles.

The source terms in the normalized Euler constraints are \(-2a\mu/(m\sqrt{\det\gamma})\) and \(-aj_i/(m\sqrt{\det\bar\gamma})\), with \(m=M_P^2\). Use the conformal, longitudinal and mean-trace correction about the fixed vacuum seed, with zero æther tilt, zero mediator, and their velocities zero. The sources are analytic and vanish at \(a=0\), so the same invertible projected derivative gives a local analytic family solving the lapse row and the mean-zero momentum rows. The corrected geometric mean curvature is spatially constant. The integrated vacuum translation generator is again a constant times \(\int e^{3\phi}\partial_i\phi\,d^3x=0\). Hence the remaining momentum rows vanish exactly by the imposed balance of \(j\). Translations of the smooth source profiles give a smooth Sobolev-valued orbit of the unique projected correction and therefore all spatial regularities on the same amplitude interval. The normal-energy derivative of the trace is
\[
 \tau'(0)=\frac{6}{25mK\,\operatorname{Vol}_{\bar\gamma}}\int\mu\,d^3x .
\]
Here \(\mu\) includes the prescribed normal-frame kinetic contribution when \(j\ne0\). [Projected constraint inverse](https://github.com/the-omega-institute/trureturing-experiments/tree/71c11fc53dd9966cd1eee15572de78302ad3644d/experiments/quantum-geometry/curved-inversion-ift) · [Fixed-density balance for gravitating material data](https://github.com/the-omega-institute/trureturing-experiments/tree/b32a167405871266b2c128abf899f57713e2bc76/experiments/quantum-geometry/curved-dust)

## A joint local evolution

Write the future unit fluid four-velocity as \(U\), and put \(c_f=\sqrt w\) and \(L=c_f\log(\rho/a)/(1+w)\). The energy and velocity equations from \(\nabla_\mu T^{\mu\nu}=0\) take the form
\[
 U^\alpha\partial_\alpha L+c_f\nabla_\alpha U^\alpha=0,\qquad
 U^\alpha\nabla_\alpha U_\beta
     +c_f(\delta_\beta^\alpha+U_\beta U^\alpha)\partial_\alpha L=0 .
\]
Here \(a\) is constant in spacetime. Using this logarithm at \(a>0\) gives a system in \(L,U\) whose fluid equations are independent of \(a\). The stress source uses \(\rho=a\exp((1+w)L/c_f)\) and is smooth in \(a\), extending to zero as a source. At \(a=0\) the normalized fluid variables satisfy the same background transport and acoustic equations with zero stress in the geometric equations.

In the orthonormal fluid rest frame, the principal fluid unknown is the scalar variation of \(L\) and the three independent variations of the unit velocity. For a positively oriented time covector with fluid-frame components \((n_0,\mathbf n)\), its symmetric symbol is
\[
 \begin{pmatrix}
 n_0 & c_f\mathbf n^{\mathsf T}\\
 c_f\mathbf n & n_0 I_3
 \end{pmatrix}.
\]
A strictly metric-timelike covector has \(n_0>|\mathbf n|\), so the eigenvalues \(n_0\), \(n_0+c_f|\mathbf n|\), and \(n_0-c_f|\mathbf n|\) are positive. The first eigenvalue has multiplicity two away from \(\mathbf n=0\). The rest-frame construction pulls back smoothly to the unit-velocity variables by choosing a local velocity chart, or by using the positive fiber norms on \(U^\perp\). This gives the usual causal Euler sound and transport cones. [First-order relativistic fluid systems](https://arxiv.org/abs/gr-qc/0202014)

The Einstein–æther–mediator sector uses the separated harmonic reduction with first derivatives as auxiliary fields. In an initial coordinate chart with the unit and orthogonality variables eliminated, its principal coefficients depend smoothly on the fields as in the finite geometric Cauchy theorem. The perfect-fluid stress is algebraic in the metric, velocity and \(L\). The derivatives of the metric in the Euler equations can be replaced by the retained geometric derivative variables, so their appearance is lower order in the joined first-order system. Thus the principal symbol is a direct sum of the existing geometric symbol and the fluid symbol. A covector strictly inside the metric timelike cone and the outer auxiliary timelike cone supplies positive time coefficients for both systems. The Gaussian initial normal of the constructed LRS data has this property, which persists in a small coordinate neighborhood. The direct sum of the smooth geometric symmetrizer and the positive Euler energy gives the joint estimate. This argument uses no spectral gap between the two sectors.

For integer Sobolev order \(s_0\ge5\), choose compatible gauge and derivative initial data with geometric configurations in \(H^{s_0+1}\) and their first derivatives and fluid fields in \(H^{s_0}\). The joined first-order local Cauchy theorem gives a solution on a common short interval for \(a\) in a sufficiently small compact interval, with all first-order variables in \(C_tH^{s_0}\cap C_t^1H^{s_0-1}\). Uniformity follows from the smooth dependence of the initial family and the normalized variables, the uniform initial cone margins, and the source factor \(a\). In particular the coefficients contain no factor \(1/a\). Uniqueness and continuous dependence are those of the common fixed gauge. Smooth data are propagated by the higher-order estimates on the same local interval. [Finite modified-mediator Cauchy system](https://github.com/the-omega-institute/trureturing-experiments/tree/98c53bf4abb27bea0be490741552f096e3c9c13c/experiments/quantum-geometry/aether-modified-mediator-cauchy)

The defining equations of the geometric derivatives propagate by the same æther Lie-transport identity as in the finite wave reduction. For the harmonic residual, fluid stress conservation holds once these defining relations and the Euler equations hold. Replacing the metric Euler row by the row with the fluid stress source leaves its divergence identity unchanged because the Euler equations give conserved stress and the fluid contributes no variation of the æther or mediator fields. This gives the same homogeneous auxiliary wave equation for the residual. The exact normal constraints, including the fluid source, and an initially vanishing gauge condition give zero subsidiary Cauchy data. Thus the local solution satisfies the original coupled equations. [Derivative and gauge subsidiary equations](https://github.com/the-omega-institute/trureturing-experiments/blob/98c53bf4abb27bea0be490741552f096e3c9c13c/experiments/quantum-geometry/aether-modified-mediator-cauchy/README.md#derivative-and-metric-gauge-constraints)

## Material time and space labels

Set three circle-valued labels \(Z^i=x^i\bmod 2\pi\) on the initial torus and one real label \(T=0\) there. Evolve them by \(U(Z^i)=0\) and \(U(T)=1\). They describe the integral curves of the reference fluid and their proper time. Their initial coordinate Jacobian is \(1/U^0>0\), since the initial spatial derivative of \(Z\) is the identity and that of \(T\) is zero. The smooth flow therefore gives a local material chart on a common shorter interval near the initial slice. This constructs a classical dynamical reference whose prescribed positive stress gravitates. The argument fixes \(w>0\), while a limit to zero sound speed and the quantization of these labels remain open.

## Replay

Run the standard-library replay with Python 3.

    python3 -B ch39-pressure-reference.py

At \(s=K=m=1\), take \(w=1/4\), \(\mu=1+\cos(3x)/8\), and \(j/\mu=(10/17)(\cos z,\sin z,0)\). The initial balanced covector profile has nonzero drift. In the homogeneous seed metric the inversion gives \(\beta=1/2\) and \(\rho/a=12\mu/17\). Along the drift, the two sound speeds are \(4/5\) and zero, and the transport speed is \(1/2\), so it coincides with a geometric characteristic. The coincidence involves independent principal blocks. The replay checks the inversion, strict timelikeness, current balance, fluid time energy and the trace derivative with exact rational arithmetic.
