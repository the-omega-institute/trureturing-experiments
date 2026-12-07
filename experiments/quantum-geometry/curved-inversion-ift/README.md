# Integrating inversion-invariant linear data on the curved LRS torus

Every smooth inversion-invariant linear Cauchy jet satisfying the normal constraints of the aligned LRS Einstein–æther mediator background is tangent to a smooth curve of exact periodic constraint data. The corrections use a conformal scalar, a longitudinal curvature tensor and a homogeneous trace. The result allows smooth superpositions in non-collinear directions. Inversion forces the three mean momentum constraints to vanish, and the nonzero background expansion makes the mean lapse equation regular. [Exact curved background and linear reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state/README.md) · [Flat standing-wave construction](https://github.com/the-omega-institute/trureturing-experiments/pull/1732)

## Jets and constraints

Fix an interior proper-time slice \(s>0\) with spatial metric \(\bar\gamma=\operatorname{diag}(s^{-1},s^{-1},s^4)\) and homogeneous curvature \(\bar K=K\operatorname{diag}(-1/2,-1/2,2)\) in its orthonormal coframe, where \(K=\varepsilon/s\ne0\). Write \(m=M_P^2\), \(c_{13}=0\), \(c_2=7/2\), \(\lambda=1+c_2\), and \(\bar\Sigma=\bar K-KI/3\). Use the finite modified mediator action with \(c_{14}=1\), \(c_1=-c_3=1/4\), mediator speed \(1/2\), positive mass and the acceleration coupling. The slice has zero æther tilt and zero mediator in the background. Let
\[
 Q(U)=U:U-\lambda(\operatorname{tr}U)^2,\qquad Q(\bar K)=0 .
\]
Use the extrinsic curvature sign \(U=(\dot\gamma-\mathcal L_B\gamma)/(2N)\). A real jet is
\[
 J=(\gamma,U,w,\dot w,X,\dot X),
\]
where \(w_i=u_i\) and \(X_i\) are covariant spatial fields, and the dots are coordinate velocities at \(N=1,B=0\) on the slice. In a solution these gauge values can be imposed by a diffeomorphism fixing the slice pointwise. A given linear solution can be put in this initial coordinate gauge using the first normal derivatives of a diffeomorphism parameter that vanishes on the slice. The prescribed jet, including its covector velocities, is read in that gauge.

The unit and orthogonality conditions are solved exactly by
\[
 \Gamma=(1+|w|_\gamma^2)^{1/2},\qquad
 u^0=\Gamma/N,\qquad u^i=w^i-\Gamma B^i/N,\qquad
 u_0=-N\Gamma+B^i w_i,\qquad
 X_0=B^iX_i-N(w^iX_i)/\Gamma .
\]
Define the constraints as the lapse and shift Euler derivatives of the action in this chart, evaluated at the Gaussian initial values. The lapse and shift Euler variations hold retained coordinate velocities fixed. The symbol U parameterizes the curvature jet after evaluation at those initial gauge values. Normalize the lapse row \(\mathsf H\) by \(2/(m\sqrt\gamma)\), and the lower-index momentum density \(\mathsf M\) by \(1/(m\sqrt{\bar\gamma})\), using the fixed background volume density for the momentum row. The chart implements the algebraic conditions before taking the variations. The normal derivatives of the diffeomorphism parameter appear in the lapse and shift transformations and are absent in the Lie variations of the retained spatial fields and spatial metric. Thus these are the four normal rows of the diffeomorphism identity for the reduced action.

The first-order ADM density has no temporal derivative of \(N,B\). The æther derivative terms use its exterior derivative, acceleration and expansion. The covariant exterior derivative uses \(\partial_t u_i-\partial_i u_0\), and the expansion uses
\[
 \nabla_\mu u^\mu
 =\frac{\partial_t(\sqrt\gamma\,\Gamma)+
         \partial_i(N\sqrt\gamma\,w^i-\sqrt\gamma\,\Gamma B^i)}
        {N\sqrt\gamma}.
\]
The mediator electric and curl terms use \(dX\), which contains \(\partial_t X_i-\partial_i X_0\). Its projected divergence satisfies
\[
 (g^{\mu\nu}+u^\mu u^\nu)\nabla_\mu X_\nu
     =\nabla_\mu X^\mu-X_\nu a^\nu,\qquad
 N\sqrt\gamma\,X^0=\sqrt\gamma\,w^iX_i/\Gamma.
\]
The first identity differentiates \(u\cdot X=0\) along \(u\), and the second cancels the lapse and shift in the temporal density. The acceleration uses \(a_\mu=u^\nu(du)_{\nu\mu}\). These formulas account for all differentiated matter terms, including the acceleration coupling.

Take integer \(r\ge5\). The configurations \(\gamma,w,X\) lie in \(H^r\), and \(U,\dot w,\dot X\) lie in \(H^{r-1}\). All fields are spatially periodic. After the ADM boundary term, the spatial curvature contains at most second spatial derivatives of \(\gamma\). The remaining density depends analytically on the fields, their first spatial derivatives, and the retained velocities. Any divergence in the lapse or shift Euler rows differentiates a flux formed from \(H^{r-1}\) quantities once. Evaluating at \(N=1,B=0\) therefore gives a real analytic map into \(H^{r-2}\) for both rows near the background. Matrix inverses and positive square roots are analytic there by the Sobolev algebra estimates.

## Correction operator

Prescribe a smooth linear jet \(\delta J=(h,k,w_1,\dot w_1,X_1,\dot X_1)\) in the stated initial chart. The tensors \(h,k\) have even coordinate components under the marked torus inversion \(x\mapsto-x\). All four covector fields have odd components. Assume the derivative of each exact normal row on \(\delta J\) vanishes. These hypotheses describe the inversion-fixed subspace of the linear constrained jets. For instance, at zero position data and \(k=0\), arbitrary odd divergence-free \(\dot w_1\) and arbitrary odd \(\dot X_1\) meet the linear rows. The lapse coupling of a lone \(\dot w_1\) at the background comes from the divergence in the acceleration square, and a lone \(\dot X_1\) contributes only at quadratic order. The tensor example below has nonzero \(k\).

For small real amplitude \(a\), set
\[
 \gamma=e^{2\phi}(\bar\gamma+a h),\qquad
 U=e^{2\phi}(\bar K_{\rm cov}+a k)+\mathbb L_\gamma W
      +\tfrac{\tau}{3}\gamma,\qquad
 (w,\dot w,X,\dot X)=a(w_1,\dot w_1,X_1,\dot X_1),
\]
where \(\mathbb L_\gamma W=\mathcal L_W\gamma-\frac23\gamma\,\operatorname{div}_\gamma W\), \(\phi,W\) have zero coordinate mean, and \(\tau\in\mathbb R\). In the covariant expression \(\bar K_{\rm cov}\) denotes the two-lower-index background curvature. Coordinate Haar means commute with inversion and translations. The conformal factor on the seed curvature leaves its mixed-index endomorphism fixed under the \(\phi\) variation.

In the correction columns at \(a=\phi=W=\tau=0\), all matter jets are zero. With zero matter jets the normal rows reduce to \(R^{(3)}-Q(U)\) and \(\sqrt{\det\gamma/\det\bar\gamma}\,\nabla_i (U^i{}_j-\lambda\operatorname{tr}U\delta^i_j)\). The background divergence vanishes. The exact linearization in the corrections is
\[
 D(\mathsf H,\mathsf M)(\phi,W,\tau)
 =\left(-4\Delta\phi-2\bar\Sigma:\mathbb L_{\bar\gamma} W
                  +\tfrac{25K}{3}\tau,\
        \operatorname{div}_{\bar\gamma}\mathbb L_{\bar\gamma}W+
                  3\bar\Sigma\nabla\phi\right).
\]
The mean lapse coefficient is \(2(c_2+2/3)K=25K/3\), from the curvature trace variation. The dependence of the momentum connection on \(\phi\) yields \(3S-\operatorname{tr}(S)I=3\bar\Sigma\), with \(S=\bar K-\lambda K I\). Indeed in its mixed-index divergence the two Christoffel variations give \(3S\nabla\phi-\operatorname{tr}(S)\nabla\phi\), since the background \(S\) is constant and symmetric.

For a nonzero physical Fourier covector \(\xi=\rho e\), set \(R_e=I+ee^{\mathsf T}/3\), whose inverse is \(I-ee^{\mathsf T}/4\). For prescribed complex Fourier outputs \((H_\xi,M_\xi)\) the equations are
\[
 4\rho^2\phi_\xi-4i\rho(\bar\Sigma e)\cdot W_\xi=H_\xi,\qquad
 -\rho^2R_eW_\xi+3i\rho\bar\Sigma e\,\phi_\xi=M_\xi .
\]
Eliminating \(W_\xi\) gives scalar denominator
\[
 D_\xi=4\rho^2+12\left(|\bar\Sigma e|^2-
                          \tfrac14(e\cdot\bar\Sigma e)^2\right)
 \ge4\rho^2.
\]
The upper and lower diagonal blocks of the inverse have bounds \(O(\rho^{-2})\), and the off-diagonal blocks have bounds \(O(\rho^{-3})\) at large \(\rho\). There is a positive lower bound on \(\rho\) on this fixed lattice. The inverse respects reality and inversion. At the zero covector the mean of \(\mathsf H\) determines \(\tau\), and the momentum has no image.

The latter holds on all raw jet columns. To see this, use an infinitesimal spatial diffeomorphism vanishing on the slice with first time derivative \(b\). On the slice its variation of the shift is \(b\) and its variation of the retained velocities is \(\mathcal L_b q\), where \(q=(\gamma,w,X)\). Diffeomorphism covariance and spatial integration by parts give the identity
\[
 \int m\sqrt{\bar\gamma}\,b^j\mathsf M_j
     =-\int \sum p\cdot\mathcal L_b q ,
\]
where \(p\) denotes the momenta of the retained velocities as densities. With the fixed normalization, a constant \(b\) measures the coordinate mean of the momentum row. At the homogeneous background \(q,p\) are spatially constant. Differentiating the right-hand side for constant \(b\) gives zero by periodicity. The three constant components are the entire momentum cokernel, by the inverse on all nonzero modes. The mean lapse mode has no cokernel for \(K\ne0\).

## Exact curve and smoothness

Apply the analytic implicit function theorem to \((\mathsf H,\mathsf M-\overline{\mathsf M})\) with the seed perturbation as a parameter. The preceding inverse is bounded from \(H^{r-2}\) scalar and mean-zero vector targets to \(H^r\) mean-zero \((\phi,W)\) and \(\mathbb R\) for \(\tau\). This gives a unique small correction in that chart near the zero perturbation. The projected map is defined on the unrestricted seed neighborhood for this application of the theorem. Equivariance and uniqueness make its correction \(\phi\) even and \(W\) odd for inversion-fixed seeds. The actual \(\mathsf M\) is then an odd covector, so its three coordinate means vanish exactly. All four original rows vanish on the corrected inversion-invariant family.

The correction has zero amplitude derivative at the origin because the supplied seed already lies in the kernel of the full linearized rows. Thus the exact family has the prescribed first variation and corrections \(O(a^2)\) in the stated Sobolev norms. This step uses a linear mean lapse derivative at a curved slice. At the flat slice the same derivative disappears, as in the quadratic mean-lapse balance for the earlier flat standing-wave construction.

The same amplitude interval gives smooth spatial data. Translation of the raw seed is a smooth map into the fixed Sobolev parameter space whenever the seed is smooth. Translations preserve the norm and the projected constraint equations. Composing the translated seed with the analytic correction map therefore yields a smooth Sobolev-valued translation orbit of the correction, by uniqueness in the small neighborhood. Differentiating this orbit gives every spatial derivative in the original Sobolev space. Joint differentiation with respect to \(a\) supplies smooth amplitude dependence at every finite Sobolev order. The exact solution claim uses inversion in the original marked coordinates. Subtracting the momentum means in the intermediate projection serves the implicit function theorem and this translation argument.

Under the hypotheses of the finite modified-mediator Cauchy theorem, choose initial coordinate lapse and shift velocities to impose the separated harmonic gauge on the exact data. The solved normal rows give the compatible subsidiary data. For a sufficiently short common time interval, the small smooth curve then has exact local developments. Uniform local estimates follow by choosing a sufficiently high fixed Sobolev order and a small closed amplitude interval in the admissible neighborhood. The linearized solution with the indicated jet is obtained by differentiating in a common wave chart, with a lower Sobolev energy estimate for the difference quotients as needed. This keeps the claim within the admissible local evolution regime and within the inversion-fixed sector of first variations. [Finite modified-mediator Cauchy theorem](https://github.com/the-omega-institute/trureturing-experiments/pull/1709)

## Two non-collinear tensor velocities

At \(s=K=1\) on the \(2\pi\)-period torus set \(h=w_1=\dot w_1=X_1=\dot X_1=0\). Denote by \(a\odot b=a b^{\mathsf T}+b a^{\mathsf T}\) the unnormalized symmetric product, and use
\[
 k=H_1\cos z+H_2\cos(3x+4z),\qquad
 H_1=e_x\odot e_y,\qquad H_2=\tfrac15(4e_x-3e_z)\odot e_y .
\]
Each velocity is transverse in its own direction, trace-free, and \(\bar K:H_j=0\). The linearized lapse and momentum vanish. The uncorrected initial data at arbitrary small amplitude have \(\mathsf M=0\) and \(\mathsf H=-a^2|k|^2\), from the exact flat-spatial-metric gravitational density. The mixed harmonics \(\cos(3x+3z)\) and \(\cos(3x+5z)\) each occur in \(|k|^2\) with coefficient \(8/5\). The mean of \(|k|^2\) is \(2\). Hence the quadratic trace correction is \(6a^2/25\). At \(\xi=(3,0,3)\), \(D_\xi=1477/16\) and the quadratic coefficient of \(\cos(3x+3z)\) in \(\phi\) is \(128/7385\). The longitudinal correction is determined by the same Fourier inverse.

The rational replay checks the projected symbol, the constant modes and parity, and representative exact coefficients of this mixed-phase fixture. The implicit function theorem supplies the nonlinear continuation.

~~~sh
python3 -B ch39-curved-inversion-ift.py
~~~
