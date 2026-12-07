# A positive-energy flat branch for stress-free relational references

The clock-and-rod reference configuration admits a second Einstein–æther coupling choice. The change makes the gauge-reduced quadratic energy positive at every nonzero wave number while keeping the tensor front on the metric cone. The massive tensor emission shell survives. [Reference action and kinematics](https://github.com/the-omega-institute/trureturing-experiments/pull/1575) · [Scalar reduction](https://github.com/the-omega-institute/trureturing-experiments/issues/1576)

## Couplings and physical principal speeds

Keep the reference Lagrangian, the zero-background matter doublet, and the flat solution with \(T=t,\ X^I=x^I,\ u=\partial_t\). Set
\[
 c_1=3/5,\qquad c_3=-3/5,\qquad c_4=2/5,\qquad c_2=-2 .
\]
Then \(c_{13}=0\), \(\Delta=c_{14}=1\), and \(2+3c_2=-4\). The Einstein–æther squared physical speeds are \(1,3/5,1/2\) for tensor, vector and scalar. The reference clock, transverse rods and longitudinal rods have squared speeds \(1/8,1/4,1/2\) when \(s^2=1/8\) and \(a=1/2\). The matter doublet has principal squared speeds \(1/4,3/4\). The cross terms between derivative matter and gravitational perturbations have lower differential order in the second-order system. Thus all physical principal cones on this flat configuration lie inside or on the metric cone. These statements concern the physical characteristic speeds of the constrained model. [Jacobson and Mattingly, wave speeds](https://arxiv.org/abs/gr-qc/0402005)

## Longitudinal energy after the auxiliary equations

For \(k>0\), set the scalar spatial shear and the longitudinal covariant æther perturbation to zero. These gauge conditions fix the two scalar diffeomorphisms. The lapse \(n\) and shift \(S\) remain auxiliary. With \(M_P^2=1/(8\pi G)\), let
\[
 H=\eta-M_P^2 c_2 k^2,\qquad J=\eta+M_P^2\Delta k^2 .
\]
The clock and rod kinetic weight \(\eta\) is positive. Both auxiliary denominators are strictly positive for the chosen couplings. The kinetic block of scalar curvature perturbation \(\zeta\) and longitudinal rod \(\chi\) has
\[
 K_{\chi\chi}=\eta\left(1-\frac{\eta}{H}\right)>0,
 \qquad
 \det K_{(\zeta,\chi)}=-\frac{\eta M_P^4(4+6c_2)k^2}{H}
                     =\frac{8\eta M_P^4 k^2}{H}>0 .
\]
The clock coefficient is \(K_{\theta\theta}=\eta M_P^2\Delta k^2/J>0\) and has no off-diagonal kinetic term. These formulas follow from solving the shift equation, whose linear velocity term is \(S[M_P^2(2+3c_2)k\dot\zeta-\eta\dot\chi]\), and the lapse equation, whose linear term is \(n[2M_P^2 k^2\zeta-\eta\dot\theta]\).

The rod and clock potential coefficients are \(\eta a k^2\) and \(\eta s^2 k^2\). In the remaining Schur complement of the potential put \(y=M_P^2 k^2/\eta\). The normalized complement is
\[
 \frac{V_{\zeta\zeta}-V_{\zeta\chi}^2/V_{\chi\chi}}{\eta}
       =2a-2y+\frac{4y^2}{1+y}
       =\frac{1-y+2y^2}{1+y}>0 .
\]
The velocity term \(2\eta M_P^2 k^2\zeta\dot\theta/J\) cancels from the energy. Consequently both the kinetic and potential forms of all three physical scalar coordinates are positive at each nonzero wave number. The quadratic generator is skew-adjoint in the positive energy inner product, so its solutions have real nonzero normal-mode frequencies there.

## Transverse, tensor and matter energy

In each transverse sector solve the shift as in the reference experiment. With \(x=M_P^2 k^2/(2\eta)\), the resulting coefficient of the rod velocity is positive and the æther stiffness is
\[
 U_k/\eta=s^2+\tfrac65 x-\frac{x}{1+x}
           =s^2+\tfrac15 x+\frac{x^2}{1+x}>0 .
\]
The two physical transverse coordinates have positive kinetic and potential energy. The tensor sector has the positive Einstein kinetic coefficient with the reference mass \(\mu_T^2=\eta a\kappa^2/4\). The zero-background matter doublet contributes its positive kinetic, gradient and mass forms independently at quadratic order. This accounts for two tensor, four transverse vector, three longitudinal scalar, and two matter polarizations. The result uses finite nonzero \(k\), where the scalar and vector spatial gauges are available.

For \(\eta\kappa^2=72/25\), \(a=1/2\) the tensor mass is still \(9/25\) in squared units. At matter radius \(r^2=13/16\) the two energies remain \(2,1\). The emitted tensor therefore has \(k=4/5\), the squared transverse momentum is \(261/400\), and the normalized plus coefficient is \(-261\kappa/(1600\sqrt2)\) up to the external phase convention. The nondegenerate radial energy residual has derivative \(-1\).

The positive quadratic Hamiltonian pertains to the flat constrained modes. The nonlinear Cauchy estimate at these couplings and the interacting relational Peierls algebra remain separate problems. In the pure æther homogeneous isotropic model, the Friedmann coupling at these parameters is \(G/[1+(c_{13}+3c_2)/2]=-G/2\). The result here uses the nonzero-wave-number flat Hessian with the reference fields present. [Foster and Jacobson, homogeneous coupling](https://arxiv.org/abs/gr-qc/0509083)

~~~sh
python3 ch39-aether-stable-reference.py
~~~
