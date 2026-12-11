# Induced homogeneous expansion measurements on the radiation torus

Use the flat radiation torus \(a(t)=a_0\sqrt t\) in Einstein gravity and a conserved classical radiation fluid as a clock. Let \(\kappa=8\pi G\), \(U\) be the unit velocity of the fluid, \(\Theta=\nabla_\mu U^\mu\), and \(\rho_{\rm r}\) its proper energy density. The background has \(H=1/(2t)\), \(\Theta=3H\) and \(3H^2=\kappa\rho_{\rm r}\). Treat the centered, spatially averaged quantum stress of the minimally coupled massless scalar as a first-order source evaluated in this fixed background. Only its homogeneous isotropic stress projection enters this experiment. The model keeps the induced linear response to this source. The Einstein–Langevin matter-polarization term and independent metric perturbation data are further inputs to a self-consistent linearized theory. [Induced and intrinsic metric correlations](https://arxiv.org/abs/gr-qc/0402029)

For the following observable, use the homogeneous perturbation of the scalar
\[
 C=\Theta^2/3-\kappa\rho_{\rm r}.
\]
Its first variation is gauge invariant because \(C\) vanishes throughout the background. The time argument of a first-order \(C\) window can consequently use the background proper-time function. Equivalently use the proper-time slices fixed by the monotone background radiation clock. Changing the time labels of the window at first order multiplies the background \(C=0\).

## Constraint and response

In the homogeneous isotropic sector write the spatial metric in comoving proper time as \(a^2(1+2u)\delta_{ij}\). Fix the homogeneous integration constant in fluid conservation, so \(\delta\rho_{\rm r}=-4\rho_{\rm r}u\) from \(\dot\rho_{\rm r}+4H\rho_{\rm r}=0\). The first-order Einstein energy constraint with quantum density source \(\xi_\rho\) is
\[
 \delta C=6H\dot u+4\kappa\rho_{\rm r}u
         =\frac3t(\partial_t+t^{-1})u
         =\kappa\xi_\rho .
 \tag{1}
\]
The isotropic pressure projection is the spatial trace divided by three. It obeys \(\xi_p=-\xi_\rho-\dot\xi_\rho/(3H)\) in the sense of distributions: covariant conservation of the stress on the background gives this relation after spatial averaging, and its flux divergence integrates to zero on the torus. Centering subtracts a conserved expectation. Equations (1) and the fluid conservation law imply the remaining isotropic Einstein equation by differentiating the energy constraint and using this source conservation. Traceless stress components source independent shear at first order and drop out of this scalar projection.

For an ideal smooth source with initial value \(u(t_i)=0\) at \(t_i>0\), the solution is \(u(t)=\kappa(3t)^{-1}\int_{t_i}^t s^2\xi_\rho(s)\,ds\). To use stress as an operator distribution, put a smooth switch \(\chi\) in the density, supported above \(t_i\) and equal to one on the measurement interval. Define the switched pressure by the same conservation formula with \(\chi\xi_\rho\) in place of \(\xi_\rho\). The retarded first-order solution then defines \(u\) paired with every smooth compact time test by duality. The adjoint of the retarded integral takes such a test \(j\) into \(\kappa\,\chi(s)s^2(3^{-1})\int_s^\infty j(t)t^{-1}dt\), which is smooth and compactly supported in regular times. Thus (1) holds on the measurement interval as a distributional identity. The local curvature readout can also be expressed as a smearing of \(u\) with the compact test \(-3j'(t)/t+6j(t)/t^2\) by integration by parts. This test annihilates the homogeneous response \(u=c/t\).

## Ordered readouts and the large species limit

For a smooth nonnegative unit-mass \(g\) in rescaled proper time, put \(j_\varepsilon(t)=g(t/\varepsilon)/\varepsilon\) and choose the switch equal to one on its support. The smeared \(\delta C\) is exactly \(\kappa Y_\varepsilon(g)\) by (1). Each window has the self-adjoint centered Wick-stress realization of the radiation calculation. All comparisons of ordered unitary products of these induced \(C\) measurements therefore follow by the same identity. In particular, disjoint positive readouts with nonzero imaginary covariance distinguish the two orders in the limiting characteristic product. A real classical random source with the symmetrized covariance gives the same real covariance after (1). Its scalar characteristic factors commute, so their products are order independent. The Einstein–Langevin description also contains the retarded response kernel, which carries commutator information separately from its classical noise. [Commutator and retarded propagator in the linearized theory](https://arxiv.org/abs/gr-qc/0507073)

For \(N\) independent identically prepared fields, take \(\kappa_N=\kappa_*/N\) and choose the classical background fluid density \(3H^2/\kappa_N\). With the centered sum of the \(N\) quantum densities, the window variance is \(\kappa_*^2\operatorname{Var}_0(Y_\varepsilon)/N\), exactly. Use a fixed window \(g\ne0\), and divide the readout by \(3H(\varepsilon)^2=3/(4\varepsilon^2)\). Its reference-state variance obeys
\[
 \operatorname{Var}_0\!\left(\frac{\delta C(j_\varepsilon)}
                                     {3H(\varepsilon)^2}\right)
 \sim \frac{4\kappa_*^2\hbar^2}{9\pi a_0^3}\,
       \frac{\int |b_g(z)|^2dz}{N\varepsilon^{5/2}} .
 \tag{2}
\]
Here \(b_g=q_g'+q_g/z\) with \(q_g=g/(4\sigma^2)\) in \(z=4\sqrt\sigma\). The numerator is strictly positive. Thus the relative root mean square fluctuation goes to zero precisely when \(N\varepsilon^{5/2}\to\infty\), with the dimensional constants fixed. For \(N\varepsilon^{5/2}\to c\in(0,\infty)\) equation (2) gives a finite nonzero limiting variance. This criterion concerns the induced constraint scalar in the driven linear model.

After vacuum standardization, the fixed-window ordered Gaussian formula holds also along every integer path \(N=N(\varepsilon)\ge1\). To check this uniformly, combine species and reciprocal modes in a single ordered product. A single-mode coefficient now carries \(\mathcal L_\varepsilon^{-1/2}/\sqrt N\) instead of \(\mathcal L_\varepsilon^{-1/2}\). For the vacuum, the sums of the quadratic terms and of the discarded variances are unchanged because there are \(N\) independent copies. On each fixed annulus the maximum mode coefficient is at most that of one species, and the summed Taylor error is \(O(\mathcal L_\varepsilon^{-1/2}/\sqrt N)\) for that annulus. Then restore the soft and hard tails by their bounded vacuum variance exactly as in the fixed-window ordered calculation. The homogeneous mode variance has the same cancellation of the \(N\) factors. Thus even in a species regime with vanishing unstandardized relative fluctuations, the standardized order-dependent phase has the same limit.

For moving windows that reach the sharp covariance deficit, an increasing species count changes the fraction of the variance that survives in the weak limit. Let \(h=2\pi\varepsilon/a(\varepsilon)\), \(L=\log(2R/d)\), and suppose \(hL^2\to0\) and
\[
 A_N=\lim_{\varepsilon\downarrow0}\frac{3\log(1/h)+\log N}{2L}
\]
exists in \([0,\infty]\). Each window has unit prelimit vacuum variance after standardization. The left and right ordered products have the Gaussian limiting covariance with diagonal \(\rho_N\) and left-to-right cross term \(-i\rho_N\), where
\[
 \rho_N=\gamma_N-\frac{\sin(2\pi\gamma_N)}{2\pi},\qquad
 \gamma_N=\min\{1,A_N\}.
 \tag{3}
\]
For example, along \(d=h^\beta\) and \(N=\lceil h^{-\alpha}\rceil\) with \(\alpha\ge0\), full variance survives if \(\beta\le(3+\alpha)/2\).

For this assertion, reference standardization and summation over independent species leave every standardized two-window covariance unchanged at each \(\varepsilon\). The uniform covariance transfer and sharp-profile rigidity therefore still give the oriented sine profiles in log distance. Use the two frequency cutoffs \(P_\pm=h^{-3/2}\sqrt N\,e^{\pm\delta L}\). Below \(P_-\) the maximum standardized oscillator number coefficient is bounded by \(C(h^{1/2}/\sqrt N+e^{-\delta L})\). The total squared pair amplitudes summed over species have the same bound as for one species. Above \(P_+\), the lower bound for the standardized number coefficient is \(c_\eta\sqrt L\,e^{(\delta-3\eta/2)L}\) by the sharp-profile window mass estimate. The total spectral floor deficit there tends to zero by the same sum-of-squares estimate, with the sum now including all species. The Fourier covariance below either cutoff is determined by the sine mass at log frequency \(A_N-\delta\) for the lower cutoff and \(A_N+\delta\) for the upper one. The middle-band variance is the difference of those masses, tending to zero as \(\delta\downarrow0\). At \(A_N=0\) only the upper cutoff is needed, and at \(A_N=\infty\) only the lower cutoff is needed. The two end bands give the same ordered Gaussian factors as in the single-species proof. This establishes (3) in the product reference vacuum, including paths with a changing number of fields.

## Replay

The companion verifies both pinned inputs, checks the constraint and spatial trace equation with conserved power-law sources in exact rational arithmetic, and integrates the log-profile fractions independently. [Stress-window scaling](https://github.com/the-omega-institute/trureturing-experiments/blob/f89db38f6f54375d3be22911d515251ac690d82a/experiments/quantum-geometry/radiation-log-endpoint-window-variance/README.md) · [Optimal window classification](https://github.com/the-omega-institute/trureturing-experiments/blob/a7a967b924e601532367e924ab536ab7a04888a7/experiments/quantum-geometry/radiation-window-sharp-weak-limit/README.md)

~~~sh
python3 -B ch39-radiation-induced-expansion-window.py
~~~
