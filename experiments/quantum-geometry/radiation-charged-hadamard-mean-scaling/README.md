# Logarithmic scaling of the charged Hadamard stress mean

Use the compact charged radiation background with fixed nonzero scalar charge \(J\) and positive shear, and the homogeneous pure Hadamard test-field state obtained from an auxiliary static past. The scalar field is minimally coupled. At fixed Hadamard mass scale, its renormalized mean energy ratio in a smooth proper-time window of width proportional to \(\varepsilon\) has a positive \(\varepsilon^{-2}\log(1/\varepsilon)\) term. Its coefficient is determined by the local curvature and is independent of the finite curvature shifts that affect the next \(\varepsilon^{-2}\) term.

## Scaling and normalization

Set \(\ell=2\delta\), \(r=1-\delta\), and \(c=4\delta-6\delta^2=\kappa J^2/L^2\), where \(0<\delta<1/3\). Use the spatial dilation
\[
 t=\varepsilon\sigma,\qquad
 (x,y)=\big(\varepsilon^\ell X/b_0,\varepsilon^r Y/a_0\big),\qquad
 \widetilde g_\varepsilon=\varepsilon^{-2}\Phi_\varepsilon^*g ,
\]
where \(y,Y\) are transverse vectors. The scaled torus has coordinate volume \(L\varepsilon^{-2}\), and the scaled spatial volume density is \(\widetilde V_\varepsilon(\sigma)=V(\varepsilon\sigma)/(L\varepsilon)\). The rescaled mass is \(m_\varepsilon=\varepsilon\mu\). On compact positive \(\sigma\) intervals the metrics and every finite derivative converge to the scalar Kasner geometry of exponents \((1-2\delta,\delta,\delta)\). The metric coefficients there depend smoothly on \(\varepsilon^{2/3}\), including at zero. This follows from the exact volume equation by integration and inversion in \(V^{2/3}\), and from the factored spatial scale formulas.

The rescaled field is \(\varepsilon\Phi_\varepsilon^*\phi\), preserving the Klein–Gordon normalization in four dimensions. If \(U_n=\sqrt L\,\chi_n\) is the original unit-current oscillator, its expression on rescaled coordinates is \(U_n/\sqrt{L\varepsilon^{-2}}\) times the unnormalized Fourier wave. The rescaled time equation has \(dT/d\sigma=1/\widetilde V_\varepsilon\). For comparing two homogeneous states on this scaled torus, their energy density difference at time \(\sigma\) is \(\hbar/(2\widetilde V_\varepsilon^2)\) times the per-coordinate-volume sum of the differences in their mode energies \(G=|U_T|^2+w^2|U|^2\).

## Bounded fixed-scale mean after rescaling

Fix a compact window of positive \(\sigma\) and a slightly larger compact regular slab. For this paragraph wave vectors on the scaled torus are \(p=(\varepsilon^\ell k/b_0,\varepsilon^r k_\perp/a_0)\) and \(P=|p|\). At sufficiently large \(P\) the exact frequency is comparable to \(P\) on the window and increases toward the preparation slice in the near-endpoint region with \(w_T/w\ge\ell/2\). All fixed-order relative time derivatives are bounded there. On the remaining regular interval \(w\asymp |(k,k_\perp)|\) and has the same relative bounds. These are the estimates of the time-smeared variance calculation.

For comparison of mean values, use the fourth-order iterative WKB frequency. More explicitly, write \(R_f=(f^{-1/2})_{TT}/f^{-1/2}\). With \(W_2=w+R_w/(2w)\) and \(W_4=(w^2+R_{W_2})^{1/2}\), the differences \(W_2-w=O(w^{-1})\), \(W_4-W_2=O(w^{-3})\), with the same relative differentiation estimates, imply \(R_{W_4}-R_{W_2}=O(w^{-4})\). The fourth-order WKB pair has coefficient residual \(O(w^{-5})\) in its unit-current basis. Its coefficients agree with the propagated static-past Hadamard data at the fixed physical preparation slice to \(O(|(k,k_\perp)|^{-5})\) by the same estimate over the auxiliary regular slab. Propagating to the window again gives coefficient errors \(O(P^{-5})\) up to phase, since the integral of \(w^{-5}\) is \(O(P^{-5})\). The error in \(G\) is then \(O(P^{-4})\).

Construct an auxiliary reference on the scaled torus by a second choice of static past, now on a common regular \(\sigma\) slab. Freeze the scaled spatial scales at fixed constants in that past, interpolate their logarithms smoothly into the scaled geometry before the window, and smoothly switch a fixed positive past mass to \(m_\varepsilon\) before the window. The interpolations are smooth in the pair of parameters \((\varepsilon^{2/3},m_\varepsilon^2)\) on a compact parameter range and have a uniform positive metric. The initial mass keeps the zero and small-frequency modes bounded. The mode energy of this reference also agrees with the same local fourth-order WKB energy on the window to \(O(P^{-4})\), by propagating the residual over its compact regular slab. Thus the actual and auxiliary expectation difference is an absolutely summable scaled lattice expression. Its per-coordinate-volume contribution from \(P>R\) is bounded independently of \(\varepsilon\) by a constant times \(\int_{|p|>R/2}(1+|p|)^{-4}\,d^3p\) when \(R\) is large. At bounded \(P\), the local directional transfer and the past affine estimates give convergence of the actual energy away from the origin and a uniform bound at the origin. Ordinary finite-interval propagation gives convergence and a bound for the auxiliary energy. A fixed homogeneous mode contributes order \(\varepsilon^2\) in the scaled density. Riemann convergence on compact annuli now shows the scaled mean difference has a finite limit, uniformly on the window.

To control the fixed-scale auxiliary mean itself, use the same auxiliary evolution on \(\mathbb R^3\) before evaluating it on the growing tori. The local expectation in this continuous family is smooth in the two parameters. One way to apply parameter-dependent Hadamard propagation with compactly supported metric perturbations is to fix a compact spatial ball containing all causal footprints of the chosen coincidence neighborhood back to the static slice. Inside it use the homogeneous interpolation. Smoothly glue its spatial metric logarithms and mass potential to the common static ones outside a larger ball. Restore the same static metric and mass potential after the slab. Relative to the localized limiting-parameter geometry, the nearby extensions are smooth compactly supported perturbations of a common globally hyperbolic background. The unit-lapse time remains a Cauchy time and its coordinate vector is timelike. These extensions have common past data and uniform finite propagation speed on the slab. The common initial Hadamard two-point function gives the same kernel as homogeneous evolution near the desired coincidence points by finite propagation in both arguments. The parameter-smooth propagated Hadamard kernels have smooth remainders after local parametrix subtraction. Applying the split energy derivative and taking coincidence therefore gives a finite limit. [Parameter-dependent Hadamard states and fundamental solutions, §4.3 and Appendix C](https://arxiv.org/html/2508.00487v4)

For the scaled torus auxiliary state the spatial kernels are the periodizations of these homogeneous kernels. Here the static initial positive mass removes the low-momentum singularity. At equal times the energy symbols are ordinary symbols of order one plus rapidly decaying remainders, uniformly on the window and in the small parameters. This follows by iterating the oscillator WKB residual on the compact slab. For any fixed number of momentum derivatives, differentiating the Volterra transfer has bounded derivatives of the phase integrals in momentum of every positive order. Increasing the number of WKB iterations therefore makes the needed differentiated remainder rapidly decreasing. The phase cancels in the approximate diagonal quantities, leaving the ordinary symbols. After sufficiently many momentum integrations by parts, the equal-time nonzero-image energy kernels decay uniformly faster than \(|\mathrm{image}|^{-4}\). Their sum tends to zero since the minimum spatial period tends to infinity. The local parametrix is shared with the continuous geometry on the coincidence neighborhood, so it only affects the zero-image term. This proves convergence of the auxiliary fixed-scale mean in the growing tori, and hence boundedness and convergence of the actual fixed-scale rescaled mean.

## The coefficient from the Hadamard scale

For a fixed Hadamard mass scale \(M\), constant metric and field scaling give
\[
 \varepsilon^4\rho_g(\varepsilon\sigma;M)
    =\rho_{\widetilde g_\varepsilon}(\sigma;\varepsilon M).
\]
This scaling uses the convention that the Hadamard logarithm has argument \(M^2\) times the world function. The argument rescales by \(\varepsilon^2\). Choose the usual point-split prescription with a local conservation term and finite curvature coefficients fixed under constant scaling. Any fixed alternative finite curvature coefficients add the geometric terms computed in the time-smeared variance calculation.

Let \(E_f=\frac1{\sqrt{-g}}\frac{\delta}{\delta g^{ab}}\int\sqrt{-g}f\) denote inverse-metric variation in the convention of that calculation. In four dimensions for a massless minimally coupled scalar, the scale change from \(M\) to \(M'\) adds
\[
 -\frac{\hbar}{16\pi^2}\log\left(\frac{M'^2}{M^2}\right)
           \left(\frac{E_{R^2}}{120}+\frac{E_{R_{ab}R^{ab}}}{60}\right).
 \tag{1}
\]
The Gauss–Bonnet combination eliminates the Riemann-squared variation from the second heat coefficient. The minus sign in (1) uses inverse-metric variation. It can also be fixed from the scale-dependent trace \(-\hbar\Box R\log(M'^2/M^2)/(192\pi^2)\), since our variations have traces \(6\Box R\) and \(2\Box R\). The extra massive terms in the scaled coordinates are \(O(m_\varepsilon^2)\) on the window before the logarithm. [Hadamard mass-scale change, equations (79), (82), (143), (178) and (186)](https://arxiv.org/html/gr-qc/0512118)

On the limiting Kasner slab the time component of the tensor in parentheses is \((c/15-3c^2/80)\sigma^{-4}\). The exact rescaled coefficient differs by \(O(\varepsilon^{2/3})\) uniformly on the window. The scaled expectation at fixed \(M\) converges by the preceding argument, so the scale change gives the only term proportional to \(\log\varepsilon\) at this order. Converting to the ratio with background density \(J^2/(2V^2)\) and averaging against the given normalized smooth window \(g\) yields
\[
 \int g(\sigma)\frac{2V(\varepsilon\sigma)^2}{J^2}
              \rho_g(\varepsilon\sigma;M)\,d\sigma
    = A_g\varepsilon^{-2}\log(1/\varepsilon)
                    +B_{g,M}\varepsilon^{-2}+o(\varepsilon^{-2}),
\quad
 A_g=\frac{\hbar\kappa}{4\pi^2}
              \left(\frac1{15}-\frac{3c}{80}\right)
                   \int g(\sigma)\sigma^{-2}d\sigma .
 \tag{2}
\]
Here \(g\) is nonnegative with compact support in positive time. The curvature coefficient and the integral are strictly positive. A different fixed finite curvature term shifts \(B_{g,M}\). The divergence describes the stress evaluated on the prescribed background. Solving semiclassical evolution with the specified couplings requires a new analysis.

## Leading pressures and sourced shear on the prescribed metric

The fixed-scale comparison applies also to each orthonormal pressure of the homogeneous reference. Its per-mode expression replaces \(G\) by \(|U_T|^2+(2w_i^2-w^2)|U|^2\), where \(w_i\) is the contribution of the \(i\)-th spatial momentum to the frequency and \(w^2=\sum_i w_i^2+\widetilde V^2 m_\varepsilon^2\). Its absolute value is bounded by \(G\). The fourth-order WKB error stays \(O(P^{-4})\), and the image sum uses an equal-time pressure symbol of the same order as the energy symbol. The scaled fixed-mass expectation of each pressure is thus bounded on compact positive time windows.

The spatial components of the scale-change tensor follow from spatial metric variation. On the Kasner metric write \(p_i\) for the three powers, \(H_i=p_i/t\), and \(\Theta=\sum H_i=1/t\). The curvature identities in unit lapse are
\[
 R_{00}=-\dot\Theta-\sum_i H_i^2,\qquad
 R_{\hat i\hat i}=\dot H_i+\Theta H_i,\qquad
 R=2\dot\Theta+\Theta^2+\sum_i H_i^2 .
\]
Vary one logarithmic scale factor by a compactly supported function \(f(t)\). The variation of the scalar curvature is \(2f''+2(\Theta+H_i)f'\), and the variation of \(R_{00}\) is \(-f''-2H_i f'\). Because the spatial Ricci components vanish at the Kasner metric, the variations of the two action densities after dropping their common spatial constant are
\[
 \delta(\sqrt{-g}R^2)=c^2t^{-3}f-4c(1+p_i)t^{-2}f'-4ct^{-1}f'',\qquad
 \delta(\sqrt{-g}R_{ab}R^{ab})=c^2t^{-3}f-4cp_it^{-2}f'-2ct^{-1}f'' .
\]
Integrate by parts and use the inverse-metric variation \(\delta g^{ii}=-2g^{ii}f\). The spatial coefficients of \(E_{R^2}\) and \(E_{R_{ab}R^{ab}}\) in the orthonormal frame are \((4cp_i+8c-c^2/2)t^{-4}\) and \((4cp_i+2c-c^2/2)t^{-4}\), respectively. Let \(e_0=c/15-3c^2/80\) be the scale-change energy coefficient in (2), and put \(e_i=c(1+p_i)/10-c^2/80\). These obey \(\sum_i p_i e_i=3e_0\), which is the homogeneous conservation equation for the diagonal \(t^{-4}\) coefficient, and \(-e_0+\sum_i e_i=c/3\), in agreement with the scale-dependent trace.

At proper time \(t\) the leading quantum principal pressures are \((\hbar/8\pi^2)e_i t^{-4}\log(1/t)+O(t^{-4})\). For equal transverse periods the two transverse pressures coincide. For unequal periods take their mean in the following difference, whose coefficient is the same. The longitudinal-minus-transverse coefficient is \(e_x-e_a=c(1-3\delta)/10>0\). This is a fixed-background source for the homogeneous shear charge. Specifically, for a diagonal Einstein system with principal pressures \(P_i\), subtracting its two spatial equations gives \(\partial_t[V(H_x-H_a)]=\kappa V(P_x-P_a)\). Evaluate the quantum source on the exact charged background with \(V=Lt(1+O(t^{2/3}))\). The forced contribution with zero initial response at a regular slice \(t_*\) is
\[
 \Delta S(t)=\kappa\int_{t_*}^t V(v)\,[P_x(v)-P_a(v)]\,dv
   =-\frac{\kappa L\hbar c(1-3\delta)}{160\pi^2}\,
          t^{-2}\log(1/t)+O(t^{-2}).
\]
The leading forcing is independent of fixed finite curvature coefficients. The calculation evaluates the quantized test field on the unperturbed metric. The actual semiclassical solution calls for controlling the geometric and state changes together.

For the homogeneous first variation, choose equal transverse periods and a transverse-exchange-invariant static past, and keep the background radiation normalization and scalar charge fixed. Let a formal multiplier \(\lambda\) multiply the quantum stress and write \(s_1=\partial_\lambda S|_0\), \(v_1=\partial_\lambda V|_0\). In this expansion the order-\(\lambda\) source is exactly the stress evaluated on the original solution. Put \(h=S/L=1-3\delta\), \(\Delta=e_x-e_a=ch/10\), \(K=\kappa\hbar/(16\pi^2)\), and \(B=3e_0-h\Delta\). The shear equation gives \(s_1/L=-K\Delta t^{-2}\log(1/t)+O(t^{-2})\). The first-order volume constraint is
\[
 2\dot V\dot v_1=2S s_1+\frac{2A}{3}V^{-1/3}v_1
                    +3\kappa V^2\rho_g,qquad A=3\kappa m_*.
\]
Its integrating factor has a finite nonzero limit at zero, with relative error \(O(t^{2/3})\). The leading power from the forcing is therefore
\[
 \frac{v_1}L=-KB t^{-1}\log(1/t)+O(t^{-1}),\qquad
 B=c\left(\frac1{10}+\frac{3c}{80}\right)>0.
\]
A finite initial homogeneous volume or shear variation gives smaller terms. Define the anisotropy coordinate \(\beta\) by \(\log a_i=\log V/3+d_i\beta\) with \(d_x=2/3\), \(d_a=-1/3\), so \(\dot\beta=S/V\). Its first variation satisfies \(\dot\beta_1=s_1/V-Sv_1/V^2\). Inserting the leading terms gives
\[
 \partial_\lambda \log a_i\big|_0
    =-K\left[\frac B3+\frac{d_i}{2}(hB-\Delta)\right]t^{-2}\log(1/t)
         +O(t^{-2}),qquad hB-\Delta=\frac{3hc^2}{80}.
\]
The remaining spatial trace equation follows at this order from conservation of the background matter, covariant conservation of the quantum source on the background, and the derivative of the constraint on the expanding interval. The first variation is singular toward the endpoint. In particular the linear expansion at fixed \(\lambda\) loses smallness once the resulting dimensionless correction is order one. These equations determine the sign and magnitude of the initial perturbative forcing, with the nonlinear response still open.

## Dependence on the Hadamard state

On this fixed compact background the displayed leading logarithm also holds for the expectation in any Hadamard state, including a state with inhomogeneous correlations. Write the smooth two-point difference from the constructed reference as a \(2\times2\) matrix of Cauchy kernels for \(U=\sqrt L\,\phi\) and \(U_T\) on a fixed regular slice. Their double Fourier coefficients decay faster than any power in both mode labels. The difference of renormalized stress expectations is obtained by applying the classical split differential operator to this smooth difference. [Hadamard two-point differences](https://arxiv.org/html/2305.11388v2#S5.SS2)

For each Fourier mode let \(f_n^{(0)},f_n^{(1)}\) be the real transfer solutions for the two unit Cauchy coordinates. The exact frequency increases on the expanding charged branch, since the three terms in \(L^2w_n^2\) are proportional to \(a^4 k^2\), \(b_x^2a^2|k_\perp|^2\) and \(V^2\mu^2\), respectively. For either solution \(f\),
\[
 \frac{d}{dT}\big(|f_T|^2+w_n^2|f|^2\big)=(w_n^2)_T|f|^2\ge0 .
\]
Thus on all earlier times \(|f_T|\le C_1\langle n\rangle\) and \(|f|\le C_2\langle n\rangle(1+|\log t|)\). The equation and \(w_n^2\le C_3\langle n\rangle^2t^{2\ell}\) near zero further give
\[
 f_T=B_n+O\big(\langle n\rangle^3t^{2\ell}(1+|\log t|)\big),\qquad f=A_n+B_nT+O\big(\langle n\rangle^3t^{2\ell}(1+|\log t|)\big).
\]
Indeed \(f_{TT}=-w_n^2f\) has an integrable bound at \(T=-\infty\), and two integrations give the remainders. These polynomial bounds allow differentiation of the double Fourier series in space and dominated passage to the endpoint. They include the zero mode by the same equation.

Let \(D_B(x,x')\) be the smooth amplitude kernel obtained by applying the endpoint \(B_n\) row of Cauchy transfer in each argument of the rescaled difference \(L(\omega_2-\omega_{\mathrm{ref},2})\). In the orthonormal frame, divide the expectation difference by the scalar density \(J^2/(2V^2)\). The time-derivative product gives the limit \(L D_B(x,x)/J^2\) for both energy and every diagonal pressure. Each gradient factor in the ratio carries \(V/a_i=O(t^\ell)\) or a faster power. The anisotropic pressure difference between the two states obeys
\[
 \frac{(P_i-P_j)_\omega-(P_i-P_j)_{\rm ref}}{J^2/(2V^2)}
    =O\big(t^{2\ell}(1+|\log t|)^2\big).
\]
For the longitudinal-minus-transverse difference divided by \(t^{2\ell}\log^2 t\), the limit is \((2a_0^4/(LJ^2))\partial_x\partial_{x'}D_B(x,x')|_{x'=x}\). The longitudinal gradient dominates because \(r>\ell\). All of these limits also hold after each fixed number of spatial derivatives. A coherent shift by a real solution with a nonzero longitudinal log-mode amplitude attains the anisotropic rate wherever its longitudinal derivative is nonzero. Such endpoint data exist since the affine endpoint rows of two independent real solutions preserve their nonzero Wronskian. Thus any fixed Hadamard state change gives a bounded difference in the smeared mean, below both terms in (2). The homogeneous first-variation equations apply when the expectation also has the stated translation and transverse symmetries.

## Exclusion of the same endpoint powers at fixed couplings

The leading logarithm also excludes a concrete class of semiclassical solutions. Consider a smooth positive regular metric for \(t>0\) with
\[
 b_x=b_0t^{1-2\delta}B(t^\nu),\qquad a=a_0t^\delta A(t^\nu),
 \quad 0<\delta<1/3,\quad \nu>0,
\]
where \(A,B\) extend smoothly and positively to zero with \(A(0)=B(0)=1\). The scalar test field is minimally coupled and in a fixed Hadamard state on the regular region. In the mode equation use \(L_0=b_0a_0^2\) in place of \(L\). The proof of the energy scaling uses only the local factored powers and the fixed regular preparation interval. In particular \(T-\log t\) has a finite limit with error \(O(t^\nu)\), the rescaled metric is smooth in \(\varepsilon^\nu\), and the factored frequency gives \(w_T/w\ge\ell/2\) sufficiently near zero, uniformly in all nonzero-frequency modes. The regular interval away from zero only needs bounded relative derivatives and frequency comparable to its physical wave number in the ultraviolet. The WKB and affine-endpoint arguments therefore give the same uniform rescaled mean control. For changing the Hadamard state the positive frequency derivative is needed only near zero, using a fixed slice inside that interval.

The energy density on the candidate metric consequently has leading term
\[
 \frac{\hbar}{8\pi^2}\left(\frac c{15}-\frac{3c^2}{80}\right)
                      t^{-4}\log(1/t),\qquad c=4\delta-6\delta^2.
\]
This is a local frame statement. The spatial periods and state change only the remainder \(O(t^{-4})\). The Einstein tensor is \(O(t^{-2})\), the classical radiation and stiff scalar densities are \(O(t^{-4/3})\) and \(O(t^{-2})\), and all fixed finite local curvature terms through curvature squared are \(O(t^{-4})\). These bounds follow by differentiating the factored scale factors. Thus the semiclassical time constraint with fixed finite gravitational couplings and ordinary conserved classical matter cannot hold throughout an endpoint neighborhood with these powers. The mismatch follows already after division by \(t^{-4}\log(1/t)\), where the quantum coefficient has a nonzero limit. The exclusion assumes this precise differentiable power-law class and leaves other endpoint asymptotics open.

## Replay

Run the standard-library companion in a checkout with the neighboring experiments below. It verifies the immutable source digests and checks the fourth-order angular coefficient, diagonal variational tensor and volume response. [sharp time hadamard](https://github.com/the-omega-institute/trureturing-experiments/blob/11d3c3ab9458020aa58697ee3ecaf11914e74aba/experiments/quantum-geometry/radiation-charged-sharp-time-hadamard/README.md) · [time smeared variance](https://github.com/the-omega-institute/trureturing-experiments/blob/5c7dc7ecd369c95c02ba5e5f1f36c21869982215/experiments/quantum-geometry/radiation-charged-time-smeared-variance/README.md)

~~~sh
python3 -B ch39-radiation-charged-hadamard-mean-scaling.py
~~~
