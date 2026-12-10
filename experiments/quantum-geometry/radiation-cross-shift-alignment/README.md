# Polarized radial alignment of coupled radiation lower shifts

Consider the actual coupled two-standing-mode radiation Hamiltonian and its variational forward contraction at positive lower common time shifts. On a compact strictly postcritical interior, the phase-space dissipation measure is supported on the two pure outgoing directions with an exponential radial law. We prove a polarized relation between any two comparable lower shifts, including a common real time translation of the same scale. This gives a strong Hilbert-space alignment of their normalized dissipation vectors at a common physical longitudinal position. A bounded holomorphic example shows that these alignment statements and their limiting energy identities alone permit a slowly varying temporal frequency in the normalized outgoing amplitude.

[Coupled positive drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Outgoing radial dissipation measure](https://github.com/the-omega-institute/trureturing-experiments/issues/2518)

## Shift normalization

Write \(A(t)\) for the analytic generator in the increasing drift clock, \(W=1+N_1+N_2\), and \(B(t)=W^{-1}A(t)W^{-1}\). Its degree-four principal symbol \(p(t,Z)\) has positive time derivative, and the normalized derivative \(B'(t)\) is bounded and uniformly positive. All times below lie in a compact strictly postcritical interval \(I\) strictly after a fixed source. All test functions in time have compact support in its interior. In the physical longitudinal chart \(x=q_2,\xi=\xi_2\), put
\[
 y=y_o(t),\quad g=p_\xi(t,0,1,y)>0,\quad d=p_t(t,0,1,y)>0,
 \qquad w=(1+y^2)/2,\quad \kappa=d/g,\quad b=2d/w^2 .
\]
The root equation gives \(y'=-\kappa\). The real positive time dissipation measure for a fixed source vector \(\psi\) is \(\mu=-\partial_t\|V(t,s)\psi\|^2\) in distributions. For the ordinary lower shift put
\[
 u_\delta(t)=U_\delta(t,s)\psi,\qquad
 v_\delta(t)=\sqrt\delta\,W u_\delta(t).
\]
The known strong time-integrated Hilbert convergence from every fixed source gives \(u_\delta\to u(t)=V(t,s)\psi\) in \(L^2_t\mathcal H\), and the dissipative norm identity gives
\(\int\|v_\delta\|^2dt\le C\|\psi\|^2\).
The total position radial measure, after summing spatial ends and using \(r=\delta x^2\), is
\[
 b(t)\|v_\delta(t,x,\cdot)\|_\perp^2\,dx\,dt
 \ \longrightarrow\ \kappa(t)e^{-\kappa(t)r}\,dr\,d\mu(t)
 \tag{1}
\]
as measures pushed forward to the compactified radial interval. The angular part is supported at \(U=0,\xi=yx\), where \(U\) denotes the transverse phase variables. There is zero radial mass at the endpoints. Every fixed finite occupation part of \(v_\delta\) vanishes in \(L^2_t\mathcal H\). The above conclusions also imply
\[
 \|(B'(t)-d(t)/w(t)^2)v_\delta\|_{L^2_t}\longrightarrow0.
 \tag{2}
\]
Indeed the square of this bounded normalized operator has principal angular symbol zero on the outgoing directions. The uniform negative-order remainder is compact, and its action tends to zero by vanishing of finite occupation parts.

Let \(\lambda>0\) and \(c\in\mathbb R\) be fixed. Compare the two paths
\[
 u_1(t)=U_\delta(t,s)\psi,\quad
 u_2(t)=U_{\lambda\delta}(t+c\delta,s+c\delta)\psi,\qquad
 v_1=\sqrt\delta W u_1,\quad v_2=\sqrt{\lambda\delta}W u_2 .
 \tag{3}
\]
The real common translation stays within the analytic interval for small enough \(\delta\). Both \(u_1,u_2\) converge in \(L^2_t\mathcal H\) to the same real path. For \(u_2\), first remove the source translation by comparing it with \(U_{\lambda\delta}(t+c\delta,s)\psi\). The finite Hermite source estimate gives
\[
 \|U_{\lambda\delta}(r_2,r_1)\phi-\phi\|
 \le |r_2-r_1|\sup_{r_1\le a\le r_2}\|A(a-i\lambda\delta)\phi\|
\]
for a finite Hermite vector \(\phi\). It follows by the source variation formula, or by the ordinary finite shifted variation equation and its variational limit. Its right side is uniformly \(O_\phi(|r_2-r_1|)\). Exact shifted composition and density with the contraction bound give the corresponding source continuity for every fixed \(\psi\), uniformly in small shifts. For either sign of \(c\), the two paths starting at the later of \(s,s+c\delta\) thus differ by an initial difference tending to zero. Their normalized weighted paths differ in \(L^2\) by \(o(1)\), by applying the dissipative identity at the shift \(\lambda\delta\) to that difference. After removal of the translated source use strong \(L^2\) convergence and ordinary time translation continuity of the fixed \(L^2\) path. This proves the claims for (3), including the angular support, vanishing finite parts and (2) for \(v_2\) with coefficients evaluated at \(t\) rather than \(t+c\delta\). Uniform smoothness of the coefficients makes this last change \(O(\delta)\).

With the common radial variable \(r=\delta x^2\), the diagonal position measures of \(v_1,v_2\) weighted by \(b(t)\) have the unique respective limits
\[
 \nu_1(dt,dr)=\kappa e^{-\kappa r}\,dr\,d\mu(t),\qquad
 \nu_2(dt,dr)=\lambda\kappa e^{-\lambda\kappa r}\,dr\,d\mu(t).
 \tag{4}
\]
Here the extra factor \(\lambda\) comes from changing the second path's radial coordinate \(\lambda\delta x^2\) to \(r\). The translation in time tends to zero and leaves the limiting measure unchanged against continuous tests on the compact time interior.

## Polarized norm and radial identities

Use the antilinear-first inner product. The two paths solve \(u_1'=-iA(t-i\delta)u_1\) and \(u_2'=-iA(t+c\delta-i\lambda\delta)u_2\) in the variational scale. Their ordinary Hilbert pairing has distribution derivative
\[
 \partial_t\langle u_1,u_2\rangle
 =-i\langle u_1,(A(t+c\delta-i\lambda\delta)-A(t+i\delta))u_2\rangle .
\]
This follows by Hilbert-scale approximation and the Schwarz adjoint identity. Analytic Taylor expansion in weighted form norm gives
\[
 -i(A(t+c\delta-i\lambda\delta)-A(t+i\delta))
     =-[(1+\lambda)+ic]\delta A'(t)+O(\delta^2) .
\]
The integrated error after the normalization (3) tends to zero, since \(\int\|v_j\|^2\) is bounded. Also \(\langle u_1,u_2\rangle\to\|u\|^2\) in time \(L^1\). Using (2), the resulting exact cross limit is
\[
 \lim_{\delta\downarrow0}\int\eta(t)b(t)\langle v_1(t),v_2(t)\rangle\,dt
       =\frac{2\sqrt\lambda}{1+\lambda+ic}\int\eta\,d\mu .
 \tag{5}
\]
In particular the sign of the imaginary part in this denominator comes from the real translation of the second path.

Define the complex position measures on \((t,r)\) by pushing forward
\[
 b(t)\langle v_1(t,x,\cdot),v_2(t,x,\cdot)\rangle_\perp\,dx\,dt .
\]
They have bounded total variation by the diagonal measures. Let \(\Gamma\) denote a subsequential limit. It has no radial endpoint mass, and
\[
 |d\Gamma|\le\sqrt\lambda\,\kappa
           e^{-(1+\lambda)\kappa r/2}\,dr\,d\mu .
 \tag{6}
\]
For the domination, apply Cauchy-Schwarz on each Borel set to the two diagonal measures before taking limits. Equivalently use diagonal and cross positivity of the \(2\times2\) matrix measure, which passes to the limit against nonnegative tests. Its density with respect to any common dominating measure is a positive Hermitian matrix almost everywhere, giving (6). The positive marginals (4) ensure vanishing endpoint mass. Equation (5) fixes the time marginal of \(\Gamma\).

There is also a polarized radial differential identity. Take a real smooth \(\chi(r)\) on the compactified half-line with \(\chi(0)=0\) and with derivative bounds \(|\chi^{(j)}(r)|\le C_j(1+r)^{-j}\). One may take compact radial support. Use the longitudinal position multiplier \(M_\delta=\chi(\delta x^2)\). It is uniformly bounded on \(\mathcal H\) and the scale \(D(W)\), tends strongly to zero, and is self-adjoint. On differentiating \(\langle u_1,M_\delta u_2\rangle\), subtracting the unshifted Hamiltonian and dividing the form expectation by \(\sqrt\lambda\delta\) gives the operators
\[
 \frac1{\sqrt\lambda}\left\{
 \delta^{-1}W^{-1}i[A,M_\delta]W^{-1}
 -W^{-1}\big(A'M_\delta+(\lambda+ic)M_\delta A'\big)W^{-1}
 \right\}
\]
on the two normalized weighted paths. This follows from
\(i A(t+i\delta)M_\delta-i M_\delta A(t+c\delta-i\lambda\delta)\).
The Taylor error is \(O(\delta)\) in integrated expectation. The time-pairing derivative tends to zero against compact time tests, since the two unweighted paths converge strongly in time and \(M_\delta\) tends strongly to zero.

The leading commutator on the outgoing support is \(2g w^{-2}\chi'(\delta x^2)\), and each damping term has leading coefficient \(d w^{-2}\chi(\delta x^2)\). We justify the anisotropic multiplier computation. In the finite polynomial Weyl commutator \(i[A,\chi(\delta x^2)]\), the first derivative symbol is \(p_\xi\,2\delta x\chi'(\delta x^2)\). After division by \(\delta\) the cubic and lower terms, and the third-derivative Weyl terms, have uniformly bounded multiplier coefficients and polynomial degree at most three. Indeed the derivatives of \(\chi(\delta x^2)\) have the chain-rule factors \(\delta x,\delta,\ldots\), and the divided third derivative is uniformly bounded. A lower-degree monomial sandwiched by \(W^{-1}\) on both sides can be split by normal ordering with at most two canonical letters on one side of the multiplier and at most one on the other. This yields a bounded factor and a compact factor, or the adjoint placement of the compact factor. The same argument applies after derivatives hit the multiplier. Its expectation against \(v_1,v_2\) tends to zero because both have vanishing fixed occupation parts. Move \(\chi'\) outside the normalized quartic \(W^{-1}(xp_\xi)^w W^{-1}\); Weyl reordering produces the same degree-three error, and the commutator with \(W^{-1}\) follows from \([W^{-1},f]=-W^{-1}[W,f]W^{-1}\) and the uniformly vanishing first and second derivative sizes of \(f=\chi'(\delta x^2)\). The normalized quartic acts as the stated scalar on both paths by their angular concentration and the squared-norm symbol argument in (2). For the damping terms commute the multiplier past the weights, using the same bounded derivative estimate. Then apply (2) to the appropriate slot. These estimates do not require convergence of the cross phases.

Thus the cross measure obeys
\[
 \int\eta(t)\left(\frac{\chi'(r)}{\kappa(t)}
              -\frac{1+\lambda+ic}{2}\chi(r)\right)d\Gamma(t,r)=0 .
 \tag{7}
\]
Disintegrate the dominated measure (6) with respect to \(\mu\). Using a countable dense set of smooth radial tests in the open half-line, equation (7) states that for \(\mu\)-almost every \(t\) its complex radial measure has distribution derivative equal to \(-\kappa(t)(1+\lambda+ic)/2\) times itself. Multiplication by the reciprocal exponential gives a distribution with zero derivative on the connected open half-line. It is therefore a constant times Lebesgue measure. Equation (5) fixes its integral, and (6) excluded radial endpoint mass. We obtain
\[
 \boxed{\displaystyle
 d\Gamma(t,r)=\sqrt\lambda\,\kappa(t)
        e^{-(1+\lambda+ic)\kappa(t)r/2}\,dr\,d\mu(t).
 }\tag{8}
\]
This proves uniqueness of the cross limit, after summing the two spatial ends. It includes a complex phase as well as a modulus.

## Strong alignment at the common physical position

For \(\lambda\ge1\) define the bounded position multiplier
\[
 T_\delta(t,x)=\sqrt\lambda
     \exp\left[-\frac{(\lambda-1)+ic}{2}\,\kappa(t)\delta x^2\right] .
\]
Let \(\eta\) be a nonnegative smooth time test with compact support in the strict interior. The squared norm of the difference \(v_2-T_\delta v_1\), integrated with weight \(\eta(t)b(t)\), is the sum of the two diagonal integrals minus twice the real cross integral with multiplier \(\overline T_\delta\). Equations (4) and (8) give their limits \(\int\eta\,d\mu\), \(\int\eta\,d\mu\), and \(2\int\eta\,d\mu\), respectively. Bounded continuity of the multipliers in the radial compactification holds when \(\lambda>1\). At \(\lambda=1\) the possible oscillation at the endpoint infinity is handled by cutting off there and using the absence of radial endpoint mass in (4) and (6). We conclude the strong alignment
\[
 \boxed{\displaystyle
 \int\eta\,\|v_2-T_\delta v_1\|^2\,dt\longrightarrow0 .
 }\tag{9}
\]
The removal of the scalar positive weight \(b\) uses its uniform positive lower bound on the compact interval. The analogous result for \(\lambda<1\) follows by interchanging the two paths, with the smaller height serving as reference. Since a finite transverse projection or spatial sign projection is a contraction, (9) also holds after applying such projections to both sides. A smooth time-dependent finite transverse projector at the translated time differs from its reference-time value in operator norm by \(O(\delta)\).

This estimate compares shifted waveforms at the same physical \(x\). The complex factor for the real time translation \(c\delta\) is consistent with \(y_o'=-\kappa\). Comparing each waveform with its own scaled radial position and sending the shift to zero involves the remaining dependence of its demodulated amplitude on time and scale.

## A holomorphic slow-frequency example

The following analytic comparison establishes the limitation of (8)–(9) for proving temporal trace compactness from the limiting identities alone. It uses the same positive functions \(g,d,w,\kappa\) and the outgoing slope \(y\) on a compact real interval \(I\). It is a family of spatial Hilbert vectors rather than a solution of the coupled evolution equation.

For a lower common shift \(z\) put \(q=iz\), so \(\operatorname{Re} q>0\). On a small lower half-disk \(|z|<e^{-2}\), use the holomorphic principal branches of \(\log q\) and \(\log(-\log q)\). Define
\[
 f(t,z)=\exp\big(i t\log(-\log q)\big).
\]
The real part of \(-\log q\) is greater than two and its imaginary part has magnitude less than \(\pi/2\). Thus \(f(t,z)\) is bounded uniformly in the common shift and compact real \(t\). Along \(z=-i\delta\) it is the pure phase \(e^{it\log\log(1/\delta)}\). Its time frequency tends to infinity, whereas
\[
 \frac{f(t,(c-i\lambda)\delta)}{f(t,-i\delta)}
            \longrightarrow1
\]
uniformly in compact real \(t\) for every fixed \(\lambda>0,c\in\mathbb R\). This follows by expanding \(\log(-\log q)\) for \(q=(\lambda+ic)\delta\), whose inner logarithms differ by the fixed complex constant \(\log(\lambda+ic)\).

Choose a smooth longitudinal cutoff \(\chi_0(x)\) supported on \(x>1\), equal to one for \(x\ge2\). Fix \(0<\beta<1\) and a fixed normalized Schwartz transverse function \(\phi(t)\), for example a single smooth transverse oscillator eigenfunction. Put
\[
 H(t,z,x,q_1)=a(t) f(t,z)\chi_0(x)
   x^{-3/2}e^{iy(t)x^2/2}
 (1-e^{-q^\beta x^2})e^{-\kappa(t)q x^2/2}\phi(t,q_1),
 \tag{10}
\]
where \(a(t)\) is a fixed smooth positive amplitude. This is holomorphic with values in the spatial Hilbert space on the lower half-disk. In fact \(\operatorname{Re}q^\beta>0\), the exponential damping is bounded by one, and the common \(Cx^{-3/2}\) majorant is square integrable. Pointwise holomorphy and dominated integration give weak holomorphy, and local norm boundedness gives Hilbert-valued holomorphy. Its bulk limit as \(z\to0\) in the lower half-disk is zero strongly, including for nontangential approaches, by dominated convergence. This limit holds uniformly for compact \(t\), since the majorant and compact-time coefficients are uniform. At each fixed positive imaginary height the vector is Schwartz in space.

For the shifts in (3), the leading normalized vector obtained by applying \(\sqrt{\lambda\delta} W\) to (10) at \(z=(c-i\lambda)\delta\) is
\[
 V_{\lambda,c,\delta}=
   \sqrt{\lambda\delta}\,w(t)a(t)f(t,(c-i\lambda)\delta)
       \chi_0(x)x^{1/2}e^{iy(t)x^2/2}
       (1-e^{-[(\lambda+ic)\delta]^\beta x^2})
       e^{-\kappa(t)(\lambda+ic)\delta x^2/2}\phi(t).
\]
The difference tends to zero strongly in time-integrated spatial Hilbert norm. To check this, conjugate \(W\) by the real chirp. Its leading multiplication term is \(w x^2\). The remaining longitudinal terms differentiate the amplitude at most twice and have factors at most \(x\), while the transverse oscillator acts on the fixed Schwartz vector. Derivatives of either Gaussian supply inverse powers of \(x\) times a polynomial in their Gaussian argument. Their positive real parts on each fixed shift ray make these polynomials uniformly bounded after Gaussian damping. The fixed cutoff derivatives are bounded and compactly supported. After multiplication by \(\sqrt{\lambda\delta}\) all these terms are bounded by \(C\sqrt\delta\,x^{-3/2}\) on the tail and tend to zero in norm. The initial factor \(1-e^{-q^\beta x^2}\) tends to one at every positive scaled radial coordinate \(r=\delta x^2>0\), since \(\delta^{\beta-1}r\to\infty\). It is uniformly bounded by two.

The phase ratio of \(f\) on the two shift rays tends to one. Changing variables from \(x\) to \(r=\delta x^2\) in the diagonal and cross integrals yields the limits (4) and (8) with
\[
 d\mu(t)=g(t)|a(t)|^2\,dt .
\]
Indeed the product weight \(b w^2/2=d\), and \(d=\kappa g\). The angular support is the pure outgoing direction by the normalized chirp and fixed transverse state. All the normalized mass is in one fixed transverse oscillator channel. Equations (8) and (9) therefore hold for this family. After removing the real chirp and radial half-density and using the scaled variable \(r\), the remaining normalized outgoing waveform contains the factor \(e^{it\log\log(1/\delta)}\). The envelope converges strongly to a nonzero exponential radial profile. Against any smooth compact time test, this time phase converges weakly to zero by the Riemann-Lebesgue lemma, and density gives weak Hilbert convergence to zero. Its positive norm has zero loss from the phase. Thus it has no strongly convergent subsequence in the time-integrated radial profile space.

One can also match the limiting unweighted norm derivative and the polarized integrated energy identities by adding an independent bulk vector. Take a fixed normalized smooth compact spatial vector supported in the region \(|x|<1/2\), and add \(h(t)\) times that vector, independent of \(z\), with \(|h(t)|^2=N_0-\int_{t_0}^t g(v)|a(v)|^2\,dv>0\) throughout the chosen compact interval. Its normalized weighted vector contributes \(o(1)\) to every radial measure and cross integral. The unweighted strong bulk limit then has negative norm derivative equal to the above \(\mu\), and the leading cross integrals give exactly (5). Boundary references supported on \(|x|>1\) and their local differential residuals pair to zero against this bulk limit. The family has the analytic common-shift property, the aligned radial profiles, the stated limiting norm and cross identities, and a zero weak trace in that channel. It does not satisfy the original shifted differential equation. This identifies the missing role of a dynamical estimate controlling time or radial oscillations beyond the established limiting identities.

## Replay

Run the accompanying standard-library Python script. It integrates the diagonal radial densities and complex cross kernel for four fixed pairs of comparable heights and time translations. The numerical integrals agree with (5) and give a squared alignment residual below \(10^{-20}\) on the sampled exponential profiles. It also evaluates the analytic slow-frequency factor without forming the extremely small imaginary height. Frequencies \(1,10,100,1000\) have comparable-shift phase error tending to zero and constant-time-test Fourier overlap bounded by twice the inverse frequency.
