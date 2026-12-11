# The bottom longitudinal rows have a crossover reflection

The proposed uniform O(R^(-1/5)) bound, even with the #3220 axis term subtracted, fails on the first positive row and on the full bottom band. There is an explicit order-one periodic term. The proof below imports the exact affine inverse and inner Hankel transfer in #3220 estimates lines 133–158. The extension to the whole off-plane sphere also imports its high-row formula (1).

## Fixture and statement

Use all sufficiently large real R, p,zeta in [1,2], ell=p/R, nu=1-3ell/2, L=1/nu, r=1-ell/2, y=(L²+3x^(2/3))^(1/2), f=((y+L)/(2L))^nu, c=1/f(1), lambda=c²/L. This is the instantaneous bare massless fixture at x=1, with S=v*=a*=hbar=P_perp=1, kappa=1/2, A=3, mu=0 and transverse ray momentum (1,0). Set beta=x^nu/(c³f³), x_c=(ell/(R lambda))^(1/ell), longitudinal ray momentum beta(x_c), and x_R by the exact ratio xi_ell(x_R)/xi_ell(x_c)=zeta with affine origin zero. Equivalently integrate the density v^(1-ell)(L/y(x_cv)) f(x_cv)^(-2) / sqrt(1+v^(2nu)[f(x_c)/f(x_cv)]^6) from 0 to x_R/x_c and divide by its integral from 0 to 1. Set b_R=lambda R x_R^ell/ell.

Write h=|n1|, M=sqrt(n2²+n3²), s=log x, t=h/R, Q=lambda²x^(2ell)f⁴, chi=Q beta² and q_L=h²Q, q_T=M²chi. The exact prepared mode solves u''+(q_L+q_T)u=0 with T-time data (1,-i omega*)/sqrt(2 omega*) at x=1 and dT/ds=L/y. Use e_L=(pi/ell)(|u'|²+q_L|u|²) at x_R, F(t)=(pi²/4)t²(|H_0^(2)'(t)|²+|H_0^(2)(t)|²), and D_L=R^(-3) sum(e_L-F(b_Rt)). Derivatives fix R, zeta and the integer mode. B_R(J) includes both n1 signs on the full transverse disks of rows h in J. Each transverse lattice point occurs once per sign. The squared cap is floor(R²)-h² for the inclusive sphere and ceil(R²)-1-h² for the strict sphere.

Put lambda_0=4/9, c_0=2/3, H_*=ceil(R^(1/4)), q=log(2+R), and define
\[
\Theta_R(p)=2[\lambda/\ell+3\lambda_0\log c_0-\lambda_0\log R],\qquad
a_h=h\lambda_0,\quad
S_h=\frac{\Gamma(1-i a_h)^2(\lambda_0/2)^{2i a_h}}{2\pi a_h}.
\]
Then for all fixed positive h the row derivative is P_h(Theta_R(p),p)+o(1) uniformly on the stated parameter box and sphere conventions, where
\[
 P_h(\theta,p)=-\frac{8\pi}{p^2}\operatorname{Re}
 \left(\frac{a_h\overline{S_h}}{1-i a_h}e^{ih\theta}\right).
\]
For J any subset of the positive bottom rows, including a varying J, the derivative is sum_{h in J} P_h(Theta_R(p),p)+o(1) with uniform error. This includes B_R({1,...,H_*-1}), where the sum can instead run over all h>=1. The series converges absolutely, and its first Fourier coefficient is nonzero. In particular even the full bottom band has positive liminf_R of the supremum over p of the absolute derivative. These statements also hold for the raw normalized e_L sum. The bottom profile derivative is O(H_*/R²).

## Phase factor and differentiated energy

Let v_- be the exact oscillator initialized at x_R by the current-one longitudinal Hankel column G_-(Z)=(sqrt(pi)/2)sqrt(Z) H_0^(2)(Z) in W=sqrt(h sqrt Q) u and Z=h eta_ell(x), where eta_ell(x)=int_{-infinity}^{log x} sqrt Q (L/y) ds. In (v_-,conj v_-) write u=A v_-+B conj v_-. At the exact slice set D^-=e_L(v_-) and C=(pi/ell)(v_-'²+q_L v_-²), so the mode energy is (|A|²+|B|²)D^-+2 Re(A conj B C). The affine inverse and slice estimates of #3220 give D^-=F(b_Rt)+O(R^-N) in C^1_p for every N, and C=C_L^0(b_Rt)+O(R^-N) with C_L^0(t)=(pi²/4)t²(H_0^(2)'(t)²+H_0^(2)(t)²). The p derivatives of the bounded slice forms are O(R^-1). On the entire bottom band C=-1+o(1) uniformly, since H_0^(2)'(t)=-2i/(pi t)+O(t(1+|log t|)) and H_0^(2)=O(1+|log t|). In particular the leading C factor has no potential-type t² suppression.

Use the optical time d tau_o/dT=omega, U=sqrt(omega) u and the free state columns (1,-i)/sqrt(2) and (1,i)/sqrt(2). Let the exact column v_- at preparation have coefficients c_-,d_- in these columns. Write g=G_-(Z_m)/|G_-(Z_m)|, where s_m=-24 log R and Z_m=h eta_ell(exp s_m). Then c_-=g c_g and d_-=g d_g. The instantaneous state in the free columns is (a_*,b_*), where a_*=1-b_*, b_*=-i gamma_*/2 and gamma_*=omega_*'/(2 omega_*²). The current determinant is one in coefficient coordinates, so
\[
 A=\bar c_- a_*-\bar d_- b_*,\qquad B=-d_- a_*+c_- b_*,
 \quad
 A\bar B=-\overline{c_-d_-}(|a_*|^2+|b_*|^2)
       +\bar c_-^2 a_*\bar b_*+\bar d_-^2 b_*\bar a_* .
\]
Here |b_*|<=C/omega_* and omega_*=sqrt(h²+M²)/L. The product c_-d_- has the common Hankel factor g² and its two opposite optical phases cancel. This term is lost if the entire reflection is assigned the preparation-end optical phase.

For clarity, the requisite uniform p bounds follow from the optical free-column coefficient equation. Put Phi(s)=int_{s_m}^s omega (L/y) ds, K(s)=V_o omega (L/y) with
\[
 V_o=(\tfrac14[(\log\omega)']^2-\tfrac12(\log\omega)'')/\omega^2
\]
and primes here in T. The equation is K times a bounded fixed matrix conjugated by diag(exp(-i Phi),exp(i Phi)). On the optical interval omega>=ch sqrt(1+v²) with v=M beta/h. The T derivatives of log sqrt Q have first derivative O(ell+x^(2/3)) and higher fixed derivatives O(x^(2/3)), directly from the displayed geometry. The contribution from log sqrt(1+v²) has first derivative nu sigma and next 2 nu² sigma(1-sigma), sigma=v²/(1+v²), since v'=nu v. Thus |K|<=C(L/y)(ell²+x^(2/3)+sigma)/omega and int |K| ds<=C/h. For sigma use dT=dv/(nu v), and integrate v/(1+v²)^(3/2). For ell² and x^(2/3) use the optical length O(q) and its geometric decay respectively. The fixed-s log-frequency and geometry derivatives in p are O((1+|s|)/R), also with the needed fixed T derivatives by the explicit smooth formulas. Consequently Phi_p=O(q²) and the integrated derivative of the coefficient matrix is O(q³), using the preceding integrable density and the coarse |K_p|<=Cq/(R omega). The flow and its inverse are bounded, with p derivatives O(q³). The Hankel transfer at s_m and its derivative have the bounds in #3220 lines 154–158 and 225. The free coefficients after removing g are bounded with p derivatives O(q³), including their optical phases at preparation.

The large-Z Hankel expansion gives -arg g=Z_m-pi/4+O(1/(hR)), with differentiated error O(1/(hR)). The identity 2Z_m=h Lambda_R-2h int_{s_m}^0 sqrt Q (L/y) ds gives (\bar g²)_p=i[h Lambda_R'+O(q²)]\bar g². Here Lambda_R=2 eta_ell(1) and Lambda_R'=-2lambda_0 R/p²+O(R^-1). Hence the exact mode derivative is
\[
 \partial_p(e_L-F(b_Rt))=2\operatorname{Re}(i h\Lambda_R' A\bar B C)+O(q^3)
\]
uniformly on the bottom band. In particular it is O(hR+q³) on every mode. On a fixed row with M/R in [epsilon,1], terms with b_* contribute o(R). The derivative divided by R is therefore 2 Re[-2i a_h p^(-2) conj(c_-d_-)]+o(1), including the signs from C approaching -1 and the negative leading term of A conj B.

## The crossover limit and its normalization

Choose T(1)=0. The exact identity (log beta)'=nu gives beta=exp(nu T). For M/R in [epsilon,1] and fixed h introduce tau=T+nu^(-1)log M. The mode frequency squared in this variable is Q(h²+exp(2nu tau)). On every compact tau interval Q→lambda_0² with its fixed local derivatives. Using x^nu=c³ f³ exp(nu tau)/M gives
\[
 Z=h[\lambda/\ell+\lambda_0(3\log c_0-\log M)+\lambda_0\tau]+o(1).
\]
In this expansion eta_ell(x)=lambda x^ell(1+O(ell x^(2/3)))/ell, ell log x=O(q/R), and x^(2/3)→0. All convergence here is uniform for fixed epsilon,h and p,zeta in the compact box. Define Gamma_{h,R,M}=h[lambda/ell+3lambda_0 log c_0-lambda_0 log M]-pi/4.

One can take the scattering limit by first cutting at tau=-D,+D. Before -D the optical residual integral from the match is O_h(exp(-2nu D)+ell² q+x(-D)^(2/3)) uniformly. This follows from the K bound and v=exp(nu tau)/h. Also int before -D of omega-h sqrt Q in T is O_h(exp(-2nu D)), by sqrt(1+v²)-1<=v²/2 with sqrt Q bounded. The phase-free match error tends to zero and the Hankel asymptotics give, after multiplying v_- by exp(i Gamma_{h,R,M}), the incoming state of the constant-frequency mode exp(-i a_h tau)/sqrt(2 a_h) at -D, up to O_h(exp(-2D)) in the successive limit. On the compact interval the exact evolution converges by the ODE integral equation. For the limit oscillator, the propagator in free optical coefficients has bounded norm independent of D, since its residual is integrable on the whole real line by the same sigma estimate. Therefore sending D to infinity keeps the incoming approximation error small. After +D the original optical residual integral until preparation is <= C_h exp(-nu D), since the derivatives of log omega are bounded, sqrt Q is bounded below there, and omega>=c exp(nu tau). The limiting oscillator has the same late-tail control. The free optical coefficients after dropping their opposite phases change by O_h(exp(-nu D)). Their product is invariant under dropping these phases, so the original product at preparation obeys
\[
 c_-d_- = e^{-2i\Gamma_{h,R,M}}(S_h+o(1)).
\]

To compute S_h solve the limit equation u_{tau tau}+(a_h²+lambda_0² exp(2tau))u=0 with the incoming state above. For z=lambda_0 exp(tau), its solution is N J_{-i a_h}(z), N=Gamma(1-i a_h)(lambda_0/2)^(i a_h)/sqrt(2a_h), by the series at zero. At infinity the positive and negative optical coefficients with phases exp(-i(z-pi/4)) and exp(i(z-pi/4)) have values N exp(pi a_h/2)/sqrt(pi) and N exp(-pi a_h/2)/sqrt(pi). This uses the fixed-order large-positive-argument Bessel expansion, and its derivative, with U=sqrt(omega)u and the two free state columns divided by sqrt(2). Their product is S_h=N²/pi. The Euler reflection and recurrence formulas give |Gamma(1-ia)|²=pi a/sinh(pi a), so |S_h|=1/(2 sinh(pi a_h))>0.

## Signed transverse rows and the whole bottom band

For fixed h, exp(2i Gamma_{h,R,M})=exp(i h Theta_R-i pi/2)(M/R)^(-2ia_h). On epsilon<=M/R<=1, ordinary lattice Riemann sums converge to the disk integrals, for either sharp sphere. The contribution of the removed M/R<epsilon is O_h(epsilon²)+o(1) by the uniform mode derivative bound, including the transverse zero. The disk integral is int_{|v|<1}|v|^(-2ia_h) d²v=pi/(1-ia_h). The two signs of n1 give equal terms. Taking epsilon to zero in the mode derivative yields exactly P_h. This logarithmic radial phase retains a nonzero disk integral. In particular a potential-style pointwise bound with hR t²(1+|log t|)² fails on a fixed h and fixed nonzero transverse ratio along a charge phase chosen for nonzero real part.

For the uniform tail, take h>=h0 a fixed sufficiently large integer, still below H_*. In the corrected optical columns of #3220 line 162, j=sqrt(1+V_o) stays positive and a_o=(2j)^(-1/2). Let delta=ell²+x^(2/3)+sigma. The explicit log-frequency formulas above, differentiated in T through the necessary fixed orders, give |D_{tau_o}^k V_o|<=C delta/omega^(2+k) for k=0,1,2. Indeed differentiation of the pure longitudinal log derivative of order at least one contributes x^(2/3), derivatives of sigma are O(sigma), and squares of the first-derivative terms are bounded by C delta. Thus |a_{o,tau_o tau_o}/a_o|<=C delta/omega^4 and its integral in optical time is at most C/h³, using the sigma substitution above with denominator (1+v²)^(3/2) and the same integrable pure longitudinal terms. This replaces the length bound O(q/h³). The corrected optical coefficient flow differs from identity by O(h^-3). At the early match the free/corrected column change and the gauge-removed match error are O((hR)^-2+R^-15), because delta at s_m is O(R^-2) and Z_m is comparable to hR. At preparation the corrected/free discrepancy is O(omega_*^-2) by the j and a_o derivatives. The exact negative free coefficient therefore has size O(h^-3+(hR)^-2+R^-15+omega_*^-2). Combining this with the instantaneous b_* gives
\[
 |B|\le C[h^{-3}+(hR)^{-2}+R^{-15}+\omega_*^{-1}].
\]
At h<h0 use the bounded flow; the displayed bound then holds after increasing C. The transverse sum of omega_*^-1 is O(R) for h>=1, by counting unit-width annuli. Combining the derivative identity with these bounds, for any K>=h0 the normalized absolute contribution of rows K<=h<H_* is
\[
 O(K^{-1}+H_*^2/R+q^3 H_*/R+\log(2+H_*)/R^2).
\]
The hR R^-15 term is absorbed. Taking first R large and then K large proves the asserted uniform bottom formula, since the Fourier coefficients have exponential tails. The same modulus bound and |A|²-|B|²=1 give |D_L|<=C/R on any subset of bottom rows, by summing the per-mode O(|B|)+O(R^-N) error. Together with the uniform O(1) derivative this gives the exact common-label gap estimate |Delta D_L|<=C min(Delta p,1/R).

For each fixed p0 in (1,2), Theta_R'=-2lambda_0 R/p²+O(R^-1), so every phase is realized modulo 2pi at p=p0+O(R^-1). P_1 is a nonzero first harmonic. The full series also has this first Fourier coefficient, which proves failure of uniform o(1) even with all bottom rows included. The #3220 axis term on all bottom rows is O(H_*²/R²), by bounded C_L^0(t), and cannot absorb the periodic term. On a phase-tuned R^-3 charge advance the phase displacement is O(R^-2), so the same failure holds for the bottom divided difference. Conditional on the high-row derivative estimate from #3220, the full positive-row sphere has derivative T_L plus the full bottom periodic term plus uniform o(1). The established high-row detuning and gap estimates apply on their original h>=H_* domain. For any fixed a>0 the fixed-fraction formula also stays on its original domain. At h=0 the preparation and longitudinal matching require separate analysis. This proof uses the bare oscillator at its exact affine label, with no fixed proper-time or coupled-curvature inference.

## Empirical scope

The pinned #3220 replay checks finite geometry, phase, affine inverses and model integrals. Two independent finite C++ diagnostics use double-precision RK4 and the Hankel match approximation at s_m. The axial diagnostic uses zeta=1, the three below-cutoff rows in axial-check.txt, and a centered p finite difference. The crossover diagnostic uses h=1, p=3/2, M/R=1/2 and 1 at those radii and propagates to tau=6, also comparing the limiting oscillator there to the exact scattering modulus. These sample checks use step refinement and a current check. The exact scattering and signed disk statements follow from the analytic proof. The checks supply no certified radius threshold, uniform numerical error bound, whole-disk ODE sum or kernel verification.
