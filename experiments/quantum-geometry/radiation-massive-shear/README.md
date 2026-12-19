# Massive scalar stress after a homogeneous shear pulse on radiation

Put a free real scalar of mass \(m>0\) and curvature coupling \(\xi\in\mathbb R\) on the prescribed metric
\[
 ds_\epsilon^2=a(\eta)^2\left[-d\eta^2+
    (\exp(\epsilon h(\eta)e))_{ij}\,dx^i dx^j\right],\qquad a=A\eta,\quad A>0 .
\]
Space is \(\mathbb R^3\), \(e\) is a nonzero real symmetric trace-free matrix and \(h\) is real, smooth, and compactly supported in \((\eta_-,\eta_+)\), with \(\eta_->0\). In the early common radiation region prepare the exact radiation out vacuum. Evolve its data through the pulse. Let \(\Pi_{m,e}(\eta)\) be the \(\epsilon\) derivative at zero of \(e^j{}_i\langle T^i{}_j\rangle\) in the late common radiation region. The derivative is taken at fixed \(\eta\) before taking \(\eta\to\infty\). A homogeneous shear uses the zero spatial wave number.

Define \(\mu=mA\), \(\tau=\sqrt\mu\,\eta\), \(L=\log\tau\), proper time \(t=A\eta^2/2\), and \(q(\boldsymbol k)=k_i e_{ij}k_j\). Use the unit-Wronskian out mode \(v_{\boldsymbol k}\) with phase \(\tau^2/2+(|\boldsymbol k|^2/(2\mu))\log\tau\). The pulse overlap is
\[
 I_m(k)=\int h(u)v_{\boldsymbol k}(u)^2\,du,\qquad k=|\boldsymbol k| .
\]
If \(h\ne0\), the entire function of \(z\) given by \(I_m(\sqrt{\mu z})\) has a first nonzero coefficient \(c_{m,j}\) at a finite degree \(j\ge0\). The late proper anisotropic stress is
\[
 \Pi_{m,e}(\eta)
 =\frac{\hbar \mu^{7/2}\operatorname{tr}(e^2)\Gamma(7/2+j)}
        {30\pi^2m\,a^5L^{7/2+j}}
   \operatorname{Re}\!\left(i\overline{c_{m,j}}\,
                 e^{-i(2mt+\pi(7+2j)/4)}\right)
      +O(a^{-5}L^{-9/2-j}).
 \tag{1}
\]
In particular the generic logarithmic power is \(7/2\). Moments of a tuned pulse can remove this leading power and reveal the next one. In a finite signed collection with the same preparation for each species, cancellation of the entire late massive response to any nonzero pulse requires zero net weight separately at each mass. This condition also suffices at first order. Positivity and moment cancellations for the flat spectral cuts allow more general signed weights. Equation (1) tests a curved response of such weights, on prescribed radiation. The following sections give the response at a fixed nonzero spatial wave number and the resulting formal forced metric coefficient. Self-consistent Einstein evolution remains open.

This calculation uses the exact modes and phase convention of the radiation pressure fixture, and the high-frequency expansion of the radiation out-vacuum fixture. Hartle and Hu studied dissipation with conformally invariant fields on a nearly isotropic homogeneous background. [Radiation pressure modes](../radiation-pressure-coherence/README.md#mode-normalization-and-coherence-amplitude) · [Out-vacuum expansion](../radiation-out-vacuum/README.md#the-uniform-expansion) · [Hartle and Hu (1980)](https://doi.org/10.1103/PhysRevD.21.2756)

## Retarded variation on the late common metric

For \(\chi=a\phi\), the squared frequency is
\[
 \boldsymbol k^{\mathsf T}e^{-\epsilon h e}\boldsymbol k
       +m^2a^2+\xi a^2 R_\epsilon-a''/a .
\]
The exponential has determinant one because \(\operatorname{tr} e=0\). At first order the curvature scalar is unchanged. For example, writing the directional proper-time Hubble rates as \(H_i=H+(\epsilon/2)e_i\, dh/dt\) in a basis diagonalizing \(e\), the curvature scalar \(2\sum_i dH_i/dt+\sum_i H_i^2+(\sum_i H_i)^2\) has no linear term. The linear frequency variation is therefore \(-h q\).

In the common future put \(v_\epsilon=\alpha_\epsilon v+\beta_\epsilon\bar v\). The first variation solves \(\delta v''+(k^2+m^2a^2)\delta v=h q v\) with zero early data. With \(v\bar v'-v'\bar v=i\), variation of constants gives
\[
 \delta\alpha=i q\int h |v|^2,\qquad \delta\beta=-i q I_m(k).
 \tag{2}
\]
In the relative stress, all local curvature counterterms cancel between states on the common metric. The expectation of the Wick square is spatially homogeneous. In the improvement term, \(\nabla^i\nabla_j\langle\phi^2\rangle\) and \(G^i{}_j\langle\phi^2\rangle\) are spatially isotropic there. The \(e\) projection of the remaining kinetic term measures \(q\,a^{-4}|v_\epsilon|^2\) per mode. Since \(\delta\alpha\) is imaginary, (2) gives
\[
 \Pi_{m,e}(\eta)=\frac{2\hbar}{a^4}
       \operatorname{Re}\int_{\mathbb R^3}\!
       q^2\,i\overline{I_m(k)}\,v_{\boldsymbol k}(\eta)^2\,
                          \frac{d^3 k}{(2\pi)^3}.
 \tag{3}
\]
This sector is independent of \(\xi\). For a distinct trace-free readout matrix \(f\), replace one factor \(q\) by \(k_i f_{ij}k_j\) and \(\operatorname{tr}(e^2)\) by \(\operatorname{tr}(ef)\).

Here are high-frequency controls for the integral and the derivative. On any fixed positive-time interval containing the pulse, use the out-vacuum expansion to arbitrarily high order \(N\), with real frequency \(W_N\) and phase \(\Psi_N' = W_N\). Use the outgoing phase normalization at infinity. In dimensionless variables set \(\Omega=\sqrt{\tau^2+\kappa^2}\), where \(\kappa=k/\sqrt\mu\), and \(d=1/(\tau\Omega)\). The trial frequency is \(\Omega\) times a polynomial in even powers of \(d\), with polynomial coefficients in \(\tau^2/\Omega^2\). The normalized oscillator residual is \(O(d^{2N+2})\). At large \(\kappa\) and for \(\tau\ge\tau_->0\), \(W_N\ge\Omega/2\). The Volterra equation for the outgoing mode multiplied by \(\sqrt{W_N}e^{i\Psi_N}\) has a kernel proportional to \(1-e^{-2i\int_\tau^s W_N}\) against the normalized residual times \(W_N ds\). Derivatives in \(\kappa\) of the kernel cost at most a polynomial in \(\kappa\) times powers of \(1+\log(s/\tau_-)\). Indeed \(W_N\) and its derivatives are rational expressions in \(\tau,\kappa,\Omega\) and \(\partial_\kappa^p W_N\) for \(p\ge1\) has a bound \(C_{N,p}(1+\kappa)^{M_p}/s\). Derivatives of the residual have the same decay in \(s\) and can be bounded by \(C_{N,p}(1+\kappa)^{M_p}d^{2N+2}\). The polynomial degree can be chosen independently of \(N\) at fixed derivative order: derivatives of \(\Omega\), \(d\), and \(\tau^2/\Omega^2\) introduce only inverse powers of \(\Omega\) or factors bounded by powers of \(\kappa/\Omega\). Integrating the residual bound against \(W_N ds\) gives at least \(O(\kappa^{-2N-1})\) before the polynomial cost. Differentiating the Volterra equation and solving it at each derivative order therefore makes the error in the modulated mode smaller than any inverse power of \(\kappa\) by increasing \(N\). The phase and its \(\kappa\)-derivatives on the pulse are polynomially bounded. For \(\Omega\), this follows by differentiating the subtracted outgoing phase integral in the radiation pressure fixture. The correction \(\Psi_N'-\Omega\) and its derivatives are integrable at infinity. On the pulse, \(W_N\) grows as \(\kappa\) and its time derivatives are symbols of order at most one. Repeated integration by parts in \(u\) against \(e^{-2i\Psi_N(u)}\) then gives rapid decrease of \(I_m\) with every momentum derivative. The exact cylinder representation gives smoothness at \(k=0\).

For small finite \(\epsilon\) the momentum part of the perturbed frequency is bounded above and below by positive constants times \(k^2\), uniformly in direction. The same frequency recursion on the compact pulse interval has a residual \(O(k^{-2N-2})\) relative to the squared frequency. The input and output comparison frequencies and derivatives agree with their unperturbed values on the two common strips. A finite-interval sine and cosine variation estimate for the normalized oscillator bounds the outgoing negative-frequency error by the initial error plus the integrated residual times the comparison frequency. Each \(\epsilon\) derivative through first order costs only a fixed polynomial in \(k\), from the phase integral and coefficients. Increasing \(N\) gives rapid decay of the exact mixing and its \(\epsilon\) derivative, uniformly on a small closed interval about zero. Together with polynomial mode bounds, this controls differentiating the smooth relative stress integral on the late metric. The out mode itself has the infinite-order adiabatic behavior on all fixed positive-time intervals exhibited by the same recursion. [Adiabatic states and the Hadamard condition](https://arxiv.org/abs/math-ph/0109010)

## A nonzero pulse has a finite first overlap coefficient

For clarity use dimensionless time \(u=\sqrt\mu\,\eta\) and write \(g(u)=h(u/\sqrt\mu)\). The overall factor in \(I_m\) is \(\mu^{-1}\) after scaling the time and the modes. It does not affect nonvanishing. Let \(C_z,S_z\) solve \(w''+(u^2+z)w=0\) with initial pairs \((1,0),(0,1)\) at zero. Let \(f_z\) be the dimensionless normalized cylinder out mode. The cylinder formula gives an entire function of \(z\) on any compact time interval, so the integrated square is entire. Where \(f_z(0)\ne0\), write
\[
 f_z(u)=f_z(0)(C_z(u)+\ell(z)S_z(u)),\qquad
 \ell(z)=-(1+i)\sqrt2\,\frac{\Gamma(3/4+iz/4)}{\Gamma(1/4+iz/4)} .
\]
The simple poles of \(\ell\) occur at \(4i(n+3/4)\), \(n=0,1,\ldots\). Define \(F_{XY}(z)=\int g(u)X_z(u)Y_z(u)\,du\) for \(X,Y\) equal to \(C,S\). The regular solutions and all \(F_{XY}\) are entire. On compact time intervals their growth is bounded by \(C\exp(C\sqrt{|z|})\). To see this, use finite-interval Duhamel with the free frequency \(\lambda=\sqrt z\). For \(|z|\ge1\), the free kernel has bound \(e^{|\operatorname{Im}\lambda|(u-s)}/|\lambda|\). Multiplying the solution bound by \(e^{-|\operatorname{Im}\lambda|u}\) gives an ordinary Volterra bound independent of \(z\). [Cylinder values at zero](https://dlmf.nist.gov/12.2.ii) · [Gamma poles and zeros](https://dlmf.nist.gov/5.2)

If \(I_m\) vanished identically, division by \(f_z(0)^2\) would give the meromorphic identity \(F_{CC}+2\ell F_{CS}+\ell^2F_{SS}=0\). The double-pole coefficient implies that \(F_{SS}\) vanishes at every pole. A nonzero entire function with this growth has at most \(O(\sqrt R+\log R)\) zeros in \(|z|\le R\), by dividing off any zero at zero and using Jensen's formula at \(2R\). The pole sequence has a linear count in \(R\). Thus \(F_{SS}=0\) identically. The same argument at the simple poles gives \(F_{CS}=0\), and the identity then gives \(F_{CC}=0\).

The three identities force \(g=0\) by a finite-interval Fourier argument. For real \(\lambda\), \(y=C_{\lambda^2}+i\lambda S_{\lambda^2}\) starts as the regular solution with free term \(e^{i\lambda u}\). Duhamel gives
\[
 y(u)=e^{i\lambda u}+\int_{-u}^{u}K(u,r)e^{i\lambda r}\,dr
\]
with a bounded kernel on each finite triangle \(0\le u\le b,\ |r|\le u\). In the Duhamel series, replace \(\sin(\lambda(u-s))/\lambda\) by \(\tfrac12\int_{-(u-s)}^{u-s} e^{i\lambda r}\,dr\). The first correction has density bounded by \(u^3/6\). Each subsequent density has maximum at \(u\) bounded by the integral of \(s^2(u-s)\) times the preceding maximum at \(s\). On \(0\le u\le b\) the factorial Volterra bound follows from \(s^2(u-s)\le b^3\). The support remains in \([-u,u]\). Squaring the representation gives \(y^2=e^{2i\lambda u}+\int_{-2u}^{2u}K_2(u,r)e^{i\lambda r}\,dr\), with \(K_2\) bounded by the shifted density and its convolution. Now \(\int g y^2=0\) at every real \(\lambda\), by the three identities. Fourier uniqueness at \(r=2t_0>0\) gives
\[
 \frac12 g(t_0)+\int_{t_0}^{b}g(u)K_2(u,2t_0)\,du=0
\]
for almost every \(0<t_0<b\). A reverse Volterra bound gives \(g=0\). This contradicts a nonzero pulse and proves that the first nonzero overlap degree is finite.

## Late phase and the signed-mass obstruction

The radiation out estimate, after squaring and replacing the phase, gives \(v^2=(2ma)^{-1}e^{-i(\tau^2+\kappa^2 L)}\) plus an error bounded by \(C a^{-3}(1+\kappa^4)\), uniformly in momentum for late conformal time. Its contribution to (3) is \(O(a^{-7})\) by rapid decay. Angular integration with \(\boldsymbol n=\boldsymbol k/k\) uses
\[
 \int_{S^2} (n_i e_{ij} n_j)^2\,d\boldsymbol n=\frac{8\pi}{15}\operatorname{tr}(e^2).
\]
This follows from rotational invariance of the fourth angular moment and \(\sum_{i,j}\int n_i^2n_j^2=4\pi\). Dilation from \(k\) to \(\kappa\) contributes \(\mu^{7/2}\) from the radial measure and the two vertices. Quadratic stationary phase of
\[
 \int_0^\infty \kappa^6\,i\overline{I_m(\sqrt\mu\,\kappa)}
                                  e^{-iL\kappa^2}\,d\kappa
\]
uses the first nonzero term \(i\overline{c_{m,j}}\kappa^{6+2j}\). Its Fresnel coefficient is \(\Gamma(7/2+j)e^{-i\pi(7+2j)/4}/2\), obtained by adding a positive Gaussian damping before removing it. The next stationary term loses one power of \(L\). The radial endpoint expansion follows from stationary phase on the even extension, since the amplitude is smooth and Schwartz. Substitution in (3) gives (1).

Group equal masses by their net signed weight. If any net weight is nonzero, take the least \(j\) among the surviving masses. The ratios \(L_m/L_{m'}\) tend to one. After removing the common leading positive envelope, the sum is a finite real trigonometric sum at distinct frequencies \(2m\), plus a term tending to zero. Its mean square on growing proper-time intervals tends to half the sum of squared nonzero complex amplitudes, by integrating the exponentials. Thus the exact sum cannot be zero for all sufficiently late times. Local geometric terms and compactly supported classical anisotropic stresses contribute no \(e\)-projected variation after the metric returns. With such sources this gives an obstruction to returning *exactly* to the background at linear order even though the background is prescribed. A coupled evolution can retain a metric tail and requires its own analysis.

## One nonzero spatial wave number

Let \(p\ne0\) be a fixed comoving wave vector and \(e p=0\). Replace the homogeneous shear in the metric exponential by \(2h(\eta)e\cos(p\cdot x)\), so each of its Fourier coefficients at \(\pm p\) is \(h(\eta)e\). Write \(\Pi_{m,e,p}\) for the \(+p\) coefficient of the linear variation of the \(e\)-projected mixed stress. Use the same state preparation and limits as above. Then, with \(q(k)=k^{\mathsf T} e k\),
\[
 I_{p,m}(k)=\int h(u)v_k(u)v_{p-k}(u)\,du,\qquad
 \Pi_{m,e,p}=\frac{2\hbar}{a^4}\operatorname{Re}\int_{\mathbb R^3}
    q(k)^2\,i\overline{I_{p,m}(k)}v_k(\eta)v_{p-k}(\eta)\frac{d^3k}{(2\pi)^3}.
 \tag{4}
\]
The mode labels on \(v\) stand for the magnitudes of their vector arguments. The response is independent of \(\xi\). Set \(I_0=I_{p,m}(p/2)\). The leading term is
\[
 \Pi_{m,e,p}
 =\frac{\hbar \mu^{7/2}\operatorname{tr}(e^2)}
            {16\pi^{3/2}m\,a^5L^{7/2}}
  \operatorname{Re}\!\left[
      i\overline{I_0} e^{-i(2mt+|p|^2 L/(4\mu)+7\pi/4)}\right]
   +O(a^{-5}L^{-9/2}).
 \tag{5}
\]
The corresponding coefficient for a pulse with profile \(h e\cos(p\cdot x)\) is half of (5). A sufficiently narrow nonnegative real pulse has \(I_0\ne0\). For any fixed finite list of masses, its width can be chosen to make this true simultaneously. The response is a density on \(\mathbb R^3\). A compact spatial torus gives a discrete momentum sum and requires a separate late-time analysis.

To obtain (4), write the linearized wave equation for the incoming positive-frequency mode \(k\). The perturbed spatial inverse metric contributes \(h q(k)v_k\) to the forcing on each \(l=k\pm p\). In the Laplace operator the derivative on the metric perturbation drops out because \(ep=0\). The linear scalar curvature variation also vanishes. In the curvature variation formula, the trace, the contraction with the spatial background Ricci tensor, and the double divergence all vanish for this spatial transverse-traceless perturbation. The \(l\) wave then has late coefficients
\[
 \delta\alpha_{lk}=i q(k)\int h\,\bar v_l v_k,\qquad
 \delta\beta_{lk}=-i q(k)\int h\,v_l v_k .
\]
For each coupled pair \(q(l)=q(k)\), and \(\delta\alpha_{lk}=-\overline{\delta\alpha_{kl}}\). In the two-point function the terms with \(\delta\alpha\) from the two slots therefore cancel after relabeling the integration variable. This cancellation holds for different observation times and points in the late region. The \(\delta\beta\) terms yield the pair \(v_k v_{p-k}\) and its conjugate in the \(+p\) Fourier coefficient. In a spatial derivative contraction on this pair the factor is \(-k^{\mathsf T}e(p-k)=q(k)\). The second vertex is in \(\delta\beta\). The late stress improvement from the Wick-square Hessian is proportional to \(p_i p_j\) plus an isotropic term, while the curvature-tensor improvement is isotropic. The TT projection removes these terms. The late geometry and its local renormalization terms are common to the two states.

The Wick derivative can be justified locally without assuming a global Fock-space Bogoliubov transformation. For a compact late observation neighborhood, choose a smooth spatial cutoff equal to one on its causal past through the pulse, using a uniform propagation-speed bound for small \(\epsilon\). Propagating the shared incoming data makes the cut and uncut state restrictions identical there. For a compactly supported metric change, the incoming Hadamard two-point function minus its local parametrix depends smoothly on the perturbation parameter near the diagonal. The parametrix is common on the late region. Differentiating the Cauchy evolution gives the forced mode equation there, and the cancellation leaves a smooth two-point derivative as above. The outgoing bounds used for the homogeneous case apply to \(v_k v_{p-k}\), since the two magnitudes are comparable for large \(k\) at fixed \(p\). On the pulse their summed phase has time derivative at least a positive constant times \(k\). Time integration by parts and differentiated outgoing estimates give Schwartz decay of \(I_{p,m}\). This justifies taking spatial and time derivatives before setting the points equal. [Hollands and Wald, Lemma 6.2 and Appendix A](https://arxiv.org/pdf/gr-qc/0404074#page=69)

To compute (5), shift \(k=p/2+\sqrt\mu\,r\). Then
\[
 \frac{|k|^2+|p-k|^2}{2\mu}=|r|^2+\frac{|p|^2}{4\mu},
 \qquad q(k)=\mu r^{\mathsf T}er .
\]
The absolute integrated error from the two leading outgoing mode approximations is \(O(a^{-7})\) after projection. At the stationary point the quartic vertex multiplies \(i\overline{I_0}\). The amplitude around it is even in \(r\) by symmetry under \(k\mapsto p-k\). There need be no radial symmetry away from the stationary point. The angular factor and the quartic Fresnel integral are those in (1) at \(j=0\). The shifted phase contributes the additional \(|p|^2L/(4\mu)\). The error estimate is for fixed \(p,m,A,h\). For a narrow pulse centered at a fixed positive time, \(I_0\) divided by its positive time integral tends to \(v_{p/2}^2\) at the center, which is nonzero by the Wronskian.

With a common narrow pulse for a finite signed list of positive masses, the Fourier coefficient vanishes for all sufficiently late times exactly when every net mass weight is zero. Group equal masses in (4) and scale out the common leading envelope in (5). In proper time, each phase differs from \(2mt+\alpha_m\log t\) by a constant, with \(\alpha_m=|p|^2/(8mA)\). The error after rescaling tends to zero. Products at distinct frequencies, and the doubled frequencies appearing in the squares of the real parts, have zero mean on \([T,2T]\). Indeed for \(\omega\ne0\) and fixed real \(\alpha\), integrating \(e^{i\omega t}t^{i\alpha}\) by parts bounds its integral there by \((2+|\alpha|\log2)/|\omega|\). The mean square of the sum tends to half the sum of squared leading amplitudes. This is positive if any net mass weight survives. Local geometric terms vanish from the perturbation in the late common region. Equation (5) gives one mode of the matter response needed for a coupled tensor equation. Its stability and backreaction require an evolution calculation.

## Formal first-order metric tail

Use the computed matter stress as a prescribed force in the linear tensor equation on exact radiation. This is the formal first coefficient of a prescribed background calculation. Its interpretation as a perturbation of a self-consistent background requires the background equations as additional input.

Normalize the polarization by writing the metric variation as \(h_1 e\) in the same homogeneous or Fourier channel, and denote its projected proper stress by \(\Pi\). The equation in the common late region is
\[
 h_1''+2(a'/a)h_1'+|p|^2 h_1
       =16\pi G a^2\Pi/\operatorname{tr}(e^2).
\]
Write \(x=ah_1\), \(F=16\pi G a^3\Pi/\operatorname{tr}(e^2)\), and \(\varpi=|p|\). Then \(x''+\varpi^2 x=F\). After subtracting the outgoing solution of the unforced equation whose amplitudes match those of \(x\), the remaining term is
\[
 X(\eta)=\int_\eta^\infty S_\varpi(u-\eta)F(u)\,du,\qquad
 S_\varpi(d)=
 \begin{cases}
 \sin(\varpi d)/\varpi,&\varpi>0,\\
 d,&\varpi=0.
 \end{cases}
\]
The nonzero-frequency integral converges because \(F=O(\eta^{-2}L^{-7/2})\). At zero spatial frequency, its first time moment is integrable because \(\eta |F|=O(\eta^{-1}L^{-7/2})\). Thus both free data exist, including the constant and affine terms of \(x\) at zero frequency. Direct differentiation gives \(X''+\varpi^2 X=F\), with \(X,X'\to0\).

For a single massive species, the coefficient after free subtraction obeys
\[
 \frac{X}{a}=-\frac{4\pi G}{m^2\operatorname{tr}(e^2)}\,\Pi
                  +O(a^{-7}).
 \tag{6}
\]
The error is smaller than \(a^{-5}L^{-K}\) for any fixed \(K\), so the oscillation and first nonzero logarithmic order in the stress transfer to the particular metric. The formula applies per mass in a finite signed sum. It is an estimate in the time domain after the pulse and after removal of the unforced data.

For a uniform estimate, keep the momentum integral in the stress until after the future integrations. On the late strip use the first corrected outgoing WKB frequency \(W=\omega(1+d^2Q_2(r))\), with the variables and polynomial of the out-vacuum expansion. In conformal time, \(d=1/(\eta\omega)\), \(r=(mA\eta/\omega)^2\), and \(\omega=\sqrt{|k|^2+(mA\eta)^2}\). The dimensionful comparison mode is \(v=(2W)^{-1/2}e^{-i\Psi}\), with \(\Psi'=W\) and the same outgoing phase at infinity. The residual relative to \(\omega^2\) is \(O(d^4)\). Its norm integrated in phase from \(\eta\) to infinity is \(O(\eta^{-6})\) uniformly in \(k\), since \(\int_\eta^\infty u^{-4}\omega(u)^{-3}\,du=O(\eta^{-6})\). The uniform Volterra estimate in the mode then gives relative error \(O(\eta^{-6})\) in its product. Since each mode is \(O(\eta^{-1/2})\) and the overlap is Schwartz, the error in \(F\) is \(O(\eta^{-8})\). Its future integral contributes \(O(\eta^{-7})\) in \(X\) for \(\varpi>0\), and \(O(\eta^{-6})\) for \(\varpi=0\).

For the WKB product the complex time integrand per momentum is \(B(u,k)e^{-i\theta(u,k)}\), with \(\theta'=\Phi=W_k+W_{p-k}\). The time amplitude \(B\) contains \(a^{-1}(4W_kW_{p-k})^{-1/2}\) and the overlap and vertices, which are independent of \(u\). Its first three time derivatives satisfy \(|\partial_u^\ell B|\le C_\ell(u^{-2-\ell})M(k)\) for \(\ell\le3\), with an integrable \(M(k)\) including any fixed polynomial momentum weights. The first three derivatives of \(1/(\Phi\pm\varpi)\) are bounded by \(C_\ell u^{-1-\ell}\) for late \(u\). These bounds follow from the rational \(W\) formula, \(W\gtrsim muA\), and \(|\partial_u^\ell W|\le C_\ell W u^{-\ell}\). In particular \(\Phi>\varpi\) on the strip.

For \(\varpi>0\), expand the sine into the two shifted exponentials. For each one, integrate \(e^{-i(\theta\mp\varpi u)}\) three times by parts. The lower endpoint at the first step combines to give \(-B(\eta,k)e^{-i\theta(\eta,k)}/(\Phi(\eta,k)^2-\varpi^2)\). The difference of the second endpoints divided by \(2\varpi\) is \(O(\eta^{-6})M(k)\). To see the extra inverse power, hold \(B,\Phi\) fixed and differentiate \(B'/(\Phi-P)^2-B\Phi'/(\Phi-P)^3\) in the scalar shift \(P\in[-\varpi,\varpi]\). Each third endpoint and the absolute integral of the remaining third-order amplitude are \(O(\eta^{-7})M(k)\) for fixed \(\varpi\). For \(\varpi=0\), integrate the amplitude \((u-\eta)B\) by parts three times with phase derivative \(\Phi\). The first endpoint is zero and the second is \(-B(\eta,k)e^{-i\theta(\eta,k)}/\Phi(\eta,k)^2\). The third boundary term and integral are \(O(\eta^{-6})M(k)\). All estimates use \(u-\eta\le u\).

The denominator differs from \(4m^2a^2\) by \(O(1+|k|^2+|p-k|^2)\). For the uncorrected frequencies this follows from the arithmetic-mean bound for their product and the lower bound \(ma\) on each. The \(W\) correction changes the squared sum by \(O(\eta^{-2})\) for fixed \(p\), since \(\omega_k/\omega_{p-k}\) and its inverse are uniformly bounded at late times. Therefore the reciprocal can be replaced by \(1/(4m^2a^2)\) at a cost \(O(a^{-4})(1+|k|^2+|p-k|^2)\) in the reciprocal. With \(B=O(\eta^{-2})M(k)\), this costs \(O(\eta^{-6})\) in \(X\) after momentum integration. Dividing by \(a\) yields (6).

## Reproduce the checks

Install mpmath 1.3.0 in a Python 3 environment and run the replay.

~~~sh
python3 ch39-radiation-massive-shear.py
~~~

The replay evolves the exact pulse frequency for two momentum values and compares a centered finite difference of the outgoing mixing with (2). It verifies the cylinder Wronskian, exhibits a nonzero three-bump pulse whose leading overlap vanishes and whose next coefficient survives, and checks the angular and Fresnel constants by quadrature. The examples use \(A=m=1\), \(e=\operatorname{diag}(1,-1,0)\), and minimal coupling for the finite pulse. The proof gives the late first variation for all stated masses, couplings, and pulses.

The spatial replay evolves two coupled momentum modes, checks the opposite-slot cancellation and the shifted Gaussian phase, and evaluates a future Green integral with a model chirp at zero and nonzero wave number. The model chirp tests the predicted sign and relative convergence of the metric factor independently of the proof for the complete massive source.
