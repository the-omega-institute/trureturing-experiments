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
In particular the generic logarithmic power is \(7/2\). Moments of a tuned pulse can remove this leading power and reveal the next one. In a finite signed collection with the same preparation for each species, cancellation of the entire late massive response to any nonzero pulse requires zero net weight separately at each mass. This condition also suffices at first order. Positivity and moment cancellations for the flat spectral cuts allow more general signed weights. Equation (1) tests a curved response of such weights, on prescribed radiation. The spatially varying response and self-consistent Einstein evolution are open in this experiment.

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

## Reproduce the checks

Install mpmath 1.3.0 in a Python 3 environment and run the replay.

~~~sh
python3 ch39-radiation-massive-shear.py
~~~

The replay evolves the exact pulse frequency for two momentum values and compares a centered finite difference of the outgoing mixing with (2). It verifies the cylinder Wronskian, exhibits a nonzero three-bump pulse whose leading overlap vanishes and whose next coefficient survives, and checks the angular and Fresnel constants by quadrature. The examples use \(A=m=1\), \(e=\operatorname{diag}(1,-1,0)\), and minimal coupling for the finite pulse. The proof gives the late first variation for all stated masses, couplings, and pulses.
