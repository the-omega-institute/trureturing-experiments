# Spatially clustering radiation states with different local Weyl data

Spatial clustering does not restore state identification from all polynomial correlations in the exact late radiation model. The states below are homogeneous and isotropic. Their two-point functions equal the exact infrared state's two-point function, so they give the same mean-stress metric equation on shared homogeneous trial metrics. All finite polynomial correlation distributions agree, and every nonempty open set in the late radiation era admits a bounded Weyl observable that distinguishes the two states. [Moment-indeterminate radiation mixtures](https://github.com/the-omega-institute/trureturing-experiments/blob/8f345bd8c732541c3eabe9158957f15d7915ae85/experiments/quantum-geometry/radiation-nongaussian-weyl-moment-indeterminacy/README.md) · [Exact radiation covariance](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## Stationary Poisson displacement

Use unitary spatial Fourier transform and choose the real radial kernel \(K\) with
\[
 \widehat K(\mathbf k)=\frac{\sqrt{f(|\mathbf k|)}}{\sqrt{4\pi}\,|\mathbf k|}.
\]
Every spatial Sobolev norm of finite order is finite, since \(\int_0^\infty (1+k^2)^n f(k)\,dk<\infty\). Let \(\mu_\pm\) be the two unit-mean lognormal Stieltjes laws from the mixture construction. Use symmetric marks \(m=\pm\sqrt z\) with the sign independent and uniform and \(z\sim\mu_\pm\). Write \(\phi_\pm(t)=\mathbb E_\pm\cos(tm)\). The mark laws have variance one and the same moments of every order.

For each real compact spacetime test \(h\), let \(k_h\) be its conjugate initial velocity test obtained by free mode evolution and let \(g_h=K*k_h\). The reference time-zero conformal Cauchy evolution is the ordinary flat wave. Equivalently \(g_h(y)\) is the test against the physical solution obtained by evolving initial conformal velocity \(K(\cdot-y)\) and zero displacement. Finite propagation gives compact smooth \(k_h\). Young's inequality and Cauchy–Schwarz give \(g_h\in L^2\cap L^\infty\). The map is real linear and vanishes on tests in the image of the field equation. The compensated unit-intensity marked Poisson integral \(Y_\pm(h)=\int m g_h(y)\,\widetilde N_\pm(dy,dm)\) exists in \(L^2\). Its characteristic exponent is the absolutely convergent integral
\[
 \log\mathbb E_\pm e^{iY_\pm(h)}
 =\Psi_\pm(g_h)=\int_{\mathbb R^3}[\phi_\pm(g_h(y))-1]\,dy .
\]
Indeed the odd part cancels and \(|1-\phi_\pm(t)|\le t^2/2\). One can first integrate on bounded spatial windows and then pass to the \(L^2\) limit by the compensated isometry. [Last and Penrose, compensated Poisson integrals](https://www.math.kit.edu/stoch/~last/seite/lectures_on_the_poisson_process/media/lastpenrose2017.pdf#page=123)

Define \(\omega_\pm(W(h))=\omega_{\rm vac}(W(h))\exp\Psi_\pm(g_h)\). For each finite positivity test the finitely many random integrals have simultaneous representatives, with the required finite linear relations holding almost surely. Multiplying the vacuum expectation matrix by the phase matrix from a real linear displacement preserves positivity, and averaging preserves positivity. This proves the Weyl state condition and uses only finite collections of the \(L^2\) integrals. Continuity on one-parameter Weyl groups follows by dominated convergence. Radiality and translation invariance of the marked Poisson law give homogeneity and isotropy.

The displacement contribution to the two-point function is \(\int g_h g_\ell\). By Plancherel the initial velocity covariance at separation \(\mathbf R\) is \(\int e^{i\mathbf k\cdot\mathbf R}|\widehat K(\mathbf k)|^2d^3\mathbf k\). Angular integration and mode propagation give exactly \(B_f\), including the factor \(\sin(kR)/(kR)\). In a mixed derivative of order \(n\ge2\) of the Poisson characteristic exponent the cumulant is \(\mathbb E_\pm[m^n]\int g_{h_1}\cdots g_{h_n}\). This follows by differentiating the exponent after the order-one compensated term. The product is integrable by putting two factors in \(L^2\) and the rest in \(L^\infty\). Every finite derivative is dominated by such bounds and finite mark moments. These cumulants agree in both states. The higher connected spacetime kernels are smooth, since the pointwise mode functions of \(K\) and their derivatives of all fixed orders are locally bounded in time in \(L^2\cap L^\infty\) as functions of the Poisson coordinate. The common covariance is Hadamard and the states extend continuously to the free Wick-polynomial algebra. Their fourth connected smearing moment is positive whenever \(g_h\ne0\), so the states are non-Gaussian. [Extended Wick state condition](https://arxiv.org/abs/gr-qc/0108032)

## Spatial clustering

For a spatial translation of the second smearing, the translated Poisson envelope is \(g_{\ell,\mathbf z}(y)=g_\ell(y-\mathbf z)\). The exponent defect in the expectation of the product uses
\[
 |\Psi_\pm(g_h+g_{\ell,\mathbf z})-\Psi_\pm(g_h)-\Psi_\pm(g_{\ell,\mathbf z})|
 \le\int|g_h g_{\ell,\mathbf z}|.
\]
This follows by bounding the product \((e^{im g_h}-1)(e^{im g_{\ell,\mathbf z}}-1)\) by \(m^2|g_h g_{\ell,\mathbf z}|\). The integral tends to zero, since the two absolute-value factors are in \(L^2\) and spatial translates are weakly null. The vacuum covariance cross term tends to zero by the Riemann–Lebesgue lemma applied to products of the square-integrable one-particle test wave functions. This also eliminates the Weyl commutator phase. Thus \(\omega_\pm(A\alpha_{\mathbf z}(B))\to\omega_\pm(A)\omega_\pm(B)\) for all Weyl generators, and linearity, norm density and the state norm bound extend it to all Weyl algebra elements. Homogeneous free evolution intertwines spatial translations, so the same property holds after propagation on any shared regular homogeneous trial metric. Equality of the two-point function also persists under this evolution. Point splitting therefore gives identical mean stress, and the exact incoming radiation solution and nearby causal semiclassical metric responses are common to the two states. [Causal semiclassical response](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md)

## A signed Mellin certificate after smearing

Set \(d(t)=\phi_+(t)-\phi_-(t)\). Equal mark moments make \(d(t)\) vanish to every order at zero, while \(|d(t)|\le2\) everywhere. The following absolutely convergent identity holds:
\[
 \int_0^\infty t^{-3}d(t)\,dt
 =\tfrac12\Delta\mathbb E[|m|^2\log|m|]
 =\pi e\,e^{-2\pi^2}>0 ,
\]
where \(e\) is the Stieltjes tilt in the first experiment and \(\Delta\mathbb E=\mathbb E_+-\mathbb E_-\). To verify the first equality, let \(a=|m|\) and integrate \(t^{-3}[\cos(at)-1+a^2(1-\cos t)]\). Its expectation is absolutely integrable using the fourth moments at zero and the second moments at infinity. On truncating at a lower cutoff \(\epsilon\), substitution gives \(a^2[L(a\epsilon)-L(\epsilon)]\), where \(L(\epsilon)=\int_\epsilon^\infty t^{-3}(\cos t-1)dt=\frac12\log\epsilon+C+o(1)\). The integral is therefore \(\frac12a^2\log a\), including zero by continuity. The \(a^2\) compensation cancels between the mark laws. For the second equality differentiate the Gaussian tilted moment as a function of real exponent at \(n=1\), which gives \(\Delta\mathbb E[z\log z]=4\pi e\,e^{-2\pi^2}\). Since \(a=\sqrt z\), this supplies the stated normalization.

For any nonzero \(g_h\), Fubini and the substitution \(u=t|g_h(y)|\) give
\[
 \int_0^\infty t^{-3}[\Psi_+(t g_h)-\Psi_-(t g_h)]dt
 =\pi e\,e^{-2\pi^2}\|g_h\|_2^2>0 .
\]
Absolute integrability follows from the same factorization with \(|d|\). Thus some \(t>0\) distinguishes the characteristic exponents and the Weyl expectation on \(W(th)\), since the vacuum expectation is strictly positive. In every nonempty open region of the late era one can choose a nonnegative real product test supported in a small box. Its velocity response is nonzero near zero spatial momentum by \(\sin(k\eta)/(k a(\eta))\to\eta/a(\eta)>0\) and the positive integral of the test. Therefore \(g_h\ne0\) by \(f>0\) near zero. This establishes separation with arbitrary nonempty local support regions in the reference spacetime.

## Replay

Run the Python 3 companion. It checks the signed Mellin moment, the radial normalization and a finite Poisson covariance and translation fixture. Pass the pinned lognormal mixture, exact infrared and causal metric README files in that order for immutable inputs.
