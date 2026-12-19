# Non-Gaussian radiation states with identical polynomial observations

Use the exact late spatially flat semiclassical radiation solution and its centered mixed infrared state of the massless minimally coupled scalar. Its two-point function can be written \(W_{\rm vac}+B_f\), with \(W_{\rm vac}\) the conformal plane-wave covariance and \(B_f\) the smooth positive symmetric bisolution built from the positive velocity density \(f\). The two states below have this same two-point function, yet differ on a local Weyl operator in every nonempty open region of the exact late era. They have identical finite-order polynomial correlation distributions and give identical mean-stress metric responses. [Exact infrared radiation state](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## The same moments with distinct mixing laws

Let \(0<e<1\), let \(\varphi(x)=e^{-x^2/2}/\sqrt{2\pi}\), and let \(\mu_\pm\) be the pushforward under \(z=e^{x-1/2}\) of the measures
\[
 \varphi(x)(1\pm e\sin(2\pi x))\,dx.
\]
The densities are positive and integrate to one. The pushforward is injective on probability measures because \(x\mapsto z\) is one-to-one with continuous inverse, so the two mixing laws are distinct. For every integer \(n\ge0\),
\[
 \int_{\mathbb R} e^{n(x-1/2)}\varphi(x)\sin(2\pi x)\,dx
 = e^{(n^2-n-4\pi^2)/2}\sin(2\pi n)=0.
\]
To obtain the formula, complete the square to shift the Gaussian mean by \(n\), then use its real Fourier transform. Thus \(\int z^n\,d\mu_\pm=e^{(n^2-n)/2}\) for all \(n\), in particular the mean is one and the variance is positive. [Heyde's lognormal moment indeterminacy](https://doi.org/10.1111/j.2517-6161.1963.tb00521.x)

For each \(z\ge0\), let \(\omega_z\) be the centered quasifree state with two-point function \(W_{\rm vac}+z B_f\). Positivity of \(B_f\) preserves the covariance bound and adding a symmetric bisolution preserves the commutator. Define \(\omega_\pm=\int\omega_z\,d\mu_\pm(z)\) on the Weyl algebra. On a finite linear combination of Weyl operators the integrand is continuous in \(z\) by its Gaussian characteristic function. The uniform state norm bound extends continuity to all elements by approximation of a fixed element in the algebra norm. The integral defines a positive normalized functional, and dominated convergence along one-parameter Weyl groups gives regularity in the smearing amplitude.

Every finite-order derivative of a product of Weyl expectations comes from differentiating a Gaussian with a covariance affine in \(z\) and a phase independent of \(z\). On compact amplitude sets the derivative is bounded by a polynomial in \(z\) of finite degree, since the absolute value of the Gaussian factor is at most one. Equivalently the \(2m\)-point function is a sum of Wick pairings, each a polynomial of degree at most \(m\) in \(z\); the odd functions vanish. Averaging gives the same correlation distributions for both states. Each term is a tensor product of two-point distributions acting in disjoint variables, with finite coefficients. This also gives distributional continuity in spacetime tests.

Both mixtures have the common Hadamard two-point function because the mean of \(z\) is one and \(B_f\) is smooth. For truncated functions above order two, take the formal logarithm of the moment expansion of the Weyl characteristic function. Its vacuum term is quadratic. All remaining terms use powers of the diagonal smearing form of \(B_f\) with finite scalar coefficients, so after polarization the higher truncated kernels are smooth. Only finitely many terms are needed at any fixed order. The states therefore obey the Hollands–Ruan condition for extension to free Wick polynomials. Their expectations of each finite product of Wick polynomials agree in the common extension. The states are non-Gaussian: for any \(h\) with \(B_f(h,h)>0\), their fourth connected moment on \(h\) is \(3\operatorname{Var}(z)B_f(h,h)^2>0\). [Hollands and Ruan on the extended state space](https://arxiv.org/abs/gr-qc/0108032)

## Local Weyl separation

For a real spacetime test \(h\), let \(v=W_{\rm vac}(h,h)\) and \(w=B_f(h,h)\). The Weyl characteristic function is
\[
 \omega_\pm(W(rh))=e^{-r^2v/2}\int_0^\infty e^{-r^2wz/2}\,d\mu_\pm(z).
\]
Every nonempty open region of the exact era contains a time-space product box. Choose a nonzero nonnegative real product test therein with positive time and space integrals. In the velocity covariance, the conformal mode factor \(\sin(k\eta)/[k a(\eta)]\) tends to \(\eta/a(\eta)>0\), and the spatial plane wave tends uniformly over angles to one on the support. The spacetime volume weight is positive. The test's mode transform therefore has strictly positive limiting modulus, and \(f>0\) near zero gives \(w>0\). Uniqueness of the Laplace transform of finite measures now supplies a positive argument, and hence a value of \(r\), for which the Weyl expectations differ. Their difference has all derivatives zero at \(r=0\), as follows from equality of all mixing moments and the regularity argument above. [Local Weyl observations in the radiation model](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

## Equality of mean-stress metric responses

Fix any shared regular homogeneous trial metric with the same incoming matching slice and propagate the two states by its free field equation. This propagation pulls each test back by the common linear symplectic evolution. The two-point functions remain equal, including the smooth part that contributes to point splitting. The same argument transports equality of every finite polynomial correlation distribution. With the same geometric renormalization prescription, the two mean stress tensors agree on every such trial metric. At zero source this is the stress of the exact mixed infrared state. The nonlinear semiclassical metric equation, its incoming data, and its source are consequently identical for the two mixtures. The earlier local existence and uniqueness argument applies using their common two-point functional, giving the same nearby causal histories for every sufficiently small source on a fixed regular interval. It also applies to sources specified by the same comoving proper clock. [Finite-interval nonlinear causal metric equation](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md)

## Replay

Run the Python 3 companion. It checks the normalized moment identities and a strictly separated Laplace readout for the two mixing laws. It also checks the sign of the infrared response of a compactly supported box fixture. To replay with exact inputs, pass the infrared, nonlinear causal constraint and Weyl observation READMEs in that order.
