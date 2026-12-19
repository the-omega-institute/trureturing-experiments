# The leading energy variance at the logarithmic FLRW endpoint

Consider the fixed flat FLRW geometry on a torus of unit coordinate volume with
\[
 a(t)=a_0t^{1/2}L_t^\gamma e^{f(L_t^{-1})}A(t^\nu),\qquad
 L_t=\log(t_0/t),\quad f(0)=0,\quad A(0)=1.
\]
The functions of the displayed arguments are smooth at zero, \(A\) is positive, and \(\nu>0\). Take the homogeneous pure Hadamard reference of the logarithmic endpoint calculation, prepared from an auxiliary static past on a fixed regular slice. Use a real \(g\in C_c^\infty((0,\infty))\), \(g\ge0\), \(\int g=1\), and the centered spacetime-smeared energy \(Y_\varepsilon\) on the window \(t=\varepsilon\sigma\). It averages the spatial energy density with coordinate measure, then averages in time with \(g(\sigma)\,d\sigma\). In a covariant smearing the only test component is \(F^{tt}=g(t/\varepsilon)/(\varepsilon a^3)\).

The vacuum variance has a finite positive limit when multiplied by \(a(\varepsilon)^3\varepsilon^5\), which is asymptotic to \(a_0^3\varepsilon^{13/2}L_\varepsilon^{3\gamma}\). The standardized law converges to a normal distribution for each fixed normal state of the reference representation, using the reference mean and variance. The same limit holds for cutoffs exhausting the rescaled momentum space, with each cutoff centered by its own reference mean.

## Scaling and mode transfer

Rescale the spatial coordinates by \(x=\varepsilon X/a(\varepsilon)\). The scaled torus has coordinate volume \(\mathcal L_\varepsilon=(a(\varepsilon)/\varepsilon)^3\). The rescaled metric has spatial factor \(a_\varepsilon(\sigma)=a(\varepsilon\sigma)/a(\varepsilon)\) and the rescaled mass is \(\varepsilon\mu\). In the rescaled coordinates write \(\chi_\varepsilon(\sigma,P)\) for the unit-current mode, with \(P=|k|\varepsilon/a(\varepsilon)\). Its Klein–Gordon current is normalized with weight \(a_\varepsilon^3\). Each real sine or cosine mode uses the additional spatial normalization \(\mathcal L_\varepsilon^{-1/2}\) in the field. The original field is \(\varepsilon^{-1}\) times the rescaled field. Scalar geometric renormalization terms disappear upon reference centering.

Put \(\Omega_\varepsilon^2=P^2/a_\varepsilon^2+\varepsilon^2\mu^2\), denote \(d/d\sigma\) by a dot in the rescaled equation, and define
\[
 B_\varepsilon(P)=\int g(\sigma)
        [\dot\chi_\varepsilon^{\,2}+\Omega_\varepsilon^2\chi_\varepsilon^2]\,d\sigma,
 \qquad
 D_\varepsilon(P)=\int g(\sigma)
        [|\dot\chi_\varepsilon|^2+\Omega_\varepsilon^2|\chi_\varepsilon|^2]\,d\sigma .
\]
The centered mode quadratic in the original energy window is
\[
 \frac{\hbar\varepsilon^{-4}}{2\mathcal L_\varepsilon}
       \big[2D_\varepsilon a_n^\dagger a_n+
             B_\varepsilon a_n^2+\overline B_\varepsilon(a_n^\dagger)^2\big].
\]
Its vacuum variance is \(\hbar^2\varepsilon^{-8}|B_\varepsilon|^2/(2\mathcal L_\varepsilon^2)\). Distinct real modes give orthogonal vacuum two-particle vectors. In particular, the time integrations add pair amplitudes before taking their squared modulus.

On each compact positive momentum annulus the rescaled exact modes converge, up to one constant phase per mode, to the radiation mode
\[
 \chi(\sigma,P)=\frac{e^{-2iP\sqrt\sigma}}{\sqrt{2P\sigma}} .
\]
This is the compact-annulus transfer from the logarithmic endpoint calculation. To pass the square of the amplitude through the lattice sum, the low-momentum estimate is needed with a power strictly less than \(3/2\). The earlier physical energy bound applies with the smooth inverse-logarithm factor, whose logarithmic derivatives stay bounded. In scaled variables it gives \(D_\varepsilon(P)\le C P^{-d}\) for any fixed \(d>1\) sufficiently close to one, plus individually controlled fixed low modes. Choose \(1<d<3/2\). The squared bound on \(|B_\varepsilon|\le D_\varepsilon\) is integrable in three momentum dimensions. More precisely, on a dyadic shell with radius at least a fixed multiple of the lattice spacing the scaled contribution is bounded by \(C P^{3-2d}\). Each fixed low mode has unscaled energy \(O(\varepsilon^{-3}L_\varepsilon^{-6\gamma})\) and makes a vanishing contribution to the variance after scaling.

For high \(P\), set \(v=a_\varepsilon\chi_\varepsilon\) and \(d\eta=d\sigma/a_\varepsilon\). On the fixed observation window the conformal frequency is \(P+O(P^{-1})\), with bounds on all fixed relative derivatives. The exact positive-frequency mode agrees up to constant phase with the local high-order WKB wave, with normalized error of arbitrarily high inverse order in \(P\). To see that the estimate is uniform despite the remote fixed slice, use logarithmic time and the positive growth of \(t\Omega\) near the endpoint. The high-order residual is integrable back to the window with a bound of the corresponding inverse order there. The regular remainder of the interval contributes at most that bound, and the static-past data match the same phase construction. This is the high-frequency transfer used for the inverse-logarithm expansion. The WKB wave on the observation window has the form \(P^{-1/2}\) times a smooth amplitude and a phase whose derivative has magnitude comparable to \(P\). The pair expression has amplitude \(O(P)\) with the same bounds under any fixed number of \(\sigma\) derivatives, after removing its phase. Integrating against \(g\) by parts arbitrarily often, and increasing the WKB order for the exact remainder, proves \(|B_\varepsilon(P)|\le C_N P^{-N}\) for each fixed \(N\), uniformly for small \(\varepsilon\). Thus the high-frequency tail is uniformly square summable with the scaled lattice weight.

## Limit and explicit window coefficient

The scaled lattice cell has volume \((2\pi)^3/\mathcal L_\varepsilon\), with one real mode per full nonzero reciprocal lattice point after pairing sine and cosine. Annular Riemann convergence with the two tail estimates gives
\[
 \lim_{\varepsilon\downarrow0}\varepsilon^8\mathcal L_\varepsilon
      \operatorname{Var}_0(Y_\varepsilon)
   =\frac{\hbar^2}{2(2\pi)^3}\int_{\mathbb R^3}|B(P)|^2\,d^3P .
 \tag{1}
\]
This holds also along any joint path where an ordinary reciprocal-mode cutoff contains every fixed scaled ball eventually. The corresponding Gaussian limit uses the exact vacuum center and standard deviation of the retained sum. The homogeneous mode contributes only a fixed-head term.

In the limiting radiation mode,
\[
 B(P)=\int g(\sigma)e^{-4iP\sqrt\sigma}
             \left(\frac{i}{2\sigma^{5/2}}+\frac{1}{8P\sigma^3}\right)d\sigma .
\]
For \(z=4\sqrt\sigma\), integration by parts gives \(P B(P)=\int e^{-iPz}b_g(z)\,dz\), where
\[
 b_g(4\sqrt\sigma)=\frac{g'(\sigma)}{8\sigma^{3/2}}
                       -\frac{3g(\sigma)}{16\sigma^{5/2}} .
\]
Extend \(b_g\) by zero outside its compact positive support. The usual one-dimensional Fourier Plancherel identity and the reality of \(b_g\) reduce (1) to
\[
 \lim_{\varepsilon\downarrow0} a(\varepsilon)^3\varepsilon^5
              \operatorname{Var}_0(Y_\varepsilon)
       =\frac{\hbar^2}{4\pi}\int_{\mathbb R} b_g(z)^2\,dz .
 \tag{2}
\]
Positivity also follows from \(\lim_{P\downarrow0}P B(P)=\tfrac18\int g(\sigma)\sigma^{-3}\,d\sigma>0\).

For a fixed positive \(\varepsilon\), the centered cutoff quadratics have summable vacuum variances. They strongly commute across the mode factors, and their infinite centered sum is the self-adjoint multiplication operator given by the joint spectral calculus. Indeed independent centered variables with summable variance converge almost surely and in \(L^2\) in the vacuum law. The event of convergence also has projection one on each vector with vacuum tail, since only a fixed finite head of its joint distribution can change. The resolvents of the centered cutoffs then converge strongly by bounded convergence. For each mode with strictly positive frequency, \(D_\varepsilon>|B_\varepsilon|\) because the pointwise unit-current energy strictly dominates the modulus of the pair expression. These quadratics have Schwartz graph cores by oscillator diagonalization. A massless homogeneous mode is a multiple of the square of a conserved momentum plus a scalar after centering. Its Schwartz graph core follows from the Fourier representation of the momentum. The finite-head Schwartz union is a core for the infinite sum, using the finite-cutoff inverse of \(Y_\varepsilon-i\) on a larger head and the small tail vacuum variance to approximate its range. The corresponding centered Wick stress agrees on that core by spatial orthogonality of the real modes and the same square-summable two-particle tail. This is the spectral and Wick argument for the earlier charged window.

## Standardized fluctuations and the order of state-specific noise

For a compact annulus the centered fourth vacuum moments of the normalized individual quadratics, after dropping their common \(\hbar\varepsilon^{-4}/(2\mathcal L_\varepsilon)\) factor, are uniformly bounded. Applying each centered quadratic twice to the vacuum uses at most four particles with uniformly bounded coefficients. The number of included modes is \(O(\mathcal L_\varepsilon)\). On an annulus with positive limiting variance, Lyapunov's criterion therefore gives a Gaussian law. The two tails can be dropped and restored with arbitrarily small scaled vacuum variance by the estimates for (1). This proves the weak Gaussian limit for the full vacuum law or the stated joint cutoff paths.

For any fixed normal input state compress to a finite set of mode factors tensored with the reference vacuum on the rest. Such compressions approximate the state in trace norm. On the retained head, approximate further in trace norm by bounded-number states. The exact fixed-mode energy estimate makes the normalized head uniformly negligible in probability, since \(\varepsilon^{-3}L_\varepsilon^{-6\gamma}/(\varepsilon^{-4}/\sqrt{\mathcal L_\varepsilon})\to0\). On each bounded-number sector this follows from the uniform bound on the relevant oscillator quadratic applied to that sector. The independent vacuum tail gives the same Gaussian limit. Contractivity of spectral measurement extends weak convergence to the original normal state. The statement uses no finite stress moment assumption on that input.

The equal-stress coherent mixtures from the noise comparison have variance difference of order \(\varepsilon^{-6}L_\varepsilon^{-12\gamma}\). Its ratio to the reference variance in (2) is of order \(\varepsilon^{1/2}L_\varepsilon^{-9\gamma}\), which tends to zero. The mixtures also have the same leading variance as the reference separately. Their additional linear cross term for a single classical displaced mode contributes at most \(O(\varepsilon^{-6}L_\varepsilon^{-12\gamma})\) to the variance, by the fixed-head energy bound on the classical mode and the normalized reference mode. Thus the nonzero state-specific coefficient is below the leading variance in this window, while the full covariances remain distinct.

## Ordered measurements of several windows

The single-window normal laws extend to ordered characteristic products. For each of finitely many smooth real nonnegative windows \(g_j\), define \(Y_\varepsilon(g_j)\) with its own vacuum scalar subtracted. All windows act on the same field representation. Put
\[
 X_\varepsilon(g_j)=\frac{2\varepsilon^4\sqrt{\mathcal L_\varepsilon}}{\hbar}
                          Y_\varepsilon(g_j),\qquad
 K(g,h)=\frac{2}{(2\pi)^3}\int_{\mathbb R^3} B_g(P)\overline{B_h(P)}\,d^3P .
\]
Then for real \(s_1,\dots,s_l\) and any fixed normal state \(\omega\),
\[
 \lim_{\varepsilon\downarrow0}
 \omega\!\left(\prod_{j=1}^l e^{is_jX_\varepsilon(g_j)}\right)
 =\exp\!\left(
     -\frac12\sum_j s_j^2 K(g_j,g_j)
     -\sum_{i<j}s_is_j K(g_i,g_j)\right).
 \tag{3}
\]
The product is ordered by increasing index from left to right. In particular the real quadratic part comes from the symmetric covariance, and the phase is set by \(2\operatorname{Im}K\). [Noncommutative central limits](https://doi.org/10.1007/BF00341282)

To prove (3) on a compact annulus, set \(Q_g=2D_g a^\dagger a+B_g a^2+\overline B_g(a^\dagger)^2\) for a single prelimit mode, with its \(\varepsilon\)-dependent coefficients. The single-mode contribution to each \(X_\varepsilon\) is \(Q_g/\sqrt{\mathcal L_\varepsilon}\). The vacuum expectation of \(Q_g\) is zero and \(\langle0|Q_gQ_h|0\rangle=2B_g\overline B_h\). Expand the ordered product on the mode vacuum through second order, starting at its rightmost factor. A polynomial truncation at each step acts on a bounded number sector. There the Taylor remainder of each exponential is bounded by the third power of its small parameter times the norm of the cubed quadratic on that sector, by the spectral calculus. Unitary norm preserves errors from earlier steps. The coefficients are uniformly bounded on the annulus, so the per-mode error is \(O(\mathcal L_\varepsilon^{-3/2})\). Factorization across modes and the annular Riemann limit now give (3) with annular integrals.

For the vacuum, split each exponential into the annulus and its complement, which commute across factors. For a tail unitary \(U\) of the form \(e^{isX}\), its distance on the vacuum from the identity is bounded by \(|s|\sqrt{\langle X^2\rangle_0}\). In a product of tail unitaries, telescoping and the unitary norm bound give the sum of these separate distances. The estimates on the tails around (1) therefore recover the full kernel. For a fixed normal state compressed to a finite head with vacuum tail, the head product converges to the identity in expectation by the same telescoping argument on bounded occupation sectors, using the fixed-mode bound. Its vacuum tail has (3). Trace-norm approximation works because the products have operator norm one. The same reasoning applies to cutoffs that exhaust the rescaled momentum space.

The imaginary part of \(K\) can be nonzero even for windows with disjoint time support. In the variable \(z=4\sqrt\sigma\), write \(q_g(z)=g(\sigma)/(4\sigma^2)\). The explicit profile above gives \(b_g=q_g'+q_g/z\). For disjoint supports with \(z<w\) for the first and second windows, the Abel-regularized positive frequency integral gives
\[
 \operatorname{Im}K(g,h)
 =\frac{1}{\pi^2}\int\!\!\int
           \frac{b_g(z)b_h(w)}{w-z}\,dz\,dw.
\]
Indeed \(K=\pi^{-2}\int_0^\infty \widehat b_g(P)\overline{\widehat b_h(P)}\,dP\), with the Fourier sign used for \(P B(P)\) above. Since the supports are separated, the imaginary part of \((\epsilon+i(z-w))^{-1}\) tends uniformly to \(1/(w-z)\) there as the Abel parameter \(\epsilon\downarrow0\). Integration by parts in both variables moves the derivatives from \(q_g,q_h\) to the kernel and gives
\[
 \operatorname{Im}K(g,h)=\frac{2}{\pi^2}\int\!\!\int q_g(z)q_h(w)
       \left[\frac1{zw(w-z)}-\frac1{(w-z)^3}\right]\,dz\,dw .
\]
Choose two separated positive windows close enough that \((w-z)^2<zw\) everywhere on their product support. Both \(q\)'s are nonnegative with positive integrals, so the imaginary part is strictly negative in this order. Swapping the windows reverses that phase in (3). The real part is \(\operatorname{Re}K(g,h)=\pi^{-1}\int b_g b_h\,dz\) by Plancherel for real profiles. In particular these separated windows have zero symmetric covariance and a nonzero commutator in the limiting ordered products. The joint data cannot come from a pair of commuting Gaussian random variables, whose characteristic products are independent of order.

## Replay

The companion checks the pinned sources and compares the radiation-mode integral, the Fourier formula and the separated-window covariance by independent quadratures. [log endpoint noise nonclosure](https://github.com/the-omega-institute/trureturing-experiments/blob/f793331887baae43e745e1bc8a3ac5db97d3d2f3/experiments/quantum-geometry/radiation-log-endpoint-noise-nonclosure/README.md) · [charged time smeared variance](https://github.com/the-omega-institute/trureturing-experiments/blob/5c7dc7ecd369c95c02ba5e5f1f36c21869982215/experiments/quantum-geometry/radiation-charged-time-smeared-variance/README.md)

~~~sh
python3 -B ch39-radiation-log-endpoint-window-variance.py
~~~
