# Time-smeared stress fluctuations near the charged endpoint

On the compact charged radiation background, average the spatially integrated scalar energy ratio over a smooth proper-time window whose width is proportional to its distance from the endpoint. For the homogeneous Hadamard reference, the centered observable has finite vacuum variance at each fixed window. As the window shrinks, the variance diverges as the inverse square of its distance, with a strictly positive coefficient determined by the directional matching equation. The centered law, divided by its standard deviation, becomes Gaussian. Both results hold if an anisotropic cutoff is retained and its scaled radius tends to infinity along any path.

## Same-state time correlation

Use the charged background scales \(b_x\sim b_0t^{1-\ell}\), \(a\sim a_0t^{1-r}\), \(b_0 a_0^2=L\), and \(\ell+2r=2\), where \(0<\ell<r\). The spatial coordinate volume is one. Write \(C=\hbar L/J^2\) and choose real \(g\in C_c^\infty((0,\infty))\) with \(g\ge0\) and \(\int g=1\). For width parameter \(\varepsilon>0\), the exact time-averaged observable is \(\int g(\sigma) Y(\varepsilon\sigma)\,d\sigma\). It averages the ratio to the homogeneous scalar energy on each slice. The single-mode quadratics are represented on the same fixed Cauchy oscillator algebra at all times.

For one normalized mode \(U_n\), put \(G_n=|U_{n,T}|^2+w_n^2|U_n|^2\) and \(F_n=U_{n,T}^2+w_n^2 U_n^2\), where \(dT/dt=L/V\). Define
\[
 M_{n,\varepsilon}=\int g(\sigma)G_n(\varepsilon\sigma)\,d\sigma,
 \qquad A_{n,\varepsilon}=\int g(\sigma)F_n(\varepsilon\sigma)\,d\sigma .
\]
The exact vacuum-centered mode term is
\[
 C\big[2 M_{n,\varepsilon} a_n^\dagger a_n+
         A_{n,\varepsilon}a_n^2+\bar A_{n,\varepsilon}(a_n^\dagger)^2\big].
 \tag{1}
\]
Its vacuum vector is \(\sqrt2 C\,\bar A_{n,\varepsilon}|2_n\rangle\). Orthogonality between distinct modes gives variance \(2C^2\sum|A_{n,\varepsilon}|^2\), with the sum restricted to the retained modes at finite cutoff. In particular, the integrand is the square modulus of a time-integrated amplitude. It incorporates the quantum correlation of all pairs of times in the window.

## Local profile and a uniform ultraviolet bound

Set \(X=\varepsilon^\ell k/b_0\), \(Y=\varepsilon^r k_\perp/a_0\), and \(P=(X^2+|Y|^2)^{1/2}\). For \(P>0\), define \(u>0\) and \(\alpha\in[0,1]\) by \(X^2=\alpha u^{2\ell}\) and \(|Y|^2=(1-\alpha)u^{2r}\). In the limiting oscillator set \(s=\log(\sigma u)\), so
\[
 q_\alpha^2(s)=\alpha e^{2\ell s}+(1-\alpha)e^{2rs}
              =X^2\sigma^{2\ell}+|Y|^2\sigma^{2r}.
\]
Let \(U_\alpha\) be its unit-current positive WKB solution, with arbitrary constant phase, and set
\[
 A_g(X,Y)=\int g(\sigma)
     \big(U_\alpha'(s)^2+q_\alpha(s)^2 U_\alpha(s)^2\big)\,d\sigma .
 \tag{2}
\]
The exact directional transfer gives \(|A_{n,\varepsilon}|^2\to|A_g(X,Y)|^2\) on scaled compact regions separated from the origin, uniformly over the scaled lattice points there. The transfer aligns one constant phase per mode on the whole compact \(s\)-interval traversed by the window. The reference state has the same leading WKB transfer as the instantaneous data. The same argument gives bounded \(M_{n,\varepsilon}\) on scaled bounded regions, including the origin. Indeed high physical frequencies start from uniformly bounded data at their matching scale, and the affine past estimates bound the energy for all preceding times. The finitely many low physical frequencies have bounded endpoint energies individually.

The Hadamard reference obtained from a static past also gives the estimate
\[
                 |A_{n,\varepsilon}|\le C_g(1+P)^{-2}.
 \tag{3}
\]
Here \(C_g\) is independent of mode and of sufficiently small \(\varepsilon\). For large \(P\), the exact \(w_n\asymp P\) uniformly on the window. On sufficiently small positive times, \(w_n^2\) is the sum of three nonnegative terms with factored powers \(t^{2\ell}\), \(t^{2r}\), \(t^2\). Their smooth factors are positive and have relative corrections \(O(t^{2/3})\) with the same bounds after any fixed number of \(t\partial_t\) derivatives. It follows that \(w_{n,T}/w_n\ge\ell/2\) there and \(|\partial_T^j w_n|\le C_j w_n\) for each fixed \(j\). On the remainder of the regular interval from a small fixed time to the preparation slice, \(w_n\asymp |(k,k_\perp)|\) and has the same relative derivative bounds.

Use the second WKB frequency \(W=w+R_w/(2w)\), \(R_w=(w^{-1/2})_{TT}/w^{-1/2}\). Unit-current variation of constants between the preparation slice and a window point has integrated coefficient bound \(C_g P^{-3}\). This follows by integrating \(O(w^{-3})\), using the growth of \(w\) on the near-endpoint interval and the high physical frequency bound on the regular remainder. The Hadamard data at preparation differ from the same WKB data by \(O(|(k,k_\perp)|^{-3})\) in normalized coefficients after phase alignment. Thus the exact pair amplitude on the window is, up to one constant phase,
\[
 F_n=e^{-2i\int W\,dT}
   \left[\frac{w^2-W^2+(W_T/2W)^2}{2W}
           +i\frac{W_T}{2W}\right]+O(P^{-2}).
 \tag{4}
\]
The bracket and its first two \(\sigma\) derivatives are bounded. Since \(dT(\varepsilon\sigma)/d\sigma=\varepsilon L/V(\varepsilon\sigma)\asymp1\) on the window, the phase has \(\sigma\) derivative of magnitude at least \(c_gP\) and next two derivatives \(O(P)\). Two integrations by parts, with zero boundary terms, give the bound (3), including the integrated remainder. The compact-region bound above handles smaller \(P\). The same proof for the limiting oscillator gives \(|A_g|\le C_g(1+P)^{-2}\).

At small \(P\), \(u\to0\) uniformly in \(\alpha\). The uniform affine asymptotic at \(s\to-\infty\) gives \(U_\alpha'^2+q_\alpha^2 U_\alpha^2\to b_\alpha^2\) uniformly. The current and compactness of the direction interval give \(\inf_\alpha |b_\alpha|>0\). Therefore \(|A_g|\) is bounded below by a positive constant on a punctured ball around the origin.

## Joint cutoff limit and Gaussian law

For a cutoff \(\Lambda\), include points with \(k^2/(b_0^2\Lambda^{2\ell})+|k_\perp|^2/(a_0^2\Lambda^{2r})\le1\). Take \(\varepsilon\to0\) and \(\varepsilon\Lambda\to\infty\), allowing the entire lattice as well. The scaled cell volume is \((2\pi)^3\varepsilon^2/L\). The cutoff becomes the ellipsoid \(X^2/(\varepsilon\Lambda)^{2\ell}+|Y|^2/(\varepsilon\Lambda)^{2r}\le1\), which eventually contains each fixed ball. Uniform transfer on compact annuli gives the usual Riemann limit there. Uniform boundedness near the origin and (3) control the discarded regions. In particular, comparison with rectangular cells of both widths tending to zero bounds the scaled tail sum by a constant times \(\int_{|z|>R/2}(1+|z|)^{-4}dz\) for any sufficiently large \(R\). Hence
\[
 \lim_{\substack{\varepsilon\to0\\\varepsilon\Lambda\to\infty}}
      \varepsilon^2\operatorname{Var}(Y_{\Lambda,g,\varepsilon})
   =\frac{2C^2 L}{(2\pi)^3}\int_{\mathbb R^3}|A_g(X,Y)|^2\,dX\,dY
     \quad\text{in }(0,\infty).
 \tag{5}
\]
If one instead first takes \(\Lambda\to\infty\) at fixed \(\tau=\varepsilon\Lambda\), the variance coefficient per \(\Lambda^2\) is \(\tau^{-2}\) times the same integral over the ellipsoid of scaled radius \(\tau\). Thus its subsequent \(\tau\to\infty\) limit after multiplication by \(\tau^2\) also gives (5).

For the Gaussian law, first restrict to a fixed large ball in \((X,Y)\). The centered fourth moments of (1) are uniformly bounded there, since its coefficients are bounded. The number of included modes is \(O(\varepsilon^{-2})\), and the variance divided by \(\varepsilon^{-2}\) has a strictly positive limit. Lyapunov's criterion yields a Gaussian limit for the sum multiplied by \(\varepsilon\), with variance equal to the corresponding restricted integral. The omitted tail tends to zero in probability uniformly as the scaled ball grows, by (3) and the vacuum variance estimate. This proves the full centered and standardized Gaussian limit without restrictions on how fast the cutoff grows.

The same weak limit holds in every fixed normal state of the reference Fock representation, with centering and variance still from the vacuum. Compress in trace norm to a fixed finite head and a vacuum tail, and use the preceding argument with that head omitted. Its own laws are uniformly tight before scaling. This follows by occupation-number compression of the finite head, boundedness of its coefficients and the second-moment bound on each finite occupation sector. Multiplication by \(\varepsilon\) then washes out the head, and contractivity of measurement extends the result to the original input.

For the continuum version at any fixed small \(\varepsilon>0\), the independent centered one-mode spectral variables have summable variances by (3). Their sums converge in \(L^2\) and almost surely in the vacuum product measure by the convergence theorem for independent centered variables. The commuting spectral measures of the individual self-adjoint quadratics also act on the whole vacuum Fock space. For any vector supported in a finite head with vacuum elsewhere, its joint scalar spectral measure has the tail vacuum product and can change only the finitely many head coordinates. Thus the event of convergence of the sum has projection one on a dense family of such vectors, and hence on the whole space. Joint spectral calculus defines a self-adjoint centered sum and gives strong resolvent convergence of scalar-centered cutoffs by bounded convergence. This construction fixes the finite scalar by the reference vacuum.

## Centered Wick stress and finite geometric shifts

For the minimally coupled test field this self-adjoint centered sum is the closure of the corresponding centered Wick stress on the finite-mode Schwartz core. In the spacetime measure \(V\,dt\,d^3x\), smear the proper-time component with the sole nonzero test component
\[
 f^{tt}(t)=\frac{2V(t)}{\varepsilon J^2}g(t/\varepsilon).
]
The factor is fixed by the background energy \(J^2/(2V^2)\). Subtract the reference expectation of the smeared locally covariant stress. The resulting normal-ordered stress has the matrix elements of (1) on finite-mode Schwartz vectors, since spatial integration enforces diagonal real-mode pairing and Wick ordering removes the vacuum scalar. The tails create mutually orthogonal two-particle vectors with squared norm \(2C^2\sum|A_{n,\varepsilon}|^2\), establishing the operator action on this dense domain. A separately retained homogeneous test oscillator gives a bounded-in-probability finite head contribution with the same limiting law. [Construction of the Wick stress as a spacetime distribution](https://arxiv.org/abs/gr-qc/9510056)

Each one-mode quadratic has \(M_{n,\varepsilon}>|A_{n,\varepsilon}|\). This follows by integrating \(G_n>|F_n|\) against the nonnegative window and using the triangle inequality. It can therefore be brought to a shifted positive oscillator by a linear canonical transformation that preserves Schwartz space. Finite-head Schwartz vectors are a core for each finite sum on that head. To see that their union is a core for the full sum \(Q\), take a vector \(\phi\) in a finite head with vacuum tail, and take a larger finite head with sum \(Q_N\). The vector \(\psi_N=(Q_N-i)^{-1}\phi\) has vacuum tail beyond that head. Its error under \(Q-i\) has norm bounded by \(\|\phi\|\) times the square root of the omitted vacuum variance. Approximation of \(\psi_N\) by larger-head Schwartz vectors in the \(Q_N\) graph norm also converges in the \(Q\) graph norm, because the tail acts on the fixed vacuum with finite norm. The range of \(Q-i\) on the core is dense. Since \(Q\) is self-adjoint, graph-norm density follows from the bounded inverse of \(Q-i\). The finite geometric terms of a locally covariant prescription shift the expectation by a scalar and cancel in the centered operator.

The size of the mean ambiguity can be calculated in this model. Define the variational tensors with respect to the inverse metric by
\[
 E_{f,ab}=\frac1{\sqrt{-g}}\frac{\delta}{\delta g^{ab}}
              \int\sqrt{-g}\,f\,d^4x ,
 \qquad f=R^2\ \text{or}\ R_{cd}R^{cd}.
\]
Use metric signature \((-+++ )\) and the Ricci convention for which the charged scalar Kasner metric has \(R_{00}=c/t^2\), where \(c=1-[(1-2\delta)^2+2\delta^2]=\kappa J^2/L^2\). Insert a lapse \(N(t)\) into that metric, leaving its spatial powers \(p_i\) fixed. In the orthonormal frame the resulting curvature is
\[
 R_{\hat0\hat0}=\frac c{N^2t^2}+\frac{N'}{N^3t},
 \qquad R_{\hat i\hat i}=-\frac{p_iN'}{N^3t},
 \qquad R=-\frac c{N^2t^2}-\frac{2N'}{N^3t}.
\]
At \(N=1\), the volume weight is proportional to \(Nt\), and the two first variations per common spatial constant are \(\int[-3c^2 t^{-3}\delta N+b c t^{-2}\delta N']\,dt\), with \(b=4,2\) respectively. Integration by parts and \(\delta g^{00}=2\delta N\) give the time components
\[
 E_{R^2,00}=(4c-3c^2/2)t^{-4},\qquad
 E_{R_{cd}R^{cd},00}=(2c-3c^2/2)t^{-4}.
\]
The exact metric has corrections \(O(t^{2/3})\) with differentiated bounds, so these leading values have errors \(O(t^{-10/3})\). Local covariant finite shifts by \(a_1 E_{R^2}+a_2 E_{R_{cd}R^{cd}}\) change the smeared ratio mean by
\[
 2\kappa\big[(4-3c/2)a_1+(2-3c/2)a_2\big]\,
    \varepsilon^{-2}\int g(\sigma)\sigma^{-2}\,d\sigma
       +O(\varepsilon^{-4/3}).
\]
Either coefficient can therefore shift an order \(\varepsilon^{-2}\) mean term, a scale larger than the order \(\varepsilon^{-1}\) fluctuation standard deviation in (5). The result controls the centered test-field fluctuation. The renormalized mean for specified gravitational couplings and the response of the evolving geometry remain open. [Finite geometric ambiguities in four dimensions](https://arxiv.org/html/gr-qc/0512118#S4.SS1.SSS3) · [Curvature counterterms in semiclassical gravity](https://arxiv.org/abs/2108.12668)

## Replay

Run the companion in a checkout with the two experiment directories below. It verifies their immutable digests and checks the windowed oscillator and lapse-variation formulas. [sharp time hadamard](https://github.com/the-omega-institute/trureturing-experiments/blob/11d3c3ab9458020aa58697ee3ecaf11914e74aba/experiments/quantum-geometry/radiation-charged-sharp-time-hadamard/README.md) · [instantaneous subtraction](https://github.com/the-omega-institute/trureturing-experiments/blob/1faa2f67ec651a0db306675a583ee07da2331adf/experiments/quantum-geometry/radiation-charged-instantaneous-subtraction/README.md)

~~~sh
python3 -B ch39-radiation-charged-time-smeared-variance.py
~~~
