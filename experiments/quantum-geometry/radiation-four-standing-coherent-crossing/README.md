# Unitary crossing for completed exact-symbol coherent-state dynamics

The exact planar trace energy defines a time-dependent coherent-state evolution after a positive completion on a short interval containing the first four-standing threshold. The propagator is unitary across that reading. Radial symbol cutoffs converge strongly to it, including their adjoints, uniformly for source and target in the compact interval. The construction uses fixed raw canonical modes, fixed coherent states and a chosen positive completion.

## Time comparison for the exact constraint

Use the expanding homogeneous radiation reference with scale factor \(a_{\rm ref}\), proper-time rate \(H_{\rm ref}\), and fixed positive material density \(D_0\). The reference energy density is \(C_{\rm mat}(D_0/a_{\rm ref}^3)^{4/3}\). The reference constraint gives \(H_{\rm ref}\propto a_{\rm ref}^{-2}\). Consequently \(X=(a_{\rm ref} H_{\rm ref})^{-2}\propto a_{\rm ref}^2\) and \(\Pi_*=M^2a_{\rm ref}^3H_{\rm ref}\propto\sqrt X\). Use fixed coefficients of the logarithmic shape \(u\) and of the unnormalized planar canonical momentum \(P_{\rm raw}\) as the phase variables \(z\). The planar shape and momentum commute in their symmetric-frame matrices, so the canonical momentum coincides with its symmetric-frame representative in these slots. Constant linear normalizations of the coefficients give canonical quadratures. In this chart the prescribed dimensionless \(p\) is \(X^{-1/2}p_0\), with \(p_0\) independent of \(X\), and the shape \(u\) is independent of \(X\). [Marked canonical momentum and conformal Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md)

In the exact planar constraint let \(w=r-y\) and \(r=p-\frac32\int_0^\theta p u'\). Write \(\widetilde r=r/\sqrt X\), \(\widetilde w=w/\sqrt X\), and \(\widetilde y=\widetilde r-\widetilde w\). Then \(\widetilde r=X^{-1}r_0\), where \(r_0=p_0-\frac32\int_0^\theta p_0 u'\), and the normalized equation is
\[
 X^{-2}p_0^2+e^{-2u}\left(\tfrac{21}{4}(u')^2-3u''\right)
       +\frac{R(X^2 e^{-2u}(\widetilde w')^2/36)}{X}
       -\widetilde y^2=0 .
\]
The \(X\)-dependence of the pressure term is uniformly bounded over all possible slopes. In fact for \(v\ge0\), putting \(z_p=X^2v=\ell^2-\ell^{-1}\) with \(\ell\ge1\) gives
\[
 \partial_X\left(\frac{R(X^2v)}{X}\right)
   =X^{-2}(2z_p R'(z_p)-R(z_p))
   =-\frac{9}{X^2\ell^2}.
\]
The curvature term in the normalized equation is independent of \(X\). Since the finite-mode coefficients of \(u,p_0\) are linear in \(z\), both \(\|p_0\|_\infty^2\) and \(\|r_0\|_\infty\) are bounded by \(C(1+|z|^2)\). [Exact planar radiation equation](https://github.com/the-omega-institute/trureturing-experiments/pull/2407)

Choose a compact \(X\)-interval about the threshold with positive lower endpoint. On that interval the exact viscosity trace exists on a fixed small reference neighborhood, and on fixed narrow high-amplitude cones in the canonical chart. This follows from the strict uniform cone estimates and continuity of the linear normalization relating the threshold rays to the raw variables. The cone solution has \(y\ge1\), and the reference neighborhood can be chosen with a uniform positive lower bound by the near-homogeneous comparison. Thus \(\widetilde y\ge m>0\) on the retained domains. Use the proper extension \(G_m\) of \(y^2\) below \(m\) in the normalized equation, with derivative at least \(2m\). At two \(X\) values the slope-dependent and potential terms differ by at most \(C|X_1-X_2|(1+|z|^2)\), uniformly in the slope, and \(\|\widetilde r_1-\widetilde r_2\|_\infty\) has the same bound. Translating \(\widetilde w_1\) upwards and downwards by a constant at least the latter difference plus the former bound divided by \(2m\) gives a supersolution and a subsolution at \(X_2\), respectively. This follows by applying the test for \(\widetilde w_1\) with the identical test derivative and using strict properness. Comparison on the circle then gives
\[
 \|\widetilde y_1-\widetilde y_2\|_\infty
            \le C|X_1-X_2|(1+|z|^2).
\]
[Uniform exact trace on the ray cones](https://github.com/the-omega-institute/trureturing-experiments/blob/6cf9c5135fd30f32e01c6f8548736795c78cb42a/experiments/quantum-geometry/radiation-four-standing-nontempered/README.md)

In the conformal clock the energy equals a fixed positive multiple of \(\int y\), since \(2a_{\rm ref}H_{\rm ref}\Pi_*=2M^2a_{\rm ref}^4H_{\rm ref}^2\) is constant. More generally a smooth increasing clock reparametrization with strictly positive derivative on the compact interval gives a smooth positive prefactor. The conversion from \(\widetilde y\) to \(y\) also gives a smooth positive factor \(\sqrt X\). Take fixed smooth phase masks \(\chi\) inside the uniform known domains, as in the frozen construction, and use the completed energy \(F_t=1-\chi+\chi H_{\rm ex}(t,\cdot)\). Here \(t\) is the chosen clock with smooth \(X(t)\). The exact cone energy has a uniform positive exponential lower bound on the masks at large \(|z|\). On the bounded reference mask the trace is bounded below by a positive constant. The polynomial factor of the comparison is therefore bounded by a constant times the normalized integrated trace on the same supports. Multiplication by \(\chi\) and the smooth factors gives
\[
 |F_t(z)-F_s(z)|\le C|t-s| F_s(z),\qquad
 c\le F_t(z)\le C e^{b|z|}.
\]
All constants can be uniform on the compact time interval. The masks are independent of time. [Frozen coherent-state form and cutoffs](https://github.com/the-omega-institute/trureturing-experiments/blob/7e7c1edb426995867cba57d9a6f3e72201f9710e/experiments/quantum-geometry/radiation-four-standing-positive-form/README.md)

## Passage from the forms to unitary evolution

Use a fixed unit oscillator coherent-state transform \(\mathcal C\) in four modes. The forms \(q_t[f]=\|\sqrt{F_t}\mathcal C f\|^2\) are densely defined and closed. They have one common domain \(\mathcal Q\) by uniform equivalence. For the polarized forms, the pointwise comparison and Cauchy–Schwarz give
\[
 |(q_t-q_s)[f,g]|
          \le C|t-s|q_s[f]^{1/2}q_s[g]^{1/2}.
\]
Choose a partition of a time interval and on each subinterval use the autonomous unitary of the self-adjoint operator of the left endpoint form. Concatenate the pieces. For initial \(\psi\in\mathcal Q\), each frozen unitary preserves its frozen energy and its form domain. At a step change, energy increases by a factor at most \(1+C\Delta t\). Hence the energy along the approximate trajectory, measured in the current or a comparable frozen form, is bounded by \(C_I q_s[\psi]\), uniformly over partitions and over endpoints in the compact interval \(I\).

For two such products from the same datum, differentiate their Hilbert inner product on the common refined partition. The derivative is, up to the factor \(i\) fixed by the inner-product convention, the polarized difference of the two frozen forms evaluated on the corresponding trajectories. To justify the derivative for form data, separately approximate the two initial vectors on each frozen interval by spectral graph vectors of their respective generators. Their autonomous products converge uniformly in the respective form norms there, which are equivalent. The integrated identity on graph vectors passes to the limit. The polarized Lipschitz estimate then gives
\[
 \|U_\pi(t,s)\psi-U_{\pi'}(t,s)\psi\|^2
          \le C_I\,(\operatorname{mesh}\pi+\operatorname{mesh}\pi')q_s[\psi].
\]
For backwards evolution the same estimate uses the same energy comparisons and signs in the reversed subintervals. The strong limits on the dense \(\mathcal Q\) therefore extend to inverse unitaries on the full Hilbert space, uniformly in endpoints. Joining partitions at a common reading gives composition. Since the approximation at each fixed partition is continuous across its joins, the uniform strong approximation by products sampled on a fixed mesh of \(I\) also gives joint strong continuity.

The limit preserves the form domain with the stated energy bound by weak lower semicontinuity on \(\mathcal Q\). For each fixed time it is the weak form limit of the bounded form-energy approximants because the strong Hilbert limit identifies any weak form subsequence. Integrating the step equations against a fixed form-domain test and using the polarized estimate passes to the weak form Schrödinger equation by dominated convergence. The integral equation determines the weak derivative as a bounded function into \(\mathcal Q^*\) on bounded time intervals. Uniqueness among these bounded-energy solutions follows from the Hilbert triple norm identity, since the generator is represented by a real symmetric form. [Constant-domain time-dependent forms](https://arxiv.org/abs/2112.11063)

## Radial symbol cutoffs

Take \(\theta_R\uparrow1\) as in the frozen construction and use \(F_{t,R}=1+\theta_R(F_t-1)\). The cut operators are positive and bounded, and their forms have the same relative time comparison with constants independent of \(R\), since \(F_{t,R}=1-\theta_R+\theta_R F_t\). For fixed \(\psi\in\mathcal Q\) their initial form energies are uniformly bounded. The time mesh estimates are therefore uniform in the cutoff. At a fixed sample reading the forms of \(\theta_R F_t\) increase to \(q_t\), and the bounded correction \(1-\theta_R\) after coherent-state quantization tends strongly to zero. Thus \(F_{t,R}\) gives the same strong resolvent limit at that reading. Strong resolvent convergence of the self-adjoint operators gives strong convergence of their unitaries uniformly for the evolution parameter in compact intervals, by continuous spectral calculus and a spectral truncation of the fixed vector.

Now keep a finite time mesh fixed and take the radial cutoff limit in its finite product. The strong convergence is uniform when the endpoints vary in \(I\). Indeed each factor has uniform convergence for its compact segment of evolution parameters, and the corresponding limiting vector families are compact by continuity, so boundedness extends the strong convergence uniformly on those compact vector sets. Then take the mesh to zero using the uniform form estimates, first on \(\mathcal Q\) and then by density. The same reasoning gives convergence of the inverse products. This proves the strong crossing for the chosen completed exact-symbol coherent-state model.

## Replay

The standard-library verifier checks the exact constitutive time derivative, the homogeneous radiation clock normalization, and the relative bound under convex radial cutoffs. The comparison and form arguments above establish convergence of the full evolution.

`python3 ch39-radiation-four-standing-coherent-crossing.py`
