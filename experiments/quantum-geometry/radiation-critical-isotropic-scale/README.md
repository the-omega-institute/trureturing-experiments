# Isotropic high-occupation exclusion at the critical record endpoint

If the physical two-standing radiation model has a nonzero complementary critical record direction, all its bounded longitudinal critical-scale and normalized transverse-action cutoffs have vanishing norm. Here we exclude a further region in which the transverse action or scaled normal momentum can be unbounded in those coordinates. The actual critical quartic has a quadratic vanishing along its sole projective zero. Its Hamiltonian flow is complete with an exponential-in-time radius estimate. Compact semiclassical propagation can therefore reach every physical isotropic occupation window of order \(1/h\), and even a window of order \(\log\log(1/h)/h\) for a fixed positive coefficient. In that last window the actual critical atom has an operator norm bound of arbitrary order in \(h\).

[Actual coupled first-threshold certificate](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Negative definite projective critical Hessian](https://github.com/the-omega-institute/trureturing-experiments/issues/2506) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553) · [Actual finite-band and regular-flow exclusion](https://github.com/the-omega-institute/trureturing-experiments/issues/2571)

## Actual critical quartic and complete flow

Use the increasing analytic drift time, let \(c\) be the first critical reading, and retain the fixed critical shear placing the double pure second-mode characteristic at slope zero. Write the four canonical letters in this chart as \(Z=(x,\zeta)\), where \(x\) is the longitudinal position and \(\zeta=(\eta,U)\) consists of its sheared momentum and both transverse canonical letters. The reversed homogeneous quartic at \(c\) is \(p_c(Z)=-p_4(c,Z)\).

The exact coupled first-threshold result proves \(p_c\ge0\), and its only projective zero is the pure \(x\) line. The exact projective Hessian is positive definite in the other three coordinates at that line, from the strict transverse matrix and simple nonzero second slope derivative at the repeated root. The fixed real linear canonical shear and the positive drift rescaling preserve these properties. We consequently have constants \(c_1,C_1>0\) such that
\[
 c_1 |Z|^2|\zeta|^2\le p_c(Z)\le C_1 |Z|^2|\zeta|^2,
 \qquad |\nabla p_c(Z)|\le C_1 |Z|^2|\zeta|. \tag{1}
\]
For the first assertion use the projective Taylor expansion near the two opposite \(x\)-axis points of the unit sphere, with its strictly positive transverse quadratic. The quotient \(p_c(Z)/|\zeta|^2\) is then bounded above and below on that neighborhood away from the axis. Outside that neighborhood it has a positive minimum and finite maximum by compactness and the unique-zero property. Homogeneity supplies the factor \(|Z|^2\). For the gradient assertion note that every quartic monomial has at least two normal letters in \(\zeta\). The \(x^4\) and \(x^3\zeta\) terms vanish by the critical zero and full homogeneous gradient zero there, respectively. This last gradient zero follows both from nonnegativity and from the projective first derivative and Euler identities. Differentiating the remaining monomials leaves at least one normal letter and the bounds in (1).

On any trajectory of \(p_c\) its nonnegative energy \(E=p_c(Z)\) is constant. The Hamilton vector field therefore satisfies
\[
 |\dot Z|\le C_2 |Z|\sqrt E ,
\]
by (1) and the fixed canonical symplectic matrix. If \(E=0\), its vector field is zero by the same bound. Otherwise integration gives
\[
 |Z(s)|\le |Z(0)| e^{C_2\sqrt E |s|}. \tag{2}
\]
Ordinary finite-dimensional continuation now proves completeness in both time directions, since finite-time escape of a polynomial vector field requires unbounded phase-space radius. For every fixed compact initial set, (2) bounds its image at times \(|s|\le T\) by \(R_0 e^{C_0 T}\), with \(R_0,C_0\) depending only on that initial set and the exact critical quartic.

## A growing isotropic scale

Let \(h=t_{\rm terminal}-c>0\), and let \(\chi\in C_c^\infty(\mathbb R^4)\) be fixed. Choose a somewhat larger compact initial cutoff equal to one on a neighborhood of its support. Use the constants \(R_0,C_0\) in (2) for that larger set, enlarging them if necessary for a positive margin. For sufficiently small \(h\), write \(H=\log(1/h)\) and choose
\[
 T_h=\nu\log H,\qquad
 R_h=(T_h/h)^{1/2},\qquad
 \hbar_h=R_h^{-2}=h/T_h,\qquad
 L_h=4R_0 e^{C_0 T_h}. \tag{3}
\]
Here \(\nu>0\) is a sufficiently small fixed constant, chosen so \(2C_0\nu<1/2\). We scale all four physical canonical letters by \(R_h\) using the unitary dilation in both position variables. It includes the fixed critical shear, and the two scaled momentum variables are quantized with semiclassical parameter \(\hbar_h\). Use reverse scaled time \(s=R_h^2(c+h-t)\in[0,T_h]\). The exact scaled generator in the equation \(i\hbar_h\partial_s\) is
\[
 P_h(s,Z)=R_h^{-4}[-A(c+h-\hbar_h s,R_h Z)] .
 \tag{4}
\]
Here \(A(t,Z)\) denotes the actual full polynomial Weyl symbol in the fixed shear, with its analytic time discount and scalar addition. The reversal changes the entire sign. Its leading quartic differs from \(p_c\) by coefficients \(O(h)\). Cubic, quadratic, linear and scalar terms in (4) have factors \(R_h^{-1}=\sqrt{\hbar_h}\), \(\hbar_h\), \(\hbar_h^{3/2}\) and \(\hbar_h^2\), respectively. All remaining coefficient functions have uniform bounds on the real interval from \(c\) to \(c+h\), including their required derivatives, because the actual polynomial has analytic coefficients at this positive critical reading. In particular on the radius-\(L_h\) region the vector field difference is at most
\[
 C\big(h L_h^3+\sqrt{\hbar_h}L_h^2+\hbar_h L_h
                                      +\hbar_h^{3/2}\big). \tag{5}
\]
The number multiplying each term is independent of \(h\). Higher symbol derivatives have the corresponding polynomial bounds.

Use a real smooth cutoff \(\rho_h(Z)=\rho(Z/L_h)\), equal to one on the radius-\(L_h/2\) ball and zero beyond radius \(L_h\). Consider the global compact extension \(a_h(s,Z)=\rho_h P_h(s,Z)\). Its vector field is globally Lipschitz with constant at most \(C L_h^2\): the leading degree-four term has Hessian of order \(L_h^2\) there, and each cutoff differentiation costs \(L_h^{-1}\). The critical reference trajectory stays in the radius-\(L_h/4\) ball by (2). The vector field of the extended actual symbol at the reference trajectory differs by at most (5). Gronwall therefore bounds the difference, for every starting point of the larger initial set, by
\[
 C T_h\big(h L_h^3+\sqrt{\hbar_h}L_h^2+\hbar_h L_h+
                                    \hbar_h^{3/2}\big)e^{C T_h L_h^2}. \tag{6}
\]
Since \(L_h=4R_0H^{C_0\nu}\) and \(T_h=\nu\log H\), the exponential factor is \(e^{o(H)}=h^{-o(1)}\). The prefactor in (6) is \(h^{1/2-o(1)}\). Hence (6) tends to zero and the extended actual flow lies strictly within the region where \(\rho_h=1\), with margin comparable to \(L_h\). This gives an actual regular tube for the entire growing time interval.

The differentiated finite-time flow estimates remain subpolynomial in \(1/h\) at every fixed order. For first derivatives the matrix variational equation has coefficient bounded by \(CL_h^2\), giving \(e^{CT_h L_h^2}=h^{-o(1)}\) both forwards and backwards for the global compact extension. At higher orders its homogeneous principal coefficient is the same first derivative of the vector field. Its sources are finite products of lower flow derivatives and higher vector field derivatives, bounded by fixed powers of \(L_h\) times the previous estimates. Induction and integration over the length \(T_h\) therefore give \(h^{-o(1)}\) for each fixed differentiated order. The constants and the function denoted \(o(1)\) may depend on that order. The time derivatives of the vector field coefficients are bounded by fixed powers of \(L_h\) since the physical time argument varies smoothly and \(\partial_s t=-\hbar_h\). These estimates also bound fixed mixed derivatives. This is the reason for using the particular growing time in (3). Independent of the precise constant in (6), all these factors are subpolynomial.

## Uniform quantum reachability with the complete polynomial

Let \(S_h(s,r)\) be the unitary evolution of the compact real Weyl generator \(a_h^w\) in the equation with parameter \(\hbar_h\). Its coefficient is bounded for each fixed \(h\), and the smooth compact symbol preserves Schwartz functions on the finite interval. We obtain localization to arbitrary order in \(h\) of \(S_h(s,0)\chi^w\) on the actual inner tube.

The scalar semiclassical symbol estimates used here are uniform up to subpolynomial factors in \(1/h\). Every fixed derivative of the compact symbols \(a_h\) and of the transported cutoffs has bound \(h^{-o(1)}\); their support radii are powers of \(H\). The finite Weyl product expansion to any fixed order, and its differentiated remainder estimates, therefore have constants \(h^{-o(1)}\). In the compact terms one may see the operator norm estimates from integration by parts in their Weyl Fourier kernels with the finite derivative bounds. Any fixed polynomial weight in the symbol variables only introduces an additional power of the support radius, still \(h^{-o(1)}\). Symbols constant outside a compact set are treated as a scalar identity plus the compact term. Equivalently the usual finite-order Weyl expansions with bounded derivative seminorms apply, with those seminorms now explicitly subpolynomial. No derivative count grows with \(h^{-1}\) in an estimate of a fixed chosen order.

Construct a finite Heisenberg expansion for the larger initial cutoff. Its leading coefficient is transported by the actual global compact flow of \(a_h\). Each successive coefficient solves a linear transport equation with source from the preceding finite Weyl commutator terms and zero initial coefficient. These sources involve finitely many bounded derivatives of the symbols and lower coefficients. Their support lies on the transported support of the initial cutoff, because the differential commutator terms have a derivative of the preceding transported symbol. The finite flow derivative bounds and integration over \(T_h\) give \(h^{-o(1)}\) for all their fixed-order derivatives, by induction on the expansion order. The resulting finite symbol \(b_h(s,Z)\) agrees with the larger initial cutoff at \(s=0\), is supported in the inner actual tube, and for any prescribed \(L\) can be constructed with
\[
 \partial_s b_h^w+\tfrac i{\hbar_h}[a_h^w,b_h^w]
                   =O(\hbar_h^L h^{-o(1)})
\]
in operator norm, including each prescribed fixed semiclassical weighted graph norm. This follows by canceling each term in the finite Moyal commutator expansion with its transport solution, with the remaining higher-order compact symbol estimates just given. Integrating its conjugated Heisenberg equation with the unitary evolution supplies the same arbitrary-order norm estimate for the transported cutoff, because the extra length \(T_h\) is subpolynomial.

For the weighted version, take the positive semiclassical oscillator \(W_h=1+|Q|^2+|\hbar_h D_Q|^2\) on the two scaled position coordinates \(Q\). Commuting its fixed integer power with the compact Weyl polynomial gives a bounded operator after division by \(\hbar_h\). In fact \(W_h^m\) has a polynomial Weyl symbol of bounded degree, and its exact finite commutator expansion against \(a_h^w\) gives compact terms with at most fixed polynomial growth in \(L_h\), hence \(h^{-o(1)}\) operator cost. Variation of constants, using the unitary unweighted evolution, shows
\[
 \|W_h^m S_h(s,r)v\|
  \le \|W_h^m v\|+T_h h^{-o(1)}\|v\|.
\]
It first holds on the common Schwartz core and then extends to the weighted domain by density. This provides the subpolynomial graph propagation bound for the cutoff remainder integral. In particular the weighted Heisenberg estimates retain arbitrary positive powers of \(h\).

At the initial slice the transported cutoff acts as identity on \(\chi^w\), up to arbitrary-order Weyl composition remainder, since its initial symbol equals one on a neighborhood of \(\operatorname{supp}\chi\). At every time insert an exterior symbol equal to zero on the inner actual tube and one on the support of \(1-\rho_h\). Its product with each term of \(b_h(s,Z)\) is of arbitrary semiclassical order, by the separated symbol supports. All derivatives again have the indicated bounds and positive spatial separation. The Heisenberg identity thus shows that the exterior cutoff applied to \(S_h(s,0)\chi^w\) has norm \(O(\hbar_h^L h^{-o(1)})\), in each required fixed graph norm, uniformly in \(s\). Since \(\hbar_h=h/T_h\), one can equivalently achieve \(O(h^M)\) for every fixed \(M\) by taking sufficiently high expansion order.

Now let \(w(s)=S_h(s,0)\chi^w f\) for any scaled Hilbert input \(f\). Its norm is exactly the terminal norm \(\|\chi^w f\|\). Its residual under the full actual generator (4) is
\[
 (P_h^w-i\hbar_h\partial_s)w
       =\operatorname{Op}_{\hbar_h}^w((1-\rho_h)P_h)w.
\]
This is arbitrary-order small in Hilbert norm, since the exterior localization just proved is arbitrary-order small in the fixed graph norm needed for a polynomial of degree four. One can insert the same exterior symbol on the right of this Weyl operator with arbitrary-order weighted remainder. The separated supports and finite polynomial coefficients at infinity give that assertion by the finite symbolic expansion; the cutoff derivatives only contribute powers of \(L_h\). Thus the divided residual, and its integral over \(s\in[0,T_h]\), also have bounds \(C_M h^M\|f\|\) for every chosen \(M\). For fixed \(h\) these are Schwartz approximate paths.

Return by the unitary physical scaling \(\mathcal S_h^{-1}\) that includes the fixed shear and the isotropic dilation \(R_h\), and reverse the path parameter to forward time. The physical starting norm is exactly \(\|\mathcal S_h^{-1}\chi^w f\|\). At fixed \(h\) the positive-shift residual converges in Hilbert norm to the real one, by the actual polynomial action on the Schwartz path and the smooth coefficient dependence. The positive-shift Duhamel formula and weak lower semicontinuity of the real boundary limit give a physical initial vector \(\psi_h\) such that
\[
 \|\psi_h\|=\|\mathcal S_h^{-1}\chi^w f\|,\qquad
 \|V(c+h,c)\psi_h-\mathcal S_h^{-1}\chi^w f\|
                                  \le C_M h^M\|f\|.
\]
Here the integrated residual in scaled time divided by \(\hbar_h\) is exactly the physical Duhamel bound. The elementary contraction estimate and \(Q_c(c+h)\le1-V(c+h,c)V(c+h,c)^*\) therefore give
\[
 \boxed{\displaystyle
 \|Q_c(c+h)^{1/2}\mathcal S_h^{-1}\chi^w\|
              \le C_{\chi,M}h^M\quad\text{for every fixed }M . }\tag{7}
\]
The parameter \(\nu>0\) in (3) depends on the compact initial phase-space support and the critical quartic, and can be fixed independently of \(h,M\). The factor \(h^M\) after taking the square root is obtained by choosing twice the desired order in the preceding residual estimate. Unlike the bounded longitudinal critical-scale proof, this result does not separate longitudinal and transverse indices or restrict a normalized transverse action window.

## Physical occupation projection

Let \(W=1+N_1+N_2\) be the total physical oscillator weight in the original canonical chart. Its conjugate by \(\mathcal S_h\), after multiplication by \(R_h^{-2}\), is the semiclassical Weyl operator of a fixed positive quadratic symbol \(w_2(Z)\), plus a scalar of order \(\hbar_h\). The fixed canonical shear produces the corresponding positive quadratic form. The exact eigenvalues and multiplicity count are still those of \(R_h^{-2}W\), since the transformations are unitary. Fix an occupation threshold \(C>0\) in these scaled units. Choose \(\chi\in C_c^\infty(\mathbb R^4)\) equal to one on a neighborhood of \(\{w_2\le C+1\}\). The spectral projection
\(\widetilde P_h=\mathbf1_{\{W\le C R_h^2\}}\), returned to the scaled chart, is localized by \(\chi^w\) with arbitrary-order operator error.

For a direct justification, for each scaled eigenstate of eigenvalue at most \(C\) absorb the bounded scalar correction into its eigenvalue parameter \(e\in[0,C+1/2]\). Outside \(\{w_2\le C+1\}\), \(w_2-e\) is uniformly separated from zero, and grows quadratically at infinity. The symbol \((1-\chi)/(w_2-e)\) is well-defined there, extended by zero inside where \(1-\chi=0\). Compose it in Weyl order with \(w_2-e\). Its principal product is \(1-\chi\); its higher product terms contain derivatives and are supported where the denominator is separated, with bounded derivative seminorms and polynomial decay at infinity. Successively divide the negative of each such error coefficient by \(w_2-e\) to obtain a finite parametrix through any prescribed order. Because the right factor is quadratic, its Weyl product is finite at each step, and the remaining higher-order symbols have uniform bounded derivatives for all \(e\) in this interval. The residual Weyl operators are bounded of the corresponding arbitrary order. Applying the identity to an exact eigenstate kills the principal factored operator, so its exterior cutoff norm is \(O(\hbar_h^L)\) for every prescribed \(L\), uniformly over these eigenvalues. There are \(O(\hbar_h^{-2})\) such eigenstates counting multiplicity for two oscillators. Summing the individual bounds by Cauchy–Schwarz therefore loses at most \(O(\hbar_h^{-1})\), absorbed by taking \(L\) larger. This proves the arbitrary-order operator localization for the projection.

By choosing the support constants in (3) for this cutoff \(\chi\), and using (7), we conclude
\[
 \|Q_c(c+h)^{1/2}\mathbf1_{\{W\le C R_h^2\}}\|
                     \le C_{C,M}h^M
 \quad\text{for every fixed }M .
\]
In particular there exists a fixed \(\nu_*>0\) (for example take \(C=1\) and the corresponding \(\nu\)) such that
\[
 \boxed{\displaystyle
 \|Q_c(c+h)^{1/2}
       \mathbf1_{\{W\le \nu_* h^{-1}\log\log(1/h)\}}\|
       \le C_M h^M \quad\text{for all fixed }M .}\tag{8}
\]
By the critical complementary-projection compression, every actual transported unit critical complementary direction obeys the same bound for its projected bulk entrance norm. This strengthens the previous exponential smallness below a fixed small multiple of \(1/h\) from the finite-band argument by a diverging occupation factor. It excludes a region with unbounded normalized action and normal momentum in the anisotropic critical coordinates, while leaving genuinely larger physical occupation regimes and pure longitudinal radii at or above the critical scale to further estimates. It does not establish global tightness of the entrance.

## Replay

The companion script checks the actual critical shear monomial structure and the positive transverse Hessian numerically using the pinned critical coefficient producer. It checks the exact radial power identity and estimates entering the isotropic rescaling. It evaluates a sample logarithmic-time hierarchy in (3)–(6) and representative critical rays to illustrate the energy-complete flow. The exact global sign and critical Hessian used in (1) are the prior rational certificates. The arbitrary-order norm and projection bounds (7)–(8) follow from the analytical argument above.
