# Joint occupation cutoff and imaginary time shift limits

For the actual two-standing-mode radiation generator on its compact analytic positive-drift interval, the hard occupation cutoff and the positive lower imaginary shift admit two different joint limit regimes. The distinction persists for fixed Hilbert initial inputs at pairs with nonzero radiation loss. We give quantitative bounds for both regimes, using the actual polynomial estimates rather than independent fixed-shift compactness.

## Notation and the small-shift regime

Use the increasing analytic drift time and scalar addition of the coupled drift construction. Let \(H=\ell^2(\mathbb N_0^2)\), \(W=1+N_1+N_2\), and \(P_M\) be the orthogonal projection onto total occupation at most \(M\). The actual analytic degree-four polynomial \(A(z)\) has fixed occupation bandwidth at most four, and its matrix entries are bounded by \(C(1+n_1+n_2)^2\) uniformly on a compact complex strip. The same upper bound holds for the first analytic time derivative. For small positive \(\delta\),
\[
 A(r-i\delta)=C_\delta(r)-i\delta D_\delta(r),\qquad D_\delta(r)\ge cW^2
\]
as weighted forms, for one \(c>0\). The finite zero-padded shifted evolution is denoted \(U_{\delta,M}(t,s)\), and the real identity-extended finite evolution \(U_M(t,s)\). On the retained space both solve their respective finite compressed equations, with the real one unitary and the shifted one contractive. For comparison extend the latter also by the identity on the exterior and denote it \(\widetilde U_{\delta,M}\). [Actual coupled positive drift and weak uniqueness](https://github.com/the-omega-institute/trureturing-experiments/blob/e7a7c0e4e949e9ef99af357225b099f3849e362d/experiments/quantum-geometry/radiation-two-standing-drift/README.md)

Bounded bandwidth and the analytic coefficient estimate imply
\[
 \|P_M(A(r-i\delta)-A(r))P_M\|\le C\delta(M+1)^2.
\]
The finite Duhamel identity, using the norm-one bounds of the evolutions on each subinterval, then gives
\[
 \|\widetilde U_{\delta,M}(t,s)-U_M(t,s)\|
       \le C(t-s)\delta(M+1)^2.
\]
Hence along \(\delta_M\downarrow0\) with \(\delta_M(M+1)^2\to0\), the shifted sections have the same joint weak limit as the unitary real sections, and their fixed-input norms tend to the original norms. This is uniform in all ordered pairs on the compact interval. At a pair with positive real norm loss on a fixed input, these shifted sections therefore cannot converge strongly to that real limit on that input.

## Weak convergence for every vanishing shift

The smallness condition above is needed for norm proximity, but all vanishing shift schedules have the same weak limit. To see this, take finite Hermite test vectors \(\phi,\psi\), and use the identity-extended finite propagator's analytic endpoint formula. Differentiating its scalar matrix element along the common lower shift gives
\[
 \partial_\delta\langle\phi,\widetilde U_{\delta,M}(t,s)\psi\rangle
 =
 -\langle A_M(t-i\delta)^*\phi,\widetilde U_{\delta,M}(t,s)\psi\rangle
 +\langle\phi,\widetilde U_{\delta,M}(t,s)A_M(s-i\delta)\psi\rangle.
\]
Here \(A_M=P_M A P_M\) is zero on the exterior. The endpoint operator actions on the fixed finite tests are uniformly bounded in \(M,\delta,s,t\), since the polynomial has fixed bandwidth and uniformly bounded analytic coefficients. The shifted propagator is contractive. Integrating this scalar derivative from zero to \(\delta\) gives a uniform scalar matrix difference of order \(C_{\phi,\psi}\delta\), independently of the cutoff. Arbitrary fixed Hilbert tests follow by density and the uniform norm-one bounds. The previous joint weak cutoff uniqueness theorem then gives the same joint weak limit \(V\) for every sequence \(\delta_M\to0\), uniformly on fixed matrix elements on the compact ordered time square. The exterior identity contributes a weakly and strongly vanishing term on each fixed input when comparing to the zero-padded sections.

## A smoothed occupation localization bound

Choose a smooth real \(0\le f\le1\) with \(f=1\) on \([0,1/3]\) and \(f=0\) on \([2/3,\infty)\). For \(M\) sufficiently large put \(Q_M=f(W/(M+1))\). Its range lies in \(P_M H\) with a margin exceeding the fixed occupation bandwidth. For a fixed source and input \(\psi\), let \(u_\delta(r)=U_\delta(r,s)\psi\) be the actual infinite positive-shift variational solution. The Hilbert-scale product rule gives
\[
 \sup_{r\ge s}\|u_\delta(r)\|\le\|\psi\|,\qquad
 2c\delta\int_s^t\|Wu_\delta(r)\|^2\,dr\le\|\psi\|^2.
\]
The cutoff \(w=Q_Mu_\delta\) lies in the retained space and solves the finite shifted equation with a residual given, up to a unit scalar factor, by \([Q_M,A(r-i\delta)]u_\delta\). This follows by testing the variational equation against the finite occupation coordinates. The support margin gives the exact compressed equation for \(w\).

For occupations \(\alpha,\beta\) connected by a nonzero entry of \(A\), their weights \(w_\alpha,w_\beta\) are comparable, their difference is at most four, and
\[
 |f(w_\alpha/(M+1))-f(w_\beta/(M+1))|\le C/(M+1).
\]
The two-sided weighted commutator accordingly has bounded row and column sums \(O((M+1)^{-1})\), since the matrix has a fixed number of nonzero bands and its entries grow at most quadratically. Thus
\[
 \|W^{-1}[Q_M,A(r-i\delta)]W^{-1}\|\le C/(M+1).
\]
In particular
\[
 \|W^{-1}[Q_M,A(r-i\delta)]u_\delta(r)\|
       \le \frac{C}{M+1}\|Wu_\delta(r)\| .
\]
These estimates also hold with a retained projection on the residual.

Let \(v(r)=U_{\delta,M}(r,s)Q_M\psi\) and \(e(r)=w(r)-v(r)\). Its initial value is zero. In the finite equation, the real part of the generator contributes no norm derivative and the imaginary part gives negative damping. With \(F(r)=[Q_M,A(r-i\delta)]u_\delta(r)\), the norm estimate is
\[
 \frac{d}{dr}\|e\|^2
 \le -2c\delta\|We\|^2+
               2\|We\|\|W^{-1}F\|
 \le -c\delta\|We\|^2+\frac{\|W^{-1}F\|^2}{c\delta}.
\]
Here the first inequality follows from the antilinear-first norm derivative and Cauchy–Schwarz in the weighted pairing. Integrating and using the exact infinite energy estimate gives
\[
 \boxed{\displaystyle
 \sup_{s\le r\le t}
 \|Q_M U_\delta(r,s)\psi-U_{\delta,M}(r,s)Q_M\psi\|
 \le \frac{C}{\delta(M+1)}\|\psi\| .}
 \tag{1}
\]
All constants are uniform on the actual compact drift interval and small positive shifts.

In particular the following estimate for the physical cutoff with its usual initial projection is valid:
\[
 \|U_{\delta,M}(t,s)\psi-U_\delta(t,s)\psi\|
 \le \|(1-Q_M)U_\delta(t,s)\psi\|
      +\|(P_M-Q_M)\psi\|
      +\frac{C}{\delta(M+1)}\|\psi\| .
 \tag{2}
\]
The identity extension contributes only the additional fixed-input tail \(\|(1-P_M)\psi\|\).

## Quantitative two-sided operator approximation

For zero-padded shifted evolutions one can strengthen (2) to an operator estimate at each positive elapsed time \(T=t-s\). The weighted energy argument of the fixed-shift singular-value result gives, on the finite retained space,
\[
 E=\|Wu\|^2,\qquad
 E'\le -2c\delta\|W^2u\|^2+C\|W^{3/2}u\|^2+C\delta E.
\]
Indeed the real commutator with \(W^2\) has band entries of size \(O(W^3)\), whereas \(\{D_\delta,W^2\}=2WD_\delta W+[W,[W,D_\delta]]\) and the double commutator has band entries of size \(O(W^2)\). The scalar spectral inequality \(w^3\le \eta w^4+w^2/(4\eta)\), with \(\eta\) proportional to \(\delta\), yields \(E'\le (C_1/\delta)E\) for small shifts, with constants independent of \(M\). This also holds for the reversed adjoint. ([Weighted moment argument](https://github.com/the-omega-institute/trureturing-experiments/blob/524462bdec0145d83d24ba241ebf3747f887aa43/experiments/quantum-geometry/radiation-coupled-shift-singular-values/README.md))

Take \(\ell=\min(T,\delta)\). The unweighted damping identity ensures some \(r\in[t-\ell,t]\) has \(E(r)\le\|\psi\|^2/(2c\delta\ell)\). Propagating to \(t\) costs at most \(\exp(C_1\ell/\delta)\le\exp(C_1)\). Thus both the forward and reversed adjoint finite shifted maps have \(W\)-weighted operator norm at most \(C/\sqrt{\delta\ell}\). The corresponding two-sided tail bounds pass to the infinite shifted map by strong convergence at fixed positive shift. As \(1-Q_M\) vanishes below \(W=(M+1)/3\), both the finite right tail and infinite left tail have norm at most \(C/((M+1)\sqrt{\delta\ell})\). The exact decomposition
\[
 U_{\delta,M}-U_\delta=
 U_{\delta,M}(1-Q_M)
 +(U_{\delta,M}Q_M-Q_MU_\delta)
 -(1-Q_M)U_\delta
\]
and (1) then give
\[
 \boxed{\|U_{\delta,M}(t,s)-U_\delta(t,s)\|
 \le \frac{C}{\delta(M+1)}
       +\frac{C}{(M+1)\sqrt{\delta\min(T,\delta)}}.}
 \tag{3}
\]
For a fixed \(T>0\), the right side is \(O(1/(\delta(M+1)))\) as \(\delta\downarrow0\). Consequently the large diagonal regime controls the approximation to the positive-shift infinite map in operator norm. This estimate is for zero-padded section maps. The identity-extended maps still agree on fixed input vectors in the limit, but their exterior is unitary and cannot approximate the compact shifted map in operator norm.

## A sufficient diagonal strong limit

The established all-target real lower-shift limit gives
\(U_\delta(t,s)\psi\to V(t,s)\psi\) strongly for every fixed input and ordered pair in the first transition interval. [Actual all-target norm balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md)

Let \(\delta_M\downarrow0\) with \(\delta_M(M+1)\to\infty\). The terminal tail on the right of (2) tends to zero: insert the fixed vector \(V(t,s)\psi\) and use the strong lower-shift limit, the uniform bound on \(1-Q_M\), and \(Q_M\to1\) strongly. The initial tail also tends to zero. The quantitative third term of (2) tends to zero by the stated growth condition. Therefore
\[
 \boxed{U_{\delta_M,M}(t,s)\psi\longrightarrow V(t,s)\psi
              \quad\text{in Hilbert norm}.}
\]
The same conclusion holds for the identity extension on fixed inputs. Both estimates employ the actual coupled coefficients and the polynomial finite band. For the adjoints on strict intervals the identical argument applies after reversing time, since the reverse generator has the same coercive imaginary shift form and its strong real boundary is established there.

The small-shift and large-shift sufficient conditions describe genuinely different outcomes at a pair where the actual escaping-packet theorem gives positive norm loss. The intermediate scales between these sufficient conditions retain the same weak limit; their fixed-input norm limits remain a question. In particular the estimates do not assert a sharp threshold in the joint cutoff-shift parameter, and real strong convergence in the large-shift regime holds on fixed inputs, with (3) additionally quantifying the operator approximation to the shifted infinite map.

## Replay

The finite fixture uses a time-dependent Hermitian banded polynomial matrix with a positive diagonal quadratic drift. It checks the small-shift norm estimate, the common analytic shift endpoint derivative on fixed tests, the normalized smoothed commutator, and the localization comparison to a larger finite section at three cutoffs. The discrete commutator calculation uses a piecewise linear cutoff, whose Lipschitz estimate suffices for the fixture. The two infinite-dimensional regimes follow from the actual pinned generator estimates and the preceding argument.
