# A strong unitary endpoint before the first standing-wave radiation threshold

The frozen one-standing-mode radiation quartic has multiple strong-resolvent cluster points as its first critical ratio \(X_1\) is approached from below. Here we study the actual time-dependent subcritical family. Under a smooth transverse increasing volume path, its propagator has a strong unitary endpoint. The argument uses a positive anisotropic energy whose commutator cost is integrable near the loss of ellipticity. [Frozen domain and norm-resolvent obstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/f0bcd7a5004fb5a7d29912d2f316421092b91342/experiments/quantum-geometry/radiation-norm-resolvent-threshold/README.md) · [Fourth-order turning phases](https://github.com/the-omega-institute/trureturing-experiments/pull/2441)

## Time-dependent family and anisotropic energy

Work in the common oscillator representation \(L^2(\mathbb R,dq)\), with \(D=-i\partial_q\) and \(W=1+\mathcal N\), where \(\mathcal N\) is the oscillator number operator. Let \(t<t_c\) be the time parameter and assume the canonical normalization and positive free frequency are smooth at \(t_c\), with the quartic coupling nonzero. Assume \(X(t)\uparrow X_1\) transversely with positive derivative. A smooth oscillator rotation along the stationary quartic direction implements the normal form of the preceding frozen analysis. The time-dependent rotation contributes a smooth quadratic term to the actual generator. It commutes with \(\mathcal N\), as do the rotation unitaries.

Write the rotated generator as the Weyl polynomial

\[
 H(t)=\operatorname{Op}_W\left(-\epsilon(t)q^4+a(t)q^2\xi^2+b(t)q\xi^3+c(t)\xi^4+d(t)q^2+e(t)q\xi+f(t)\xi^2+g(t)\right).
\]

All coefficients are smooth to the endpoint. The simple stationary-value crossing gives \(\epsilon(t)>0\), \(\epsilon'(t)\le0\) in a left neighborhood, and \(\epsilon(t)\asymp t_c-t\). At the endpoint the mixed binary form is negative definite, with \(a,c<0\), \(b^2-4ac<0\). These strict inequalities persist nearby. For example on the flat expanding radiation reference in conformal time \(a=a_{\rm rad}t\), \(X=N_{\rm wave}^2t^2\), so the crossing is transverse at its positive critical time.

On each compact strictly subcritical interval the self-adjoint realizations have the common domain \(D(W^2)\) by the elliptic graph estimate. The generators vary continuously differentiably as operators from that domain with its graph norm to the Hilbert space. The common-domain evolution theorem for self-adjoint operators with graph-smooth generators gives the unitary propagator \(U(t,s)\) there, preserving the domain and graph continuity. One can apply the theorem to the stable skew-adjoint family \(-iH(t)\). The compatible propagators on compact subintervals are the subcritical evolution used below.

Define, with fixed sufficiently large positive numbers \(L,C_0\),

\[
 K(t)=-H(t)+Lq^2+C_0I,
\]
\[
 E_t(\psi)=\epsilon(t)\|q^2\psi\|^2+\|qD\psi\|^2+\|D^2\psi\|^2+
                         \|q\psi\|^2+\|\psi\|^2 .
\]

Uniformly near the endpoint, the quadratic form of \(K(t)\) is comparable to \(E_t\) above and below by strictly positive constants. To see this, the exact Weyl identities on Schwartz functions give

\[
 \begin{aligned}
 \langle\operatorname{Op}_W(q^2\xi^2)\rangle&=\|qD\psi\|^2-\tfrac12\|\psi\|^2,\\
 \langle\operatorname{Op}_W(q\xi^3)\rangle&=\operatorname{Re}\langle qD\psi,D^2\psi\rangle,\\
 \langle\operatorname{Op}_W(q\xi)\rangle&=\operatorname{Re}\langle q\psi,D\psi\rangle.
 \end{aligned}
\]

The strict positive definiteness of the matrix with entries \(-a,-b/2,-c\) controls the middle terms by \(\|qD\psi\|^2+\|D^2\psi\|^2\). The lower terms are absorbed using \(\|D\psi\|^2\le \delta\|D^2\psi\|^2+C_\delta\|\psi\|^2\), followed by choosing \(L,C_0\) large. Finite Hermite functions are dense in \(D(W^2)\), so the estimates hold there.

The same exact forms and bounded derivatives of the coefficients show

\[
 \langle\psi,K'(t)\psi\rangle\le C E_t(\psi).
\]

The only term whose relative bound could deteriorate is \(\epsilon'(t)\|q^2\psi\|^2\), which is nonpositive.

## Integrable commutator estimate

Since \(q^2\) is quadratic, the Weyl commutator with it equals the classical Poisson expression exactly. The form of \(i[H,q^2]\) has symbol

\[
 2q\partial_\xi P=4a q^3\xi+6b q^2\xi^2+8c q\xi^3+2e q^2+4f q\xi ,
\]

where \(P\) is the full Weyl polynomial. The additional Weyl form is \(\langle\operatorname{Op}_W(q^3\xi)\rangle=\operatorname{Re}\langle q^2\psi,qD\psi\rangle\). All terms except this one are bounded by \(C E_t\). Its form is bounded by \(C\epsilon^{-1/2}E_t\) through the two factors in the energy. Thus

\[
 |\langle i[H,q^2]\rangle|\le C(1+\epsilon^{-1/2})E_t .
\]

The expectation of this commutator on \(D(W^2)\) means the mixed form involving \(H\psi\) and \(q^2\psi\). Both are in the Hilbert space. The exact identity extends from the finite Hermite core by graph density and requires no second application of \(H\).

For initial data in the common domain let \(\psi(t)=U(t,s)\psi_s\). On each compact subcritical interval the orbit is graph-continuous and strongly differentiable in the Hilbert space. For the derivative of \(\langle\psi,K\psi\rangle\), split the difference quotients into the operator derivative (as a map on the graph domain) and the vector increments. Graph continuity gives \(K(t)(\psi(t+h)-\psi(t))\to0\), and the vector difference quotient converges to \(-iH(t)\psi(t)\) in the Hilbert space. These facts justify

\[
 \frac d{dt}\langle K\rangle=\langle K'\rangle+2\operatorname{Re}\langle -iH\psi,K\psi\rangle
                           =\langle K'\rangle+L\langle i[H,q^2]\rangle .
\]

The \(-H\) and identity terms in \(K\) cancel in the real part. The form comparison yields a differential inequality

\[
 \frac d{dt}\langle K\rangle\le C(1+\epsilon(t)^{-1/2})\langle K\rangle .
\]

The coefficient is integrable through \(t_c\) because of the transverse crossing. Gronwall's inequality gives \(\sup_{t<t_c}\langle K(t)\rangle<\infty\) near the endpoint for each common-domain initial datum. In particular, both \(\|q\psi(t)\|\) and \(\|D^2\psi(t)\|\) are uniformly bounded, hence \(\langle(1+\mathcal N)\rangle\le C_{\psi_s}\). For the number projection \(P_R\) onto levels through \(R\),

\[
 \|(1-P_R)\psi(t)\|^2\le \frac{C_{\psi_s}}{R+1}.
\]

This prevents occupation escape.

## Forward and inverse endpoint limits

For every fixed finite Hermite \(\phi\), the inverse-endpoint derivative \(\partial_t U(s,t)\phi=iU(s,t)H(t)\phi\) has bounded Hilbert norm near \(t_c\) because the finite-band coefficients are smooth. Therefore \(U(s,t)\) converges strongly on a dense set, and the norm-one bound extends it to all vectors. Its limit \(V\) is an isometry. The forward operators have weak limit \(V^*\), by adjointness.

For common-domain initial vectors the uniform occupation estimate gives precompactness in Hilbert norm: finite-dimensional projections are precompact and their tails vanish uniformly. Every strong cluster point of the forward orbit equals its weak limit \(V^*\psi_s\). Thus forward strong convergence holds on the dense domain and then on all vectors by the norm-one bound. The strong limits are inverse to one another, using uniform norm bounds to pass to limits in both products \(U(t,s)U(s,t)\) and \(U(s,t)U(t,s)\). The endpoint transport is unitary. Transforming back by the strongly converging rotation and its adjoint preserves this conclusion.

For a general family for which only the inverse limit is known, there is an exact diagnostic. If \(U(s,t)\to V\) strongly, then for every \(\psi\)

\[
 \lim_{R\to\infty}\limsup_{t\uparrow t_c}\|(1-P_R)U(t,s)\psi\|^2
  =\|\psi\|^2-\|V^*\psi\|^2
  =\|(I-VV^*)\psi\|^2.
\]

Indeed the finite-rank projection of the weakly convergent forward vectors converges in norm and their full norms are constant. The endpoint is unitary exactly when this escape quantity vanishes for all vectors. The anisotropic energy estimate proves this for the actual subcritical radiation family.

The result gives the one-sided endpoint of the nonautonomous evolution. A compatible right-side time-dependent extension and propagation for the retained interacting model remain open.

## A finite-band counterexample to a generic endpoint criterion

Let \((e_n)_{n\ge0}\) be a Hilbert basis and choose a nonnegative smooth pulse \(\varphi\) compactly supported in \((0,1)\) with integral one. Define

\[
 \ell_n=\frac{\pi}{2(n+1)^2},\quad t_n=\sum_{j<n}\ell_j,\quad
 T=\sum_{n\ge0}\ell_n=\pi^3/12 .
\]

On the interval \((t_n,t_n+\ell_n)\) take the bounded self-adjoint generator

\[
 H(t)=(n+1)^2\varphi((t-t_n)/\ell_n)
       (|e_n\rangle\langle e_{n+1}|+|e_{n+1}\rangle\langle e_n|).
\]

Set it to zero at the joining times and at \(T\). The path acts smoothly on each finite-core vector through \(T\), since each such vector is annihilated by all sufficiently late pulses. The bandwidth is one and the matrix entries obey the quartic-size bound \(C(n+1)^2\). Instantaneous generators converge strongly resolvent to the zero operator, since they converge on the finite core of zero and their resolvents have the uniform nonreal bound.

Each completed pulse is \(-i\) times the swap on its pair and identity on the complement. Thus

\[
 U(t_{n+1},0)e_0=(-i)^{n+1}e_{n+1},\qquad
 U(0,t)e_j\longrightarrow i e_{j+1}\quad(j\ge0).
\]

The backward limit is \(i\) times the unilateral shift, an isometry with proper range. The forward vacuum escapes in occupation and has no strong limit. This example respects finite-core smoothness and polynomial-size band entries. The actual radiation energy estimate uses the more specific polynomial structure of its generator.

## Replay

The standard-library replay verifies the relevant Weyl forms via exact Gaussian-polynomial moments, calculates the quadratic commutator coefficients and checks the completed swap permutations and phases. The compactness and differential inequality are the analytic proof above.
