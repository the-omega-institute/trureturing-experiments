# Transverse spacetime closure for all smooth trace labels

A regular Gaussian representation of the trace fields allows the finite trace construction to extend to all smooth spatial labels with one fixed interior temporal window. The transverse corrected Fock representation is the same for every label. One self-adjoint generator produces an exactly strongly commuting family of conjugated trace momenta. Their first variation is the prescribed spacetime-smeared transverse quadratic block. [Research issue #2095](https://github.com/the-omega-institute/trureturing-experiments/issues/2095) · [Finite trace construction](https://github.com/the-omega-institute/trureturing-experiments/pull/2101) · [Corrected spacetime pair calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2096)

## Uniform dependence on the Fourier profile

Fix a real temporal window \(\chi\in C_c^\infty((\eta_0,\eta_1))\). Use positive conformal species speeds and one common high-mode transverse sector on the expanding marked \(2\pi\)-torus. Quantize that sector in the corrected initial Gaussian. For a real spatial profile \(f\), write \(H(f)\) for the vacuum-normal-ordered quadratic with spacetime test \(\chi(\eta)f(x)\). We use \(\hbar=1\).

The signed quadratic construction extends from smooth profiles to the weighted Fourier space
\[
 \mathcal X=\left\{f:\ \|f\|_{\mathcal X}
             =\sum_{t\in\mathbb Z^3}\langle t\rangle^3|\widehat f(t)|<\infty,\quad
              \widehat f(-t)=\overline{\widehat f(t)}\right\}.
\]
To check the finite spatial regularity required, write \(k,j\) for the transported number labels, \(r=\langle k\rangle\), \(s=\langle j\rangle\), \(t=k-j\). The number block is bounded entrywise by \(C\sqrt{rs}\,|\widehat f(t)|\) after the reference oscillator scaling. Every local kinetic term contributes \(\sqrt{rs}\), each curl contributes one momentum factor compensated by a position scaling \(r^{-1/2}\) or \(s^{-1/2}\), and the fixed lower-order terms obey the same upper bound. Homogeneous matching, time transport and the initial correction all act boundedly and mode by mode in these scaled coordinates. Thus the number bound is at most \(C r\langle t\rangle^{1/2}|\widehat f(t)|\). Its cutoff commutator adds at most one further transfer power. Both bounds suffice for the Schur estimates and the adjoint graph argument.

For the pair block the corrected spacetime proof gives the more precise bound
\[
 \|B_f(k,j)\|\le C|\widehat f(t)|\,\frac{\langle t\rangle^3}{r^2}.
\]
Indeed for \(|t|\le |k|/2\), the difference between the curl overlap and \(|k||j|\) times the ordinary overlap is \(O(|t|^2)\). Ordinary homogeneous pairs cancel at equal radii. The leading changes of their matched frames and bounded affine terms contribute \(O((1+|t|)/r)\) to the local pair block. Both estimates and their time derivatives are uniform. The first mixed-mode Sylvester integration gains \(1/r\) in the time-averaged result. The other leading contribution contains one terminal \(K=O(r^{-2})\) times an order-\(r\) number entry and gains the same factor. The order-\(r^{-3}\) propagation error multiplies at most an order-\(r\) local entry. These are exactly the terms in the corrected spacetime pair calculation, and give a bound \(C\langle t\rangle^2/r^2\) in this region. In the far region \(|t|>|k|/2\), both \(r,s\) are \(O(\langle t\rangle)\). The unexpanded scaled matrix is bounded by \(C\langle t\rangle|\widehat f(t)|\), which is at most the displayed majorant after a change of constant.

The pair is Hilbert–Schmidt, since the squared radial weight is summable and the \(\ell^1\) norm in \(\mathcal X\) controls the weighted \(\ell^2\) sum over \(t\). The number, its cutoff commutator, and the pair estimates apply by finite Fourier approximation to all of \(\mathcal X\). The adjoint graph arguments of the finite trace construction therefore give a self-adjoint \(H(f)\) for any real \(f\in\mathcal X\). The finite Fourier, finite-particle Fock domain is a common operator core, on which the action is linear and continuous from \(\mathcal X\) to the norm of the output on each fixed vector. Strong resolvent continuity follows from that same core. With simultaneous profile and transverse cutoffs tending to the identity, the same argument gives strong resolvent convergence when the profiles converge in \(\mathcal X\).

## A regular Gaussian trace representation

Use a real orthonormal Fourier basis for trace functions on the torus, with constant, cosine and sine modes. Write \(e_a\) for the basis functions and \(k_a\in\mathbb Z^3\) for their respective frequency labels. Let \(\gamma\) be the independent centered Gaussian product on their amplitudes \(q_a\), with variances
\[
 \sigma_a^2=\langle k_a\rangle^{-2s_0},\qquad s_0>6 .
\]
The weighted sum \(\sum_a\langle k_a\rangle^3 |q_a|\) has finite expectation, since the standard deviations contribute \(\langle k_a\rangle^{-s_0}\) and the number of modes in a radial shell is \(O((1+|k|)^2)\). The sum is also finite in \(L^2(\gamma)\) by Minkowski's inequality. The cosine and sine basis contributes fixed normalization factors and at most two Fourier coefficients per real basis vector. Thus \(q\mapsto f_q=\sum_a q_a e_a\) takes values in \(\mathcal X\) almost surely, with finite \(L^2\) norm there, and its finite trace truncations tend to \(f_q\) in \(\mathcal X\) by absolute convergence.

The Cameron–Martin directions of this product are the \(v\) with \(\sum_a v_a^2/\sigma_a^2<\infty\). Every smooth real spatial label belongs to that space, and also has \(\sum_a\langle k_a\rangle^3|v_a|<\infty\). On \(\mathcal H=L^2(\gamma;\mathcal F)\), with the corrected transverse Fock fiber \(\mathcal F\), use the trace translations
\[
 (T_v\psi)(q)=
    \exp\!\left[-\tfrac12\sum_a v_a q_a/\sigma_a^2
               -\tfrac14\sum_a v_a^2/\sigma_a^2\right]\psi(q+v).
\]
The Gaussian pairing in the exponent converges in \(L^2(\gamma)\) and almost surely. The density change is the Cameron–Martin formula, or follows by taking limits of the finite-coordinate Gaussian density ratios. It makes \(T_v\) unitary. Its multiplicative identity gives \(T_vT_w=T_{v+w}\), and it is strongly continuous in each direction parameter, by the finite-coordinate approximations on bounded cylindrical functions and the Gaussian \(L^2\) density identity. Therefore \(T_{\tau v}=e^{i\tau P(v)}\) gives self-adjoint strongly commuting trace momenta \(P(v)\) for all smooth spatial labels. This recovers the finite-coordinate momentum formula after the usual Gaussian density change. [Gaussian translation formula](https://doi.org/10.2307/1969276)

## A single generator and the cutoff comparison

The map \(q\mapsto f_q\in\mathcal X\) is measurable as the almost-sure limit of its Fourier partial sums. Hence \(q\mapsto e^{-i\epsilon H(f_q)}\) is strongly measurable by the resolvent continuity and defines a direct-integral unitary \(U_\epsilon\) on \(\mathcal H\). The group is strongly continuous by dominated convergence in \(q\). Its self-adjoint generator \(G\) acts as \(H(f_q)\) on bounded cylindrical trace functions times algebraic Fock vectors, because the latter action is bounded on each fixed vector by \(C\|f_q\|_\mathcal X\) and this norm is in \(L^2(\gamma)\).

For a smooth direction \(v\), the Gaussian density ratio and \(f_{q+v}=f_q+f_v\) show that the image of a bounded cylindrical trace vector under \(T_v\) is also in \(\operatorname{Dom}G\). This follows either from shifted Gaussian moments or by changing variables in the \(L^2\) integral, using the unitarity of \(T_v\) and the shifted linear bound. Thus on this dense domain
\[
 [G,T_v]\psi=-H(f_v)T_v\psi,\qquad
 \left.\frac{d}{d\epsilon}U_\epsilon T_v U_\epsilon^*\psi\right|_{\epsilon=0}
       =iH(f_v)T_v\psi .
\]
This identifies the same transverse first correction for every smooth label, including signed profiles. Define \(C_\epsilon(v)=U_\epsilon P(v)U_\epsilon^*\). The bounded groups generated by these operators comprise the same abelian translation representation conjugated by one unitary, so all the \(C_\epsilon(v)\) strongly commute.

Let trace and transverse cutoffs exhaust their modes. For almost every \(q\) the trace-truncated \(f_q\) converges in \(\mathcal X\), and the finite transverse compression converges on each common Fock core vector. Therefore the cutoff fiber unitaries converge strongly for each \(q\) and \(\epsilon\), and dominated convergence gives the strong limit on the trace–Fock Hilbert space. The conjugated Weyl translations and momenta converge strongly and in strong resolvent sense, respectively. One may also truncate each smooth direction \(v\) first, since the Cameron–Martin norm of its discarded tail tends to zero. Normalized finite-cylinder group averaging can be transported by the same unitary from the linear trace representation whenever it is defined there.

The choice \(s_0>6\) is a sufficient regularity condition for this construction. The Gaussian fixes a representation, and the common temporal window and transverse quadratic correction fix the modeled constraints. The higher terms are generated by conjugation. The full nonlinear local density, its other coupled canonical fields and the selection of physical states remain open.

## Replay

    python3 -B ch39-spacetime-continuum-traces.py

The replay checks a weighted Gaussian Fourier-tail bound and the exact finite-coordinate translation cocycle in two rational directions, then tests how the first correction depends on a translated profile. These controls accompany the infinite-product and operator arguments.
