# Conformal vacuum domination of homogeneous tensor noise

Use the exact late coupled radiation branch with the finite repaired signed list of massive scalar fields and a positive massless conformal vacuum sector. Use its fixed fourth-order stress convention and multiply the signed massive covariance by the same positive coefficient \(\epsilon\) as in the semiclassical Friedmann equation. There is a common late open ray and \(\epsilon_*>0\) such that the sum of the two connected homogeneous transverse-traceless (TT) variance densities is strictly positive on every nonzero real compact smooth time test when \(0<\epsilon<\epsilon_*\). This is a homogeneous, zero-external-momentum covariance result. [Exact coupled branch](../massive-friedmann-nonlinear/README.md) · [Isolated negative massive variance](https://github.com/the-omega-institute/trureturing-experiments/pull/3590)

## The conformal norm

Let \(t\) denote conformal time and \(g(t)=a_\epsilon(t)^{-4}h(t)\), extended by zero outside the time support. For a real trace-free polarization \(e\ne0\), the variance density is the common positive Wick factor \(K_e\) times the sum of radial pair norms, with the species weights. For each massive species the radial transform is
\[
 {\mathcal T}_{\epsilon}g(k)=k^3\int g(t)v_{\epsilon,k}(t)^2\,dt .
\]
For a massless conformal scalar the normalized rescaled mode is \(e^{-ikt}/\sqrt{2k}\). In the convention \(\widehat g(\nu)=\int e^{-i\nu t}g(t)\,dt\), Parseval and the reality of \(g\) give
\[
 \|{\mathcal T}_{\rm conf}g\|_{L^2(dk)}^2
 =\frac1{128}\int_0^\infty \nu^4|\widehat g(\nu)|^2d\nu
 =\frac{\pi}{128}\|g''\|_2^2 .
 \tag{1}
\]
The conformal anomaly adds a local mean term in this covariance. The tensor variance uses the centered operator. [Conformal stress covariance on conformally flat spacetimes](https://arxiv.org/abs/1407.3907)

We prove, for each massive species and a fixed \(T\) valid for all sufficiently small \(\epsilon\),
\[
 \|{\mathcal T}_{\epsilon}g\|_{L^2(dk)}
 \le C_m\|g''\|_2,\qquad
 g\in C_c^\infty((T,\infty)).
 \tag{2}
\]
The massive operator is also bounded on these inputs with complex \(g\). The reality condition enters (1). Write \(F_j=t^{j-2}g^{(j)}\) for \(j=0,1,2\). Half-line Hardy inequalities give \(\|F_1\|_2\le2\|F_2\|_2\) and \(\|F_0\|_2\le(2/3)\|F_1\|_2\), by integrating \((t^{-1})'\) and \((t^{-3})'\) against \(|g'|^2\) and \(|g|^2\) and applying Cauchy–Schwarz.

## Bound for the smooth background modes

Use the exact reference oscillator frequency \(W_0=(2|v_0|^2)^{-1}\), so the squared mode is \(e^{-2i\theta_0}/(2W_0)\), where \(\theta_0'=W_0\). Put \(Q_t=t+k\). On the fixed late ray, \(W_0\asymp Q_t\) and \(\partial_t^lW_0=O_l(Q_t t^{-l})\) with the corresponding rescaled radial symbols. The first radial derivative on \(k\asymp K\) is \(\partial_{k/K}W_0\asymp K^2/Q_t\). Higher rescaled radial derivatives are bounded by constants times that scale. These are the square-root estimates on the smooth reference branch, with the exact-frequency correction controlled by the outgoing expansion. [Exact reference symbols and radial phase bounds](../massive-friedmann-ray/README.md#estimate-for-the-transported-stress)

Integrate twice in time, using \((-2iW_0)^{-1}\partial_t\) on the exponential. Each term now acts on \(F_j\) with amplitude \(b_j(t,k)\). Its modulus is at most \(C(k/Q_t)^3\), using \(k^3/(2W_0)\) from the transform and two inverse frequencies from the integrations by parts. Its \(l\)-th time derivative is bounded by \(C_l(k/Q_t)^3t^{-l}\), with the corresponding rescaled radial estimates. We prove the \(L^2(dt)\to L^2(dk)\) bounds for these oscillatory kernels.

Use smooth dyadic radial annuli \(k\asymp K\), with cutoffs \(\psi_K\) normalized by \(\sum_K|\psi_K|^2=1\) on \(k>0\). Split each row by a smooth function of \(t/K\) into a region \(t\gtrsim K\) and a region \(t\lesssim K\). On the first region further localize time to smooth dyadic blocks \(t\asymp S\). Only \(S\gtrsim K\) occur. For a single block, the time-space kernel of the adjoint composed with the operator is an integral over momentum with phase \(2\int_t^s W_0(u,k)du\). On the two time supports its rescaled radial derivative has size comparable to \(K^2|s-t|/S\). Two radial integrations by parts with annular cutoffs give the time kernel estimate
\[
 C K(K/S)^6(1+K^2|s-t|/S)^{-2}.
\]
Schur's bound gives block operator norm \(C(K/S)^{5/2}\). This holds also at \(K<1\), by integrating the displayed upper bound over the entire time line. The positive scalar matrix \((K/S)^{5/2}{\boldsymbol 1}_{K\lesssim S}\) has uniformly bounded row and column sums on dyadic indices. Discrete Schur and the bounded overlap of the time supports sum these blocks in squared radial norm.

For the second region \(t\lesssim K\), use one cutoff in \(t/K\) on the entire annulus and a fixed smooth time cutoff that vanishes for \(t\le T/2\) and equals one for \(t\ge T\). These rows have \(K\gtrsim T\). The same argument now gives \(CK(1+K|s-t|)^{-2}\) for the adjoint-product kernel and a uniform norm of each row. To sum, project its input onto the temporal Fourier band \([cK,CK]\), with fixed constants chosen to include every \(2W_0(t,k)\) on the support. Those bands have bounded overlap. Outside that band the phase in the time Fourier representation is \(\nu t-2\theta_0(t,k)\), with first derivative bounded below in absolute value by \(c'(K+|\nu|)\). Every higher derivative of the phase is \(O_l(K)\) and the amplitude time derivatives are uniformly bounded there, including derivatives of the two cutoffs. Integrating by parts \(N\) times gives the bound \(C_N K(K+|\nu|)^{-N}\), since the time support has length \(O(K)\). The off-band Hilbert–Schmidt norm of the row is \(O(K^{2-N})\), after integrating over the radial annulus and the complementary frequencies. The squares sum over these dyadic \(K\) for \(N>2\). Together with the on-band bound this proves (2) for \(v_0\). This argument uses frequency localization only after taking the two time derivatives of \(g\).

## Uniform passage to the coupled modes

The weighted \(C^3\) norm of \(a_\epsilon-a_0\) is bounded uniformly in small \(\epsilon\) in the exact existence proof. In its notation, at \(\sigma=16\),
\[
 q=U[a_\epsilon]-U[a_0]=O(t^{2-\sigma}),\qquad
 q'=O(t^{1-\sigma}).
\]
Use \(W=(W_0^2+q)^{1/2}\), \(B_0=W_0'/(2W_0)\), \(d=(q'-4B_0q)/(4W^2)\), and the future-normalized amplitudes \(A_k,B_k\). Set \(\Delta\theta=-\int_t^\infty (W-W_0)ds\) so \(\theta=\theta_0+\Delta\theta\). Because \(W+W_0\asymp Q_t\),
\[
 |\partial_t^l\Delta\theta|\le C t^{3-\sigma-l}/Q_t,\qquad 0\le l\le2 .
\]
The first derivative is \(W-W_0\), and differentiating that quotient once needs only \(q'\). The difference between the two leading squared modes, with the background exponential removed, splits as
\[
 a_W=e^{-2i\Delta\theta}\left(\frac1{2W}-\frac1{2W_0}\right),\qquad
 a_\theta=\frac{e^{-2i\Delta\theta}-1}{2W_0}.
\]
Their bounds are \(|\partial_t^l a_W|\le C t^{2-\sigma-l}Q_t^{-3}\) for \(l\le1\) and \(|\partial_t^l a_\theta|\le C t^{3-\sigma-l}Q_t^{-2}\) for \(l\le2\). Apply one background-phase time integration by parts to \(k^3g a_W\) and two to \(k^3g a_\theta\). In terms of the inputs \(F_j\), all resulting kernels are bounded by \(C k^3t^{3-\sigma}Q_t^{-4}\). The square integrates over \(k,t\), with total bound \(C\int_T^\infty t^{5-2\sigma}dt\).

It remains to compare the leading squared mode \(e^{-2i\theta}/(2W)\) to the exact one. The modulus of the error is bounded by \(CQ_t^{-1}(|B_k|+|A_k-1|)\). The second term is bounded in modulus by \(Ct^{4-2\sigma}Q_t^{-4}\) using the Volterra amplitude equations. For the first term we use
\[
 \int_0^\infty k^4 |B_k(t)|^2 dk\ \le C(t^{5-2\sigma}+t^{9-2\sigma}).
 \tag{3}
\]
Here \( |B_k(t)|\le Ct^{2-\sigma}Q_t^{-2}\) gives the \(k\le t\) bound. For \(k\ge t\), expand \(B_k\) once as the integral of \(-d(s)e^{-2i\theta(s)}\), with cubic amplitude error bounded by \(Ct^{6-3\sigma}Q_t^{-6}\). For \(t\le s\le k\), replace \(k^2d\) by \(q'/4\) and the phase relative to \(t\) by \(2k(s-t)\). The amplitude error before integration in \(s\) is \(O(s^{3-\sigma}k^{-2})\) by \(B_0=O(s/k^2)\) and \(W-k=O(s^2/k)\). The phase error is at most \(Cs^3/k\), so integrating the weighted error gives \(Ct^{5-\sigma}/k\). The tails over \(s\ge k\) of the actual and free integrals after the \(k^2\) multiplication are \(O(k^{2-\sigma})\). Plancherel bounds the \(L^2(k\ge t)\) norm of the free comparison by \(C\|q'\|_{L^2(s\ge t)}\). Squaring and integrating the comparison errors gives (3). This estimate needs no derivative of \(q'\).

Use \(F_0=g/t^2\) for the exact mixing error. The squared Hilbert–Schmidt norm of the term containing \(B_k\) is bounded by
\[
 C\int_T^\infty t^4\int_0^\infty k^4|B_k(t)|^2\,dk\,dt
 \le C'\int_T^\infty(t^{9-2\sigma}+t^{13-2\sigma})dt .
\]
The pointwise bound on \(A_k-1\) gives a finite integral by direct rescaling. Every comparison constant uses the fixed reference and the bounded weighted norm of the exact metric perturbation through order three. Combining these estimates with the background bound and Hardy proves (2) uniformly in the coefficient of the coupled solution.

## Positivity at the tied coupling

Let \(C=\sum_i |c_i|C_{m_i}^2\), including the fixed couplings \(\xi_i\) in the constants of (2). For a net positive massless conformal multiplicity \(c_{\rm conf}\), the combined homogeneous variance at the branch coupling is at least
\[
 K_e\left(\frac{c_{\rm conf}\pi}{128}-\epsilon C\right)\|g''\|_2^2 .
\]
Choose \(\epsilon_*\) below the existence threshold and small enough that the bracket is positive. A compactly supported smooth \(g\) has \(\|g''\|_2>0\) if \(g\ne0\). This establishes strict positivity in the homogeneous TT channel. Uniform stability of the covariance in general inhomogeneous scalar or tensor tests remains open.

The real chirps used for the isolated negative massive variance give a concrete example. With fixed smooth complex \(f\), \(x=\log(t/T)\), and \(\mu=mA\), those chirps have \(g_T=(2\mu+O(t^{-4}))(f(x)e^{i\mu t^2}+\overline{f(x)}e^{-i\mu t^2})\). Their conformal norm satisfies
\[
 T^{-5}\|g_T''\|_2^2 \longrightarrow
 128\mu^6\int_1^{e^\ell}r^4|f(\log r)|^2\,dr .
\]
Two time derivatives produce \(-8\mu^3t^2\) on each carrier at leading order. The error in \(L^2\) is \(O(T^{1/2})\) and the oscillatory cross term after scaling tends to zero by time integration by parts on the compact envelope. The isolated massive variance for those same tests is of order \(T^{-6}\). The uniform comparison above applies to all compact homogeneous time tests on the fixed ray.

## Replay

Run `python3 ch39-conformal-tt-domination.py`. It checks the conformal chirp limit with an exactly differentiated real test and the radial Hilbert–Schmidt comparison scaling in separate rational integrals.
