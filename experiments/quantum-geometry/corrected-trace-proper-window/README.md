# Trace positivity on fixed proper-duration windows

Fix a finite massive list from the cubic trace correction on its smooth expanding late radiation branch. For every prescribed finite proper duration \(L>0\), the exact signed homogeneous trace covariance, including the conformal vacuum contribution, has a strictly positive lower bound on all real tests supported in any one window of duration at most \(L\) sufficiently late on that branch. The lower bound uses the \(L^2\) norm of the rescaled test in the local time coordinate below. [Cubic correction and high-carrier coefficient](../curved-trace-cubic-correction/README.md) · [Localized covariance reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/3613)

## Scaling of the covariance

Let \(T\) be an observation conformal time, \(A_T=a(T)\), \(\tau=A_T(t-T)\), \(b_T(\tau)=a(t)/A_T\), and \(q=k/A_T\). On a fixed compact \(\tau\) interval, \(b_T=1+O(T^{-2})\) and its derivatives of every fixed positive order are \(O(T^{-2})\). These estimates follow from the smooth symbol bounds on the late branch. Primes in the scaled variables denote \(\tau\) derivatives. Write \(H_T=b_T'/b_T\), \(X_T=b_T''/b_T\), and \(V_T(\tau,q)=\sqrt{A_T}\,v(t,A_Tq)\). The scaled oscillator potential is \(m^2b_T^2+\alpha X_T\), where \(\alpha=6\xi-1\). Its trace pair row is
\[
 D_T=m^2 b_T^2 V_T^2
           +\frac{\alpha}{2}\bigl((V_T^2)''-(2H_TV_T^2)'\bigr).
\]
The original trace row is \(A_TD_T\). With \(g(t)=a(t)^{-4}h(t)=G(\tau)\), the time integral of the pair row is unchanged by this rescaling, and \(k^2dk=A_T^3q^2dq\). Thus the normalized quadratic form is
\[
 C_T[G]=A_T^{-3}\mathcal V(h)
       =\frac{\epsilon\hbar^2}{\pi^2}
           \sum_i c_i\int_0^\infty q^2\left|\int G D_{T,i}\,d\tau\right|^2 dq.
\]
For the conformal massless vacuum the centered trace vanishes. One may equivalently use unitary time dilation \(g=A_T^{1/2}G\) and divide the original covariance by \(A_T^4\).

## Operator norm limit on bounded scaled intervals

Fix a compact interval \(J\) in \(\tau\), with a slightly larger fixed compact interval to carry smooth cutoffs. For every species let \(E(q)=\sqrt{m^2+q^2}\). On the enlarged interval the high-order trial frequencies divided by \(A_T\) converge to \(E\). Their difference is \(O(T^{-2}\langle q\rangle^{-1})\), with the same estimate after fixed \(\tau\) derivatives and the corresponding symbol estimates after momentum derivatives. Here \(\langle q\rangle=(1+q^2)^{1/2}\). Indeed the coefficients \(m^2b_T^2+\alpha X_T\) differ from \(m^2\) by \(O(T^{-2})\) in each fixed \(C^n\) norm. The square root and the finite adiabatic recursion give the stated bounds, also for the finite inverse-momentum expansion and its remainder.

The normalized exact mode first jets compare to the scaled trial first jets, up to constant phase, with relative error \(O([T^2\langle q\rangle]^{-2n-1})\) at trial order \(2n\). This is the outgoing Volterra estimate on the physical ray, since \(t(t+k)\asymp T^2\langle q\rangle\) on the entire fixed scaled interval. The same estimate applies at bounded \(q\), including \(q=0\), since the mass is positive and the ray can start late enough for any fixed trial order. Use the oscillator equation to compare the second jets needed in \(D_T\). Choosing \(n\) large makes the difference of the exact and trial pair kernels absolutely integrable in \(q\), with an \(O(T^{-2})\) Hilbert–Schmidt bound on \(J^2\). The phases may be set to zero at \(\tau=0\), since only products with one conjugate enter the kernel. The bounded-\(q\) trial kernel therefore converges uniformly to its flat value at rate \(O(T^{-2})\).

For large \(q\), apply the averaged pair frequency change of variables to the trial kernel. The inverse coordinate, the amplitude of order four and its classical coefficients converge to their flat counterparts at rate \(O(T^{-2})\) in each of the finitely many symbol estimates used in the lag reduction. To verify the inverse estimate, use \(\partial_q\omega=2+O(q^{-2})\) on the common high-frequency region. All scaled potentials and their derivatives in that region stay in a fixed compact range around the flat data. Smooth inversion and the inverse-momentum recursion then preserve the \(O(T^{-2})\) bound for the differences. The transition cutoff at bounded frequency is a smooth contribution with the same kernel convergence.

The lag Taylor transfers through degree four give a continuous linear estimate from these amplitude seminorms to each transferred coefficient and to the Hilbert–Schmidt remainder. For the remainder, five frequency derivatives reduce the lag Taylor error to a symbol bounded by \(C T^{-2}\langle\omega\rangle^{-1}\), with compact midpoint and lag support and the same estimates after lag derivatives. The Fourier transform in the lag followed by convolution therefore has an \(L^2\) bound \(O(T^{-2})\). The off-diagonal smooth errors obey the same bound by repeated integration by parts. All positive-frequency orders above zero disappear for both operators on \(J\) by the cubic-corrected high-carrier formula, applied in the scaled variables. At order zero the coefficient of multiplication is
\[
 p_T=\frac{\epsilon\hbar^2}{8\pi}
        \bigl(b_T^4 M_0-b_T^2 X_T M_1-X_T^2 M_2/2\bigr).
\]
It converges uniformly to the flat constant \(\epsilon\hbar^2 M_0/(8\pi)\). We conclude that \(\|C_T-C_{\rm flat}\|_{\rm op}=O_J(T^{-2})\), with both operators compressed to \(L^2(J;\mathbb R)\). The comparison constant may depend on the fixed list and its fixed coupling.

## Positive lower bound on the flat compression

In flat space \(V=e^{-iE\tau}/\sqrt{2E}\). At positive pair frequency \(\omega=2E\), the radial measure times the squared trace row is
\[
 q^2 dq\left|\frac{m^2-2\alpha E^2}{2E}\right|^2
  =\frac1{128}(4m^2-2\alpha\omega^2)^2
       \sqrt{1-4m^2/\omega^2}\,d\omega .
\]
Fold the positive-frequency form onto the full axis for real \(G\). With Fourier measure \(d\omega/(2\pi)\), the multiplier is \(\epsilon\hbar^2 U(\omega^2)/(128\pi)\), where \(U\) is the signed flat scalar numerator. It is nonnegative and tends to \(16M_0>0\) before the common prefactor. In particular the multiplier is bounded below by some \(c_0>0\) on \(|\omega|\ge B\) for a finite \(B\).

The band projection to \([-B,B]\), compressed to \(J\), is a positive compact contraction. Its kernel is square integrable on \(J^2\) since the frequency band is finite. Its norm is strictly below one. If its norm were one, a corresponding unit eigenvector would be both time supported and band limited. The Fourier transform of the compactly supported \(L^2\) vector is entire and cannot vanish on the open complement of the band without vanishing identically. Hence
\[
 C_{\rm flat}[G]\ \ge\ c_0(1-\|P_{J,B}\|)\|G\|_2^2 .
\]
By operator-norm convergence \(C_T[G]\) has at least half this lower bound for sufficiently late \(T\). This includes every smooth real test of the prescribed support and extends to \(L^2(J;\mathbb R)\).

Proper time satisfies \(d s=b_T\,d\tau\), so a window of fixed proper duration at most \(L\), starting at \(T\), lies in \(0\le\tau\le 2L\) for all sufficiently late \(T\). Use that fixed \(J\) in the bound. The onset time depends on \(L\) and on the fixed corrected list. Negative witnesses with windows whose proper durations increase down the ray remain compatible with this result. [Time and frequency concentration](https://doi.org/10.1002/j.1538-7305.1961.tb03977.x)

## Replay

The companion checks the flat mode Jacobian and the frequency concentration estimate in a finite window. The operator-norm comparison uses the exact modes and the kernel estimates above.
