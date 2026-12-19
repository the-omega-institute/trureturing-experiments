# Trace positivity on logarithmically growing proper-time windows

Fix a cubic-corrected finite list and an exact smooth coupled expanding late branch. For a time \(T\) on this branch there is a constant \(\gamma>0\), depending on the fixed list, such that every real homogeneous trace test supported in a window starting at \(T\) and of proper duration at most \(\gamma\log(T/T_{\rm ref})\) has strictly positive variance unless it vanishes. Here \(T_{\rm ref}>0\) is a fixed reference conformal time and \(T\) is sufficiently large. [Fixed-window comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/3615) · [Cubic moment correction](../curved-trace-cubic-correction/README.md)

## Dependence of the comparison on window length

Use \(A_T=a(T)\), stretched time \(\tau=A_T(t-T)\), radial momentum \(q=k/A_T\), and \(b_T(\tau)=a(t)/A_T\). As in the fixed-window comparison, write \(a^{-4}h(t)=G(\tau)\) and divide the variance by \(A_T^3\). Denote the resulting compressed operator on \(J=[0,\ell]\) by \(C_T\), and the corresponding flat compression by \(C_{\rm flat}\). For \(\ell\le c\log(T/T_{\rm ref})\) with any fixed \(c\), the operator bound is
\[
 \|C_T-C_{\rm flat}\|\le C T^{-2}(1+\ell)^3 .
 \tag{1}
\]
The constant is uniform in \(\ell\) and \(T\) in this range. The powers of \(T\) use fixed units for conformal time.

Use a unit-width extension of the time interval and cutoffs with uniformly bounded derivatives. Put \(D_T=T^{-2}(1+\ell)\). The late metric symbol bounds give \(b_T-1=O(D_T)\), with each fixed positive-order derivative bounded by \(O(T^{-2})\). For a sufficiently high fixed adiabatic trial the scaled frequency differs from \(E(q)=\sqrt{m^2+q^2}\) by \(O(D_T\langle q\rangle^{-1})\), with the corresponding bounds on the time derivatives, momentum derivatives, and finite symbol coefficients used in the midpoint reduction. This follows from square-root subtraction and the frequency recursion, since the scaled potential differs from \(m^2\) by \(O(D_T)\) in those norms. The contributing times all satisfy \(t\asymp T\).

On bounded \(q\), the trial amplitude differs from its flat value by \(O(D_T)\). The pair phase difference is \(O(|r|D_T)\) at lag \(r\), by integration of the frequency. The kernel difference is therefore \(O(D_T(1+|r|))\) on this momentum range. Integrating the bound in either time slot gives operator norm \(O(D_T(1+\ell)^2)\) by Schur's estimate. The exact-to-trial error at all momenta has relative bounds \(O(T^{-14}\langle q\rangle^{-7})\) in the first two jets from a fixed trial of sufficiently high order, using the oscillator equation for the second derivative. The trace row has order one in \(q\). After inserting the radial measure, the pair kernel error is bounded pointwise by \(C T^{-14}\int_0^\infty\langle q\rangle^{-3}dq\), which contributes \(O(\ell T^{-14})\) in operator norm.

For large \(q\), express the averaged pair frequency as \(2\int_{-1/2}^{1/2}W_T(\tau+ur,q)\,du\). Each lag derivative yields only a bounded power of \(u\). The inverse momentum-frequency maps and the amplitudes in the two kernels differ by \(O(D_T)\) in the finite symbol seminorms of order four. The frequency cutoff can be chosen the same for both, fixed and above the bounded-momentum thresholds. Near zero lag use a fixed cutoff supported in \(|r|\le2\), equal to one on \(|r|\le1\). Taylor expansion in lag through degree four and five frequency integrations by parts on its remainder give a difference amplitude of order \(-1\) with seminorm \(O(D_T)\). The lag Fourier transform and Plancherel give a Hilbert–Schmidt bound \(O(D_T\sqrt{1+\ell})\), since the midpoint support has length \(O(1+\ell)\). Outside the local lag cutoff, six integrations by parts in frequency give a difference kernel bounded by \(C D_T |r|^{-6}\) and hence an \(O(D_T)\) Schur bound. The same estimate handles the off-diagonal errors when removing the lag cutoff from the diagonal polynomial terms. The positive orders of those polynomials vanish after the cubic correction. At order zero the multiplication coefficient differs from the flat constant by \(O(D_T)\). Summing gives (1). [Lag reduction and constant coefficient](../corrected-trace-local-index/README.md)

## Spectral leakage and positivity

The flat multiplier \(p_{\rm flat}\) is nonnegative and tends to a positive constant at large angular frequency. Fix \(B>0\) and \(p_*>0\) with \(p_{\rm flat}(\omega)\ge p_*\) for \(|\omega|\ge B\). Nazarov's time-frequency inequality gives universal constants \(C_1,C_2>0\) such that for a real \(G\) supported in \(J\),
\[
 \int_{|\omega|>B}|\widehat G(\omega)|^2\,\frac{d\omega}{2\pi}
 \ge C_1 e^{-C_2(B/\pi)\ell}\|G\|_2^2 .
\]
In the Fourier convention with a \(2\pi\) in the exponent the frequency band has length \(B/\pi\), and the time leakage term vanishes on the supported tests. Set \(C_B=C_2 B/\pi\). The flat coercive lower bound is \(c_0e^{-C_B\ell}\|G\|_2^2\) with \(c_0=p_* C_1>0\). Equation (1) then gives the exact lower bound \((c_0/2)e^{-C_B\ell}\|G\|_2^2\), uniformly for \(\ell\le\gamma\log(T/T_{\rm ref})\) whenever \(C_B\gamma<2\) and \(T\) is sufficiently late. The factor \(T^{-2+C_B\gamma}(1+\log(T/T_{\rm ref}))^3\) tends to zero. [Nazarov's uncertainty inequality](https://www.mathnet.ru/eng/aa397)

On the expanding branch \(b_T\ge1\) to the future of \(T\), so stretched duration is bounded by proper duration. Returning to the unscaled test gives
\[
 \mathcal V(a^4g)\ \ge\ (c_0/2)e^{-C_B\ell}a(T)^4\|g\|_2^2 .
\]
The argument addresses real, zero-spatial-momentum tests and allows the envelope to vary with the window. The status of positivity on arbitrary late supports for the lifted-threshold corrected list remains open.

## Replay

The companion checks the length dependence for a bounded-momentum kernel with a variable phase and verifies the comparison of the polynomial error with an exponential leakage lower bound on a logarithmic scale. The proof uses the exact scaled modes and Nazarov's inequality.
