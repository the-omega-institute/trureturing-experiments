# Local trace coercivity after the cubic correction

Fix a corrected finite massive list and its exact smooth coupled late branch. Use the same connected homogeneous trace covariance, including the positive conformal sector, and set \(g=a^{-4}h\) for a real time smear \(h\). On a compact interior interval \(J\), the quadratic form in \(g\) extends to a bounded self-adjoint operator on \(L^2(J;\mathbb R)\). It is multiplication by an explicit function plus an operator with a square-integrable kernel. On any sufficiently late compact interval the multiplication coefficient has a strictly positive minimum. The negative index there is finite, and every sufficiently short subinterval has a strictly positive uniform lower bound for its supported tests. [Cubic cancellation and high-carrier coefficient](../curved-trace-cubic-correction/README.md) · [Negative tests on broader windows](../corrected-trace-threshold/README.md)

## Exact pair kernel

Use conformal time \(t\), \(X=a''/a\), \(\mathcal H=a'/a\), and the matched signed moments of the cubic correction. For a species with mass \(m\) and \(\alpha=6\xi-1\), the homogeneous amplitude, up to an overall sign, is the integral of \(g(t)D(t,k)\), with
\[
 D=m^2a^2 v_k^2+\frac{\alpha}{2}\bigl((v_k^2)''-(2\mathcal H v_k^2)'\bigr).
\]
This is the trace row obtained by transferring the derivatives of \(g\) to the squared mode. The radial norm uses \(k^2dk\), and the covariance is the real part of the summed pair kernel with weights \(\epsilon\hbar^2 c_i/\pi^2\). The conformal trace is a local multiple of the identity, with zero centered covariance.

Localize both time slots with a real smooth compact cutoff equal to one on a neighborhood of \(J\), supported inside the smooth ray. Bounded momentum gives a continuous kernel on this support. At large momentum, replace each exact mode by a sufficiently high outgoing adiabatic trial. The exact-to-trial difference in the first two jets decays to any prescribed inverse power on the compact time support by taking the trial to high enough finite order. The second derivative is controlled by the oscillator identity and the trial residual. After multiplication against the other trace row, whose size is \(O(1+k)\), and the radial measure, the error has an integrable continuous majorant. This part again gives a continuous kernel.

For the trial write \(v_k^2=e^{-2i\theta}/(2W)\) with \(\theta'=W\). The trace row has this same exponential times a classical radial symbol of order one. At midpoint \(t=(t_1+t_2)/2\) and lag \(r=t_1-t_2\), change \(k\) to the paired frequency
\[
 \omega=2r^{-1}\int_{t-r/2}^{t+r/2}W(u,k)\,du.
\]
It has a smooth extension at \(r=0\) and \(\partial_k\omega=2+O(k^{-2})>0\) at large momentum. The amplitude and its derivatives in \(t,r,\omega\) are symbols on the compact time support, by the trial expansion in inverse momentum and the smooth inversion of \(\omega(k)\). After the real part is taken, the kernel is an oscillatory integral over positive and negative frequencies, with amplitude of order four. The two branches use the same smooth even frequency cutoff \(\zeta\) that vanishes near zero and equals one at large frequency. Any changes of cutoff in a bounded frequency band give smooth kernels. With the inverse Fourier measure \(d\omega/(2\pi)\), absorb all constants into the amplitude \(b\). The real covariance symmetry gives
\[
 b(t,-r,\omega)=\overline{b(t,r,\omega)}=b(t,r,-\omega).
\]
In particular the transferred diagonal coefficients are real and even in \(\omega\).

## Removing the positive orders

Away from \(r=0\) repeated frequency integrations by parts make the localized kernel smooth. Near \(r=0\), multiply \(b\) by a compact smooth even lag cutoff equal to one there and Taylor expand the original amplitude in \(r\) through degree four. Move each lag power onto a frequency derivative by integration by parts. The Taylor remainder is \(r^5\) times a compactly lag-supported amplitude of order four, so five frequency derivatives reduce it to order \(-1\). This produces a square-integrable kernel. In fact, if \(c(t,r,\omega)\) is such an order-\(-1\) amplitude, its Fourier transform in \(r\) is bounded by \(C_N(1+|\eta|)^{-N}(1+|\omega|)^{-1}\). The lag transform of the kernel is then bounded by \(C(1+|\xi|)^{-1}\) by convolution with that rapidly decreasing factor. Plancherel and compact midpoint support give a square-integrable kernel. The same reasoning includes the order-\(-1\) remainders of the diagonal frequency expansions. The lag cutoff can be removed from each transferred diagonal contribution with a smooth off-diagonal error on \(J^2\), again by frequency integration by parts. All existing smooth errors are square integrable on \(J^2\).

The remaining operator has a midpoint symbol of the form
\[
 \zeta(\omega)\sum_{j=0}^4 p_j(t)|\omega|^j
\]
with smooth real coefficients. Test it on \(g_\nu(t)=2f(t)\cos(\nu t)\), with real \(f\in C_c^\infty(\operatorname{int}J)\). In midpoint and lag variables, the two products with opposite time carriers produce factors \(e^{\pm i\nu r}\). The lag Fourier transform of \(f(t+r/2)f(t-r/2)\) is Schwartz uniformly in \(t\) on its compact support. Shifting frequency by \(\pm\nu\) therefore gives \(2\nu^j\int p_j f^2\,dt+O(\nu^{j-1})\) from the order \(j>0\) diagonal terms. The products with the same carrier give \(e^{\pm 2i\nu t}\) and are rapidly small after midpoint integrations by parts. A square-integrable kernel is compact on \(L^2(J)\), and the bounded sequence \(g_\nu\) tends weakly to zero, so its quadratic form on this sequence tends to zero. By the proved high-carrier formula, the entire signed form has a finite limit. Starting at \(j=4\) and descending, \(\int p_j f^2=0\) for every such \(f\) forces the corresponding \(p_j\) to vanish on \(J\) for \(j>0\). The midpoint of two points in \(J\) remains in \(J\), so these orders vanish for the whole compressed operator.

At order zero the high-frequency cutoff differs from constant multiplication only by a smooth kernel on \(J^2\). The chirp tests therefore yield \(2\int p_0 f^2\,dt\) in the limit. Comparing with the exact coefficient from the cubic-correction calculation gives the localized covariance
\[
 {\mathcal V}(a^4g)
   =\int_J p_0(t)\,g(t)^2dt+\langle g,K_Jg\rangle,\qquad
 p_0=\frac{\epsilon\hbar^2}{8\pi}
        \left(a^4M_0-a^2XM_1-\tfrac12 X^2 M_2\right).
\]
Here \(K_J\) is a self-adjoint Hilbert–Schmidt operator. Its kernel is square integrable on \(J^2\). As in the high-carrier calculation, \(M_0=\sum_i c_i m_i^4(1+2\alpha_i-\alpha_i^2/2)>0\), \(M_1=\sum_i c_i m_i^2\alpha_i^3\), and \(M_2=\sum_i c_i\alpha_i^4\). The factor \(1/(8\pi)\) comes from the two carriers in the real chirp. Smooth compact tests are dense in \(L^2(J)\), so the form has the stated unique continuous extension.

## Negative index and short intervals

Take \(J\) far enough into the ray that \(c=\min_Jp_0>0\), using \(a\sim At\) and \(X=O(t^{-6})\) at fixed corrected list. Let \(B=p_0^{-1/2}K_Jp_0^{-1/2}\), a compact self-adjoint operator. The invertible multiplication by \(p_0^{1/2}\) identifies the negative subspaces of the form with those of \(1+B\). The negative index is exactly the number, counted with multiplicity, of eigenvalues of \(B\) below \(-1\). It is finite and at most \(\|K_J\|_{\mathrm{HS}}^2/c^2\). Positivity of the form is equivalent to \(\inf\sigma(B)\ge -1\). A lower bound by a strictly positive multiple of the squared norm holds when \(\inf\sigma(B)>-1\). For example \(\|K_J\|_{\mathrm{HS}}<c\) gives the lower bound \(c-\|K_J\|_{\mathrm{HS}}\).

For any interval \(I\subseteq J\), the supported form has the same multiplication operator restricted to \(I\), and the remainder is the restriction of the kernel to \(I^2\). Its operator norm is bounded by its \(L^2(I^2)\) norm. Since the squared modulus of the kernel is integrable on \(J^2\), absolute continuity of the integral makes this norm smaller than \(c/2\) uniformly over intervals \(I\subseteq J\) of sufficiently short length. Every supported test then obeys \({\mathcal V}(a^4g)\ge (c/2)\|g\|_{L^2(I)}^2\). The length bound is for subintervals of the fixed \(J\). The covariance condition on arbitrary supports in an entire late ray remains open in the lifted-threshold case.

## Replay

The companion checks the index and interval compression in a multiplication-plus-rank-one example. It compares the discrete compressed operators with independently integrated thresholds. The exact covariance kernel estimates are proved above.
