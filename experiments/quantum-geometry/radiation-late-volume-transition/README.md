# The late-time and spatial-volume transition in a radiation growth reading

Use the homogeneous continuum retarded response of the radiation background \(a=A\eta\), with proper time \(t=A\eta^2/2\), and measure the minimally coupled massless scalar on cubic coordinate tori of volume \(\mathcal V\). Use the nonzero-mode conformal plane-wave vacuum and a fixed Gaussian homogeneous factor. The continuum response gives the effective energy window \(m(t)\chi(t)\) for a compact source switch \(\chi\), where \(m(t)=4(2/A)^{1/4}a^3(t)\omega(t)/\mathfrak h\), \(\mathfrak h=\hbar/(4\pi^2)\), and \(\omega\) is the proper-time source weight. The continuum kernel defines the reading on all these tori.

Fix a nonnegative smooth compact switch shape \(\chi_0\) of nonzero integral. Put \(j_T(t)=-m(t)\chi_0(t-T)\), so this positive energy test measures the negative of the growing coefficient. For its vacuum-centered spatial mean \(Y_{\mathcal V}(j_T)\), use
\[
 X_{T,\mathcal V}=\frac{2\sqrt{\mathcal V}e^{p_*T}}{\hbar}Y_{\mathcal V}(j_T).
\]
The single-window vacuum laws have a transition governed by \(r_{T,\mathcal V}=T^{1/4}/\sqrt{\mathcal V}\). Along \(T,\mathcal V\to\infty\), the limiting variance is positive and independent of that ratio. If \(r_{T,\mathcal V}\to0\), the law is Gaussian. If \(r_{T,\mathcal V}\to r>0\) finite, the law is centered compound Poisson. If \(r_{T,\mathcal V}\to\infty\), the law converges weakly to a point mass at zero.

## Moving windows and the mode coefficients

Set \(a_c=\sqrt{2A}\) and \(a_T=a_c\sqrt T\). The source-weight asymptotic gives
\[
 e^{p_*T} j_T(T+s)=m_0 T^{7/4}
              \bigl[e^{-p_*s}\chi_0(s)+O(T^{-1})\bigr],\qquad
 m_0=\frac{4(2/A)^{1/4}a_c^3(-a_*)}{\mathfrak h p_*}>0 .
\]
Here \(a_*=-p_*^2/D'(p_*)<0\) is the residue of the integrated constraint. The formula is uniform over the compact support. The rescaled window and its derivatives of every fixed order have uniform bounds. Indeed \(\omega'=-a_*e^{-p_*t}t^{1/4}\psi(t)\), and the derivative bounds from the smooth weighted remainder and its adjoint equation give bounded derivatives of \(\psi\) on the late interval. The bound for \(\omega\) itself follows by its defining integral.

For each nonzero radial comoving momentum \(P\), put \(k=2P/a_T\), and align its phase by translating \(2P\eta\) by \(2P\eta(T)\). The phase derivative in \(s\) is \(ka_T/a(T+s)\). An oscillator contributes \(2d n+e a^2+\overline e(a^\dagger)^2\), with \(d=e^{p_*T}D_{j_T}(P)/\sqrt{\mathcal V}\) and \(e=e^{p_*T}B_{j_T}(P)/\sqrt{\mathcal V}\). If \(\phi(s)=e^{-p_*s}\chi_0(s)\), \(b_0=m_0/(2a_c^3)\), and \(M_0=\int\phi\), then on every compact positive \(k\) annulus
\[
 T^{3/4} e^{p_*T} B_{j_T}(P)\longrightarrow i b_0\widehat\phi(k),
 \qquad T^{-1/4}e^{p_*T}D_{j_T}(P)\longrightarrow b_0 M_0 k .
 \tag{1}
\]
The exact pair bilinear at fixed proper time is
\(a^{-4}e^{-2iP\eta}(i\mathcal H+\mathcal H^2/(2P))\), and its number bilinear is \(a^{-4}(P+\mathcal H^2/(2P))\), with \(\mathcal H=a/(2t)\). Multiplying by the time window gives (1). Before passing to the limit, the pair amplitude on \(0<k\le1\) is bounded after multiplication by \(T^{3/4}e^{p_*T}\) by \(C(1+T^{-1}/k)\). For \(k\ge1\), all fixed inverse powers \(C_N k^{-N}\) bound it by integration by parts in \(s\), using the uniformly nonvanishing phase derivative divided by \(k\). The normalized homogeneous contribution on the vacuum has standard deviation \(O(T^{-5/4}/\sqrt{\mathcal V})\), from its conserved momentum and the time coefficient \(e^{p_*T}j_Ta^{-6}\).

The \(k\) reciprocal spacing is \(h=4\pi/(\mathcal V^{1/3}a_T)\). On any annulus, Riemann sums give
\[
 \sum |e|^2\ \longrightarrow\ \int |\widehat\phi(k)|^2\,d\nu(k),\qquad
 d\nu(k)=\frac{a_c^3 b_0^2}{16\pi^2}k^2dk .
 \tag{2}
\]
Here and below the annular integral spans the retained momenta. The radial measure comes from \(4\pi/(2\pi)^3\) in the original \(P\) coordinate and the factor \((a_T/2)^3 T^{-3/2}\). The full reciprocal lattice counts both real modes. Dyadic shells with radii at least \(h\) control the low bound by \(O(\delta^3+T^{-2}\delta)\) below a small \(\delta\) and the high tail by an arbitrary inverse power of the upper cutoff. This makes the cutoff removal uniform, and the limiting variance for the full window is \(2\int|\widehat\phi|^2\,d\nu\).

## Characteristic functions

On a compact positive \(k\) annulus and for \(r\) positive and finite, the numbers \(d\) converge to \(d_r(k)=r b_0 M_0 k>0\), uniformly, while the pair coefficients tend uniformly to zero. For one oscillator set \(\vartheta=\sqrt{d^2-|e|^2}\). A phase rotation followed by squeezing gives the spectrum \(2\vartheta n+\vartheta-d\). The original vacuum has even occupation in this basis with generating function
\[
 \bigg(\frac{1-\tau^2}{1-\tau^2 z^2}\bigg)^{1/2},
 \qquad \tau^2=\frac{d-\vartheta}{d+\vartheta}.
\]
It follows either by solving the squeezed vacuum recurrence or by the binomial series. On the annulus the logarithm of its characteristic function equals
\[
 \frac{|e|^2}{8d^2}(e^{4isd}-1-4isd)+O(|e|^4).
\]
The error is uniform because \(d\) stays in a compact positive range, and its sum tends to zero by (2) and \(\sup|e|\to0\). Thus the limiting log characteristic function on the full momentum range is
\[
 \int_0^\infty \frac{|\widehat\phi(k)|^2}{8d_r(k)^2}
                  [e^{4is d_r(k)}-1-4is d_r(k)]\,d\nu(k).
 \tag{3}
\]
To remove the annular cutoffs use the vacuum standard deviations in (2) and the spectral estimate on the exponential minus the identity. The integrand in (3) is controlled by \(C_s|\widehat\phi|^2d\nu\). The intensity measure \( |\widehat\phi|^2d\nu/(8d_r^2)\) is finite and nonzero, since \(d_r\) is proportional to \(k\), and \(\widehat\phi\) is bounded at zero and rapidly decreasing at infinity. Pushing this measure to positive jumps \(4d_r\) gives the centered compound Poisson law.

When \(r\to0\), on each annulus the supremum of \(d\) tends to zero. The quadratic vacuum Taylor remainder, summed on the annulus, is bounded by a fixed constant times \(\sup d\sum |e|^2\). This uses \(|e|\le d\) and the fact that an application of the pair term on the vacuum reaches only the two-particle sector. The resulting Gaussian exponent is \(-s^2\int|\widehat\phi|^2d\nu\) after restoring the cutoff tails. When \(r\to\infty\), the infimum of \(d\) on each fixed annulus tends to infinity. Its centered oscillator sum has spectral floor at least \(-\sum |e|^2/d=o(1)\). Its vacuum mean is zero, so the positive shift bounds its vacuum mean absolute deviation by twice the floor deficit. It therefore converges weakly to zero. The discarded parts again have arbitrarily small variance, giving the point-mass limit with the same nonzero limit of variances as in the other regimes.

## The ordered law at the transition

For finitely many switch shapes \(\chi_j\) translated by the same \(T\), put \(\phi_j(s)=e^{-p_*s}\chi_j(s)\), \(d_j(k)=r b_0 k\int\phi_j\), and use the common measure in (2). Assume the shapes are nonnegative and nonzero, and \(0<r<\infty\). Write \(L_j=4s_j d_j(k)\) for the phase corresponding to the real characteristic parameter \(s_j\), and \(f_j=(e^{iL_j}-1)/(4d_j(k))\). Then the limiting log of the ordered characteristic function is
\[
 \begin{aligned}
 &\sum_j\int_0^\infty \frac{|\widehat\phi_j(k)|^2}{8d_j(k)^2}
                   [e^{iL_j}-1-iL_j]\,d\nu(k)\\
 &\quad+2\sum_{i<j}\int_0^\infty
       \widehat\phi_i(k)\overline{\widehat\phi_j(k)}
                f_i f_j\, e^{i\sum_{i<\ell<j}L_\ell}\,d\nu(k).
 \end{aligned}
 \tag{4}
\]
The labels in the sum run from left to right in the product. The second line gives the additional cross-window information in the ordered products.

To prove (4) on a fixed annulus, expand each exponential to second order in the pair coefficients while keeping the number term exact. On an oscillator let \(Q_j=2d_j n+e_j a^2+\overline e_j(a^\dagger)^2\) in prelimit notation. The linear term in \(e^{is_jQ_j}\) from occupation zero to occupation two is \(\sqrt2\,\overline e_j f_j\). The term from occupation two to occupation zero is \(\sqrt2\,e_j f_j\). Both follow from the single time integral of the pair interaction, since the occupation-two level of \(2d_j n\) is \(4d_j\). At second order a product can leave and reenter the vacuum within one exponential, giving its single-factor logarithm above, or leave on the right at \(j\) and return on the left at \(i<j\). In the second case the untouched intervening factors give the phase \(e^{i\sum_{i<\ell<j}L_\ell}\). Use the finite-number sectors reached by the first two pair insertions to bound the remainder of Duhamel's expansion on the initial vacuum by \(C(\sum_j|e_j|)^3\). Iterating the Duhamel formula leaves the unexpanded propagator on the left of the insertions, where its norm is one. Summing the remainder over modes tends to zero since the sum of each squared pair coefficient is bounded and its supremum tends to zero. Taking the scalar product logarithms adds a vanishing error by the same bounds. The relative phases of the windows use the same phase origin per mode, so the phase cancels from the pair products. This yields (4) on the annulus. The same separate vacuum estimates on the discarded modes control an ordered product by telescoping. In (4) the inequality \(|f_j|\le |s_j|\) gives an integrable cross-term bound. The Gaussian ordered formula is recovered continuously as \(r\downarrow0\), when \(f_j\to i s_j\).

The ordered formula as \(r\to0\) has cross covariance \(2\int\widehat\phi_i\overline{\widehat\phi_j}\,d\nu\). For \(r_{T,\mathcal V}\to\infty\), each annular centered reading converges in vacuum probability to zero by the floor bound. Each annular exponential therefore converges to the identity on the vacuum. Telescoping and the variance tail estimates give a limit of one for every ordered product in this regime.

For every fixed \(r\in[0,\infty)\), close parameters around zero can distinguish the order of two disjoint nonnegative switches. In (4) the mixed derivative in the two characteristic parameters at zero is \(-2\int\widehat\phi_1\overline{\widehat\phi_2}\,d\nu\). The Fourier transforms decrease rapidly, and fixed derivatives of the phase factors grow at most polynomially in \(k\), so the derivative passes through the integral. Reversing the order conjugates this covariance. For left and right disjoint supports the Abel-regularized imaginary part of \(\int_0^\infty k^2\widehat\phi_1(k)\overline{\widehat\phi_2(k)}\,dk\) equals \(-2\int\!\int \phi_1(s)\phi_2(v)/(v-s)^3\,ds\,dv\), since the supports have positive separation and \(\int_0^\infty k^2e^{-(\delta-i(v-s))k}dk=2/(\delta-i(v-s))^3\). The sign is strictly negative. Thus the finite positive transition ratio has order-dependent products even though each individual marginal is a centered compound Poisson law.

## Replay

The companion checks the second-order single-mode formula directly from the exact squeeze and verifies the multiwindow coefficient by finite occupation matrices. It also tests the three limiting variance regimes with a fixed annular model. The analytic estimates control the full spatial lattice and the removal of the annulus. [Proper-time source weight](https://github.com/the-omega-institute/trureturing-experiments/blob/3641abac6f212d9e36f1007f02b77b9a61c3a5c9/experiments/quantum-geometry/radiation-retarded-source-weight/README.md) · [Oscillator spectral floor bound](https://github.com/the-omega-institute/trureturing/pull/43200) · [Original derivation of oscillator photon statistics](https://arxiv.org/abs/quant-ph/9509018)

~~~sh
python3 -B ch39-radiation-late-volume-transition.py
~~~
