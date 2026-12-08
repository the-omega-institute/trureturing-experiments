# Absolute subleading phase of the sharp daughter cutoff

In the marked ADM radiation scalar chart, fix a nonzero incoming lattice momentum \(k\), and use a real nonzero \(f\in C_c^\infty((0,\infty))\) to switch the Wick cubic. Use the same notation and oscillator normalization as in the [connected one-phonon phase calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/5cb9adefaee2793c001a10aa914dc5c67357f81f/experiments/quantum-geometry/marked-radiation-connected-dyson/README.md). Let \(d_R^\mathrm{d}(k)\) and \(d_R^\mathrm{c}(k)\) be the second-order one-phonon amplitudes relative to vacuum with, respectively, the sharp daughter cutoff and the sharp centered cutoff. In both cases hold \(k\) fixed as \(R\to\infty\).

For \(K=|k|\), they obey
\[
\begin{aligned}
 \operatorname{Im}d_R^\mathrm{c}(k)&=\Gamma_k R^{10}+O_k(R^{17/2}),\\
 \operatorname{Im}d_R^\mathrm{d}(k)&=\Gamma_k R^{10}-\Delta_k R^9+o_k(R^9),\\
 \Gamma_k&=\frac{4\pi P_*^2c^5}{45}\int f(t)^2
      \left[\frac{K^5t^{10}}{90}+\frac{K^3t^8}{15}
                  -\frac{Kt^6}{15}+\frac{5t^4}{K}\right]dt,\\
 \Delta_k&=\frac{4\pi P_*^2c^5}{9}\int f(t)^2
      \left[\frac{K^6t^{10}}{288}+\frac{K^4t^8}{24}
                  +\frac{3K^2t^6}{8}+\frac{25t^4}{8}\right]dt>0 .
\end{aligned}
\]
Here \(c=1/\sqrt3\) and \(P_*\) is the marked-model normalization fixed in the linked calculation. The coefficient \(\Delta_k\) comes from the [cutoff surface comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/a979b5e8859443ab9393b7de6db39c02c00de513/experiments/quantum-geometry/marked-radiation-cutoff-surface/README.md). To obtain the absolute subleading term it remains to control the centered sum through \(o_k(R^9)\).

## Matched scalar amplitudes

Write the stimulated pair as \(p=-k/2+\rho n\), \(q=-k/2-\rho n\), with \(|n|=1\). For the split channel the signed vertex momenta are \(-k\) and two hard vectors summing to \(k\). Reflect these three vectors together. The scalar bracket is invariant under this reflection because it uses spatial dot products and squared lengths. Both channels now share the same triplet of signed spatial vectors \(k,p,q\) and the same affine lattice for the variable \(\rho n\). They share the soft temporal multiplier \(icK\). The stimulated hard temporal multipliers have sign \(+\) and the split hard multipliers have sign \(-\). If the two unphased oscillator amplitudes with these choices are \(A_+\) and \(A_-\), the actual transitions use \(A_+\) and \(\overline{A_-}\), respectively.

For \(\rho>2K\), analytically expand at \(\rho=\infty\) with \(n\) fixed. The hard lengths are continued as
\[
 P(\rho)=\rho\sqrt{1-(k\cdot n)/\rho+K^2/(4\rho^2)},\qquad
 Q(\rho)=\rho\sqrt{1+(k\cdot n)/\rho+K^2/(4\rho^2)}.
\]
Their continuation to \(-\rho\) gives \(-Q(\rho),-P(\rho)\). The signed hard spatial vectors interchange, and every spatial squared length and dot product takes its interchanged value. The raw bracket is symmetric in these hard legs and depends on the signs of their continued hard lengths through the temporal multipliers. Thus its value at \((-\rho,\epsilon)\) equals its value at \((\rho,-\epsilon)\). The oscillator denominator has continuation \(\sqrt K\,\rho(1+O_k(\rho^{-2}))\) and changes sign under this interchange. It follows that \(A_\epsilon(-\rho)=-A_{-\epsilon}(\rho)\). The fixed-soft leading degree from the connected phase calculation then gives
\[
 A_\epsilon(\rho,t,n)=\epsilon \rho^4 L_k(t,n)
                       +\rho^3 M_k(t,n)+O_k(\rho^2).
\]
The remainder holds after any fixed number of time derivatives on the support of \(f\), uniformly in \(n\). The hard radii are bounded away from zero for \(\rho>2K\). The two positive transition mismatches there are
\(\Omega_\epsilon=c(P+Q+\epsilon K)=2c\rho+\epsilon cK+O_k(\rho^{-1})\).

## Cancellation at the time diagonal

For either physical amplitude \(a(t)\) including \(f\), write the retarded pair contribution before the ordered-pair factor \(1/2\) as
\[
 -\int_{\sigma<t}\overline{a(t)}\,a(\sigma)
                     e^{-i\Omega(t-\sigma)}\,d\sigma\,dt .
\]
Three integrations by parts in \(\sigma\) give
\[
 \frac{i}{\Omega}\int |a|^2\,dt
 -\frac{1}{\Omega^2}\int \overline a a'\,dt+O_k(\rho^5).
\]
The next boundary term and the integrated remainder each carry at least \(\Omega^{-3}\), and the amplitude and its time derivatives are \(O_k(\rho^4)\) on fixed compact support. The real part of \(\int\overline a a'\) vanishes by compact support.

In \(\Omega_\epsilon^{-1}|fA_\epsilon|^2\), the coefficient of \(\rho^6\) changes sign with \(\epsilon\). Its two sources are the cross term of \(L_k,M_k\) and the signed constant in \(\Omega_\epsilon\). In the second boundary term the leading physical amplitudes are \(\rho^4 f L_k\) and \(-\rho^4 f\overline{L_k}\), so their derivative pairings are conjugates. Their order-\(\rho^6\) imaginary coefficients cancel. The cancellation therefore requires using the physical conjugation in the split channel as well as both time-diagonal terms.

After including the factor \(1/2\) for each ordered-pair sum, the combined pair contribution has imaginary part \(\rho^7 F_k(n)+O_k(\rho^5)\), where
\[
 F_k(n)=\frac{1}{2c}\int f(t)^2|L_k(t,n)|^2\,dt .
\]
The finitely many low-radius, repeated or resonant pairs contribute \(O_k(1)\). The high-radius errors sum to \(O_k(R^8)\) on either ball.

## The centered weighted lattice sum

The nonnegative \(F_k\) is smooth on the unit sphere. Put \(w_R(x)=(|x|/R)^7 F_k(x/|x|)\) and set \(w_R(0)=0\). This is \(C^2\) at the origin and its derivatives of order one and two on \(|x|\le R+1\) are \(O_k(R^{-1})\) and \(O_k(R^{-2})\). For any fixed coset shift \(\alpha\), we claim
\[
 \sum_{x\in\mathbb Z^3+\alpha}w_R(x)\mathbf 1_{|x|\le R}
 =\int_{|x|\le R} w_R(x)\,dx+O_k(R^{3/2}) .
\]
To prove it, convolve \(w_R\mathbf 1_{|x|\le R\pm\varepsilon}\) with a smooth nonnegative unit-mass mollifier supported in \(|x|\le\varepsilon\). Nonnegativity and the derivative bound sandwich the sharp lattice sum between these smoothed sums up to \(O_k(\varepsilon R^2)\). The same order controls the change in the zero-frequency integral.

For nonzero integer frequency \(m\), the Fourier coefficients before smoothing are \(O_k(R|m|^{-2})\), for both perturbed radii. In the first directional integration by parts, the boundary integral is a spherical Fourier integral of a smooth angular weight with uniform derivative bounds. Its estimate is \(O_k(R^2/(R|m|))\), including the surface measure. The directional integration supplies the other factor \(1/|m|\). Integrate the interior derivative once more. The absolute boundary and volume bounds in this second integration are \(O_k(R)\), using the first and second derivative bounds on \(w_R\). Poisson summation after smoothing costs \(O_k(R/\varepsilon)\) in total at nonzero frequencies, since \(\sum_{m\ne0}|m|^{-2}(1+\varepsilon|m|)^{-4}=O(\varepsilon^{-1})\). Translation by \(\alpha\) only contributes a phase. Taking \(\varepsilon=R^{-1/2}\) proves the claim.

Multiplying by \(R^7\) and performing the radial integral gives \(\Gamma_kR^{10}+O_k(R^{17/2})\) for the leading centered weight. The matched-channel error \(O_k(R^8)\) and the cutoff surface comparison establish the two expansions.

## Consequence for fixed finite differential order

The leading bulk \(\Gamma_k\) has the diagonal form \(P(K^2)/K\). At order \(R^9\), the correction needed in the original daughter-ball scheme has coefficient \(\Delta_k\), a nonzero even polynomial in \(K\). A parity-even rotation-invariant local quadratic in the fixed field and momentum, with a common finite spatial differential order, has a vacuum-subtracted integrated one-phonon diagonal \(P_R(K^2)/K\). Exact cancellation through \(o_k(R^9)\) on each fixed incoming lattice mode would give a pointwise limit of this same form by subtracting the leading bulk, dividing by \(R^9\), and interpolating at finitely many axial modes. Multiplying the putative equality by \(K\) produces an odd polynomial equal to an even polynomial at every positive integer. Since \(\Delta_k>0\), this is impossible. The obstruction applies to the stated sharp cutoff and local quadratic class in the fixed scalar chart.

## Replay

    python3 -B ch39-marked-radiation-absolute-sharp.py

The replay uses NumPy, SciPy and mpmath. It pins the full scalar amplitude and the leading asymptotic profile from the sibling experiment directories by SHA-256. From a standalone copy, give the paths to the [nonplanar geometry script](https://github.com/the-omega-institute/trureturing-experiments/blob/b954957520092aaef66e47856612e039e71251f2/experiments/quantum-geometry/marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py) and [connected phase script](https://github.com/the-omega-institute/trureturing-experiments/blob/5cb9adefaee2793c001a10aa914dc5c67357f81f/experiments/quantum-geometry/marked-radiation-connected-dyson/ch39-marked-radiation-connected-dyson.py), in that order.

Across three directions and two smooth windows, the replay resolves nonzero individual order-\(\rho^6\) terms. The two channels cancel to relative residuals of less than \(2.5\times10^{-9}\) at the first diagonal term and \(2.9\times10^{-14}\) at the second. Direct quadrature of the retarded integral on both channels verifies the sign of the second term. The analytic argument gives the asymptotic at every fixed nonzero lattice momentum.
