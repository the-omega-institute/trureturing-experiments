# Rest-threshold tests after the cubic trace correction

The equal-mass correction cancels the large-carrier trace term proportional to the total cubic coupling moment. A negative compact trace variance still occurs arbitrarily late when the correction is below the original spectrum. A negative trace test also survives when the original lowest midpoint is \(1/4\) and the correction is at or above its mass. With a lifted lowest coefficient and no lower correction, the limiting interference form is unbounded relative to the positive threshold form. Passing this last statement to the exact variance requires estimates for envelopes varying with the time scale. [Cubic repair](../curved-trace-cubic-correction/README.md) · [Original rest-threshold test](../curved-signed-trace-noise/README.md)

## A correction below the spectrum

On a fixed corrected smooth branch let the correction mass be \(m\) below every original mass. Set \(\mu=mA\), \(x=\log(t/T)\), and \(\lambda=k^2/\mu\). Use the real chirped trace test of the original experiment with this mass and a complex compact smooth log-time envelope \(f\). Write \(\widehat f(\lambda)=\int f(x)e^{-i\lambda x}dx\). The four correction weights \(c_j\) satisfy \(\sum c_j\alpha_j^l=0\) for \(0\le l\le2\) and \(\sum c_j\alpha_j^3=6d^3>0\). Choose any reference coupling \(\alpha_0\) at this mass and match the phases at infinity. On the band \(k\le T^{1/10}\) in a fixed log-time window, the first coupling-dependent relative correction is
\[
 \frac{v_{\alpha,k}^2}{v_{\alpha_0,k}^2}
 =1-i\frac{\beta(\alpha-\alpha_0)}{3mA^3}t^{-6}
       +O(T^{-8}(1+k^2)).
\]
For the high-order outgoing trials, their frequency difference is \((\alpha-\alpha_0)X/(2\mu t)+O(t^{-9}(1+k^2))\), where \(X=-2\beta A^{-2}t^{-6}+O(t^{-10})\). Integrate the difference from infinity and multiply the phase by two for the squared mode. The same estimate with the exact modes follows by choosing enough terms in the first-jet comparison. In the trace bracket divided by \(2m^2a^2v_{\alpha,k}^2\), the dependence caused by changing the mode from \(\alpha_0\) to \(\alpha\) is \(O(T^{-8}(1+k^4))\). Indeed the leading change of the second derivative divided by the squared mode is \(-4(\alpha-\alpha_0)X\), before division by \(2m^2a^2\). Secular phase constants agree by matching at infinity. The terms with differentiated frequencies gain further time powers.

If all four amplitudes are evaluated with the reference mode, their dependence on \(\alpha\) is exactly affine, including the differentiated trace bracket. Their squared signed sum vanishes at every momentum. After removal of the common radial phase the first surviving correction to the amplitude is \(-i\,\beta(\alpha-\alpha_0)(1-2\alpha)\widehat{e^{-6x}f}(\lambda)/(3mA^3 T^6)\). After multiplication by \(T^6\), errors on the low band are \(O(T^{-2}(1+k^4))\) in the integrand before taking the \(L^2(k^2dk)\) norm. This follows from the compact support and the common standing amplitude and demodulated phase estimates in the original trace test. The norm of this error tends to zero since \(T^{-2}(T^{1/10})^{11/2}\to0\). For the complementary band, the log-time phase slope is bounded below by \(cTk^2/(T+k)\) at the resonant mass. At all momenta the other carrier and all higher masses have slopes at least \(cT(T+k)\). The corresponding log-time symbol bounds and high-order outgoing comparison give negligible tails after any fixed power of \(T\), by repeated integrations by parts. In the exact trace row the squared mode second derivative is evaluated by its oscillator equation, so the error is controlled by the two first-jet errors. This gives convergence of the signed norm difference even after multiplication by \(T^6\).

With \(\mathcal V\) the variance density in the same Wick normalization as the original trace test, the limit is
\[
 \lim_{T\to\infty} T^6\mathcal V(h_T)
 =\frac{\epsilon\hbar^2}{\pi^2}\frac{\mu^{3/2}}2
   \frac{8\beta}{3mA^3}\!
   \left(\sum_j c_j\alpha_j^3\right)
   \operatorname{Im}\int_0^\infty
      \lambda^{1/2}\overline{\widehat f(\lambda)}
                      \widehat{e^{-6x}f}(\lambda)\,d\lambda .
\]
Here \(\sum c_j(\alpha_j-\alpha_0)(1-2\alpha_j)^2=4\sum c_j\alpha_j^3\). The conformal centered trace is zero. The Hermitian form on a nonnegative bump and its translate by \(L\) has second diagonal \(e^{-6L}\) times the first. The positive-half-axis kernel for the power \(\lambda^{1/2}\) is \(\Gamma(3/2)e^{i\,\operatorname{sgn}(z)3\pi/4}|z|^{-3/2}\) away from \(z=0\). In the off-diagonal entry this kernel is multiplied by the difference of the two weights divided by \(2i\). Hence that entry has a nonzero leading term proportional to \(L^{-3/2}\), using the nonzero integral of each translated bump and the nonzero exponential-weighted integral of the first one. The determinant is negative for sufficiently large fixed \(L\). Choose \(f\) in the negative direction and then take \(T\) late. At each such finite \(T\) the broad compact spatial smears of the original trace argument converge to its homogeneous variance density, so the sign holds for some finite radius.

When the correction is above the original lowest mass and its original midpoint is \(1/4\), it contributes only the separated higher-mass error to the original chirp. At exactly that mass the added four terms cancel the common squared norm and contribute at order \(T^{-6}\) by the same single-mass calculation. The original paired threshold still contributes its negative order-\(T^{-2}\) term. The two leading metric powers on the corrected branch are unchanged because its vacuum cancellations hold through the repaired order.

## Density in the positive-frequency norm

Let \(I\) be a nonempty bounded open interval in log time, \(a>0\), and \(w(x)=e^{-ax}\). On \(C_c^\infty(I;\mathbb C)\) put \(Tf(\lambda)=\lambda^{1/4}\widehat f(\lambda)\) for \(\lambda>0\). The map \(f\mapsto (Tf,T(wf))\) has dense range in \(L^2(0,\infty)^2\). In particular the ratios
\[
 \frac{\operatorname{Im}\langle Tf,T(wf)\rangle}{\|Tf\|_2^2}
\]
are unbounded in both signs, where the pairing is conjugate linear in the first entry.

To prove density, let \((g,h)\) annihilate the range and define \(F_g(z)=\int_0^\infty \lambda^{1/4}g(\lambda)e^{i\lambda z}\,d\lambda\) for \(\operatorname{Im}z>0\), and similarly \(F_h\). The annihilation means that \(F_g+e^{-az}F_h\) has zero distributional boundary on \(I\). The distributions follow by pairing with fixed compact smooth tests and passing the multiplier \(e^{-\lambda\,\operatorname{Im}z}\) to one in the Fourier integral. Cauchy–Schwarz bounds \(|F_g(x+iy)|\) by \(C\|g\|_2 y^{-3/4}\) uniformly in \(x\), and similarly for \(h\). In a half-disk over a compact subinterval of \(I\), the primitive of the sum therefore has a continuous boundary value from above. This follows by integrating its derivative vertically, with uniform decay \(O(y^{1/4})\) for the remaining primitive integral. Its boundary derivative vanishes in distributions, so it has a constant boundary value there. Subtract the constant and reflect across the real interval. The identity theorem gives \(F_g+e^{-az}F_h=0\) globally on the upper half-plane.

Consequently \(G(z)=F_h(z+i)\) is bounded analytic with continuous real boundary and \(|G(x)|\le C e^{ax}\) for \(x<0\). If \(G\) were nonzero, map the disk conformally to the upper half-plane using a center \(z_0\) with \(G(z_0)\ne0\). Divide by a positive bound on its modulus and apply Jensen on circles of radius less than one. The means of the nonnegative negative logarithm stay bounded by the value at the center. Fatou gives a finite integral of that negative logarithm on the boundary, in the Poisson weight proportional to \(\operatorname{Im}z_0/|x-z_0|^2\). The exponential decay on the negative real half-axis makes this integral divergent, since the logarithm has at least linear growth there. Thus \(G=0\), and both \(g,h\) vanish by Fourier uniqueness at height one. This proves density. Approximate \((u,\pm iM u)\) for any fixed unit vector \(u\) and \(M>0\) to obtain the two claims about the ratios.

Every fixed nonzero compact envelope has \(\|Tf\|_2>0\) by analyticity of its Fourier transform. When the bottom coefficient is strictly positive, its fixed-envelope leading trace variance is therefore positive. The density result concerns families of envelopes in the limiting quadratic forms. The exact late-time error for such families needs control relative to their decreasing positive-frequency norms. Positivity of the exact covariance on all compact tests with a lifted bottom and no lower correction remains open.

## Replay

Run the Python companion. It checks the signed cubic and the predicted phase interference by rational arithmetic. A separate Fourier-window calculation evaluates both signs of the two-bump form. The density assertion uses the analytic proof above.
