# Windowed late-time tail at the mixed spin-one threshold

The Gaussian matter resummation has a nonzero \(e^{-iFt}t^{-5/2}\) term in the frequency-window response around the bare mixed opening \(F\). Here the wave is the canonically normalized transverse spin-one mode and \(g>0\) is fixed and small during the large-time limit. The coefficient includes the transverse shift constraint. [Mixed-threshold sheets](https://github.com/the-omega-institute/trureturing-experiments/pull/1644) · [Research issue #1645](https://github.com/the-omega-institute/trureturing-experiments/issues/1645)

## Invert the response across the mixed endpoint

Use the retarded convention of the spin-one pole calculation. The outgoing light–light continuation gives the analytic matrix \(H(z)\) near \(F\). The matrix on the mixed cover is \(\Pi(z)=H(z)+W(z)(F-z)^{3/2}\), with \(W_{AA}(F)>0\) and \(\operatorname{Im}H_{AA}(F)>0\). Let the free shift stiffness be \(d=-K_*^2/2\), and set \(L_c(z)=d-gH_{bb}(z)\). At zero fractional argument the Schur inverse is
\[
 D_c(z)=F^2-z^2-gH_{AA}(z)-
        g^2 H_{Ab}(z)L_c(z)^{-1}H_{bA}(z).
\]
The derivative of the exact Schur inverse with respect to \(\tau=(F-z)^{3/2}\) at fixed \(z\) and \(\tau=0\) is \(-g\,b(z)\), where
\[
 b=W_{AA}
   +g\frac{W_{Ab}H_{bA}+H_{Ab}W_{bA}}{L_c}
   +g^2\frac{H_{Ab}H_{bA}W_{bb}}{L_c^2}.
\]
This follows by differentiating both cross numerators and the shift resolvent. \(L_c\) stays nonzero near \(F\) for small \(g\). Since \(D_c(F)=-gH_{AA}(F)+O(g^2)\) with \(H_{AA}(F)\ne0\), it is nonzero as well. Inverting in the local coordinate \(u=\sqrt{F-z}\) and separating its even and odd powers gives
\[
 D_A(z,g)^{-1}=P(z;g)+Q(z;g)(F-z)^{3/2},
 \qquad Q(F;g)=\frac{g\,b(F)}{D_c(F)^2}.
\]
Terms with even powers of \(\tau\) are holomorphic in \(z\). Terms with odd powers have the displayed factor times a holomorphic function. The coefficient is nonzero for small \(g>0\), and \(gQ(F;g)\to W_{AA}(F)/H_{AA}(F)^2\).

The real-axis upper-rim inverse has no pole on a sufficiently small fixed frequency interval about \(F\) when \(g\) is small. The light–light contribution to the wave-source spectral density has a positive lower bound there by continuity, and the mixed cut is nonnegative in the diagonal wave entry. Real reciprocal contacts do not alter that imaginary part. The shift term is uniformly \(O(g^2)\) since the response blocks are bounded and the shift remains invertible. Thus the imaginary part of the full Schur denominator has strictly negative sign on the real interval, except for the limiting \(g=0\) case.

## Fourier transform of a smooth frequency window

Let \(\chi\) be any smooth compactly supported frequency filter in this real interval, equal to one near \(F\). With the inverse Fourier convention \(e^{-i\omega t}/(2\pi)\), set
\[
 I_\chi(t;g)=\frac1{2\pi}\int_{\mathbb R}
 e^{-i\omega t}\chi(\omega)D_A(\omega+i0,g)^{-1}\,d\omega .
\]
The response is smooth on the filter support away from \(F\). For \(x=\omega-F\), the upper rim of the fractional factor gives \((-x)^{3/2}\) for \(x<0\) and \(ix^{3/2}\) for \(x>0\). The two Fourier endpoint coefficients are \(e^{5\pi i/4}\Gamma(5/2)\) and \(i e^{-5\pi i/4}\Gamma(5/2)\), respectively. They add rather than cancel. The first omitted fractional term adds a power of \(t^{-1}\), and the compactly supported smooth terms decay faster than any inverse power. Consequently
\[
 I_\chi(t;g)=
 \frac{\Gamma(5/2)e^{5\pi i/4}}{\pi}\,
 Q(F;g)e^{-iFt}\,t^{-5/2}+O_g(t^{-7/2}),\qquad t\to+\infty.
\]
The proof is local and the remainder depends on \(g\). The small-\(g\) scaling of \(Q(F;g)\) is a separate limit. Other spectral thresholds make their own contributions to the unfiltered time signal. [Fourier endpoint expansion, DLMF §2.3(iv)](https://dlmf.nist.gov/2.3.iv)

The replay evaluates the analytic derivative of a complex Schur fixture and compares them to the symmetric branch derivative. A separate elementary endpoint integral with an exponential envelope verifies the Fourier phase and its normalization for positive time.

~~~sh
python3 ch39-aether-spin-one-threshold-tail.py
~~~
