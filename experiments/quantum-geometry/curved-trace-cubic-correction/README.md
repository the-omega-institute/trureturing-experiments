# Canceling the cubic curvature moment in trace noise

A signed correction at one mass preserves the flat spectral cuts and the vacuum cancellations used to construct the late coupled branch. It cancels the order-\(\nu^2\) obstruction for a compact trace test of carrier \(\nu\). The resulting order-one coefficient depends on two further moments. For a fixed corrected list with a strictly positive flat high-frequency scalar limit, it is positive on sufficiently late windows. [Repaired construction](../anomaly-stencil-midpoints/README.md) · [Cubic obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/3600)

## Correction at one mass

For \(\alpha=6\xi-1\), pick a fixed mass \(m_{\mathrm c}>0\). Add the four couplings \(\alpha_j=b+jd\), \(j=0,1,2,3\), with weights \((-1,3,-3,1)\). Their signed coupling moments of degrees zero through two vanish. Their cubic moment is \(6d^3\), and their fourth moment is \(24(b+3d/2)d^3\). Thus choose \(d\) so that \(6d^3=-\sum_{\rm original}c_i\alpha_i^3\). The original paired list has a strictly negative cubic moment, so \(d>0\).

At this common mass, both flat cuts are polynomials in \(\alpha\) of degree at most two times a factor independent of \(\alpha\). The four mixed heat moments and the two matched mass moments also vanish for the correction. Every canceled exact-radiation vacuum coefficient is affine in \(\alpha\), and the first curved vacuum coefficient is quadratic. These cancellations therefore hold for the enlarged list. The positive scalar moment that determines the third-derivative coefficient of the Friedmann equation is preserved because the complete flat scalar cut is preserved. The finite-weight existence and symbol arguments apply to each fixed enlarged list with sufficiently small positive backreaction coefficient. [Flat cuts and homogeneous matching moments](../anomaly-massive-derivative-loss/README.md) · [Smooth coupled branch](../massive-friedmann-hadamard/README.md)

## Constant term after cubic cancellation

Use the proper centered trace tested with \(h_\nu=a^4 f(e^{i\nu t}+e^{-i\nu t})\), where \(t\) is conformal time and \(f\) is a real smooth compact envelope in a late interior interval. Write \(X=a''/a\), \(\mathcal H=a'/a\), and \(U=m^2a^2+\alpha X\) for one species. The smeared mode-pair amplitude before the radial factor is proportional to \(\int [m^2a^2g+\alpha(g''+2\mathcal H g')/2]v_k^2dt\), with \(g=h_\nu a^{-4}\). Set
\[
 A=-\alpha f/2,\qquad B=\alpha(f'+\mathcal H f),\qquad
 C=m^2a^2 f+\alpha(f''+2\mathcal H f')/2 .
\]
The positive-carrier input is \(e^{i\nu t}(A\nu^2+iB\nu+C)\). The other carrier is negligible to any power in the radial pair norm, by nonstationary phase and the compact support. Fixed bounded \(k\) is also negligible to any power. These assertions use repeated time integration by parts on the reference WKB symbol, with the exact outgoing first-jet error made smaller than every required inverse power by increasing its finite comparison order.

For the norm square use a midpoint \(t\) and lag \(r\), with subscripts \(+\) and \(-\) denoting evaluation at \(t+r/2,t-r/2\). Use the conjugated amplitude at \(+\), so that the product is
\[
 (A_+\nu^2-iB_+\nu+C_+)(A_-\nu^2+iB_-\nu+C_-).
\]
The oscillator phase combines with the carrier as \(e^{i(\omega-\nu)r}\), with \(\omega=2r^{-1}\int_{t-r/2}^{t+r/2}W(u,k)du\), smoothly extended across \(r=0\). The time-coordinate transformation has unit Jacobian. On a fixed compact interval the frequency has symbol
\[
 W=k+\frac{U}{2k}-\frac{U^2+U''}{8k^3}+O(k^{-5}).
\]
This follows from the adiabatic iteration with \(\Omega^2=k^2+U\). The positive \(k\)-derivative of the averaged frequency permits the high-momentum change of radial variable. With \(u=\omega/2\), denote averaging over the lag by a bar and set \(V=-(U^2+U'')/8\). Then
\[
 u=k+\frac{\bar U}{2k}+\frac{\bar V}{k^3}+O(k^{-5}),\qquad
 \frac{k^2}{4W_+W_-}\frac{dk}{d\omega}
 =\frac18\left(1+b_2(t,r)\omega^{-2}+b_4(t,r)\omega^{-4}
                 +O(\omega^{-6})\right).
\]
The coefficients used below satisfy
\[
 b_2=2\bar U-2(U_++U_-),\qquad b_2(t,0)=-2U,\qquad
 \partial_r^2 b_2(t,0)=-5U''/6,\qquad b_4(t,0)=-2(U^2+U'').
\]
For the last identity set \(r=0\), so \(W_+=W_-=u\). Inverting \(u=W\) gives \(k=u-U/(2u)-(U^2-U'')/(8u^3)+O(u^{-5})\). Substitution into \((k/u)^2dk/du\) gives \(1-U/(2u^2)-(U^2+U'')/(8u^4)+O(u^{-6})\).

In the region \(\nu/2\le\omega\le2\nu\), set \(z=\omega-\nu\) and expand
\[
 \omega^{-2}=\nu^{-2}-2z\nu^{-3}+3z^2\nu^{-4}
                   +O(|z|^3\nu^{-5}),\qquad
 \omega^{-4}=\nu^{-4}+O(|z|\nu^{-5}).
\]
All coefficients have compact smooth lag support from the two factors of the test. Integrating by parts in \(r\) supplies arbitrary inverse powers of \(1+|z|\) for the remainders, which gives \(O(\nu^{-1})\) in the unscaled squared norm. Outside the central region the same integration uses \(|\omega-\nu|\gtrsim \omega+\nu\) and makes the tails arbitrarily small. The high-momentum cutoff after the change of variables is smooth and equals one on the central region for large \(\nu\). The exact-to-trial error has arbitrarily high inverse powers of \(k\) with any prescribed number of time derivatives on the compact support. On the central region these absorb the four carrier powers. Away from the center, time integration against the unmodulated carrier gives the extra inverse powers required at bounded or small \(k\).

For the displayed polynomial terms, Fourier integration over \(z\) replaces \(z^j\) by \(2\pi i^j\partial_r^j\) at \(r=0\) on the lag amplitude. The coefficients of odd positive powers of \(\nu\) vanish because their lag amplitudes are odd at the required even order, or even at the required odd order. The constant term of the radial norm, with the common prefactor \(\pi/4\) removed, is
\[
 C^2-2U(B^2+2AC)-4U(A'B-AB')
   +3U(AA''-A'^2)+(U''/2-2U^2)A^2.
 \tag{1}
\]
For instance the \(z^2\) term differentiates \(b_2 A_+ A_-\) twice in \(r\), using \((A_+A_-)''_{r=0}=(AA''-A'^2)/2\). The \(U''\) contribution from this term and \(b_4(t,0)\) combines to \(U'' A^2/2\).

In the signed sum the \(\nu^4\) and \(\nu^2\) coefficients vanish by the matched moments and the added cubic cancellation. In (1) every term with derivatives of \(f\) or \(U\) cancels by \(\sum c_i\alpha_i^2=\sum c_i\alpha_i m_i^2=0\) and \(\sum c_i\alpha_i^2 U_i=\sum c_i\alpha_i^2 U_i''=0\). The remaining terms come from \(C^2\), \(-4UAC\), and \(-2U^2 A^2\). Substituting \(U_i=m_i^2a^2+\alpha_i X\), multiplying by the Wick factor \(\epsilon\hbar^2/\pi^2\), and collecting the signed moments gives
\[
 {\mathcal V}(h_\nu)
 =\frac{\epsilon\hbar^2}{4\pi}
       \int f(t)^2\left[a^4 M_0-a^2 X M_1-\tfrac12 X^2 M_2\right]dt
       +O(\nu^{-1}),
\]
where
\[
 M_0=\sum_i c_i m_i^4(1+2\alpha_i-\alpha_i^2/2),\qquad
 M_1=\sum_i c_i m_i^2\alpha_i^3,\qquad
 M_2=\sum_i c_i\alpha_i^4 .
\]
The positive massless conformal sector contributes no centered trace term.

## Sign and remaining positivity question

The scalar cut numerator has flat high-energy limit \(16 M_0\), by expanding \((4m_i^2-2\alpha_i s)^2\sqrt{1-4m_i^2/s}\) and using the matched moments. In the repair it is strictly positive. The original base numerator has a positive limiting value, and above the grid each term added by the positive \(3/2\)-power stencils or the nonnegative midpoint Abel term is nonnegative. The equal-mass correction leaves this limit intact. For each fixed corrected list, \(a^4M_0\) thus dominates the terms with \(X\) on sufficiently late windows, since \(a\sim At\) and \(X=O(t^{-6})\). This establishes a positive high-carrier limit there for each fixed compact envelope.

The correction shifts \(M_1\) by its cubic moment times \(m_{\mathrm c}^2\). Its base point \(b\) controls \(M_2\) independently of the cubic shift. On a fixed geometry with \(X\ne0\) on the test support, the homogeneous constant coefficient can therefore be tuned to either sign by varying \(b\). This algebraic tunability is at fixed geometry. For the coupled branches at a fixed sufficiently small \(\epsilon\), each fixed corrected list still has eventual positivity for this high-carrier family. Positivity on all compact trace tests remains open.

## Replay

The Python companion evaluates the equal-mass correction exactly and checks the constant coefficient in an exact constant-potential oscillator model, after cancellation of both leading signed powers.
