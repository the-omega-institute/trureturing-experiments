# Anisotropic cutoff laws for the bare stress of a charged scalar background

On the exact charged radiation geometry, a cutoff adapted to the longitudinal and transverse frequency scales contains order \(\Lambda^2\) real Klein–Gordon modes. Its endpoint stress has an explicit limiting mean and variance per \(\Lambda^2\). At the coupled observation time \(t=\tau/\Lambda\), the bare energy has different coefficients and still admits a central limit theorem. The limiting mean at fixed \(\tau>0\) is strictly larger than the iterated endpoint value.

## Modes and cutoff

Use the expanding homogeneous Einstein–radiation–scalar model with fixed nonzero background charge \(J\), positive shear \(S\), \(L=\sqrt{S^2+3\kappa J^2/2}\), and \(\delta=(1-S/L)/3\). Put \(\ell=2\delta\), \(r=1-\delta\). As the proper-time distance \(t\) to the past endpoint tends to zero, the spatial scale factors are \(b_x\sim b_0t^{1-\ell}\), \(a\sim a_0t^\delta\), with \(b_0a_0^2=L\). Use a rectangular coordinate torus of unit coordinate volume and the corresponding normalized real sine and cosine modes. There are two real modes per nonzero pair of opposite reciprocal lattice vectors. Exclude the zero vector. Fix the test field mass and the regular observation slice used to prepare its instantaneous vacuum.

Write \(k\) for the longitudinal wave number and \(k_\perp\) for the transverse vector. The cutoff is
\[
 \mathcal K_\Lambda=\left\{(k,k_\perp)\ne0:
    x^2+|y|^2\le1,\quad x=\frac{k}{b_0\Lambda^\ell},
                     \quad y=\frac{k_\perp}{a_0\Lambda^r}\right\}.
\]
The scaled lattice cell has volume \((2\pi)^3/(L\Lambda^2)\), since \(\ell+2r=2\). The real mode count therefore satisfies
\[
 D_\Lambda/\Lambda^2\longrightarrow
                   \frac{L}{(2\pi)^3}\frac{4\pi}{3}.
 \tag{1}
\]
The same lattice normalization applies to sums of any bounded function of \((x,y)\) that is continuous on the closed ball away from the origin. This follows by rectangular Riemann sums, since the origin and the boundary sphere have measure zero.

For each \((x,y)\ne0\) in the unit ball, let \(u\in(0,1]\) and \(\alpha\in[0,1]\) be specified by
\[
 x^2 u^{-2\ell}+|y|^2 u^{-2r}=1,\qquad \alpha=x^2u^{-2\ell}.
 \tag{2}
\]
Here \(\alpha\) is the direction parameter of the uniform high-frequency transfer. Its pushforward of ball volume has density
\[
                         \pi\frac{r+(\ell-r)\alpha}{\sqrt{\alpha}}\,d\alpha .
 \tag{3}
\]
Indeed \(x=\pm\sqrt\alpha\,u^\ell\), \(|y|=\sqrt{1-\alpha}\,u^r\). For \(x>0\) the absolute Jacobian in \(x,|y|\), multiplied by the transverse radial factor \(|y|\), is \(u[r+(\ell-r)\alpha]/(2\sqrt\alpha)\). Integrating over both signs, azimuth and \(0<u\le1\) gives (3). Its mass is \(4\pi/3\), and the fraction with \(\alpha\le a\) is \((3r/2)\sqrt a+((\ell-r)/2)a^{3/2}\). The lattice with \(k=0\) has order \(\Lambda^{2r}\) real modes, giving zero fraction in (1).

## Endpoint stress cutoff

Let \(u_\alpha\) be the unit-current model solution
\[
 u_\alpha''+q_\alpha^2u_\alpha=0,\qquad
 q_\alpha^2(s)=\alpha e^{2\ell s}+(1-\alpha)e^{2rs},
 \qquad
 u_\alpha(s)=a_\alpha+b_\alpha s+o(1)\quad(s\to-\infty).
\]
It is the future positive WKB mode defined in the directional transfer. The test mode with proper-time data \(\chi=A+B\log t+o(1)\) has \(|B|^2=|b_\alpha|^2/L+o(1)\), uniformly as physical wave number increases over all directions. The \(\alpha\) of that result equals (2) because its matching scale is \(h=1/(\Lambda u)\). The profile \(|b_\alpha|^2\) is continuous and bounded below by a positive constant.

The finite-cutoff bare endpoint stress ratio to the background scalar is a sum of the commuting positive operators \(Z_n=L^2\widehat B_n^2/J^2\). It is obtained by taking the proper-time endpoint first in each normalized real mode. In the specified product vacuum, \(Z_n\) has law \(m_n\chi^2_1\), with \(m_n=\hbar L^2|B_n|^2/J^2\). If \(C=\hbar L/J^2\), its asymptotic mean profile is \(m(\alpha)=C|b_\alpha|^2\). Denote the exact vacuum sum mean by \(\mu_\Lambda\) and its variance by \(\sigma_\Lambda^2\). Uniform directional transfer, boundedness of the coefficients on the finitely many low modes, and (1)–(3) give
\[
 \frac{\mu_\Lambda}{\Lambda^2}\longrightarrow
  \frac{L}{(2\pi)^3}\int_0^1 m(\alpha)
                \pi\frac{r+(\ell-r)\alpha}{\sqrt{\alpha}}\,d\alpha,\qquad
 \frac{\sigma_\Lambda^2}{\Lambda^2}\longrightarrow
  \frac{2L}{(2\pi)^3}\int_0^1 m(\alpha)^2
                \pi\frac{r+(\ell-r)\alpha}{\sqrt{\alpha}}\,d\alpha .
 \tag{4}
\]
In particular \(\sigma_\Lambda\) is of order \(\Lambda\). The exact mean \(\mu_\Lambda\) is used for Gaussian centering, since (4) alone controls its error only on the larger scale \(\Lambda^2\).

In the product vacuum the centered third absolute moments are uniformly bounded. Dividing their sum by \(\sigma_\Lambda^3\) gives order \(\Lambda^{-1}\), so the standardized cutoff law converges to a standard normal. It converges in total variation as well. Even with any fixed finite set of omitted modes, the high-mode characteristic function modulus has the bound
\[
 \big(1+c\,v^2/D_\Lambda\big)^{-D_\Lambda/8}
\]
for fixed \(c>0\) and sufficiently large \(\Lambda\). This follows from the factors \((1+4m_n^2v^2/\sigma_\Lambda^2)^{-1/4}\) and from the positive lower bound on high \(m_n\). As \(D_\Lambda\) increases, the bound decreases pointwise for fixed \(v\). Choosing any sufficiently large lower value of \(D_\Lambda\) gives a common integrable bound. Dominated Fourier inversion gives uniform convergence of the densities and then \(L^1\) convergence by Scheffé's lemma.

For a fixed normal input state, compress to a finite set of mode factors with vacuum on the complement. These compressions converge in trace norm as the finite set exhausts the modes, since the projections increase strongly to the identity in the chosen Fock representation. For each such compressed state a fixed finite head has a tight distribution and contributes a characteristic multiplier tending to one after division by \(\sigma_\Lambda\). The vacuum tail and the head are independent, so the same integrable bound gives the Gaussian total variation limit there. Contractivity of measurement extends the limit to the original state. It also follows that the sum divided by \(\Lambda^2\) converges in probability to the first coefficient in (4). These statewise conclusions require no finite stress moment of the input state.

## Coupled time and cutoff

For \(\tau>0\), observe the exact mode energy at \(t=\tau/\Lambda\). Keep the same initial vacuum prescription. Put \(T'(t)=L/V(t)\) with \(T(t)-\log t\to0\) and \(u_{\rm ex}=\sqrt L\,\chi\), as in the directional derivation. To distinguish this mode amplitude from the radial variable \(u\) of (2), write \(s=\log(\tau u)\) in the limiting profile. Let
\[
 G_\tau(x,y)=|u_\alpha'(s)|^2+q_\alpha(s)^2|u_\alpha(s)|^2,\qquad
 Q_\tau(x,y)=x^2\tau^{2\ell}+|y|^2\tau^{2r}=q_\alpha(s)^2 .
 \tag{5}
\]
The exact spatially averaged mode energy ratio to its homogeneous scalar background is the oscillator quadratic assembled from the pair \(u_{\rm ex},u_{{\rm ex},T}\) with frequency \(w=(V/L)\Omega\). With \(a_n,a_n^\dagger\) the normalized mode operators, it has the form
\[
 Y_n(t)=C\left[
   G_n(t)(2a_n^\dagger a_n+1)
           +F_n(t)a_n^2+\overline{F_n(t)}(a_n^\dagger)^2\right],
\quad G_n=|u_{{\rm ex},T}|^2+w^2|u_{\rm ex}|^2,\quad
 F_n=u_{{\rm ex},T}^2+w^2u_{\rm ex}^2.
 \tag{6}
\]
Indeed the classical energy ratio is \(V^2(|\dot\chi|^2+\Omega^2|\chi|^2)/J^2\), and the operator has the canonical substitution \(\sqrt\hbar(u_{\rm ex} a_n+\overline{u_{\rm ex}}a_n^\dagger)\) in the \(u_{\rm ex}\) coordinate. The conserved current gives \(|F_n|^2=G_n^2-w^2\). The vacuum mean and variance in (6) are \(CG_n\) and \(2C^2|F_n|^2\), by applying the operator once to the vacuum vector.

The uniform mode transfer on bounded rescaled intervals gives \(G_n(\tau/\Lambda)\to G_\tau(x,y)\) uniformly on closed scaled regions separated from the origin, for \(\tau\) in a fixed compact positive interval. The corresponding time variable is \(T(\tau/\Lambda)-T(h)=\log(\tau u)+o(1)\). There is a bound on all included \(G_n\), independent of \(\Lambda\) at each fixed \(\tau\). Indeed the exact scaled state at normalized time \(s=0\) is uniformly bounded for high physical frequencies by the WKB comparison. The integrable comparison on negative \(s\) gives \(|u_{\rm ex}|\le C_1(1+|s|)\), \(|u_{{\rm ex},T}|\le C_1\), with \(w^2\le C_2e^{2\ell s}\). For positive \(s\) one only needs the fixed bounded interval \(s\le\log\tau+o(1)\), since \(u\le1\). The finitely many low physical frequencies obey the charged fixed-mode asymptotics. Therefore the contribution from a small scaled ball around the origin tends uniformly to zero after division by \(\Lambda^2\) and shrinking that ball.

The same Riemann argument as above yields the leading mean and variance of the sum of (6):
\[
 M(\tau)=\frac{CL}{(2\pi)^3}\int_{B^3}G_\tau\,dx\,dy,\qquad
 V(\tau)=\frac{2C^2L}{(2\pi)^3}
                   \int_{B^3}(G_\tau^2-Q_\tau)\,dx\,dy .
 \tag{7}
\]
Here \(M(\tau)\) and \(V(\tau)\) are coefficients after dividing respectively the exact vacuum mean and variance by \(\Lambda^2\). The second is strictly positive. Near the scaled origin \(u\to0\) uniformly in direction, \(G_\tau-|b_\alpha|^2\to0\) uniformly and \(Q_\tau\to0\). The uniform positive lower bound of \(|b_\alpha|^2\) therefore gives a positive integrand on a set of positive volume. The same domination shows that both coefficients tend to (4) as \(\tau\downarrow0\). Also \(d(|u_\alpha'|^2+q_\alpha^2|u_\alpha|^2)/ds=(q_\alpha^2)'|u_\alpha|^2>0\), since the unit current excludes zeros of \(u_\alpha\). Thus \(M(\tau)\) is strictly increasing and exceeds the iterated endpoint mean for every \(\tau>0\).

For each \(\tau>0\) the centered and standardized finite-time law converges weakly to the standard normal. The vacuum centered fourth absolute moments of (6) are uniformly bounded, since two applications of the centered quadratic to the vacuum involve at most four quanta and all its coefficients are bounded. This gives a Lyapunov estimate using (7). For a fixed normal state compressed to finite head modes, the head measures are uniformly tight even though the operators depend on \(\Lambda\). To prove this, compress its finite-mode density matrix further to bounded occupation number, in trace norm. There the uniform bound on the coefficients of the positive quadratic gives uniformly bounded expectation, and Markov's inequality gives tightness. Contractivity extends tightness to the full head state. Its scaled head tends to zero in probability, while the independent vacuum tail has the same Gaussian limit. Trace-norm approximation extends the weak limit to any fixed normal state. At each finite cutoff and finite positive time the energy is a sum of finitely many positive oscillator quadratics with pure point spectrum, so its probability law and the normal law have total variation distance one. The endpoint law in (4) uses the continuous squared-quadrature observables instead.

Both cutoff limits use bare test-field observables on a prescribed charged geometry. They leave the covariantly renormalized stress and its gravitational response open.

## Replay

The companion verifies the pinned directional and longitudinal sources, the direction-volume formula by lattice sums, and the finite-time single-oscillator expectation and variance formulas.
Run it in this directory in a checkout containing the two source artifacts. [Directional transfer](https://github.com/the-omega-institute/trureturing-experiments/blob/2ebc2e73c9d0edc556ec13f2d62c8aac054982ab/experiments/quantum-geometry/radiation-charged-directional-ultraviolet/README.md) · [Longitudinal stress tower](https://github.com/the-omega-institute/trureturing-experiments/blob/13665e15ae1039b5fabe1a55b03376c496ebdbc0/experiments/quantum-geometry/radiation-charged-longitudinal-ultraviolet/README.md)

~~~sh
python3 -B ch39-radiation-charged-anisotropic-stress-cutoff.py
~~~
