# High-energy phase volume of a single standing Fourier pair in material area time

Fix the mean logarithmic trace and the mean canonical momentum in the exact homogeneous material-area reduction. The common real Fourier space consists of a single sine and cosine pair. The resulting four-dimensional classical sublevel volume grows as the fifth power of the logarithm of the energy, with an explicit coefficient. The high-energy shape of the sublevel is anisotropic even though the spatial translation symmetry is exact.

## The finite-dimensional Hamiltonian

Use one positive expanding reference reading, the fixed positive material rest law and the global logarithmic Darboux coordinates \(q,P\) with \(R=R_*e^q\), \(u=P/R\). Write \(R_0=R_*e^{\bar q}>0\) and prescribe arbitrary real means \(\bar q,\bar P\). Express the nonconstant fields in polar coordinates,

\[
 q=\bar q+A\cos(x-\theta),\qquad
 P=\bar P+B\cos(x-\theta)+C\sin(x-\theta),\qquad A\ge0.
\]

Translation invariance makes the energy independent of \(\theta\). The exact energy is bounded above and below by positive constant multiples of

\[
 \int e^q\,dx+\int e^{u-q}\,dx+
                  \operatorname{TV}(u-2q/3).
 \tag{1}
\]

Indeed the dimensionless matter energy \(E_*(j/m_0)\) is between \(\max(1,|j/m_0|)\) and \(1+|j/m_0|\). The latter follows from \(E_*(0)=1\) and the derivative bound \(|E_*'|\le1\). The exact energy and the signed orthonormal momentum then give (1). Constants may depend on the fixed reference geometry and matter coefficient. [Exact logarithmic Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

## Scales of bounded sublevels

Let \(L=\log E\) and take \(E\) large. The first integral in (1), restricted to a neighborhood of the maximum of \(q\) of length at least \(c/(1+A)\), gives

\[
                     A\le L+O(\log L).
\]

To bound the remaining coordinates, there is always a point with \(P=\bar P\). At that point \(|u|\le |\bar P|e^A/R_0\). The variation bound in (1) then gives \(\|u\|_\infty\le E^{O(1)}\) and also \(\|P\|_\infty\le E^{O(1)}\). Since \(q\) and \(P\) have fixed degree, their derivatives are bounded by their respective nonconstant coefficients. The formula for \(u=P/R\) gives \(\|(u-q)'\|_\infty\le E^{O(1)}\). On a neighborhood of a maximum of \(u-q\) with length at least \(E^{-C_0}\) its value differs from that maximum by at most one. Applying the second integral of (1) proves \(\max (u-q)\le C_1 L\).

Evaluate this inequality at a point with \(\cos(x-\theta)=\operatorname{sgn}(B)/(2(1+A))\) and the sign of \(\sin(x-\theta)\) chosen to agree with \(C\). When either coefficient is zero, either sign may be chosen. There \(|q-\bar q|\le1/2\), and

\[
 P\ge\bar P+\frac{|B|}{2(1+A)}+\frac{\sqrt 3}{2}|C|.
\]

Consequently

\[
                   |B|\le C_2 (1+A)L,\qquad |C|\le C_2 L.       \tag{2}
\]

All constants in (2) are uniform over the sublevel for the two fixed means. Introduce \(\alpha=A/L\), \(b=B/L^2\) and \(c_1=C/L\). The rescaled sublevels lie in a fixed bounded set.

## High-energy exponent

Take rescaled coordinates with \(\alpha>0\) and \(b>0\), and put \(t=b/\alpha\). Along the two crossings of the changing logarithmic trace set \(s=A\cos(x-\theta)\). For \(s\) in any fixed compact interval one has

\[
 \frac{u-q}{L}\longrightarrow
            \frac{(ts\pm c_1)e^{-s}}{R_0}
\]

uniformly, since \(\sin(x-\theta)=\pm\sqrt{1-s^2/A^2}\). The maximum over both signs and all real \(s\) is

\[
                 \Lambda(t,c_1)=\frac{t}{R_0}
                                       e^{|c_1|/t-1}.
 \tag{3}
\]

For completeness, on the full intervals \(-A\le s\le A\), the term \(P/L\) equals \(\bar P/L+ts\pm c_1\sqrt{1-s^2/A^2}\). For \(s\) large positive, its absolute value is bounded by \(C(1+s)\), and exponential decay gives an arbitrarily small positive upper bound for \(u/L\). Also \(-q/L\le|\bar q|/L\) on the positive side. On the negative side with sufficiently large \(|s|\), \(P/L\le -(t/2)|s|\) and the negative exponential term dominates \(-q/L\) uniformly. Thus the maximum of \((u-q)/L\) tends to (3).

The same maximum governs the logarithmic rate of its integral exponential. The upper bound follows immediately by integration. For a lower bound, choose a finite \(s\)-interval about the maximizer on the maximizing crossing. The \(x\)-measure of this interval is at least a constant times \(1/A\). The uniform convergence on fixed \(s\)-intervals gives an exponential lower bound with logarithmic rate arbitrarily close to \(\Lambda\). Hence

\[
          L^{-1}\log\int e^{u-q}\,dx\longrightarrow\Lambda.
\]

The positive configuration integral has rate \(\alpha\), by the maximum neighborhood estimate. The variation term is bounded above by a polynomial in \(L\) times \(e^A\), by differentiating \(u=P/R\) and using the explicit finite coefficients. Using both sides of (1) yields

\[
                   \frac{\log H}{\log E}
                    \longrightarrow\max(\alpha,\Lambda).
 \tag{4}
\]

If \(\alpha>0\) and \(b<0\), choose a fixed interval on which \(\cos(x-\theta)\le-1/2\). There \(P\) is uniformly positive of order \(L^2\), and \(R\) is exponentially small in \(L\). The second term of (1) then grows faster than \(E^p\) for every fixed \(p\).

These conclusions give an almost-everywhere limit of the indicator of \(H\le E\) in the rescaled coordinates. The limiting region is

\[
   0<\alpha<1,\qquad 0<t<eR_0,\qquad
              |c_1|<t\log(eR_0/t),\qquad b=\alpha t.
 \tag{5}
\]

The exceptional sets \(\alpha=0\), \(b=0\), \(\alpha=1\), and \(\Lambda=1\) have zero Lebesgue measure.

## Asymptotic Liouville volume

The real Fourier basis is \(\cos x/\sqrt\pi,\sin x/\sqrt\pi\) in the coordinate \(L^2(dx)\) pairing. Therefore the Liouville measure in the four-dimensional coefficient space is \(\pi^2 A\,dA\,dB\,dC\,d\theta\). The extra factor \(A\) is the configuration polar Jacobian, while the momentum rotation has determinant one. In the rescaled variables the measure is \(\pi^2 L^5\alpha\,d\alpha\,db\,dc_1\,d\theta\).

Uniform boundedness (2) and almost-everywhere convergence to (5) permit dominated convergence. Changing from \(b\) to \(t\) gives the additional factor \(\alpha\) at fixed \(\alpha\). Thus

\[
 \begin{aligned}
 \lim_{E\to\infty}\frac{\operatorname{vol}_4\{H\le E\}}{(\log E)^5}
 &=2\pi^3\int_0^1\alpha^2\,d\alpha
                   \int_0^{eR_0}2t\log(eR_0/t)\,dt\\
 &=\frac{\pi^3e^2R_0^2}{3}.
 \end{aligned}
\]

The coefficient depends on the mean trace magnitude \(R_0\). The fixed mean momentum and the positive reference coupling factors contribute only subleading effects. This is a classical four-dimensional phase volume. A quantum spectral counting asymptotic for the reciprocal coherent operator requires separate control of its nonlocal smoothing.

## Replay

The standard-library companion pins the exact energy, verifies the crossing asymptotics for explicit scaled profiles, the coordinates of the maximum (3), and the limiting volume integral.

~~~sh
python3 -B ch39-radiation-one-pair-phase-volume.py
~~~
