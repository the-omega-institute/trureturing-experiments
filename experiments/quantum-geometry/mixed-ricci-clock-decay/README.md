# Clock-scalar emission from the mixed spatial Ricci vertex

The propagating trace mode supplies a second quantum channel in the specified clock model. With both poles at unit speed, the clock-scalar rate starts at order \(P^2\) for incoming momentum relative to the clock, and the TT rate starts at order \(P^4\). Both vanish at rest. [Clock vacuum spectrum](https://github.com/the-omega-institute/trureturing-experiments/pull/1525) · [TT emission calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1541) · [Research issue #1544](https://github.com/the-omega-institute/trureturing-experiments/issues/1544)

## Reduced trace pole and amplitude

Use the two-derivative action with spatial curvature \(c\), shear \(a\), trace \(b\), and lapse-gradient coefficient \(f\). Take \(a=c=3,\ b=-4,\ f=3/5\). The reduced trace kinetic coefficient and spatial coefficient are
\[
 A=\frac{2a(a+3b)}{a+b}=54,\qquad B=\frac{4c^2}{f}-2c=54 .
\]
Both the trace and tensor poles have unit speed. Use the original metric coupling \(\lambda\) in the mixed spatial Ricci term. The canonical trace field is \(\sqrt{2A}\,\zeta\) and the canonical TT field is \(\sqrt{a/2}\,h^{\mathrm{TT}}\) in unit-norm polarizations.

Work about the flat clock background and zero scalar fields. The mixed cubic uses the linear intrinsic Ricci tensor, so it contains the spatial metric perturbation and both scalar perturbations. The volume factor and raised indices are evaluated on the background at this order. The linear matter fields give no source for the auxiliary variables on this background. The second-order auxiliary solutions multiply the first variation of the quadratic action with respect to those auxiliaries, which vanishes on the linear solutions. The canonical minimal matter action gives species-diagonal cubics.

Let \(M>m>0\) be the masses, \(E=\sqrt{M^2+P^2}\), and \(\Delta=M^2-m^2\). Write \(u\) for the cosine of the emission angle relative to the incoming momentum and \(k=\Delta/[2(E-Pu)]\) for the magnitude of the emitted momentum. The scalar metric \(\delta\gamma_{ij}=2\zeta\delta_{ij}\) has \(\delta\mathcal R_{ij}=(k_i k_j+k^2\delta_{ij})\zeta\). Contracting with the incoming and outgoing scalar momenta gives the amplitude, up to a common phase,
\[
 \mathcal M_{\mathrm{s}}=\frac{\lambda}{\sqrt{2A}}\,k^2
     [P^2(1+u^2)-2kPu].
\]
The longitudinal term linear in \(P\) is present for the trace polarization.

## Exact angular rate

The radial integral and incoming pole normalization give \(d\Gamma_{\mathrm{s}}/du=|\mathcal M_{\mathrm{s}}|^2 k/[16\pi E(E-Pu)]\). With \(\beta=P/E\), set \(u=(z+\beta)/(1+\beta z)\) and \(K=\Delta E/(2M^2)\). Then \(k=K(1+\beta z)\). This gives
\[
 \begin{aligned}
  Q(z)&=P^2[(1+\beta z)^2+(z+\beta)^2]-2KP(z+\beta)(1+\beta z)^2,\\
  \Gamma_{\mathrm{s}}
     &=\frac{\lambda^2\Delta^5}{1024\pi A E M^6}
       \int_{-1}^1 Q(z)^2\,dz.
 \end{aligned}
\]
For the coefficients \(Q=c_0+c_1z+c_2z^2+c_3z^3\), the integral equals
\[
 2\left[c_0^2+\frac{c_1^2+2c_0c_2}{3}
          +\frac{c_2^2+2c_1c_3}{5}+\frac{c_3^2}{7}\right].
\]

With \(K_*=\Delta/(2M)\), the first-order term of \(Q\) is \(-2K_*Pz\). The integrated square is even in \(P\). Therefore
\[
  \Gamma_{\mathrm{s}}=\frac{\lambda^2 K_*^7}{12\pi A M^2}P^2+O(P^4),
  \qquad
  \Gamma_{\mathrm{TT}}=\frac{\lambda^2 K_*^5}{60\pi a E M}P^4,
  \qquad
  \frac{\Gamma_{\mathrm{s}}}{\Gamma_{\mathrm{TT}}}
       =\frac{5aK_*^2}{A P^2}+O(1)
\]
for nonzero \(\lambda\) and sufficiently small \(P>0\). The rates are per unit clock-frame time. These are perturbative channels about the supplied stable flat poles. A nonlinear interacting scattering construction remains open.

## Exact replay

For \(M=3,\ m=2,\ E=5,\ P=4\), the replay obtains
\(\pi\Gamma_{\mathrm{s}}/\lambda^2=54413777/3571283520\) and
\(\pi\Gamma_{\mathrm{TT}}/\lambda^2=250/6561\).
It checks the angular transform and uses exact rational integration of the polynomial square.

~~~sh
python3 ch39-mixed-ricci-clock-decay.py
~~~
