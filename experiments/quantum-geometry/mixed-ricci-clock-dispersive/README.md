# Clock emission with curvature-square dispersion

A scalar-curvature square changes the emitted clock pole without changing the mixed cubic or the flat TT pole. The tree clock channel still starts at order \(P^2\) in the incoming momentum relative to the clock. Its leading coefficient strictly decreases as the positive quartic dispersion is increased with the masses and canonical coupling held fixed. [Spatial curvature-square calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1539) · [Linear-dispersion clock emission](https://github.com/the-omega-institute/trureturing-experiments/pull/1545) · [Research issue #1546](https://github.com/the-omega-institute/trureturing-experiments/issues/1546)

## Pole, radial root and measure

Use the stable trace mode with reduced kinetic coefficient \(A>0\) and unit low-wave-number speed. Adding \(-g\mathcal R^2\) with \(g\ge0\) gives
\[
 \omega(k)=\sqrt{k^2+\gamma k^4},\qquad \gamma=16g/A .
\]
Write \(\lambda_s=\lambda/\sqrt{2A}\) using the original mixed spatial metric coupling \(\lambda\). The tree trace vertex is \(\lambda_s k^2[P^2(1+u^2)-2kPu]\), where \(P\) is the heavy spatial momentum in the clock frame and \(u\) is the emission-angle cosine. Its shell equation at heavy mass \(M\) and light mass \(m<M\) is
\[
 \omega(k)+E_l(k,P,u)=E,\qquad
 E_l(k,P,u)=\sqrt{m^2+k^2+P^2-2kPu},\quad E=\sqrt{M^2+P^2}.
\]
At \(k=0\) the left side is strictly less than \(E\), and it tends to infinity with \(k\). The derivative is
\[
 J=\omega'(k)+(k-Pu)/E_l.
\]
Since \(\omega'\ge1\) and \(|k-Pu|<E_l\), this derivative is positive and there is one positive radial root for each direction. The radial pole and energy delta function give the directional rate
\[
 \frac{d\Gamma}{d\Omega}
    =\frac{|\mathcal M_s|^2 k^2}{32\pi^2 E\,\omega(k)E_l J}.
\]
Here the canonical trace pole gives the factor \(1/(2\omega)\). The dispersive energy in the residue and the derivative in the radial delta are both needed.

## Leading clock-frame rate

At \(P=0\) let \(k_0\) be the root and set \(\omega_0=\omega(k_0)\), \(E_{l0}=\sqrt{m^2+k_0^2}\). The amplitude vanishes at \(P=0\). The leading term in its square is \(4\lambda_s^2 k_0^6 P^2 u^2\), and the denominator is smooth in \(P\) near zero. Integrating \(u^2\) over solid angle gives \(4\pi/3\). The total is even in signed \(P\), by sending \(u\) to \(-u\), so
\[
 \Gamma_s(P)=C_\gamma P^2+O(P^4),\qquad
 C_\gamma=\frac{\lambda_s^2 k_0^8}
       {6\pi M\,\omega_0(E_{l0}\omega'_0+k_0)}
   =\frac{\lambda_s^2 k_0^7}{6\pi M(M+2E_{l0}\gamma k_0^2)}.
\]
In the second form use \(E_{l0}+\omega_0=M\) and \(\omega'_0=(k_0+2\gamma k_0^3)/\omega_0\).

For nonzero coupling, \(C_\gamma\) strictly decreases with \(\gamma\ge0\). Increasing \(\gamma\) lowers the root \(k_0\), so the numerator decreases. For the denominator write
\[
 E_{l0}\gamma k_0^2
 = \frac{E_{l0}}{k_0^2}\bigl(M^2+m^2-2ME_{l0}\bigr).
\]
Both nonnegative factors are increasing as \(k_0\) decreases, with the first strictly increasing. At \(\gamma=0\), \(k_0=(M^2-m^2)/(2M)\) and the formula becomes \(C_0=\lambda_s^2 k_0^7/(6\pi M^2)\). These rates concern the stipulated free dispersion and tree coupling. The interacting quantum theory remains open.

## Exact rational replay

The fixture takes \(k_0=1\), \(m=4/3\), \(M=35/12\), and \(\gamma=9/16\). It has \(\omega_0=5/4\), \(E_{l0}=5/3\), and \(\omega'_0=17/10\). The replay checks \(\pi C_\gamma/\lambda_s^2=48/4025\) and compares it with the exact linear-pole coefficient for the same masses.

~~~sh
python3 ch39-mixed-ricci-clock-dispersive.py
~~~
