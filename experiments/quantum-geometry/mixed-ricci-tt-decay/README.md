# Quantum TT emission from the preferred-clock Ricci vertex

The mixed spatial Ricci coupling gives a nonzero tree-level process for a heavy scalar moving relative to the clock. The rate vanishes at zero heavy momentum in that frame. The calculation uses the canonical free poles and the specified cubic vertex in infinite space. [Mixed vertex normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/1522) · [Clock action](https://github.com/the-omega-institute/trureturing-experiments/pull/1525) · [Research issue #1540](https://github.com/the-omega-institute/trureturing-experiments/issues/1540)

## Amplitude and normalization

Use units \(\hbar=c=1\). The TT dispersion is \(\omega=|\boldsymbol k|\). Each tensor polarization is a canonical massless field, with kinetic term \(\tfrac12(\partial_t h_\sigma)^2\), and its real spatial polarization tensor \(\epsilon_\sigma^{ij}\) has Euclidean norm one. The two distinct real scalar species have canonical Klein–Gordon normalization and masses \(M>m>0\). The coupling \(\lambda\) includes the conversion from the metric perturbation to the canonical TT field. With these conventions the stripped vertex is \(\lambda\,\mathcal R_{\rm lin}^{ij}\partial_i\phi_H\partial_j\phi_L\). There is one outgoing light scalar and one TT quantum, so the final-state measure has no identical-particle factor.

Write \(p=(E,\boldsymbol P)\) for the heavy four-momentum in the clock frame, \(P=|\boldsymbol P|\), \(q=p-k\) for the light output, \(k=(\omega,\omega\boldsymbol n)\) for the TT output, and \(\Delta=M^2-m^2\). The angle coordinate is \(u=\widehat{\boldsymbol P}\cdot\boldsymbol n\) for \(P>0\). On shell,
\[
  E^2-P^2=M^2,\qquad \omega=\frac{\Delta}{2(E-Pu)}.
\]
The linear spatial Ricci tensor supplies the factor \(\omega^2/2\), and transversality makes \(\epsilon_\sigma^{ij}P_i q_j=\epsilon_\sigma^{ij}P_iP_j\). For the unit-norm plus and cross tensors on the transverse screen,
\[
 \sum_\sigma|\mathcal M_\sigma|^2
       =\frac{\lambda^2\omega^4 P^4}{8}(1-u^2)^2 .
\]
At \(P=0\) the amplitude vanishes for every direction, although the two-body shell still exists. The fixed timelike clock direction is part of this vertex. The covariant unequal-mass spin-selection analysis assumes a different tensor content. [Kim and Shim, Appendix B.2](https://arxiv.org/abs/2010.14347)

## Integrating the two-body measure

The time in the rate is the clock-frame coordinate time. Use the usual pole measure \(d^3 k/[(2\pi)^3 2\omega]\) and the analogous positive-energy measure for the light scalar. The spatial delta function fixes \(q\). The energy delta function gives \((E-Pu)/E_L\) in the denominator from differentiating \(\omega+E_L\), where \(E_L=E-\omega>0\) on the shell. Including the incoming factor \(1/(2E)\) and integrating the azimuth gives
\[
 \frac{d\Gamma}{du}=
  \frac{\lambda^2 P^4 \Delta^5}{4096\pi E}\,
  \frac{(1-u^2)^2}{(E-Pu)^6}.
\]
To integrate, set \(\beta=P/E\) and \(u=(z+\beta)/(1+\beta z)\) as a change of variables. The factors of \(1+\beta z\) cancel:
\[
 \frac{(1-u^2)^2\,du}{(E-Pu)^6}
   =\frac{(1-z^2)^2}{M^6}\,dz .
\]
This identity gives
\[
 \Gamma(P)=\frac{\lambda^2 (M^2-m^2)^5P^4}{3840\pi E M^6}.
\]
The quartic suppression at small \(P\) is an observable consequence of the transverse gradients of the moving scalar within this tree calculation.

For \(P>0,\ \lambda\ne0\), conditioned on this emission channel, \(z\) has density \(15(1-z^2)^2/16\) on \([-1,1]\). The emitted energy is \(\Delta(E+Pz)/(2M^2)\). Its mean is \(\Delta E/(2M^2)\) and its variance is \(\Delta^2P^2/(28M^4)\), since the second moment of \(z\) is \(1/7\). These describe the specified channel. An interacting scattering construction for the quantum metric and clock remains open.

## Exact replay

For \(M=3,\ m=2,\ E=5,\ P=4\), the replay checks the polarization sum, the unchanged pole shell at rational transformed angles, and the angular moments. It obtains \(\pi\Gamma/\lambda^2=125/2187\), mean energy \(25/18\), and variance \(100/567\). At the transverse emission angle, the amplitude has squared plus coefficient \(2\lambda^2\), matching the fixed-mass vertex.

~~~sh
python3 ch39-mixed-ricci-tt-decay.py
~~~
