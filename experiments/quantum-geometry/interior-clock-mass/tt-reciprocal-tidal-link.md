# Reciprocal near-zone tidal exchange with material loss

Two free-free longitudinal rods at a separation of 1 m have a near-zone gravitational exchange rate of magnitude \(9.53\times10^{-18}\ {\rm s}^{-1}\) in the point-quadrupole model. At a material quality factor of \(10^7\), a hold of about 135 s reaches the calculated all-duration thermal limit to the displayed precision. The corresponding power transfer is \(3.38\times10^{-31}\). Two independent material baths of equal occupation must each remain below about \(2.72\times10^{-31}\) to retain a negative partial transpose at input coherence amplitude \(0.8\). The shorter separation increases the driven response while the measured material linewidth still limits coherent transfer. [Far-separated first pass](tt-passive-tidal-link.md) · [Resonant quadrupole interaction in linearized gravity](https://doi.org/10.1140/epjc/s10052-020-8375-y)

## Separate the exchange from the damping

Take identical resonant modes with longitudinal axes along \(x\) and separation \(D\) along \(z\). Set \(y=\omega D/c\) for carrier angular frequency \(\omega\) and write the dimensionless retarded tidal transfer as

$$
Z(y)=\tfrac58 e^{iy}\left(\frac{3}{2y}+\frac{3i}{y^2}
                 -\frac{15}{2y^3}-\frac{27i}{2y^4}+\frac{27}{2y^5}\right).
$$

Using the same displacement sign at both sites, the rotating-frame off-diagonal drift is \(+i\gamma_g Z=-k/2-iJ\). Each rod's isolated radiative energy linewidth is \(\gamma_g\). The exchange is \(J=-\gamma_g\operatorname{Re}Z\), and the collective energy damping is \(k=2\gamma_g\operatorname{Im}Z=\gamma_g A(y)\), where

$$
A(y)=\frac58\int_{-1}^1(9/16+3\mu^2/8+9\mu^4/16)\cos(y\mu)\,d\mu .
$$

The angular integral gives \(|A|\le1\) and is numerically stable at small \(y\), where the polynomial expression for \(\operatorname{Im}Z\) contains large cancelling terms. The real part of \(Z\) grows as \(135/(16y^5)\) toward the near zone. Passivity bounds the radiation damping matrix and allows this large reactive part. Changing one local mode phase by \(\pi\) flips the signs of \(k,J\) together, leaving the power and noise below invariant. [Retarded and on-shell normalization](tt-passive-tidal-link.md)

A separate Newtonian calculation gives the leading static coupling. For odd longitudinal displacement shape \(f(s)=\sin(\pi s/L)\), the mixed stiffness for two line distributions is \(G\iint f(s)f(t)\partial_{s-t}^2[D^2+(s-t)^2]^{-1/2}\,dm_s\,dm_t\). The constant part \(-D^{-3}\) integrates to zero. The next term \(9(s-t)^2/(2D^5)\) yields \(-9(\int sf(s)\,dm_s)^2/D^5\). Writing the quadrupole amplitude per displacement as \(q'=2\sqrt{2/3}\int sf(s)\,dm_s\) and the mode mass as \(m_{\rm eff}\) gives

$$J_{\rm static}=-\frac{27G(q')^2}{16m_{\rm eff}\omega D^5}.$$

Here the cross term in oscillator energy is converted to frequency by the zero-point displacement and the rotating-wave approximation. It agrees with the leading term from \(Z\). The replay also evaluates the unexpanded line integral. Monopole gravity and local tidal frequency shifts can move or detune the full rods. This calculation uses the longitudinal modes after isolating the centers of mass and tuning the two shifted resonances. The point-quadrupole expansion requires \(D\) large relative to the rod dimensions.

## What the receiver can observe

Let the material energy linewidth be \(\gamma_m>0\) at both sites, \(d=\gamma_m+\gamma_g\), and let both material reservoirs have mean occupation \(N\). The radiative input is vacuum and the receiver starts in vacuum. The only initially occupied system mode can be the source, including a source prepared in the vacuum and one-quantum subspace entangled with a reference. Assume time-independent broadband baths over the two loaded resonances and a passive, rotating-wave interaction with the same carrier at both sites. The drift has normal modes with energy linewidths \(d\pm k\) and frequency shifts \(\pm J\). With \(x=dt,\ a=|k|/d,\ j=J/d,\ m=\gamma_m/d\), the received power and added mean occupation are

$$
\eta=e^{-x}\big[\sinh^2(ax/2)+\sin^2(jx)\big],\qquad
n=mN f_a(x),\qquad
f_a(x)=\int_0^x e^{-u}\cosh(au)\,du.
$$

The amplitude follows by taking the difference of the two normal-mode propagators. Independent equal material baths give the same Langevin noise drive to both modes, and their decays give the two terms of \(f_a\). A phase-insensitive Gaussian channel with these \(\eta,n\) gives the single-rail finite-window negative-partial-transpose criterion \(n(1+n-\eta)<|\lambda|^2\eta\) for input coherence amplitude \(\lambda\), \(|\lambda|\le1\). The no-go bound below applies to that encoding and test. [Frozen single-rail criterion](https://github.com/the-omega-institute/trureturing/blob/b866be820b0d7dc5dbf49114d2023fcca0504876/D5/S3/Quantum/QuantumChannels/FockAttenuator/ThermalSingleRail.lean#L136)

For perfect input coherence the criterion reduces to \(n<\eta\), by factoring the quadratic at equality as \((n-\eta)(1+n)\). Set \(K=j^2+a^2/4\). Using \(|\sin z|\le|z|\), \(\sinh z\le ze^z\) for \(z\ge0\), and \(f_a(x)\ge1-e^{-x}\), one gets

$$
\frac{\eta}{f_a(x)}
\le K\frac{x^2 e^{-(1-a)x}}{1-e^{-x}}
\le \frac{K}{(1-a)^2} C_*,\qquad
C_*=\max_{u>0}\frac{u^2}{e^u-1}=0.647610237892\ldots .
$$

The maximum lies at \(u_*=1.593624260040\ldots\), the unique positive solution of \(2(1-e^{-u})=u\). Thus \(N\ge K C_* /[m(1-a)^2]\) precludes this entanglement transfer at every positive hold. For imperfect visibility, let \(E=4K/[e^2(1-a)^2]\), which bounds \(\eta\). When \(E<1\), multiply the upper bound on \(N\) by \(\min(1,|\lambda|^2/(1-E))\). This uses the two necessary inequalities \(n<\eta\) and \(n(1-\eta)<|\lambda|^2\eta\). A lower bound on the optimal tolerable \(N\) follows by inserting \(x=u_*\) in the exact positive root of \(n(1+n-\eta)=|\lambda|^2\eta\). For weak exchange and weak collective damping the two brackets agree at the displayed precision.

## Maximizing the envelope at fixed damping

Write \(b=1-a>0\). The logarithmic derivative of the envelope \(x^2e^{-bx}/(1-e^{-x})\) is \(H(x)-b\), where

$$H(x)=\frac{2}{x}-\frac{1}{e^x-1}.$$

Since \(2\sinh(x/2)>x\) for positive \(x\), we have

$$H'(x)=-\frac{2}{x^2}+\frac{1}{4\sinh^2(x/2)}<-\frac{1}{x^2}.$$

Also \(1/x<H(x)<2/x\), from \(e^x-1>x\) and positivity of the exponential denominator. Thus there is a unique root \(x_b\in(1/b,2/b)\) of \(H(x_b)=b\). The sign of the logarithmic derivative on either side makes \(x_b\) the unique global maximum of this envelope.

Set \(u=bx\). The rescaled coefficient is \(C(a)=u_b^2e^{-u_b}/(1-e^{-u_b/b})\) at \(u_b=bx_b\). For \(a>0\), comparison with the denominator \(1-e^{-u_b}\) gives \(C(a)<C_*\). At \(a=0\) the equality case is \(x_b=u_*\). Evaluating at \(u=2\) gives \(C(a)>4/e^2\). The receiver's transfer-to-loading ratio therefore obeys \(\eta/f_a\le KC(a)/b^2\). The maximizing time for the full channel also depends on the sine and hyperbolic sine factors and the exact material loading.

| \(a\) | Envelope maximum at \(x_b\) | \(C(a)\) |
| ---: | ---: | ---: |
| 0 | 1.5936242600 | 0.647610237892 |
| 0.25 | 2.3323576185 | 0.589331389326 |
| 0.50 | 3.8300160963 | 0.552326446878 |
| 0.90 | 19.9999995878 | 0.541341134062 |

The replay solves for \(u\) in \((1,2)\) and uses \(\exp(-x)\) in the stationary equation to keep the calculation finite for large \(x\). The rod benchmark below uses its own independently calculated damping fraction. [Formalization issue](https://github.com/the-omega-institute/trureturing/issues/41057)

## Reproducible benchmark

Use the free-free rods of the first-pass experiment. The density is \(8570\ {\rm kg\,m^{-3}}\), sound speed is \(5000\ {\rm m\,s^{-1}}\), frequency is 18.74 kHz, length is 0.1334 m, radius is \(L/5\), and each rod has mass 2.5568 kg. Neglect transverse elastic displacement and take material quality factor \(10^7\) and \(|\lambda|=0.8\).

| \(D\) | \(|J|\), \({\rm s^{-1}}\) | \(\eta\) at 135.34 s | Threshold on each material bath occupation |
| ---: | ---: | ---: | ---: |
| 1 m | \(9.5324\times10^{-18}\) | \(3.3820\times10^{-31}\) | \(2.7164\times10^{-31}\) |
| 10 m | \(9.5324\times10^{-23}\) | \(3.3820\times10^{-41}\) | \(2.7164\times10^{-41}\) |
| 100 m | \(9.5316\times10^{-28}\) | \(3.3814\times10^{-51}\) | \(2.7160\times10^{-51}\) |

For 1 m the unexpanded static line integral shifts the point mixed stiffness by about 2.1 percent. This compares the line and point source idealizations. Finite cross sections, supports, other elastic modes and imperfect tuning can change a calibrated response. The equivalent equilibrium Bose temperature at the 1 m threshold is 12.78 nK. The quoted frequency, linewidth and temperature conversion are model inputs or outputs.

The reciprocal hold lasts many carrier periods and light-crossing times. Approximating the retarded envelope by its value at the carrier assumes the resolved dynamics and switch envelopes are slow over \(D/c\). A sharp onset requires a retarded evolution. A physical discrimination would compare a measured complex normal-mode splitting and transfer, along with independently calibrated bath noise and other intersite couplings, against the fixed model. These measurements would test a supplied dynamical coupling for §39.13. Deriving it from \(\Omega\) remains open.

Run the replay with Python 3. It computes the damping with the angular integral, checks the short-distance exchange with the Newtonian line integral, and compares the normal-mode solution with direct site-coordinate propagation. It also checks the all-duration bound against the finite-window criterion at synthetic couplings and the three rod separations. [Replay](tt_reciprocal_tidal_link.py)
