# The first subleading trace at the isotropic logarithmic endpoint

Consider the flat compact FLRW asymptotics \(a(t)=a_0 t^{1/2}L_t^\gamma A(t^\nu)\), \(L_t=\log(t_0/t)\), with smooth positive \(A(0)=1\) and \(\nu>0\). The leading semiclassical trace fixes \(\gamma=-1/720\). The first remaining trace coefficient can be computed from the first variation of the renormalized Wick square in the rescaled radiation geometry. It imposes a relation between the reference time \(t_0\), the Hadamard scale, and the finite curvature coupling.

## Comparison with a tangent power

Use \(\varepsilon\) as a scaling parameter, \(\zeta=L_\varepsilon^{-1}\), and \(\sigma=t/\varepsilon\). The rescaled scale factor is
\[
 a_\varepsilon(\sigma)=\sqrt{\sigma}\,(1-\zeta\log\sigma)^\gamma
              A(\varepsilon^\nu\sigma^\nu)/A(\varepsilon^\nu).
\]
At first order in \(\zeta\) it agrees with \(a_m(\sigma)=\sigma^m\), \(m=1/2-\gamma\zeta\). In both cases put \(v=a\chi\) for a Fourier amplitude, and use the conformal time \(\eta\) with \(d\eta=d\sigma/a\). Match origins at \(\sigma=1\) by \(\eta_\varepsilon(1)=\eta_m(1)=1/(1-m)\). The conformal equation is \(v_{\eta\eta}+(P^2-\mathcal V)v=0\), \(\mathcal V=a_{\eta\eta}/a-\varepsilon^2\mu^2 a^2\) for the physical family. Its comparison for the massless power has \(\mathcal V_m=\alpha(\alpha-1)/\eta^2\), \(\alpha=m/(1-m)\).

Fix a compact positive window, and let \(\eta_a>0\) be below it and \(\eta_B=\zeta^{-5}\). On this polynomially large interval the change from \(\sigma\) to \(\eta\) gives
\[
 |\mathcal V_\varepsilon|+|\mathcal V_m|\le C\zeta\eta^{-2},
 \qquad
 |\mathcal V_\varepsilon-\mathcal V_m|\le C\zeta^2\eta^{-2}(1+\log^2\eta).
 \tag{1}
\]
Indeed the Taylor remainder in \((1-\zeta\log\sigma)^\gamma-e^{-\gamma\zeta\log\sigma}\) is \(O(\zeta^2\log^2\sigma)\). The logarithmic derivatives of that remainder have bounds \(O(\zeta^2(1+\log^2\sigma))\) through each fixed required order. Integrating \(a^{-1}\) and using the same estimates for its inverse coordinate change gives (1), since \(\eta\asymp\sqrt{\sigma}\) throughout that interval, and the mass and \(A-1\) terms are exponentially small there. The two coordinate changes differ by \(O(\zeta^2)\) in \(C^3\) on the fixed window.

For \(\zeta^{3/4}\le P\le\zeta^{-1/10}\), compare normalized conformal data \((\sqrt P v,v_\eta/\sqrt P)\) at \(\eta_B\) with the common plane-wave data, allowing constant phases. The error is \(O((P\eta_B)^{-2})\). In logarithmic time, the canonical mode is \(Z=(d\eta/d\log\sigma)^{-1/2}v\), and the exact conformal plane wave transforms to the unit-current WKB wave of frequency \(q_0=P\,d\eta/d\log\sigma\). The actual logarithmic-time frequency differs by \(O(q_0^{-1})\), also after differentiation at the match. The fourth-order WKB estimate up to the fixed preparation slice has normalized error \(O(q_0^{-5})\). Thus the plane-wave discrepancy at the match is \(O(q_0^{-2})=O(\zeta^{17/2})\). For the power-law solution the same estimate follows from its future Hankel asymptotics. The norms of the intervening conformal transfer in the plane-wave frame are bounded by \(\exp(C\zeta/P)\), and (1) bounds the discrepancy at each observation time by \(C\zeta^2/P+O(\zeta^{17/2})\). Returning to \(\sigma\) and using the equations for the second derivatives gives a bound
\[
 C\zeta^2(P^{-2}+1+P^2)+C\zeta^8(P^{-1}+1+P)
 \tag{2}
\]
for the difference of the squared field amplitudes in \(C^2\). For example, the conformal data error contributes at most two momentum powers when taking derivatives, and the \(O(\zeta^2)\) mismatch of the time maps costs at most one additional derivative of the oscillating field. The integral and scaled lattice sum of (2) over the middle band are \(o(\zeta)\). For the pressure calculation let \(Q=(\sqrt P v,v_\eta/\sqrt P)\). On the window \(\|Q\|=O(1)\), and \(\|\partial_\eta Q\|\le C(P+\zeta/P)\) controls the time-map mismatch. This gives \(\|Q_\varepsilon-Q_m\|\le C[\zeta^2(P^{-1}+1+P)+\zeta^8]\). Each orthonormal-frame pressure is a quadratic form in \(Q\) with coefficients \(O(P+1+P^{-1})\). Their changes between the two metrics are \(O(\zeta^2(P+1+P^{-1}))\), so the pressure difference obeys (2) as well.

To compare renormalized Wick squares, subtract an auxiliary regular positive-mass static-past reference for each geometry. Use the same fixed preparation past and smoothly transition the metric and mass potential to the corresponding target on the observation window. Their fixed-scale renormalized local Wick squares and pressures differ by \(O(\zeta^2)\) on the common window, with the Wick-square bound in \(C^2\), by smooth parameter-dependent Hadamard propagation on the fixed chart and the torus image bounds. For the two auxiliary modes, apply finite-slab comparison in the undivided variables below \(P=1\), where the positive-mass static-past data are uniformly bounded. Above \(P=1\) use the normalized variables. These comparisons give (2) for the auxiliary difference as well. In the low region \(P<\zeta^{3/4}\) the bounds for the logarithmic metric and the tangent power give a majorant \(CP^{-d}\) in the squared-amplitude \(C^2\) norm with any fixed \(1<d<5/3\) sufficiently near one. Thus the low region contributes \(O(\zeta^{3(3-d)/4})=o(\zeta)\), plus terms exponentially small in \(1/\zeta\) from individual bounded physical modes. In the high region \(P>\zeta^{-1/10}\), iterate the WKB phase to sufficiently high fixed order. Relative derivatives and positive growth of the logarithmic-time frequency give normalized coefficient errors of each prescribed inverse power. After subtracting the corresponding auxiliary state, the \(C^2\) squared-amplitude error is \(O(P^{-N})\) for any fixed \(N\), uniformly for small \(\varepsilon\). Its high region sum is \(o(\zeta)\) for \(N>13\). This argument uses the ultrastatic oscillator in logarithmic time with its exact phase \(q_0\) as the starting solution to arbitrary order. The fourth-order expansion in the preceding calculation is the first two iterations of this positive phase recurrence.

The tangent power can be placed on the same scaled lattice as the physical modes. Only its difference from the auxiliary reference needs a momentum derivative to replace the lattice sum by an integral. In the middle band its explicit Hankel Cauchy solution and the finite-interval auxiliary solution have derivative bounds polynomial in \(1/\zeta\), also after two scaled time derivatives. The momentum mesh is exponentially small in \(1/\zeta\), and the annular counting bounds give \(o(\zeta)\) lattice error including the boundaries. The low and high contribution estimates apply equally to the integral. The arbitrary zero-mode datum of the tangent torus contributes only on the scale of one lattice cell. This proves that the actual and tangent **renormalized** Wick squares differ by \(o(\zeta)\) in \(C^2\) at fixed scaled Hadamard scale. Differences of fixed physical Hadamard states are exponentially small on this scale by the smooth Cauchy-kernel bound from the leading logarithmic calculation.

## First variation of the Wick square

For the massless tangent power use the unit-current future solution. Put \(\lambda=\alpha(\alpha-1)=-4\gamma\zeta+O(\zeta^2)\). At the radiation point the plane mode is \(e^{-iP\eta}/\sqrt{2P}\). Variation of constants from future infinity gives the first variation
\[
 \left.\partial_\lambda |v|^2\right|_0
       =\frac1{2P^2}\int_0^\infty
          \frac{\sin(2Pu)}{(\eta+u)^2}\,du .
\]
This is the derivative of the normalized Hankel solution, up to phase. It can be differentiated in scaled time through the renormalized Wick square. Near zero momentum, the Bessel index is in a small interval about \(1/2\), giving a bound \(CP^{-1-d_1}(1+|\log P|)^j\) for the squared mode and its parameter derivative, with fixed \(d_1<1\) and \(j\) finite. The same bound holds for two time derivatives on compact positive time windows. At high momentum, subtracting the regular auxiliary reference gives arbitrarily decreasing inverse momentum bounds from the WKB asymptotic, also after one parameter derivative. The latter derivative can cost a constant and polynomial factors in \(\log P\), absorbed by taking additional terms. These estimates justify differentiating the convergent remainder, while the local subtraction is smooth in the reference parameters.

Use the convention \(H=(8\pi^2)^{-1}[\Delta^{1/2}/s_{\rm g}+v_0\log(M_s^2s_{\rm g})+\cdots]\) for the symmetric Hadamard subtraction, with \(s_{\rm g}\) the Synge world function and \(v_0=-R/12\) at coincidence. Let \(x\) be the magnitude of equal-time **coordinate** separation. The radial Fourier integral of the first-order mode correction, without the outer factor \(\hbar\), is
\[
 \frac{\lambda}{8\pi^2 a^2 x\eta}I(d),\qquad
 d=\frac{x}{2\eta},\qquad
 I(d)=\int_0^\infty\frac{\log((u+d)/|u-d|)}{(1+u)^2}\,du
           =-\frac{2d\log d}{1-d^2}.
\]
The radial integral uses \(\int_0^\infty \sin(Px)\sin(2Pu)\,dP/P=\frac12\log((2u+x)/|2u-x|)\), obtainable as an Abel limit. The last expression for \(I(d)\) follows by integration by parts, taking the integral across its integrable logarithmic singularity. With equal-time separation, the spatial geodesic expansion gives \(2s_{\rm g}=a^2x^2+a^2\dot a^{\,2}x^4/12+O(x^6)\), where the derivative is in proper time. The Van Vleck expansion then gives \(\Delta^{1/2}/s_{\rm g}=2/(a^2x^2)+R/36+O(x^2)\). In the power geometry \(R=6\lambda/(a^2\eta^2)\). The Fourier logarithm and the Hadamard logarithm now cancel at coincidence. Their finite difference, including the Van Vleck term, is \(\hbar R[\log(\sqrt2 M_s a\eta)-1/6]/(48\pi^2)\) to first order. Since \(a\eta=2\sigma\) at the radiation point, the rescaled fixed-scale Wick square is \(\zeta W_1+o(\zeta)\) in \(C^2\), with
\[
 W_1(\sigma)=-\frac{\hbar\gamma}{8\pi^2\sigma^2}
                     \left[\log(2\sqrt2 M_s\sigma)-\frac16\right].
 \tag{3}
\]
An alternative fixed Wick-square curvature convention adds a multiple of the first variation of \(R\). Here the trace uses the same Hadamard subtraction as (3). [Hadamard coefficients and trace identity](https://arxiv.org/html/gr-qc/0512118)

## The fixed-coupling trace constraint

Evaluate the scaled prescription at \(M_s=t_0 M\). Its change to the scale \(\varepsilon M\) has logarithm \(-L_\varepsilon\) in the mass scale. With the inverse-metric curvature convention, the trace change in physical units is \(+\hbar L_t\Box R/(96\pi^2)\) up to subleading mass terms. The local part of the minimally coupled fixed-scale trace, in the same prescription as (3), is
\[
 \frac{\hbar}{4\pi^2}\left[
   \frac{\Box R}{120}+\frac{R_{abcd}R^{abcd}-R_{ab}R^{ab}}{720}
                            +\frac{R^2}{288}\right]
\]
in the massless limit. Its state-dependent part is \(-\tfrac12\Box\langle\phi^2\rangle\). Contributions from fixed physical mass are smaller here. For the physical logarithmic metric,
\[
 t^4\Box R=18\gamma L_t^{-1}-3\gamma L_t^{-2}
                     +O(L_t^{-3}+t^\nu),\qquad
 t^4(R_{abcd}R^{abcd}-R_{ab}R^{ab})=\frac34-3\gamma L_t^{-1}
                     +O(L_t^{-2}+t^\nu).
\]
These identities follow from \(tH=1/2-\gamma/L_t+O(t^\nu)\), \(R=6(\dot H+2H^2)\) and \(R_{abcd}R^{abcd}-R_{ab}R^{ab}=-12H^2(\dot H+H^2)\). The fixed-scale geometric coefficient at \(1/L_t\) is \(7\hbar\gamma/(192\pi^2)\), and the scale shift changes it by \(-\hbar\gamma/(32\pi^2)\). On the radiation metric \(\Box W_1(1)=\hbar\gamma[3\log(2\sqrt2 M_s)-4]/(8\pi^2)\). The full trace is therefore
\[
 t^4\langle T^\mu{}_\mu\rangle_M
 =\frac{\hbar}{3840\pi^2}(1+720\gamma)
  +\frac{\hbar\gamma}{192\pi^2 L_t}
       \big[49-36\log(2\sqrt2 t_0M)\big]+o(L_t^{-1}).
 \tag{4}
\]

Use the gravitational convention \(G+\Lambda g+\alpha E_{R^2}+\beta E_{R_{ab}R^{ab}}=\kappa(T_{\rm cl}+\langle T\rangle_M)\). Set \(\gamma=-1/720\). The Einstein and classical traces are smaller than \(t^{-4}/L_t\). The two curvature-squared traces together are \((6\alpha+2\beta)\Box R\). Since \(\gamma\ne0\), equating the first-order trace coefficients gives the necessary relation
\[
 \log(2\sqrt2\,t_0 M)
  =\frac{49}{36}-\frac{96\pi^2}{\kappa\hbar}(6\alpha+2\beta).
 \tag{5}
\]
Under changing \(M\) to \(M'\), the corresponding finite gravitational shift is
\(6\Delta\alpha+2\Delta\beta=-\kappa\hbar\log(M'/M)/(96\pi^2)\). Thus (5) is invariant under changing these two conventions together. A relative correction of order \(1/L_t\) in the scale factor may change the meaning of \(t_0\). The given smooth factor \(A(t^\nu)\) fixes this freedom within the stated class.

For the homogeneous reference, conservation with the leading trace set to zero gives \(t^4 L_t\rho\to \tau_1/4\) and \(t^4L_t P_{\rm av}\to 5\tau_1/12\), where \(\tau_1\) is the coefficient in (4). In fact \(\int_t^{t_*}s^{-3}L_s^{4\gamma-1}ds\sim t^{-2}L_t^{4\gamma-1}/2\). The comparison with the tangent rotation-invariant continuum controls the pressure differences as well. The middle-band bound (2) applies to pressure bilinears and the low and high momentum tails use the same weighted energy and WKB bounds. Hence any residual pressure anisotropy from unequal spatial periods is \(o(t^{-4}/L_t)\). State differences are lower order. Equation (5) concerns necessary asymptotic coefficients for the stated class. Construction of a self-consistent semiclassical spacetime remains open.

## Replay

Run the companion in a checkout containing the preceding logarithmic endpoint experiment. It checks the pinned source, the Born integral and the trace and coupling algebra. [Leading logarithmic constraint](https://github.com/the-omega-institute/trureturing-experiments/blob/e2129341bbffe4edcbd37058603f05be9d3be10b/experiments/quantum-geometry/radiation-log-corrected-endpoint/README.md)

~~~sh
python3 -B ch39-radiation-log-endpoint-trace-correction.py
~~~
