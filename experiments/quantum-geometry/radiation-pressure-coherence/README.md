# Pressure coherence in the radiation Weber states

Use the prescribed positive-time radiation spacetime \(a=A\eta\) on \(\mathbb R^3\), with \(A>0\), signature \((-+++)\), and a fixed \(m>0\). The difference below is the incoming state selected by the auxiliary all-real Weber oscillator minus the outgoing vacuum. Take unit-Wronskian conformal modes and the measure \(d^3k/(2\pi)^3\). Let \(\mu=mA\), \(\tau=\sqrt\mu\,\eta\), \(\kappa=k/\sqrt\mu\), \(L=\log\tau\), and \(\mathcal H=a'/a=1/\eta\), where a prime denotes a derivative in \(\eta\). The selected outgoing phase is \(\tau^2/2+(\kappa^2/2)\log\tau\). The result is independent of an overall mode phase.

For \(\xi\ne 1/4\), the relative proper pressure is
\[
 \Delta p(\eta)
   = \frac{\hbar\mu^{3/2}m(4\xi-1)}{8\pi^{3/2}a^3L^{3/2}}
        \operatorname{Re}\!\left[i\sqrt2\,e^{-i(\tau^2+3\pi/4)}\right]
      +O(a^{-3}L^{-5/2}).
 \tag{1}
\]
At \(\xi=1/4\),
\[
 \Delta p(\eta)
   =\frac{\hbar\mu^{5/2}}{2\pi m(2\pi)^3a^5}
     +\frac{\hbar\mu^{3/2}}{16\pi^{3/2}a^4\eta L^{3/2}}
          \operatorname{Re}\!\left[\sqrt2\,e^{-i(\tau^2+3\pi/4)}\right]
     +O(a^{-5}L^{-5/2}).
 \tag{2}
\]
The error bounds are for fixed \(m,A,\xi\) as \(\eta\to\infty\).

## Mode normalization and coherence amplitude

Write \(v_{\rm out}(\eta,k)=\mu^{-1/4} f_\kappa(\tau)\). Then
\[
 f_\kappa''(\tau)+(\tau^2+\kappa^2)f_\kappa(\tau)=0,\qquad
 f_\kappa\overline{\partial_\tau f_\kappa}
   -\partial_\tau f_\kappa\,\overline{f_\kappa}=i .
\]
With \(b=\kappa^2/2\) and \(\nu=-1/2-ib\), the normalized solution is
\[
 f_\kappa(\tau)=N D_\nu((1+i)\tau),\qquad
 N=2^{-1/4}\exp\!\left(-\pi b/4+i\pi/8+ib\log(2)/2\right).
 \tag{3}
\]
Indeed \(((1+i)\tau)^\nu e^{-i\tau^2/2}\) is the leading cylinder asymptotic on this ray and (3) gives \(f_\kappa\sim(2\tau)^{-1/2}e^{-i(\tau^2/2+b\log\tau)}\). The past mode on the auxiliary oscillator can be taken as \(\overline{f_\kappa(-\tau)}\), so it agrees with the incoming positive-frequency asymptotic there. [Parabolic cylinder equation and origin values](https://dlmf.nist.gov/12.2) · [Parabolic cylinder asymptotic](https://dlmf.nist.gov/12.9.E1)

For \(f_\kappa(0)=q_0\) and \(\partial_\tau f_\kappa(0)=p_0\), matching a linear combination \(\alpha f_\kappa+\beta\overline{f_\kappa}\) to \((\bar q_0,-\bar p_0)\) gives
\[
 \alpha=-2i\overline{q_0p_0}
       =\frac{\sqrt{2\pi}\,e^{-\pi b/2}2^{-ib}}{\Gamma(1/2-ib)},
 \qquad
 \beta=2i\operatorname{Re}(q_0\bar p_0)=-i e^{-\pi b}.
 \tag{4}
\]
For the first equality evaluate \(D_\nu(0)\) and \(D_\nu'(0)\), then apply the Gamma duplication formula. The reflection formula gives \(|\alpha|^2=1+e^{-2\pi b}\), so \(|\beta|^2=e^{-2\pi b}\) by the Wronskian. The expression for \(\beta\) is continuous and purely imaginary, with \(\beta(0)=-i\) from the same origin values. This fixes its sign for every \(b\ge0\). In particular \(c(\boldsymbol\kappa)=\alpha\bar\beta\) has \(c(0)=i\sqrt2\). Stirling and the differentiated Gamma asymptotics on \(\operatorname{Re}z=1/2\) give a polynomial bound for each derivative of \(\alpha\) as a function of \(\boldsymbol\kappa\). To see this, differentiate \(\log \alpha\) in \(b\), whose first derivative is \(O(1+\log(1+b))\) and whose higher derivatives are bounded by polygamma estimates, then use \(|\alpha|\le\sqrt2\) and the chain rule. The Gaussian factor in \(\bar\beta\) makes \(c\) a smooth radial Schwartz function on \(\mathbb R^3\). [Gamma duplication and reflection](https://dlmf.nist.gov/5.5) · [Stirling and psi asymptotics](https://dlmf.nist.gov/5.11)

## Uniform outgoing estimate and pressure

Put \(\Omega(\tau)=\sqrt{\tau^2+\kappa^2}\), \(\omega=\sqrt\mu\,\Omega=\sqrt{k^2+(ma)^2}\), and use the phase
\[
 \Theta(\tau,\kappa)=\frac{\tau^2}{2}+b\log\tau
   -\int_\tau^\infty\left(\sqrt{v^2+\kappa^2}-v-\frac{\kappa^2}{2v}\right)dv .
\]
Then \(\partial_\tau\Theta=\Omega\) and
\(\left|\Theta-\tau^2/2-b\log\tau\right|\le\kappa^4/(16\tau^2)\) for every \(\kappa\), by the second-order Taylor remainder for \(\sqrt{1+x}\) on \(x\ge0\). Setting \(f=\Omega^{-1/2}U(\Theta)\) transforms the oscillator to \(U_{\Theta\Theta}+(1+q)U=0\) with \(q=3\Omega'^2/(4\Omega^4)-\Omega''/(2\Omega^3)\), using derivatives in \(\tau\). Bounds \(|\Omega'|\le1\), \(|\Omega''|\le\Omega^{-1}\) and \(\Omega(v)\ge v\) give \(\int_{\Theta(\tau)}^\infty |q|\,d\Theta\le C\tau^{-2}\) uniformly in \(\kappa\). The outgoing sine Volterra equation and its first derivative imply \(U=e^{-i\Theta}/\sqrt2+O(\tau^{-2})\) and \(U_\Theta=-ie^{-i\Theta}/\sqrt2+O(\tau^{-2})\). Thus
\[
 v_{\rm out}=(2\omega)^{-1/2}e^{-i\Theta}
                      +O(\omega^{-1/2}\tau^{-2}),\qquad
 v_{\rm out}'=-i(\omega/2)^{1/2}e^{-i\Theta}
                      +O(\omega^{1/2}\tau^{-2}).
 \tag{5}
\]
All constants are uniform in \(k\). In products integrated against \(c\), replacing \(e^{-2i\Theta}\) by \(e^{-i(\tau^2+\kappa^2L)}\) introduces only an additional \(O(\kappa^4\tau^{-2})\) factor. Gaussian moments absorb the polynomial losses.

For a mode \(v\), the proper pressure bracket before the common \(a^{-4}\) is
\[
 P_\xi[v]=\tfrac12\!\left(|v'-\mathcal H v|^2-(k^2/3+m^2a^2)|v|^2\right)
       +\xi\!\left(-(|v|^2)''+3\mathcal H(|v|^2)'
                                      -3\mathcal H^2|v|^2\right).
\]
This follows from angular averaging of the canonical stress and the improvement \(\xi(G_{ab}+g_{ab}\Box-\nabla_a\nabla_b)|\phi|^2\), with \(\phi=v/a\). Define \(P_\xi^{\mathbb C}[v]\) by replacing the squared moduli by complex squares. Applying \(v''=-\omega^2 v\) gives
\[
 P_\xi^{\mathbb C}[v]
   =(\tfrac12-2\xi)v'^2
      +(6\xi-1)\mathcal Hvv'
      +\left[(2\xi-\tfrac16)k^2+(2\xi-\tfrac12)m^2a^2
                       +(\tfrac12-3\xi)\mathcal H^2\right]v^2.
 \tag{6}
\]
The relative proper pressure is \(\hbar a^{-4}\int (2|\beta|^2P_\xi[v]+2\operatorname{Re}(c P_\xi^{\mathbb C}[v]))\,d^3k/(2\pi)^3\), with \(v=v_{\rm out}\). By (5)–(6), the leading complex polarized bracket \(2P_\xi^{\mathbb C}[v]\) is \(ma(4\xi-1)e^{-i(\tau^2+\kappa^2L)}\), with \(c\)-weighted \(L^1_k\) error \(O(a^{-1})\). The number-diagonal pressure is \(O(a^{-5})\), since the nominal \(O(\omega)\) terms combine to \(k^2/(6\omega)\) in \(P_\xi[v]\). The radial Schwartz amplitude permits stationary phase on \(\mathbb R^3\),
\[
 \int_{\mathbb R^3}\!c(\boldsymbol\kappa)e^{-iL|\boldsymbol\kappa|^2}\,d^3\kappa
   =\pi^{3/2}e^{-3\pi i/4}L^{-3/2}\big(c(0)+O(L^{-1})\big).
\]
Equivalently, apply the Fresnel kernel to the Fourier transform of \(c\) and use its integrable quadratic moment to bound the error. The measure contributes \(\mu^{3/2}/(2\pi)^3\) on passage to \(\boldsymbol\kappa\). This gives (1).

At \(\xi=1/4\) the \(v'^2\) and \(m^2a^2v^2\) coefficients vanish exactly, leaving
\[
 P_{1/4}^{\mathbb C}[v]=(k^2/3-\mathcal H^2/4)v^2+\tfrac12\mathcal Hvv'.
\]
Using (5) and the phase replacement, \(2P_{1/4}^{\mathbb C}[v]\) has main amplitude \(k^2/(3ma)-i\mathcal H/2\) with \(c\)-weighted \(L^1_k\) error \(O(a^{-3})\). As \(k^2c\) vanishes at zero, its stationary-phase contribution is \(O(L^{-5/2})\). The number term is
\[
 \frac{\hbar}{3ma^5}\int_{\mathbb R^3}
           k^2e^{-\pi k^2/\mu}\frac{d^3k}{(2\pi)^3}+O(a^{-7})
   =\frac{\hbar\mu^{5/2}}{2\pi m(2\pi)^3a^5}+O(a^{-7}).
\]
For this refined error, the corresponding Hermitian bracket has only the terms \((k^2/3-\mathcal H^2/4)|v|^2+\mathcal H\operatorname{Re}(vv'^*)/2\). Its correction uses \(\operatorname{Re}(vv'^*)=O(\tau^{-2})\) from (5). This proves (2).

For any fixed finite signed species list with a nonzero relative dust coefficient, \(\Delta p_{\rm signed}/\Delta\rho_{\rm signed}\to0\). A sufficient condition for a strictly positive denominator coefficient is the matched, nonzero and everywhere nonnegative TT cut. At a given positive mass, the leading pressure oscillation is weighted by \(\sum_{i:\,m_i=m}c_i(4\xi_i-1)\), because those species share the mode prescription. This sum can vanish. If it vanishes and \(\sum_{i:\,m_i=m}c_i\ne0\), the entire relative pressure at that mass equals that total weight times the \(\xi=1/4\) expression, by linearity in \(\xi\). If both sums vanish, the relative pressure at that mass vanishes identically. These statements concern the relative state contribution on the prescribed radiation geometry. [Relative dust coefficient for the signed states](https://github.com/the-omega-institute/trureturing-experiments/blob/5c0c92dad3888cf5bae7479e0ccbd21011a43c5e/experiments/quantum-geometry/radiation-spectral-dust/README.md)

## Replay

Run from this directory.

    python3 ch39-radiation-pressure-coherence.py

The script checks the normalized Gamma amplitude and compares radial quadrature against the leading Fresnel coefficients for the generic amplitude and the amplitude weighted by momentum squared. Each numerical comparison uses two mesh sizes. The proof supplies the asymptotic and the stress conversion.
