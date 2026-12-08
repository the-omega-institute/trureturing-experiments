# A planar marked ADM radiation triad

The cubic Hamiltonian from the marked ADM radiation trace graph has a nonzero same-direction resonance in the fixed linear comoving-curvature chart. Its leading ordered coefficient grows with degree \(7/2\) when all three momenta grow together. This is the coefficient of the Hamiltonian in the specified chart, at a specified conformal time. [Research issue #2181](https://github.com/the-omega-institute/trureturing-experiments/issues/2181)

## The reduced row and its cubic coefficient

Take pure ADM gravity with \(M=M_P>0\), a regular material spatial chart with fixed material density \(D_0\), and radiation rest law \(\rho(n)=C_{\rm mat} n^{4/3}\). Use the expanding flat background with scale factor \(a\), proper expansion rate \(h>0\), volume density \(V=a^3\), and \({\cal H}=ah\). Put \(A=M^2a/2\), \(\mathfrak d=A/h\), \(Z=3M^2 Vh\), and \(s=(4/3)m_0\), where \(m_0=3M^2 Vh^2\) is the coordinate rest energy. Work at a positive scale factor and use the homogeneous log-volume clock \(Q=2\log(a/a_*)\). The perturbation coefficients below are about the chosen expanding background. [Local trace graph](https://github.com/the-omega-institute/trureturing-experiments/pull/2131) · [True log-volume Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/pull/2143)

For profiles depending periodically on \(x\), restrict to the metric \(\gamma=a^2\operatorname{diag}(e^{2u},e^{-u},e^{-u})\) and its matching scalar momenta. This is the invariant sector under transverse translations and the simultaneous quarter-turn of the two transverse coordinates and material labels on the square transverse torus. The shape momentum is \(p=2\pi^x{}_x-\pi^y{}_y-\pi^z{}_z\). With \(T=\gamma_{ij}\pi^{ij}\) the trace, the exact momentum and curvature expressions are
\[
 C=p u_x-\frac23(T+p)_x,\qquad
 R_\gamma=a^{-2}e^{-2u}(2u_{xx}-\tfrac72 u_x^2).
\]
Solving the material momentum constraint leaves the pressure energy \(E=m_0+S/(2s)+O(S^2)\), \(S=a^{-2}e^{-2u} C^2\). The scalar row is \((p^2-T^2)/(3M^2V)-M^2VR_\gamma/2+E=0\). The background \(T=-Z\) cancels the rest energy. The Hamiltonian in \(Q\) is \(-\int T\,d^3x\). No condition of zero total material translation momentum is imposed. The mean trace response is included. [Planar scalar row](https://github.com/the-omega-institute/trureturing-experiments/pull/2146) · [Pressure Legendre expansion](https://github.com/the-omega-institute/trureturing-experiments/pull/2103)

Scale \(u,p\) by \(\varepsilon\) and use the ordinary coefficients \(T=-Z+\varepsilon T_1+\varepsilon^2T_2+\varepsilon^3T_3+\cdots\). The linear row gives \(T_1=\mathfrak d\,u_{xx}\). Set \(W=p+T_1\), \(C_1=-2W_x/3\), and \(C_2=p u_x-2T_{2,x}/3\). The next two coefficients of the row give
\[
 T_2=-\frac1{2h}\left[
  \frac{W^2-2WT_1}{3M^2V}
  +A(4u u_{xx}+\tfrac72u_x^2)
  +\frac{2W_x^2}{9sa^2}\right],
\qquad
 2hT_3+B_3=0,
\]
\[
 B_3=-\frac{2T_1T_2}{3M^2V}
      -A(4u^2u_{xx}+7u u_x^2)
      +\frac{C_1C_2-u C_1^2}{sa^2}.
\]
The curvature terms come from the expansion of \(e^{-2u}\). In the pressure term \(S=O(\varepsilon^2)\), so the \(O(S^2)\) part cannot contribute at third order. The cubic conformal-time Hamiltonian is
\[
 H_{\eta,3}=-2ah\int T_3\,d^3x=a\int B_3\,d^3x ,
\]
since \(dQ/d\eta=2ah\). Periodic integration by parts combines the terms containing \(T_2\) into \(-4(W+Zu)_{xx}T_2/(9sa^2)\) inside the latter integral.

## Evaluation on a chiral free triad

Let \(c=1/\sqrt3\) and let \(\chi\) be the normalized comoving-curvature oscillator. The exact radiation background has \(a{\cal H}\) constant and \(\chi''=c^2\chi_{xx}\). Use the linear time-dependent canonical transformation as a linear change of variables on the perturbation space. Its time derivative contributes at quadratic order. The coefficient computed here uses this specified extension of the linear chart to the cubic Hamiltonian. [Linear curvature chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2149)

Put \(L=(3Mca{\cal H})^{-1}\) and \(\xi=L\chi\). The chart gives \(u=L(\chi'-2{\cal H}\chi)\) and \(W+Zu=-Z{\cal H}\xi\). For the first identity, set \(\nu=1\) in the oscillator map for \((\chi,\chi')\). With \(\sigma=c^2r^2\), the momentum term cancels in \(\chi'-2{\cal H}\chi\), leaving \(3Mca{\cal H}u\). For the second identity, use \(\mathcal R_c=-u/2-2{\cal H}W/(3as)\) and \(\chi=(2Ma/c)\mathcal R_c\). Evaluate on right-moving free data \(\chi'=-c\chi_x\), and set \(D=c\partial_x\), \(w=u+{\cal H}\xi\). Then \(u=-D\xi-2{\cal H}\xi\), \(W=-Zw\), and \(p=W-\mathfrak d\,u_{xx}\).

As an explicit reduction, substitution gives
\[
 \begin{split}
 S_2^*&=6{\cal H}^2 w^2+(2w+4u)u_{xx}+\tfrac72 u_x^2+w_x^2,\qquad
 T_2=-\mathfrak d S_2^*/2,\\
 \frac{H_{\eta,3}}{aA}
 &=\int\left[
 u u_x^2-3w_x w u_x-\frac{w_xu_{xx}u_x}{2{\cal H}^2}
 -2u w_x^2-\frac{\xi_{xx}S_2^*}{6{\cal H}}
 \right]d^3x .
 \end{split}
\]
Here the \(T_2\) term uses \(Z{\cal H}=3M^2 a^2{\cal H}^2\), \(s=4M^2 a{\cal H}^2\). On writing \(\xi_j=D^j\xi\), the seventh-order term is \(3\xi_2^2\xi_3/(2{\cal H}^2)\) and the sixth-order term is \(3(2\xi_1\xi_2\xi_3+\xi_2^3)/(4{\cal H})\), after factoring \(aA/c^2\). Both integrate to zero by periodicity. At derivative order five the terms are \(-\xi_1\xi_2^2+3\xi_1^2\xi_3-5\xi\,\xi_2\xi_3\). Integrating by parts gives \(-\tfrac92\xi_1\xi_2^2\). At orders four, three, and two the terms reduce by the same periodic identities. The result is
\[
 H_{\eta,3}=\frac{aA}{c^2}\int
 \left[-\frac92(D\xi)(D^2\xi)^2
       -5{\cal H}\xi(D^2\xi)^2
       +\frac{{\cal H}^2}{2}(D\xi)^3
       +4{\cal H}^3\xi(D\xi)^2\right]d^3x .
\]

Normalize the oscillator modes by \(1/\sqrt{2{\cal V}\omega_j}\) on the coordinate torus of volume \({\cal V}=(2\pi)^3\), with \(\omega_j=c|j|\). For positive integers \(k=p+q\), the ordered coefficient of the monomial \(a_k^*a_pa_q\) is
\[
 \frac{aA L^3}{2c^2\sqrt{2{\cal V}}\sqrt{\omega_k\omega_p\omega_q}}\!
 \left[
 -\frac{9i}{2} c^5kpq(k^2-pq)
 -5{\cal H}c^4\bigl(p^2q^2+k^2(p^2+q^2)\bigr)
 +\frac{3i}{2}{\cal H}^2c^3kpq
 +4{\cal H}^3c^2(k^2-pq)\right].
\]
Each factor of \(D\) acts by \(icj\) on the Fourier phase with signed \(j\in\{-k,p,q\}\). Summing the three choices for the conjugate slot gives the ordered convention, including at \(p=q\). The frozen-time leading term for simultaneously growing \(p,q\) at fixed positive ratio is
\[
 -\frac{9i\,aA L^3c^{3/2}}{4\sqrt{2{\cal V}}}
     \sqrt{kpq}\,(k^2-pq).
\]
Its time factor is proportional to \(a^2\) since \(L\) is constant. The remaining factors have scale-factor powers \(a,\ 1,\ a^{-1}\) after multiplication by the common prefactor. This is a comparison point for the prescribed-metric pressure cubic, whose same-direction coefficient has degree \(3/2\). A nonlinear time-dependent change of canonical variables can affect the cubic term. The finite triad leaves open the comparison in a specified nonlinear curvature chart, near-collinear nonplanar vertices, and the domain for the corresponding coupled quantum dynamics. [Prescribed-metric pressure vertex](https://github.com/the-omega-institute/trureturing-experiments/pull/2173)

## Replay

    python3 -B ch39-marked-planar-radiation-cubic.py

The replay extracts the same triad from the raw trace equation and from the chiral Hamiltonian using independent exact Fourier evaluations.
