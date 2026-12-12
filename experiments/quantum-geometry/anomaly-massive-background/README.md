# Massive out-vacuum energy on anomaly radiation

On spatially flat FLRW on \(\mathbb R^3\), take the expanding low-curvature branch from ideal radiation and the conformal vacuum stress, with the cosmological constant and net \(\Box R\) coefficient fixed to zero. Write \(H_0\) for its Hubble parameter and \(q=A/a^2\), so
\[
 H_0^2-\beta H_0^4=q^2,\qquad
 1-2\beta H_0^2=\sqrt{1-4\beta q^2}>0 .
\]
Here \(A>0\) specifies the radiation normalization and \(\beta>0\) is fixed. Add a real massive scalar test field with \(m>0\) and curvature coupling \(\xi\), in the exact future out vacuum of this branch. Fix its absolute stress by on-shell fourth-order adiabatic subtraction with the physical mass. The massless anomaly and the measured local gravitational coefficients retain their assigned values. [Background branch](../anomaly-radiation-tt-return/README.md#a-shared-semiclassical-background) · [Pure-radiation subtraction](../radiation-out-vacuum/README.md#integrating-the-subtracted-stress)

The proper energy at fixed scale factor is
\[
 \rho_0(a)=\frac{\hbar}{\pi^2}\left[
    C_6(\xi)\frac{q^6}{m^2}
    +C_8(\xi)\frac{q^8}{m^4}
    +\beta C_{\rm curv}(\xi)\frac{q^8}{m^2}\right]+O(a^{-20}),
\]
where
\[
 C_6=\frac{211-882\xi}{10080},\qquad
 C_8=-\frac{191}{480}+\frac{176\xi}{105},\qquad
 C_{\rm curv}=231\xi^2-\frac{7457}{80}\xi+\frac{1527}{160}.
\]
The pressure multiplies the \(q^6\) coefficient by \(3\) and both \(q^8\) coefficients by \(13/3\), with error \(O(a^{-20})\). The branch expansion is in the late-time small variable \(b=\beta q^2\) at fixed \(\beta\). The sixth-order curvature term depends quadratically on \(\xi\), even though the pure-radiation sixth and eighth orders are affine.

## Exact out-state remainder and coefficient

Let \(\mathcal H=a'/a\), \(\omega=\sqrt{k^2+(ma)^2}\), \(r=(ma/\omega)^2\), \(\zeta=\mathcal H/\omega\), and \(\alpha=6\xi-1\). Define \(D=\mathcal H^{-1}\partial_\eta\) at fixed comoving momentum. The oscillator frequency squared is \(\omega^2+\alpha a''/a\). On the branch,
\[
 Dr=2r(1-r),\quad Db=-4b,\quad
 D\log\mathcal H=-1-2b+O(b^2),\quad
 \frac{a''}{a\mathcal H^2}=-2b+O(b^2).
\]
The last two identities follow by implicit differentiation of \(H_0^2-\beta H_0^4=q^2\). Use a comparison frequency \(W=\omega F\), \(B=D\log W=r+D\log F\). The normalized oscillator residual at \(b\) through first order is
\[
 F^2-1+\zeta^2\left(\frac{DB-(1+2b)B}{2}
                          -\frac{B^2}{4}+2\alpha b\right)+O(b^2\zeta^2).
\]
For the argument at all retained adiabatic degrees use the exact analytic functions of \(b\) in place of their displayed first-order values. Recursively choose \(F=1+\sum_{j=1}^5\zeta^{2j}Q_{2j}(r,b)\) so the terms through degree ten vanish. At each degree the new coefficient enters with multiplier two. The \(Q_{2j}\) are polynomial in \(r\) and analytic in \(b\) near zero. The uniform error residual divided by \(\omega^2\) is \(O(\zeta^{12})\) for late time, since \(0\le r\le1\) and \(F\ge1/2\). The trial solution with phase derivative \(W\) agrees with the normalized exact out solution up to first-jet errors of relative size \(O(\zeta^{11})\). In fact the outgoing Volterra norm is bounded by \(C\int_\eta^\infty s^{-12}\omega(s)^{-11}ds\), which is \(O(\zeta^{11})\) because \(\omega\) increases. The pointwise relative estimates are uniform before integrating in \(k\). [Outgoing comparison on a radiation-like branch](../radiation-glued-massive-born/README.md#uniform-high-momentum-control)

The normalized energy bracket at the trial first jets is
\[
 \frac{S_\rho}{\omega}
  =\frac{F+F^{-1}}2+\frac{\zeta^2}{F}
    \left[\frac{B^2}{8}-\frac{\alpha(B+1)}2\right],
 \qquad
 \rho=\frac{\hbar}{2a^4}\int S_\rho\,\frac{d^3k}{(2\pi)^3}.
\]
This expression uses the general FLRW energy \(S_\rho=|v'|^2+\omega^2|v|^2+\alpha(\mathcal H (|v|^2)'-\mathcal H^2|v|^2)\), valid with the curvature term in the mode equation. Its terms at degrees zero, two and four are the specified subtractions. Degree six integrates to \(H_0^6/m^2\) times the exact radial polynomial average, and degree eight to \(H_0^8/m^4\) times its average. The degree ten trial remainder bounds the subtracted integrated energy error by \(O(a^{-20})\). At degree six it suffices to keep the constant and linear terms in \(b\), and at degree eight the constant term. The unused \(H_0^6 b^2\) and \(H_0^8b\) terms both scale as \(a^{-20}\). The same control holds for pressure after eliminating \((|v|^2)''\) by the exact oscillator equation. Integrating stress conservation on \([a,2a]\) identifies the retained pressure multipliers without differentiating a remainder.

The replay computes the degree-six coefficient through first order in \(b\). A normalized term \(r^\ell\) uses radial weight \(\tfrac13\prod_{j=1}^{\ell}2j/(2j+3)\) and the spherical factor \(1/4\). In units of \(H_0^6/m^2\), its linear coefficient is \(C_{\rm curv}-3C_6\). The factor \(H_0^6=q^6(1+3b+O(b^2))\) restores \(C_{\rm curv}\) at fixed \(a\). An independent calculation substitutes the branch into Kaya and Tarman's general sixth-order formula. The scaled derivatives \(a^{j-1}a^{(j)}/A^j\), for \(j=2,3,4,5\), have leading terms \(b(-2,10,-60,420)\). This gives the same \(C_{\rm curv}\). [Kaya and Tarman, Eq. (17)](https://arxiv.org/pdf/1104.5562#page=7)

## The translated family and the first Friedmann coefficient

Consider the translated paired stencils that cancel the first six exact-radiation vacuum orders. Their signed base has thresholds \(4m_i^2=(1,2,3)\), weights \((1,-2,1)\), and common coupling \(\xi_*=23/100\). It has inverse mass moment \(M=\sum_{\rm base} c_i/m_i^2=4/3\). Every opposite-weight same-mass pair has \(\xi_++\xi_-=1/2\), so its difference of \(C_{\rm curv}\) is \((1783/80)(\xi_+-\xi_-)\). The exact-radiation sixth-order cancellation fixes \(\sum_{\rm pairs}c_i\xi_i/m_i^2=(211/882-\xi_*)M\). Summing the curvature coefficient over the full list therefore gives, for all widths and strengths in that family,
\[
 D_{\rm curv}=
 M\left[C_{\rm curv}(\xi_*)+
       \frac{1783}{80}\left(\frac{211}{882}-\xi_*\right)\right]
 =\frac{2339359}{3307500}>0 .
\]
The pure \(q^8/m^4\) contribution also cancels by the defining second constraint of the family. The leading signed energy on the curved branch is then \(\hbar\beta D_{\rm curv} A^8 a^{-16}/\pi^2\). Both flat cut signs and the local matching identities refer to the matter list already constructed on exact radiation. [Translated six-order cancellation](../radiation-out-vacuum/README.md#translated-stencils-cancel-six-orders)

Put a formal weight \(\epsilon\) on the full massive stress and hold \(A,\beta,G\) fixed. Use the out-vacuum stress on the conformal-sector background as the coefficient at order \(\epsilon\). State and metric changes in the massive stress would enter only at subsequent orders in this construction. At fixed \(a\) the linearized Friedmann constraint gives
\[
 \delta(H^2)(a)=\frac{8\pi G\,\rho_0(a)}{3(1-2\beta H_0^2)}.
\]
The spatial coefficient follows by differentiating this constraint with the background and the massive energy conservation laws. The total radiation normalization is fixed. The equation defines a formal coefficient on the open branch where \(1-2\beta H_0^2>0\).

In conformal time fix the free translation by matching \(\eta(a)-\eta_0(a)\to0\) at infinity. Write \(a=a_0(\eta)\) when evaluating the coefficient at fixed \(\eta\). Since \(d\eta/da=1/(a^2 H)\), differentiation and inversion give
\[
 \delta a(\eta)=-\frac{8\pi G}{6}a^2H_0(a)
 \int_a^\infty
   \frac{\rho_0(s)}{s^2 H_0(s)^3(1-2\beta H_0(s)^2)}\,ds .
\]
For the translated family the result is
\[
 \delta a(\eta)=
 -\frac{8\pi G\,\hbar\,\beta D_{\rm curv} A^6}{66\pi^2}a^{-11}
 +O(a^{-15}).
\]
The correction is negative in this conformal-time normalization. It gives a consistent first homogeneous metric coefficient with the specified matter preparation and renormalized constants. A solution and stability at finite \(\epsilon\) require control of the massive stress as a functional of the evolved metric.

## Replay

Install SymPy 1.14.0 in a Python 3 environment and run the companion.

    python3 ch39-anomaly-massive-background.py

The replay checks the rational coefficients, the paired-stencil sum, and the elementary late-time integration that yields the scale-factor coefficient.
