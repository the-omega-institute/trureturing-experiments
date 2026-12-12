# Tensor returns on the anomaly-corrected radiation branch

Take a massless conformal scalar in the conformal vacuum, classical perfect radiation with positive density, and zero cosmological constant. Fix the finite curvature coupling so that the net coefficient of \(\Box R\) in the trace equation is zero. The flat FLRW equations then have a smooth expanding low-curvature branch that approaches the classical radiation scale factor. On this branch the quantum retarded tensor response forbids a nonzero smooth compact-time tensor perturbation with a compact-time external source. [Conformal stress and flat radiation in Wald](https://doi.org/10.1016/0003-4916(78)90040-4) · [Conformal-vacuum stress and linear response in Anderson, Molina-París and Mottola](https://arxiv.org/abs/0907.0823)

## A shared semiclassical background

Use signature \((-+++)\), proper time \(T\), and \(H=\dot a/a\). The Weyl tensor vanishes and the flat FLRW Euler density is \(E_4=24H^2(H^2+\dot H)\). The remaining vacuum trace is \(-\rho_{\mathrm{vac}}+3p_{\mathrm{vac}}=b'E_4\), with \(b'<0\). The conservation law and the identity for the derivative of \(a^4H^4\) give

\[
 \frac{d}{dT}(a^4\rho_{\mathrm{vac}})=-a^4 H b'E_4
 =-6b'\frac{d}{dT}(a^4 H^4).
\]

The possible state term in \(\rho_{\mathrm{vac}}\) is proportional to \(a^{-4}\). It vanishes for the conformal image of the Minkowski vacuum with normalized flat stress, as in the local conformal-vacuum formula of Eq. (3.2). Thus \(\rho_{\mathrm{vac}}=-6b'H^4\) and \(p_{\mathrm{vac}}=6b'H^4+8b'H^2\dot H\). A nonzero net \(\Box R\) term would change this background equation. In the convention of Anderson et al., with the finite \(R^2\) term on the stress side, the zero coefficient corresponds to \(\beta_R=-b/9\) in Eq. (2.13).

Write \(\rho_{\mathrm{rad}}=C_{\mathrm{rad}}/a^4\), \(A^2=8\pi G C_{\mathrm{rad}}/3\), and \(\beta=-16\pi G b'>0\). Friedmann becomes

\[
 H^2-\beta H^4=\frac{A^2}{a^4},\qquad
 H^2=\frac{1-\sqrt{1-4\beta A^2/a^4}}{2\beta}
\]

on the low-curvature branch. It is smooth in the open range \(a^4>4\beta A^2\) with \(H>0\). Differentiating the constraint yields \((1-2\beta H^2)\dot H=-2H^2(1-\beta H^2)\). The resulting \(R=-12\beta H^4/(1-2\beta H^2)\) and \(E_4=-24H^4/(1-2\beta H^2)\) verify \(-R=8\pi G b'E_4\), and conservation supplies the spatial equation. This branch is used away from the past root-merger boundary, where the scalar curvature diverges.

In conformal time \(\eta\), the expanding branch obeys

\[
 a'=A\sqrt{\frac{2}{1+\sqrt{1-4\beta A^2/a^4}}}.
\]

It has \(A<a'<\sqrt{2}A\), extends to arbitrarily large \(a\) and \(\eta\), and has reciprocal \(d\eta/da=A^{-1}[1-\beta A^2/(2a^4)+O(a^{-8})]\). Integrating and fixing the time translation gives \(\eta=a/A+\beta A/(6a^3)+O(a^{-7})\). Inverting gives \(a=A\eta-\beta/(6A\eta^3)+O(\eta^{-7})\). The local trace-anomaly background is the established part of this calculation.

## Retarded tensor response on that branch

Take an exactly transverse trace-free variation \(a^2 h_{ij}\) supported inside a compact conformal-time subinterval of the open branch. In the pure tensor sector, the background perfect fluid has zero mixed anisotropic stress variation. Its density, pressure and velocity can retain their background values at first order. Fluid conservation then follows from the vanishing spatial divergence and trace of the tensor direction. Local Einstein and curvature-counterterm variations vanish outside the support of the metric variation. The fixed incoming conformal vacuum contributes the retarded logarithmic kernel of the tensor-response calculation. Multiplication by \(a^4\) on a separated late interval removes the conformal factor from its mixed stress. The orientation and normalization of its Cauchy jump are unchanged.

If a prescribed compact external tensor stress supports a time-compact metric perturbation, the subsequent equation demands vanishing vacuum tail on an open interval. The Cauchy jump argument for the logarithmic kernel then gives \((\partial_\eta^2+|q|^2)^2h(\eta,q)=0\) at every spatial frequency \(q\). Compact time support forces \(h=0\). The external stress vanishes by the equation. The result uses one fixed state, one finite coupling, and the full retarded linear tensor response on a self-consistent expanding background. [Fixed-state tensor response and its Cauchy jump](https://github.com/the-omega-institute/trureturing-experiments/blob/f8fef75397ba33fb835fd3751269e18b04ca9aad/experiments/quantum-geometry/conformal-vacuum-tt-return/README.md)

## Replay

The companion checks the constraint, its derivative, the trace equation, and the first conformal-time expansion coefficient with rational data.

    python3 ch39-anomaly-radiation-tt-return.py
