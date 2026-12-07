# An obstruction to matching the transverse matter cut with causal mediators

The local curl-derivative mediators can match one infrared inertia coefficient. We now test a stronger requirement on an energy window. Fix \(K>0\) and retain the shift in the Gaussian matter response of the original massive doublet. A positive local mediator bath has a bound on its total deweighted cut. The constrained matter response violates that bound on sufficiently wide high-energy windows. [Finite mediator model](https://github.com/the-omega-institute/trureturing-experiments/pull/1666) · [Large-energy matter matrix](https://github.com/the-omega-institute/trureturing-experiments/pull/1658) · [Research issue #1667](https://github.com/the-omega-institute/trureturing-experiments/issues/1667)

## The shift and the cut

Write \(s=\Omega^2>0\) for squared frequency. The upper boundary of the two-source inverse on the cut is
\[
D=H-g\Pi,\qquad
\operatorname{Im}_{\mathrm H}D=\frac{D-D^\dagger}{2i}=-\frac g2\rho(\sqrt s,K).
\]
Here \(g>0\), \(H\) is Hermitian on the real cut, and \(2\operatorname{Im}_{\mathrm H}\Pi=\rho\) in the conventions of the cutoff bath. The same identity holds for a finite regulator in the interior of its cut where the spectral density is unchanged. In particular real local contact terms can change the Hermitian part freely.

Let \(S=D_{AA}-D_{Ab}D_{bb}^{-1}D_{bA}\) denote the wave Schur inverse. Where \(\rho_{bb}>0\), \(D_{bb}\neq0\) and
\[
u=(1,-D_{bb}^{-1}D_{bA})^{\mathsf T},\qquad
Du=(S,0)^{\mathsf T},\qquad S=u^\dagger Du .
\]
Therefore the effective cut of the inverse satisfies
\[
-2\,\operatorname{Im}S=g\,u^\dagger\rho u
\ge g\left(\rho_{AA}-\frac{|\rho_{bA}|^2}{\rho_{bb}}\right).
\]
This is the minimum of the Hermitian quadratic form over all complex shift components with wave component one. The minimizer of that comparison is \(-\rho_{bA}/\rho_{bb}\). The identity uses the actual complex elimination direction, regardless of the real part of the inverse.

At fixed \(K\), the massive-doublet density has
\[
\rho(\sqrt s,K)=K^2s\,\mathcal C+O_K(\sqrt s),\qquad
C_*=\mathcal C_{AA}-|\mathcal C_{bA}|^2/\mathcal C_{bb}
=\frac{1}{240\pi(1+3\sqrt3)}>0.
\]
For sufficiently large \(s\), \(\rho_{bb}>0\). Taking the Schur complement of the density gives \(K^2s C_*+O_K(\sqrt s)\). This remainder follows by expanding the quotient with \(\rho_{bb}/(K^2s)\) bounded away from zero. The density bound for \(-2\operatorname{Im}S\) is uniform in all Hermitian contacts and the cutoff value as long as the matter density remains unmodified in the window.

## The local mediator measure

Use a canonical wave of speed \(0<c_A\le1\), positive mediator masses and speeds \(0<c<1\). In the discrete model, put positive coupling-square mass \(\kappa_j^2\) at \((M_j^2,c_j^2)\). A positive continuum within the same spectral class is a positive measure \(\nu(dm^2,dc^2)\) with
\[
\int\frac{d\nu}{1-c^2}\le1-c_A^2.
\]
This includes weak limits of positive discrete realizations in the original variables which keep the bound. At fixed \(K\), let \(\nu_K\) be the pushforward under \((m^2,c^2)\mapsto m^2+c^2K^2\). Its total mass is bounded by \(1-c_A^2\). The mediator contribution to the wave inverse at complex squared frequency \(w\) is
\[
-wK^2\int\frac{d\nu_K(t)}{t-w}.
\]
The cut of this inverse on \(s>0\) is the positive measure \(2\pi K^2s\,d\nu_K(s)\), in the sense of distributions. This formula follows from the boundary-value identity for \((t-w)^{-1}\), and includes atoms. Dividing out \(2\pi K^2s\) recovers \(\nu_K\). Real subtraction polynomials contribute zero to the cut.

Suppose the mediator cut equals the constrained matter cut on \((s_0,s_1)\), with \(s_0\) fixed high enough and both endpoints interior to the retained matter spectrum. Positivity and the preceding bounds give
\[
1-c_A^2\ge
\int_{s_0}^{s_1}\frac{-2\operatorname{Im} S(\sqrt s,K)}{2\pi K^2s}\,ds
\ge
\frac{g}{2\pi}\bigl[C_*(s_1-s_0)-C_K(\sqrt{s_1}-\sqrt{s_0})\bigr]
\]
for a finite \(C_K\) independent of the contacts and cutoff. Here the argument \(\sqrt{s}\) in \(S\) denotes its positive frequency boundary value. For a fixed fraction of a frequency cutoff \(\Lambda\), \(s_1\) is of order \(\Lambda^2\). Matching each such window requires \(g_\Lambda=O(\Lambda^{-2})\). In particular fixed coupling and reciprocal logarithmic running cannot match the high-energy interval in this mediator class. This bounds the spectral match even when an infrared inertia coefficient can be fitted.

The comparison leaves open causal models with additional spatial derivative couplings, primitive matter continua, or different ultraviolet dynamics.

## Replay

The exact rational replay checks the constrained cut identity with genuinely complex shift directions, attainment of its lower bound, the deweighted atomic measure, and a rational high-energy window comparison.

```text
python3 ch39-aether-spin-one-mediator-spectral-window.py
```
