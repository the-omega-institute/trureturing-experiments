# Scalar stability bounds the acceleration mediator spectral moment

A single acceleration mediator gives a transverse inverse cut at rest but needs a minimum mass for scalar stability. A positive bath of these mediators satisfies an exact inverse-mass moment bound. The same bound controls a weighted moment of the transverse inverse cut at nonzero spatial momentum. [One-mediator action](https://github.com/the-omega-institute/trureturing-experiments/pull/1677) · [Retained matter cut](https://github.com/the-omega-institute/trureturing-experiments/pull/1668) · [Research issue #1679](https://github.com/the-omega-institute/trureturing-experiments/issues/1679)

Use the flat direct Einstein–æther fixture with \(c_{13}=0\), \(\alpha=c_{14}\in(0,2)\) and \(c_2>0\). Give each spatial polar mediator a positive mass and a bare speed \(0<c\le1\), with the projected canonical wave terms. Each mediator couples to the æther acceleration as in the one-mediator model. Write \(\mu(dm^2,dc^2)\) for the finite positive measure of coupling squares. For a finite family it places mass \(\beta_j^2\) at \((M_j^2,c_j^2)\). Independent fields at coincident parameters combine along their coupling direction, with orthogonal uncoupled fields. A continuum can use the longitudinal amplitudes in \(L^2(\mu)\), with the common linear coupling represented by the constant vector \(1\).

## Scalar criterion

Put \(\mathcal K=2(2+3c_2)/c_2\), \(h=2/\sqrt{\mathcal K\alpha}\), and \(c_S^2=h^2(2-\alpha)/2\). Let \(T_K=m^2+c^2K^2\) act by multiplication on \(L^2(\mu)\). In canonical variables \(\Psi=M_P\sqrt{\mathcal K}\,\psi\) and the longitudinal amplitudes \(X\), the scalar kinetic form is the identity. Completing the lapse square adds the rank-one stiffness \(|1\rangle\langle1|\) to the mediator block. The off-diagonal stiffness between \(\Psi\) and \(X\) is \(hK\langle1,\cdot\rangle\). These terms follow by replacing the single coupling in the lapse equation by the linear sum of mediated amplitudes. Thus the scalar stiffness for \(K>0\) is
\[
c_S^2K^2|\Psi|^2+2hK\operatorname{Re}\bigl(\overline\Psi\langle1,X\rangle\bigr)
+\langle X,T_K X\rangle+|\langle1,X\rangle|^2
\]
on the quadratic form domain of \(T_K\). The rank-one terms are bounded there because \(\mu\) has finite mass.

Complete the wave square to leave
\[
\langle X,T_K X\rangle-\frac{\alpha}{2-\alpha}|\langle1,X\rangle|^2 .
\]
The exact minimum criterion at fixed \(K\) is
\[
R(K):=\int\frac{d\mu}{T_K}\le R_*:=\frac{2-\alpha}{\alpha}.
\]
For sufficiency use weighted Cauchy–Schwarz. For necessity, use \(X=T_K^{-1}\mathbf1_{T_K\ge1/n}\) in the remaining form, while choosing \(\Psi\) to set the wave square to zero. The ratio \(|\langle1,X\rangle|^2/\langle X,T_K X\rangle\) tends to \(R(K)\) by monotone convergence, including the divergent case. A strict violation gives a negative scalar stiffness direction.

The exact criterion for stable scalar stiffness at every sufficiently small nonzero \(K\) is therefore \(R(0)=\int m^{-2}d\mu\le R_*\). If it holds, it gives positive stiffness at every \(K>0\), since \(0<c\) makes \(R(K)<R(0)\) for a nonzero measure. Positivity of the form allows accumulation of spectrum near zero if there is no common gap. At \(K=0\) the transverse inverse on the Euclidean axis has kinetic slope \(1+R(0)\) as the squared Euclidean frequency tends to zero. This follows by taking the limit of \(\int d\mu/(m^2+x)\) for \(x\downarrow0\). The scalar condition bounds that slope by \(1+R_*=2/\alpha\).

At equality, assume all masses are bounded below by \(M_*>0\). For squared frequency \(w\) near zero put \(J_K(w)=\int d\mu/(T_K-w)\). The exact scalar inverse after eliminating the rank-one longitudinal block is
\[
c_S^2K^2-w-h^2K^2\frac{J_K(w)}{1+J_K(w)}.
\]
One can obtain the denominator \(1+J_K\) by solving the longitudinal equation for \(\langle1,X\rangle\). At \(R(0)=R_*\) the order \(K^2\) term vanishes. Analytic expansion in \(K^2,w\) and the derivative \(-1\) at the origin give the soft branch
\[
w=\frac{h^2}{(1+R_*)^2}\left(\int\frac{c^2\,d\mu}{m^4}\right)K^4+O(K^6).
\]
The coefficient is strictly positive at saturation.

## Consequence for a growing spectral band

At fixed \(K>0\), let \(\nu_K\) be the pushforward of \(\mu\) by \(T_K\). The transverse inverse adds \(-w\int d\nu_K(t)/(t-w)\), where \(w=z^2\) at complex frequency \(z\). Therefore its cut has measure \(2\pi s\,d\nu_K(s)\) at \(s=\Omega^2>0\). Its moment with weight \(1/(2\pi s^2)\) is exactly \(R(K)\le R_*\). The scalar criterion applies to the same bath for every momentum.

If this cut matches the Gaussian constrained matter inverse on a retained high-energy interval \((s_0,\theta^2\Lambda^2)\), with fixed \(0<\theta<1\) and sufficiently large fixed \(s_0\), the complex Schur estimate gives
\[
R_*\ge
\frac{g_\Lambda}{2\pi}
\int_{s_0}^{\theta^2\Lambda^2}\frac{K^2s C_*-C_K\sqrt{s}}{s^2}\,ds,
\qquad C_*=\frac{1}{240\pi(1+3\sqrt3)}.
\]
The remainder integrates to a bounded term, so the right side is
\[
\frac{g_\Lambda K^2 C_*}{\pi}\log(\Lambda/\mu_0)+O_K(g_\Lambda)
\]
for any fixed reference \(\mu_0>0\). Thus \(g_\Lambda=O(1/\log\Lambda)\) is necessary at fixed nonzero \(K\). If \(g_\Lambda\log(\Lambda/\mu_0)\to\gamma\), the bound is \(\gamma K^2\le\pi R_*/C_*\). Requiring matching at every arbitrarily large fixed \(K\) with the same positive \(\gamma\) violates this bound. This tests exact inverse cut matching in the indicated acceleration class. Realization at an allowed normalization, scalar locality for general observables, and nonlinear stability remain open.

## Replay

The rational fixtures check two mediators saturating the scalar moment, a negative scalar direction beyond the bound, the \(K^4\) soft coefficient and a bracket for the actual scalar pole at small nonzero momentum.

```text
python3 ch39-aether-spin-one-acceleration-scalar-budget.py
```
