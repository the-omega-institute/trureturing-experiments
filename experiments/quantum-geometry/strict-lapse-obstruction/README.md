# The constant-lapse obstruction near the strict-CFL vacuum

On any fixed finite periodic spacetime box with strict staggered CFL, every sufficiently small joint critical point in the action class below has a constant massless scalar. The result allows smooth higher-order interactions that preserve two vacuum Taylor coefficients and give no pure metric contribution to the constant-lapse equation. [Research issue #1434](https://github.com/the-omega-institute/trureturing-experiments/issues/1434) · [Exact-action diagnostic #1427](https://github.com/the-omega-institute/trureturing-experiments/issues/1427)

## The off-shell mean energy

Let \(a_0=\tau\), let \(a_1,a_2,a_3>0\), and suppose \(s=\sum_{j=1}^3(\tau/a_j)^2<1\). On the vertex grid write \(H=-\Delta_0+\sum_j\Delta_j\) for the free massless scalar Hessian, where \(\Delta_\mu\) is the step-one second difference divided by \(a_\mu^2\). Use the counting-average inner product and write \(\phi=\bar\phi+\psi\), with \(\psi\perp 1\). The staggered point-split stress at a vertex has
\[
 T_{00}[\phi](n,x)=\frac{\phi(n,x)^2-\phi(n+1,x)\phi(n-1,x)}{2\tau^2}
                  +\tfrac14\sum_j\Delta_j(\phi^2)(n,x).
\]
The off-shell Ward improvement is \(T'_{\mu\nu}=T_{\mu\nu}+\eta_{\mu\nu}\phi H\phi/2\). [Point-split stress](../staggered-point-split-source/README.md) · [Off-shell Ward improvement](../offshell-staggered-ward/README.md)

Averaging over space and time removes the spatial second differences. If \(U\) is the forward time shift, then \(\langle U\phi,U^{-1}\phi\rangle=\langle U^2\phi,\phi\rangle\). Since \(U\) preserves the norm and \(H1=0\), the two averaged energies are
\[
 Q[\psi]=\overline{T_{00}[\phi]}=\frac{\|(U^2-I)\psi\|^2}{4\tau^2},
 \qquad
 Q'[\psi]=\overline{T'_{00}[\phi]}=Q[\psi]-\tfrac12\langle\psi,H\psi\rangle .
\]
The unmodified form \(Q\) is nonnegative on every field. The improved form \(Q'\) can be negative off shell. With even time period the spatially constant temporal Nyquist mode \((-1)^n\) has \(U^2\psi=\psi\) and \(H\psi=(4/\tau^2)\psi\).

The forms \(Q,Q'\) and the operator \(H\) are diagonal in the periodic Fourier basis. The multiplier of \(Q\) is \(\sin^2\theta_0/\tau^2\), and the free shell equation is
\[
 \sin^2(\theta_0/2)=\sum_j(\tau/a_j)^2\sin^2(\theta_j/2).
\]
A temporal angle zero modulo \(2\pi\) on this shell forces all spatial angles to be zero. Strict CFL excludes a temporal angle \(\pi\) modulo \(2\pi\). Consequently \(Q'=Q\) is positive definite on \(K=\ker H\cap 1^\perp\). When \(K\ne\{0\}\), let \(\gamma>0\) be the minimum of \(\sin^2\theta_0/\tau^2\) over the nonconstant shell modes. This minimum exists on the fixed finite box.

## The action class at fixed coupling

Let \(x=(\lambda,h)\) denote the independent metric coordinates near the vacuum. The coordinate \(\lambda\) varies \(h_{00}\) by a spacetime constant with unit amplitude, and \(h\) denotes the remaining coordinates. Use the quadratic Pauli–Fierz plus massless scalar action and the cubic interaction \(\kappa\langle h_{\rm full},T'[\phi]\rangle/2\), where \(h_{\rm full}\) is the full metric perturbation. Fix a real \(\kappa\ne0\). The full action \(S\) is \(C^4\) near the vacuum, shift invariant and even in \(\phi\). Shift invariance lets us write \(S(x,\psi)\). Put \(F=\partial_\lambda S\). Require
\[
 \begin{aligned}
 D_\psi^2 S(0,0)&=H,\\
 \tfrac12 D_\psi^2 F(0,0)[\psi,\psi]&=\tfrac{\kappa}{2}Q'[\psi],\\
 F(x,0)&=0\quad\text{for every nearby }x .
 \end{aligned}
\]
The mixed derivative uses the improved energy because \(T'^{00}=T'_{00}\). The first two equalities hold when the displayed quadratic and cubic terms are the corresponding Taylor coefficients of the full action at this fixed coupling. Field degree at least four for a correction preserves those coefficients. The last equality also requires every pure metric term to have zero constant-lapse derivative on the constant-scalar sector.

Evenness gives \(\nabla_\psi S(x,0)=0\) and \(D_\psi F(x,0)=0\). Put \(\rho=\|x\|+\|\psi\|\). Integrating \(D_\psi^2 S(x,t\psi)-H\) along \(0\le t\le1\) and integrating \(D_\psi^2 F(x,t\psi)-D_\psi^2 F(0,0)\) with weight \(1-t\) give constants \(C_\phi,C_\lambda\ge0\) on a vacuum neighborhood with
\[
 \|\nabla_\psi S-H\psi\|\le C_\phi\rho\|\psi\|,
 \qquad
 |F-\tfrac{\kappa}{2}Q'[\psi]|\le C_\lambda\rho\|\psi\|^2 .
\]
These are estimates on the full action at fixed \(\kappa\). An expansion in powers of \(\kappa\) by itself permits further contributions to these Taylor coefficients.

## Coercivity at scalar critical points

Let \(P\) be the orthogonal projection of \(1^\perp\) onto \(K\). If its orthogonal complement is nonzero, let \(g>0\) be the minimum absolute eigenvalue of \(H\) on that complement and set \(A=C_\phi/g\). At a scalar critical point,
\[
 \|(I-P)\psi\|\le A\rho\|\psi\|.
\]
This follows by applying the inverse of \(H\) on the complement to the projected scalar gradient equation. If the complement is zero, the bound holds with \(A=0\). If \(K=\{0\}\), the bound already forces \(\psi=0\) for \(A\rho<1\).

For \(K\ne\{0\}\), let \(M\ge0\) be the operator norm of the quadratic form \(Q'\) on the complement, with \(M=0\) for a zero complement. The common Fourier basis makes the cross term between \(P\psi\) and \((I-P)\psi\) vanish. Thus scalar criticality implies
\[
 Q'[\psi]\ \ge\ \gamma\|P\psi\|^2-M\|(I-P)\psi\|^2
              \ \ge\ \bigl(\gamma-(\gamma+M)A^2\rho^2\bigr)\|\psi\|^2 .
\]
Shrink the neighborhood to satisfy \((\gamma+M)A^2\rho^2\le\gamma/2\) and \(C_\lambda\rho\le|\kappa|\gamma/8\). The lapse derivative then satisfies
\[
 \operatorname{sgn}(\kappa) F(x,\psi)\ \ge\ \frac{|\kappa|\gamma}{8}\|\psi\|^2
\]
at every scalar critical point in that neighborhood. A joint critical point also has \(F=0\), so \(\psi=0\). The constants are for a fixed box and a fixed nonzero coupling.

The mean \(00\) metric component survives the periodic linear displacement gauge because the sum of a temporal difference vanishes. The theorem uses its Euler equation as an independent variation. The continuum parallel is the Taub quadratic constraint for a background Killing field on a compact Cauchy surface. In the lattice theorem the sign comes from the scalar energy and the assumed vanishing of the pure metric lapse derivative. [Moncrief, spacetime symmetries and linearization stability](https://doi.org/10.1063/1.522572) · [Fischer, Marsden and Moncrief, the quadratic integrability constraint](https://www.numdam.org/item/AIHPA_1980__33_2_147_0.pdf#page=3)

## Exact replay

On periods \((6,2,1,1)\) and spacings \((1,2,4,4)\), the rational fields
\(f(n,x)=\cos(\pi n/3)(-1)^x\) and \(g(n,x)=(-1)^n\) have \(Hf=0\) and \(Hg=4g\). The replay evaluates the point-split stress on every vertex and gives \(Q'[f]=3/8\), \(Q'[g]=-2\). The modes are orthogonal and their improved mixed term is zero. A second box checks the case with no nonconstant shell on periods \((2,2,1,1)\).

On the span \(\psi=u f+v g\), use the polynomial action
\[
 S_{\rm toy}(\lambda,u,v)=2(v+u^3)^2+\tfrac{\kappa\lambda}{2}
                    \left(\tfrac38 u^2-2v^2\right).
\]
The scalar critical points at \(\lambda=0,\ v=-u^3\) have an off-shell component and lapse derivative \(\kappa(3u^2/16-u^6)\). It has the required sign for small nonzero \(u\). To check the pure metric hypothesis, add a metric coordinate \(m\) and the pure metric term \(-\kappa\lambda(3m^4/16-m^{12})\). Then \(\lambda=0,\ u=m^2,\ v=-u^3\) are joint critical points with nonconstant scalars for arbitrarily small \(m\ne0\). The added term has field degree at least five and preserves the quadratic and cubic coefficients. The replay checks both signs of \(\kappa\) in this finite-dimensional example.

~~~sh
python3 experiments/quantum-geometry/strict-lapse-obstruction/ch39-strict-lapse-obstruction.py
~~~
