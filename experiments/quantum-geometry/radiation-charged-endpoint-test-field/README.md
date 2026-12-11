# Scalar test modes at the charged homogeneous endpoint

On the exact locally rotationally symmetric radiation background with a nonzero homogeneous scalar charge, every fixed Klein–Gordon mode has a constant and a logarithmic endpoint datum. Those data preserve the mode symplectic form. They determine whether the integrated comoving energy is finite, and distinguish the affine null stresses of longitudinal, transverse and constant modes. The limit of small background charge has a rescaled Bessel regime even though the zero-charge longitudinal modes oscillate in logarithmic time.

## Exact background and mode equation

Use the expanding homogeneous geometry
\[
 g=-dt^2+b_x(t)^2 dx^2+a(t)^2(dy^2+dz^2),\qquad V=b_x a^2,
\]
where \(t>0\) is the proper-time distance from \(V=0\). Fix the positive shear \(S\), positive Einstein coupling \(\kappa\), positive radiation constant \(m_*\), and nonzero homogeneous background scalar charge \(J\). Set \(L=(S^2+3\kappa J^2/2)^{1/2}\) and \(\delta=(1-S/L)/3\in(0,1/3)\). The exact volume equation is \(\dot V=(L^2+3\kappa m_*V^{2/3})^{1/2}\). Integrating and using the exact transverse-radius formula of the charged background gives
\[
 \begin{aligned}
 V&=Lt(1+O(t^{2/3})),\\
 a&=a_0t^\delta(1+O(t^{2/3})),&
 b_x&=b_0t^{1-2\delta}(1+O(t^{2/3})),
 \end{aligned}
 \qquad a_0^2b_0=L .
\]
The error bounds can be chosen uniformly for \(J\) near zero at fixed positive reference geometry and shear. This follows from the analytic expansion of the volume integral in \(V^{2/3}\), its smooth inversion in \(t^{2/3}\), and the analytic-in-\(V^{2/3}\) factor in the exact transverse radius after removing \(V^\delta\). The endpoint coefficients depend continuously on \(J\) and \(b_0(0)>0\). [Exact charged homogeneous solution](https://github.com/the-omega-institute/trureturing-experiments/blob/966df0b17007b96b8d3c040ae1fb86a083910e43/experiments/quantum-geometry/radiation-stiff-horizon-instability/README.md)

Take a minimally coupled test Klein–Gordon field of mass \(\mu\ge0\) on this fixed geometry. A normalized spatial Fourier mode with longitudinal wave number \(k\) and transverse wave number vector \(k_\perp\) has amplitude \(\chi(t)\). Write \(K=|k_\perp|\), \(\Pi=V\dot\chi\), and
\[
 \Omega^2(t)=\frac{k^2}{b_x^2}+\frac{K^2}{a^2}+\mu^2,\qquad
 \dot\chi=\Pi/V,\quad \dot\Pi=-V\Omega^2\chi.
 \tag{1}
\]
All estimates below are for fixed Fourier data. General wave scattering on Kasner and silent Bianchi backgrounds has been studied in stronger norms. The calculation here uses the exact radiation-corrected geometry to identify modal energy and null flux, and also resolves a rescaled small-charge limit. [Ringström, Klein–Gordon equations on Bianchi backgrounds](https://arxiv.org/abs/1808.00786) · [Li, scattering toward Kasner singularities](https://arxiv.org/abs/2401.08437)

## Endpoint data and symplectic form

Take \(m=\min\{4\delta:k\ne0;\ 2-2\delta:K\ne0;\ 2:\mu>0\}\) for a mode with \(\Omega\) nonzero, where the minimum uses only the active terms. Define
\[
 T(t)=\log t+\int_0^t\left(\frac{L}{V(s)}-\frac1s\right)ds,
 \qquad q(t)=V(t)\Omega(t)^2/L .
\]
Then \(\dot T=L/V\), \(T-\log t=O(t^{2/3})\), and \(q=O(t^{m-1})\). Every pair of endpoint data \((A,B)\) determines a unique solution through the Volterra equation
\[
 \chi(t)=A+BT(t)-\int_0^t [T(t)-T(s)]q(s)\chi(s)\,ds.
 \tag{2}
\]
For the proof use the Banach space with norm \(\sup_{0<t\le t_0}|\chi(t)|/(1+|\log t|)\) and take \(0<t_0<1\). On this interval \(T(t)-T(s)\le C\log(t/s)\) for \(s\le t\). Substituting \(s=tu\) in the integral shows that its norm on this space is bounded by \(C_m t_0^m\), since the moments \(\int_0^1 u^{m-1}|\log u|^jdu\) are finite for \(j=1,2\). For \(t_0\) small it is a contraction. Differentiation gives (1) and
\[
 \chi=A+BT+O(t^m(1+|\log t|)),\qquad
 \Pi=LB+O(t^m(1+|\log t|)).
\]
The two solutions with data \((1,0)\) and \((0,1)\) are independent, by taking the limits of \(\Pi\) and then of the bounded solution. They thus span the solution space at every regular \(t\), by uniqueness for (1). If \(\Omega\equiv0\) the solutions are exactly \(A+BT\).

For two real amplitudes of the same normalized real spatial mode, (1) gives the constant symplectic product
\[
 \chi_1\Pi_2-\Pi_1\chi_2=L(A_1B_2-B_1A_2).
 \tag{3}
\]
Indeed the logarithmic terms in (2) cancel and the errors tend to zero in the product. Hence the full endpoint coefficient space is symplectic. The bounded solutions have \(B=0\), a Lagrangian subspace of this two-dimensional space.

For the nontrivial bounded branch \(B=0\) and \(\Omega\not\equiv0\), let \(c=\lim_{t\downarrow0}t^{2-m}\Omega^2(t)>0\). The limit exists and is respectively \(k^2/b_0^2\), \(K^2/a_0^2\), or \(\mu^2\), in the order of the active cases defining \(m\). Equation (2) first gives \(\chi\to A\). Integrating \(\dot\Pi=-V\Omega^2\chi\) with \(\Pi(0)=0\) then gives
\[
 \dot\chi=-\frac{cA}{m}t^{m-1}+o(t^{m-1}),\qquad
 \chi=A-\frac{cA}{m^2}t^m+o(t^m).
\]
For \(B\ne0\) the corresponding leading behavior is \(\dot\chi\sim B/t\).

## Comoving energy and affine null stress

Use the coordinate spatial average over the periodic torus, normalizing the spatial mode to mean square one. The average comoving energy is \(\rho=(|\dot\chi|^2+\Omega^2|\chi|^2)/2\). For a nonzero solution with \(B\ne0\) one has \(\rho\sim |B|^2/(2t^2)\), so \(\int V\rho\,dt\) diverges logarithmically near zero. For \(B=0\) and a nonzero active frequency one has \(\rho\sim c|A|^2t^{m-2}/2\). Then \(\int V\rho\,dt\) is finite, and \(\int\rho\,dt\) is finite exactly when \(m>1\). The constant massless bounded mode has zero stress. The finite physical-volume-integrated energy condition thus selects the same Lagrangian subspace as boundedness.

For the longitudinal null ray, take affine parameter distance \(\xi\) with \(d\xi/dt=b_x\) and spatial slope \(dx/dt=\pm1/b_x\). Then \(\xi\sim b_0 t^{2-2\delta}/(2-2\delta)\). Average the null stress over spatial labels of the parallel rays in the torus. The mixed derivative term vanishes by averaging the product of the mode and its spatial derivative, so this flux is
\[
 \overline{T_{kk}}=\frac1{b_x^2}\left(|\dot\chi|^2+
                       \frac{k^2}{b_x^2}|\chi|^2\right).
\]
The mass term vanishes directly upon null contraction. For \(B\ne0\), the time derivative dominates and gives \(\overline{T_{kk}}\sim |B|^2/[(2-2\delta)^2\xi^2]\). Both the affine integral and the affine-distance-weighted integral diverge. For \(B=0\), \(k\ne0\), the spatial term dominates and gives
\[
 \overline{T_{kk}}\sim |A|^2 k^2 b_0^{-4}t^{-4+8\delta}
              \sim C\,\xi^{-(2-4\delta)/(1-\delta)},\qquad C>0.
\]
The exponent lies strictly between 1 and 2 for \(0<\delta<1/3\), so only the unweighted affine integral diverges. For \(B=0,k=0,K>0\) the flux approaches a finite positive constant for a nonzero mode. For a spatially constant mode with \(\mu>0\) it decays as \(t^{4\delta}\). These statements use the averaged stress; pointwise stresses on individual real-mode rays can depend on the spatial phase.

## Small-charge Bessel limit

Fix \(k\ne0\), \(K,\mu\), and all positive background reference data other than \(J\). As \(J\to0\) one has \(\delta\downarrow0\). Define the scaled variable
\[
 z=\frac{|k|t^{2\delta}}{2\delta b_0},\qquad
 t_J(z)=\left(\frac{2\delta b_0 z}{|k|}\right)^{1/(2\delta)},\qquad
 P_J(z)=V(t_J(z))/(L t_J(z)).
\]
Equation (1) becomes exactly
\[
 (P_J z\chi_z)_z+P_J z(1+R_J)\chi=0 .
\]
Here the longitudinal coefficient is \(1+O(t^{2/3})\) relative to its leading power. The transverse and mass contributions to \(R_J\) are \(O(t^{2-6\delta})\) and \(O(t^{2-4\delta})\), respectively. Indeed \(\dot z=2\delta z/t\), and division by \(4\delta^2 z^2/t^2=k^2b_0^{-2}t^{-2+4\delta}\) gives these relative powers. Also \(P_J-1=O(t^{2/3})\). All bounds are uniform for \(J\) sufficiently close to zero with fixed nonzero \(k\).

For every fixed \(Z>0\), \(t_J(Z)\to0\) so these coefficient errors vanish uniformly on \(0<z\le Z\). Normalize the two solutions in this variable to have leading endpoint data \(1\) and \((2/\pi)(\log(z/2)+\gamma)\), with \(\gamma\) Euler's constant. They converge to \(J_0(z)\) and \(Y_0(z)\) on \(0<z\le Z\) in the function norm weighted by \(1+|\log z|\), and the difference of their derivatives multiplied by \(z\) tends uniformly to zero. To show this, use (2) in \(z\) with primitive
\[
 \log z+\int_0^z [P_J(u)^{-1}-1]\,du/u
\]
and forcing \(q_J(u)=P_J(u)u(1+R_J(u))\). The integral correction to the primitive tends uniformly to zero on \(0<z\le Z\). For instance its \(P_J-1\) bound is \(C t_J(Z)^{2/3}\int_0^z (u/Z)^{1/(3\delta)}du/u\). On a fixed small interval the Volterra operator norm is \(O(z_0^2)\) uniformly for small \(J\). The kernels and endpoint terms converge in the weighted operator and function norms. The derivative formula from (2) then gives uniform convergence after multiplying by \(z\), using the integrability of \(u(1+|\log u|)\). On \([z_0,Z]\) ordinary continuous dependence for the first-order pair \((\chi,P_J z\chi_z)\) extends the result. The limiting equation is the order-zero Bessel equation with the stated endpoint normalizations. [NIST DLMF 10.7](https://dlmf.nist.gov/10.7)

For fixed \(z>0\) the corresponding time satisfies
\[
 \log(1/t_J(z))=\frac{\log(1/\delta)+O(1)}{2\delta}.
\]
This gives an endpoint mode scale beyond the \(O(1/\delta)\) logarithmic scale of fixed fractional transverse-area change. At \(J=0\) the proper log-time equation instead has a limiting positive constant squared frequency \(k^2/b_0(0)^2\). The coefficient errors are integrable in \(\log t\), and comparing the first-order system to its constant oscillator by variation of constants gives the two modes \(t^{\pm i |k|/b_0(0)}(1+o(1))\) with the corresponding logarithmic derivative. Thus the rescaled small-charge result resolves a local change of endpoint mode type. The full transfer matrix from any fixed positive proper time to the rescaled interval requires a further comparison.

## Replay

The standard-library companion verifies the pinned charged geometry, characteristic exponents and integrability, the leading mode and symplectic identities, and finite diagnostics of the coefficient errors in the rescaled Bessel regime.

~~~sh
python3 -B ch39-radiation-charged-endpoint-test-field.py
~~~
