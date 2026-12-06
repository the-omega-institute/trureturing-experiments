# The timelike endpoint budget for a prescribed plane-wave shear

Run `python3 ch39-causal-null-budget.py` from this directory. The replay uses rational arithmetic and Taylor enclosures for a nonzero constant vacuum profile. The paths are controlled accelerated curves in a supplied metric. They share transverse endpoints and longitudinal displacement, with no prescribed endpoint tangents. The causal action is the standard Brinkmann variational functional in the sign convention \(v\mapsto-v\) of Flores and Sánchez. The added constraint specifies the relative parallel transport of two paths. [Experiment #1151](https://github.com/the-omega-institute/trureturing-experiments/issues/1151) · [Flores and Sánchez, §6](https://arxiv.org/abs/gr-qc/0211086)

## Relative transport along the two paths

Take the metric \(g=-2\,du\,dv+|dx|^2+H\,du^2\) with \(H=x^{\mathsf T}K(u)x\) and smooth real symmetric trace-free \(2\times2\) profile \(K\) on \(0\le u\le1\). The result uses strict coercivity of the Dirichlet form below, which follows from \(\|K\|_\infty<\pi^2\) in operator norm and includes the fixture \(\|K\|_\infty=1\). The proof also works with a finite piecewise-smooth bounded profile, with parallel transport and the causal inequalities interpreted on each smooth segment.

Use the adapted null tetrad \(\ell=\partial_u+(H/2)\partial_v,\ k=\partial_v,\ e_i=\partial_{x_i}\) in common endpoint coordinates. Write \(N_i\ell=e_i,\ N_i e_j=\delta_{ij}k,\ N_i k=0\). The connection is \(-\sum_i (Kx)_iN_i\,du\). The coefficients along \(dv\) and \(dx\) vanish in this tetrad. Thus forward transport on path \(j\) is \(N_{B x_j}=\exp(\sum_i(Bx_j)_iN_i)\), where \(Bx=\int_0^1 K(u)x(u)\,du\). The \(N_i\) commute. The comparison obtained by going out along path 1 and transporting back along path 2 is \(N_z\) with \(z=B(x_1-x_2)\). The reverse comparison changes the sign. All comparisons here use common endpoint null gauges. [Integrated transport #959](https://github.com/the-omega-institute/trureturing-experiments/pull/959)

## Optimal endpoint displacement and proper time

With \(u\) as path parameter, define
\[
 E(x)=\int_0^1\bigl(|x'|^2+x^{\mathsf T}Kx\bigr)\,du.
\]
A future timelike path has lapse density \(\ell_x(u)=2v'(u)-|x'(u)|^2-x(u)^{\mathsf T}K(u)x(u)>0\). Its squared norm is \(-\ell_x\), and its future direction follows from \(g(\dot\gamma,k)=-1\) for future \(k\). The lapse integrates to \(2\Delta v-E(x)\). Thus a timelike lift exists for a given \(x\) exactly when that integral is positive. Take the lapse constant to attain the maximum proper time \(\sqrt{2\Delta v-E(x)}\) by Cauchy–Schwarz. This choice gives \(v'=(|x'|^2+x^{\mathsf T}Kx+2\Delta v-E(x))/2\) and the prescribed longitudinal endpoints.

For the transverse optimization take zero Dirichlet data on \(H^1_0([0,1];\mathbb R^2)\) and denote the associated operator by \(T=-\partial_u^2+K\). The Poincaré bound gives \(E(x)\ge(1-\|K\|_\infty/\pi^2)\int |x'|^2\). For \(c\in\mathbb R^2\), \(B^*c\) is the forcing \(K(u)c\), and \(T^{-1}\) means the weak Dirichlet solution. Set \(G=BT^{-1}B^*\). If \(K\) is nonzero on a set of positive measure, its trace-free real symmetric \(2\times2\) form makes \(K(u)\) invertible at each point where it is nonzero. The forcing \(B^*c\) is then nonzero for \(c\ne0\), so \(c^{\mathsf T}Gc>0\).

The unique minimum-energy difference \(w=x_1-x_2\) subject to \(Bw=z\) is \(w_*=T^{-1}B^*G^{-1}z\). It has \(Bw_*=z\) and energy \(z^{\mathsf T}G^{-1}z\). For any other admissible difference the variation \(w-w_*\) is in the kernel of \(B\), so its energy cross term with \(w_*\) vanishes. If \(m=(x_1+x_2)/2\), then the mean of the two energies is \(E(m)+E(w)/4\). Hence the maximum energy is minimized by the symmetric pair \(x_1=w_*/2,\ x_2=-w_*/2\), with value \(z^{\mathsf T}G^{-1}z/4\). These paths are smooth when the coefficient is smooth. For finite piecewise-smooth coefficients the Dirichlet solutions are continuously differentiable and smooth on each piece, as follows from \(w_*''=Kw_*-K G^{-1}z\).

The endpoint budget and best shared minimum proper time are therefore
\[
 \Delta v>\frac{z^{\mathsf T}G^{-1}z}{8},
 \qquad
 \max\min(\tau_1,\tau_2)=\sqrt{2\Delta v-z^{\mathsf T}G^{-1}z/4}.
\]
At equality the symmetric minimizers lift to null paths with lapse zero, and a strictly timelike pair requires a larger displacement. Below the budget there is no causal pair with the prescribed shear. For \(z=0\), the central pair has optimal proper time \(\sqrt{2\Delta v}\) when \(\Delta v>0\). For flat \(K=0\), only \(z=0\) occurs and this same central pair attains the optimum.

## Fixed clock and the whitening threshold

In the null tetrad identify a vector \((U,V,X,Y)\) with \(\begin{psmallmatrix}2V&X+iY\\ X-iY&U\end{psmallmatrix}\). The spin matrix \(S(z)=I+(z_x+i z_y)E_{12}\) acts by congruence. Its change in the upper off-diagonal entry is \(U(z_x+i z_y)\), fixing the convention relating the Lorentz shift \(z\) to the spin shear.

A supplied future unit observer \(C\) at the common base point has \(\alpha=-g(C,k)>0\). Its positive clock form \(h\) is the inverse of the determinant-one vector matrix of \(C\), so \(h_{11}=\alpha\). For the forms carried along the two paths, the relative trace excess \(q=\operatorname{tr}(h_1^{-1}h_2)-2\) equals
\[
q=\alpha^2|z|^2.
\]
Equivalently, this is the marked vector reading \(-2(g(C,N_z C)+1)\). The same \(q\) is shared by any sign convention for the comparison. The calibration is part of the input, and a specified observer therefore fixes a nonzero \(q\) whenever \(z\ne0\). The target side records are the trace-normalized carried forms in a common terminal laboratory, as in the supplied whitening encoding. [Clock defect #1001](https://github.com/the-omega-institute/trureturing-experiments/pull/1001) · [Carried-clock feasibility #1091](https://github.com/the-omega-institute/trureturing-experiments/pull/1091)

For specimen pinching \(0<\eta<1\), put \(L=(2-\eta)/\eta\) and \(q_*=L+L^{-1}-2>0\). Feasible exact side whitening requires and suffices that \(q\ge q_*\) in that model. At fixed supplied \(\alpha\), minimize \(z^{\mathsf T}G^{-1}z\) over this constraint. Its minimum is \(q_*/(\alpha^2\lambda_{\max}(G))\), attained at length \(\sqrt{q_*}/\alpha\) along a top eigenvector of \(G\). Thus the sharp timelike displacement requirement for some whitening-feasible pair is
\[
\Delta v>\frac{q_*}{8\alpha^2\lambda_{\max}(G)}.
\]
For prescribed \(q\ge0\) the same formula gives the least displacement threshold over directions with \(q_*\) replaced by \(q\). In the flat case the only available trace excess is \(q=0\), so no pair meets the strictly positive whitening threshold.

## Rational certificate

For \(K=\operatorname{diag}(1,-1)\), solve the two scalar Dirichlet equations defining \(T^{-1}B^*\). Their solutions for the unit axial forcings have profiles \(1-\cosh(u-1/2)/\cosh(1/2)\) and \(1-\cos(u-1/2)/\cos(1/2)\), with forcings \(+1,-1\) respectively. This gives \(G=\operatorname{diag}(1-2\tanh(1/2),\,2\tan(1/2)-1)\). The second entry is larger by the rational enclosures. The target \(z=(1/10,1/10)\) has threshold between \(0.029996\) and \(0.029997\). At \(\Delta v=1/20\), the polynomial witness \(x_1=3u(1-u)(z_x,-z_y),\ x_2=-x_1\) has squared proper time \(1/25\) for each path. With fixed \(\alpha=3/2\) and \(\eta=2/5\), \(z=(0,1)\) gives \(q=q_*=9/4\) in the optimal direction. The whitening displacement threshold lies between \(1.349\) and \(1.350\). At \(\Delta v=3/2\) the same polynomial construction gives squared proper time \(3/10\). The exact minimizers and witnesses refer to controlled trajectories in the given geometry.
