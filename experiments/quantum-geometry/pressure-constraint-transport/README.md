# Transport of the marked quadratic constraint under unit lapse

On the regular material spatial gauge, the full scalar Hamiltonian transports an initial second-order constraint defect without changing the spatial profile of the corresponding scalar-row coefficient. For an aligned expanding background, the pullback of the normalized quadratic density to initial linear constraint tangents is a time-dependent scalar multiple of the initial quadratic. The coupled transverse two-particle obstruction therefore survives any time window with nonconstant effective spatial weight. [Research issue #2102](https://github.com/the-omega-institute/trureturing-experiments/issues/2102) · [Isolated transverse spacetime calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2096)

## Full reduced flow

Use the regular pressure chart with spatial labels \(Z=x\), prescribed material density \(D_0>0\), spatial volume \(V_\gamma=\sqrt{\det\gamma}\), and \(S=\gamma^{ij}C_i^{\rm other}C_j^{\rm other}\). Write \(H[N]=\int N(\mathcal H_{\rm other}+\mathcal E(D_0,S,V_\gamma))\) for the fixed-profile scalar row after the spatial solve. Assume the parent bracket and its reduction as in #2003. The Hamiltonian for unit lapse is \(H[1]\) in these reduced coordinates. Before reduction this flow has the compensating shift \(-v\) that preserves \(Z=x\), where \(v\) is the normal label velocity in the material coordinates. The time variable \(\tau\) uses unit lapse. A test \(f(x)\) is held fixed in the material coordinates. [Canonical spatial reduction and bracket](https://github.com/the-omega-institute/trureturing-experiments/pull/2003)

On a spatially homogeneous, comoving, expanding background with \(\gamma=\ell^2\gamma_{\rm ref}\) and \(h=\dot\ell/\ell>0\), one has \(v=0\) and \(H[f]=0\) for all \(f\). The exact reduced bracket gives
\[
 \frac{d}{d\tau}H[f]=\{H[f],H[1]\}=H[v\cdot\nabla f].
\]
Consider a smooth family of reduced Hamiltonian trajectories parameterized by \(\varepsilon\), starting at this background at \(\varepsilon=0\). Equivalently, the calculation applies to solution jets of the reduced Hamilton equations. Let \(H_j\) and \(v_j\) denote the coefficients of \(\varepsilon^j\), using the same notation for a density and its pairing with a test. At first order \(\dot H_1[f]=0\). At second order \(\dot H_2[f]=H_1[v_1\cdot\nabla f]\). In this product the test is evaluated at the current phase point, and there is no differentiation of that test in the coefficient extraction. Thus if \(H_1=0\) initially, then \(H_1=0\) and \(H_2[f](\tau)=H_2[f](\tau_0)\) for every fixed \(f\). The calculation tracks the second-order violation from data tangent to the linear constraint surface. For a fully constrained family the violation vanishes at every order. In particular, the reduced flow must retain all induced second-order perturbations, including the trace response.

## Conversion to the normalized density

Put \(C=D_*-D_0\), where \(\mathcal E(D_*,S,V_\gamma)=-\mathcal H_{\rm other}\), and suppose \(0\le w<1\) in the rest law \(\rho(n)=C_{\rm mat}n^{1+w}\). On the regular positive branch the fundamental theorem of calculus gives
\[
 H[N]=-\int N A C,\qquad
 A=\int_0^1\mathcal E_D(D_0+sC,S,V_\gamma)\,ds>0 .
\]
At the homogeneous comoving solution,
\[
 h_D=A|_0=(1+w) C_{\rm mat}D_0^w V_\gamma^{-w}.
\]
Since \(C_1=0\) follows from \(H_1=0\), \(H_2=-h_D C_2\). Hence \(\ell^{-3w}C_2[f]\) is conserved. This can also be obtained directly from strong Poisson commutativity of the density root. With \(Q=\gamma_0^{ij}\delta\gamma_{ij}/3\) and \(\kappa=-2h/h_D\), the linear bracket is \(\{Q[g],C[f]\}_0=\kappa\int gf\). Since \(\mathrm d S|_0=0\),
\[
 \mathrm d A|_0=\tfrac12 h_{DD}\,\mathrm d C|_0-w h_D\,\mathrm d V_\gamma|_0/V_\gamma,\qquad
 \{C[f],A(x)\}_0=\tfrac32 w h_D\kappa f(x)=-3wh f(x).
\]
The exact identity \(\dot C[f]=-\int \{C[f],A(x)\}C(x)\) gives \(\dot C_2[f]=3wh C_2[f]\) on the same initial tangents. Products with brackets of point densities are understood by their action on smooth tests. [Strongly commuting pressure root](https://github.com/the-omega-institute/trureturing-experiments/pull/2007) · [Canonical trace normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/2031)

Take initial data affine in the initial adapted canonical chart, with tangent in the kernel of \(C_1\). On these data \(C_2(\tau_0)\) is exactly the quadratic Taylor coefficient of the initial density. Define \(F_{2,\Phi}(\tau)=C_2(\tau)/\kappa(\tau)\), where \(C_2(\tau)\) includes the second-order part of the full flow from those initial data, denoted \(\Phi\). Since \(H_2=2h F_{2,\Phi}\), the full pullback gives
\[
 F_{2,\Phi}(\tau)[f]=\frac{h(\tau_0)}{h(\tau)}\,F_{2,\Phi}(\tau_0)[f].
\]
In particular, one can restrict the initial tangent to the coupled transverse directions in #2083. An initial perturbation of the adapted trace momentum alone generally has \(C_1\ne0\). In that direction the second-order equation includes the source displayed above, and the original pure trace vacuum calculation is a separate equal-time result. [Coupled transverse restriction](https://github.com/the-omega-institute/trureturing-experiments/pull/2083) · [Pure trace calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2103)

## Effect of a time window in the initial transverse representation

For any real smooth spacetime test \(F(\tau,x)\) compactly supported in the interior of the time interval, set
\[
 f_{\rm eff}(x)=\int \frac{h(\tau_0)}{h(\tau)}F(\tau,x)\,d\tau .
\]
After restricting to the initial transverse directions, the full pulled-back time average is exactly the equal-time quadratic at \(f_{\rm eff}\). Its cutoff Weyl quantization or vacuum normal ordering in the initial coupled matched representation is linear in this quadratic. Consequently the coefficient of linear divergence of the squared two-particle vacuum norm is the equal-time coefficient with \(f=f_{\rm eff}\). It is positive exactly when \(f_{\rm eff}\) is nonconstant. When \(F(\tau,x)=\chi(\tau) f(x)\) with \(\chi\ge0\) nonzero and \(f\) nonconstant, the effective weight is a positive scalar multiple of \(f\). A time-dependent spatial profile can also average to a constant, in which case the homogeneous match cancels that pair block. [Equal-time vacuum coefficient and cutoff convention](https://github.com/the-omega-institute/trureturing-experiments/pull/2083)

The same nonconstant effective weights remain obstructed in the shared corrected vacuum from #2096. For a reflected momentum offset \(t=k-j\), the congruence by \(\exp[-K_0]\) changes the leading equal-time pair by
\[
  \frac{i\lambda_0\widehat f_{\rm eff}(t)}{|k|}\,I_\perp\otimes\zeta'(\eta_0),
  \qquad \lambda_0=\frac1{2h(\tau_0)\ell(\tau_0)} .
\]
Here \(\eta\) is conformal time and \(\zeta\) is the instantaneous high-mode squeeze coefficient of the isolated transverse Hamiltonian. Indeed \(K_{0,+-,im}=-i\zeta'_{im}/[(c_i+c_m)|k|^2]+O(|k|^{-3})\), while the number block at fixed \(t\) is \(\lambda_0\widehat f_{\rm eff}(t)|k|\operatorname{diag}(c_i)+O_t(1)\), with \(c_i\) now the conformal principal speeds. Multiplying on both sides of the form cancels the Sylvester denominator. The added symbol is orthogonal to the trace-free screen contribution and to the skew-species gyroscopic contribution in #2083, since \(\zeta'\) is symmetric in the species. Thus the order-\(|k|^{-1}\) lower bound survives. For a constant nonzero effective weight, the added term itself gives linear squared-norm divergence if \(\zeta'(\eta_0)\ne0\). [Corrected vacuum and its initial frame](https://github.com/the-omega-institute/trureturing-experiments/pull/2092)

The spacetime construction in #2096 evolves a projected quadratic under the isolated transverse Hamiltonian and obtains a shared corrected vacuum. Here the order-two observable includes the second-order trace response of the full classical reduced flow before quantization of its transverse restriction. These give different pullbacks. Nonlinear quantum evolution and a common domain for the full marked constraint family remain open.

## Replay

    python3 -B ch39-pressure-constraint-transport.py

The replay uses the spatially homogeneous radiation Hamiltonian in proper unit-lapse time and exact rational solution jets. The field-theoretic transport law follows from the reduced bracket above.
