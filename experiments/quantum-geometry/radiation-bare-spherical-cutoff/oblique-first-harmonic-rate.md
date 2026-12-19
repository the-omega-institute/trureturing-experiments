# First-harmonic rate for the prescribed common-affine oscillator

Let \(R\) be sufficiently large and real, \(p,p_0,\zeta\in[1,2]\), \(q=\log(2+R)\), \(a=4/9\), \(c_0=2/3\), and \(H_*=\lceil R^{1/4}\rceil\). Use the #3279 bare massless fixture
\[
 S=v_*=a_*=\hbar=P_\perp=1,\quad \kappa=1/2,\quad A=3,\quad
 \mu=0,\quad P_{\perp,\mathrm{ray}}=(1,0).
\]
Set \(\ell=p/R,\ \nu=1-3\ell/2,\ L=1/\nu,\ y=(L^2+3x^{2/3})^{1/2}\),
\(f=((y+L)/(2L))^\nu,\ c=1/f(1),\ \lambda=c^2/L,\ \beta=x^\nu/(c^3f^3)\), and \(Q=\lambda^2 x^{2\ell}f^4\). The clock \(T\) has \(T(1)=0\) and \(dT/d\log x=L/y\). For \(h=|n_1|\ge1,\ M^2=n_2^2+n_3^2\), the exact solution satisfies
\[
 u_{TT}+Q(h^2+M^2\beta^2)u=0,\qquad
 (u,u_T)(1)=\frac{(1,-i\omega_*)}{\sqrt{2\omega_*}},\quad
 \omega_*=\sqrt{h^2+M^2}/L.
\]
Let \(x_c=(\ell/(R\lambda))^{1/\ell}\). The ray has longitudinal momentum \(\beta(x_c)\) and affine origin zero. Its exact event \(x_a=x_cv_R\) is given by
\[
 \int_0^{v_R}g(v)\,dv=\zeta\int_0^1g(v)\,dv,\qquad
 g(v)=\frac{v^{1-\ell}(L/y(x_cv))f(x_cv)^{-2}}
 {\sqrt{1+v^{2\nu}[f(x_c)/f(x_cv)]^6}} .
\]
At an event \(x\) put \(b=\lambda R x^\ell/\ell,\ t=h/R\) and
\[
 E^c=\frac{\pi}{\ell}(|u_T|^2+h^2Q|u|^2)-F(bt),\qquad
 F(z)=\frac{\pi^2z^2}{4}(|H'(z)|^2+|H(z)|^2),\quad H=H_0^{(2)} .
\]
Here \(H'\) differentiates the argument. In the affine case \(b=v_R^\ell\). Normalize the sum of \(E^c\) by \(R^{-3}\) to obtain \(D^c\). A charge derivative fixes \(R,\zeta\) and the integer modes and follows the ray and event. Use the squared caps \(C_+=\lfloor R^2\rfloor,\ C_-=\lceil R^2\rceil-1\).

Set
\[
 \Theta_R(p)=2(\lambda/\ell+3a\log c_0-a\log R),\qquad
 S_1=\frac{\Gamma(1-ia)^2(a/2)^{2ia}}{2\pi a},\qquad
 c_1(p)=-\frac{4\pi a\overline{S_1}}{p^2(1-ia)}.
\]
Use a full winding \([2\pi N,2\pi(N+1)]\subset\Theta_R([1,2])\) at phase distance at most \(4\pi\) throughout from \(\Theta_R(p_0)\). Write \(p_R(\theta)=\Theta_R^{-1}(2\pi N+\theta)\) and \(\mathcal P_1 D=(2\pi)^{-1}\int_0^{2\pi}(\partial_pD)(p_R(\theta))e^{-i\theta}\,d\theta\).

For either cap, include both longitudinal signs and every transverse point in each of a charge-independent selection \(J\subset\{1,\ldots,H_*-1\}\) of complete affine rows. The centered coefficient is
\[
 \mathcal P_1 D^c=\mathbf1_{1\in J}\,c_1(p_0)+O(R^{-2/3}).
\]
One may also include any charge-independent selection of positive-\(h\) modes with \(h\ge H_*\), in particular the entire high band. With \(J=\{1\}\) and only that row, the affine pointwise charge derivative is \(2\operatorname{Re}(c_1(p)e^{i\Theta_R(p)})+O(R^{-2/3})\). The complete bottom-band projection and the first-row pointwise formula apply to the raw longitudinal energy as well. For the R182 cone
\[
 h\ge1,\quad m\ge1,\quad 0\le k<m,\quad 9h^2\le m^2+k^2,\quad
 h^2+m^2+k^2\le C_\pm
\]
with \(n=(h,m,k)\), the first coefficient is \(c_1(p_0)/16+O(R^{-2/3})\) at the affine event and at the single proper deadline \(\tau_*=\int_0^{x_a(p_0)}du/y(p_0,u)\), for the centered and raw readouts. All constants here are uniform on the stated parameter box, winding and membership choices.

## Row one at equal optical phase

Use the current-one column \(v_-\) initialized at the affine slice by the longitudinal Hankel column of #3220 and #3263, with preparation coefficients \(c_-,d_-\) in the free optical columns \((1,\mp i)/\sqrt 2\). The cited slice and matching estimates below apply to the stated oscillator. For \(h=1\) and \(2\le M\le R\), put \(w=\nu T+\log M\) and \(z=(y-L)/(y+L)\), \(z_1=z(1)\). The exact identities from #3279 give \(\beta=e^{\nu T}\), \(z=z_1 e^{2T/3}\), and \(f=(1-z)^{-\nu}\). Since \(2\nu+3\ell=2\), the frequency of \(\sqrt{\nu}v_-\) in \(w\) is
\[
 \Omega=B(w)\sqrt{1+e^{2w}},\qquad
 B(w)=\left(\frac{1-z_1}{1-z}\right)^2e^{\ell(w-\log M)/\nu}.
\]
Take \(w_L=-\log M,\ w_U=\log M\) and \(\Omega_0=a\sqrt{1+e^{2w}}\). Throughout this interval \(\Omega\asymp\Omega_0\). With \(\epsilon=q/R,\ \mu_M=M^{-2/3}\) and \(\delta(w)=\epsilon+\mu_M e^{2w/3}\), we have
\[
 |B-a|+|(\log B)'|+|(\log B)''|\le C\delta(w).
\]
Indeed \(z_1=1/3+O(1/R)\), \(0<z\le z_1\), and \(z\le C M^{-2/3}e^{2w/3}\) because \(w\le\log M\) and \(\nu\le1\). The exponential factor differs from one by \(O(q/R)\).

Anchor each optical coordinate at zero. Set \(\tau=\int_0^w\Omega\) and \(v\) by \(\int_0^v\Omega_0=\tau\). For \(w\le0\), integration of \(|\Omega-\Omega_0|\) gives \(|v-w|\le C(\epsilon|w|+\mu_M)\). For \(w\ge0\) the phase integrals compare to \(e^w-1\) and \(e^v-1\), giving \(|v-w|\le C\). Dividing the integrated frequency difference on \([0,w]\) by the minimum \(\Omega_0\) between \(w,v\) improves this to \(|v-w|\le C\delta(w)\). The optical state \(U=\sqrt{\Omega}\sqrt{\nu}v_-\) obeys \(U_{\tau\tau}+(1+V)U=0\), with
\[
 V(w)=\frac{\frac14[(\log\Omega)']^2-\frac12(\log\Omega)''}{\Omega^2},
 \qquad V_0(w)=\frac{5\sigma^2/4-\sigma}{a^2(1+e^{2w})},\qquad
 \sigma=\frac{e^{2w}}{1+e^{2w}} .
\]
At equal \(w\), the residual difference is at most \(C\delta(w)/(1+e^{2w})\). The model residual and its derivative are \(O(e^{2w})\) on the left and \(O(e^{-2w})\) on the right. The bounded shifts preserve these envelopes on the interval between \(v,w\). Integrating the scalar and shift differences in optical time costs
\[
 \int |V(w)-V_0(v)|\,d\tau
 \le C\left(\epsilon q+\mu_M+
       \int_0^\infty e^{-w}(\epsilon+\mu_M e^{2w/3})\,dw\right)
 \le C(q^2/R+M^{-2/3}).
\]
Both residuals have bounded \(L^1(d\tau)\) norm.

For the incoming endpoint let \(\Gamma_M=\lambda/\ell+a(3\log c_0-\log M)-\pi/4\). The #3263 Hankel match starts at \(s_m=-24\log R\), \(s=\log x\). At \(w_L\), \(M\beta=M^{-1}\) and \(x(w_L)^{2/3}=O(M^{-4/3})\). The pre-start residual integral and extra transverse phase cost \(O(M^{-2}+\ell^2q+x(w_L)^{2/3})\) by the #3263 residual bound and \(M\beta=e^w\). The Hankel phase is \(\Gamma_M+aw_L+O(q^2/R+x(w_L)^{2/3})\), by expanding \(\lambda x^\ell/\ell\) and using \(x^\nu=c^3f^3e^w/M\). The large-argument Hankel match adds \(O(R^{-1})\). Thus, after multiplying by \(e^{i\Gamma_M}\), the initial optical free state agrees to \(O(q^2/R+M^{-2/3})\) with the normalized incoming model at the aligned start. The model incoming tail costs \(O(M^{-2})\), and changing its start from \(w_L\) to \(v(w_L)\) costs \(O(\epsilon|\log M|+\mu_M)\) by the bounded optical state derivative there.

In coordinates obtained by removing the opposite free rotations \(e^{\mp i\tau}\), the two coefficient generators are the respective scalar residuals times the same bounded matrix of \(\tau\). The integral equation bounds the propagator difference by their \(L^1\) difference, using the bounded norms of each propagator. The model residual past the common upper optical time costs \(O(M^{-1})\), since \(\int_0^{w_U}\Omega\asymp M\). The product of the two coefficients is invariant under the opposite rotations. The model solution is \(\Gamma(1-ia)(a/2)^{ia}J_{-ia}(ae^w)/\sqrt{2a}\). Its small-argument series matches the normalized incoming state and its large-argument expansion gives product \(S_1\), as in #3263. Consequently at preparation
\[
 c_-d_-=e^{-2i\Gamma_M}\bigl[S_1+O(q^2/R+M^{-2/3})\bigr].
\]
The #3263 inverse preparation gives \(A\overline B=-\overline{c_-d_-}+O(M^{-1})\) for \(u=A v_-+B\overline{v_-}\). Its slice bilinear \(C\) is \(-1+O(q^2/R^2)\) at \(h=1\). Write \(\Lambda_R=2\eta_\ell(1)\) using the #3220 longitudinal phase. The smooth phase remainders give \(\Theta_R',\Lambda_R'=-2aR/p^2+O(R^{-1})\), \(\Lambda_R'-\Theta_R'=O(R^{-1})\), and \(\Theta_R''=O(R)\). Thus the inverse winding has \(|p_R-p_0|\le C/R\). The #3263 differentiated energy has leading pair \(2\operatorname{Re}(ih\Lambda_R' A\overline B C)\) and remainder \(O(q^3)\). Combining the minus signs from the preparation and slice with \(e^{2i\Gamma_M-i\Theta_R}=-i(M/R)^{-2ia}\) gives the \(h=1\) demodulated complex amplitude divided by \(R\)
\[
 U_{1,M}=-2a\overline{S_1}\,p^{-2}(M/R)^{-2ia}
          +O(M^{-2/3}+q^3/R).
\]
The finitely many transverse entries \(M<2\), including \(M=0\), have bounded normalized derivative by the same bottom-row matching bounds. Their first-row cost is \(O(R^{-2})\).

## Lattice sums and a full winding

For a complete disk, \(N(u)=\#\{0<M\le u\}\le9u^2\) for \(u\ge1\) by its containing square. Partial summation gives \(R^{-2}\sum_{0<M\le R}M^{-2/3}\le (27/2)R^{-2/3}\) per sign. For either endpoint, unit squares give the disk count \(\pi u^2+O(u)\) for \(u\ge1\). On the half-open cone sector of angle \(\pi/4\) the count is \(\pi u^2/8+O(u)\), since a fixed-width strip about its two rays and arc has area \(O(u+1)\). The same discrepancy bound covers the inner radius \(M=3\) in the first cone row. Partial summation of \((u/R)^{-2ia}\) against the count error costs \(O(R^{-1})\) after \(R^{-2}\) normalization, since its derivative has size \(2a/u\) and the boundary term at zero vanishes. The radius \(\sqrt{R^2-1}\) can be replaced by \(R\) in the area integral at cost \(O(R^{-2})\). The resulting moments per sign are \(\pi/(1-ia)\) for a disk and \(\pi/[8(1-ia)]\) for the sector. With two longitudinal signs in the disk and one in the cone, the formula for \(U_{1,M}\) gives \(c_1(p)\) and \(c_1(p)/16\). Freezing this smooth leading factor at \(p_0\) costs \(O(R^{-1})\) in projection.

For \(2\le h<H_*\), the #3263 phase-removed coefficients and slice factors are bounded with \(p\)-derivatives \(O(q^3)\). The common Hankel gauge \(g_m\) has \((\overline{g_m}^2)_p=i(h\Lambda_R'+O(q^2))\overline{g_m}^2\). Thus the divided-by-\(R\) amplitude after extracting \(e^{ih\Theta_R}\) has derivative \(O(hq^3)\), and the per-mode derivative remainder before division by \(R\) is \(O(q^3)\).

For \(h\ge H_*\), use the exact corrected optical columns of #3220. Write \(A=e^{i\vartheta/2}\widetilde A,\ B=e^{-i\vartheta/2}\widetilde B\), where \(\vartheta=2[-\arg g_m+\Phi(0)]\). The transfer error is \(O(q/h^3+(hR)^{-2}+R^{-15})\) with \(p\)-derivative \(O(q^3/h^3+(hR)^{-1}+q/(Rh^2)+R^{-12})\). Moving this transfer through the preparation phases adds at most \(O(q^2)\) times its size to the derivative, since \(\Phi_p=O(q^2)\). The phase-free columns and their inverse are bounded at preparation with \(p\)-derivatives \(O(1/R)\), as are the instantaneous optical data. The inverse system and \(B_*=O(1/h)\) then give \(|\widetilde A|\le C,\ |\widetilde B|\le C/h\) and \(|\widetilde A_p|+|\widetilde B_p|\le Cq^3/h\). Put \(V_h=e^{i(\vartheta-h\Theta_R)}\widetilde A\overline{\widetilde B}C\). The slice bounds and \(\vartheta_p=h\Lambda_R'+O(q^2)\) give \(|V_h|\le C/h,\ |(V_h)_p|\le Cq^3/h\). The exact centered energy is \(D^--F+2|\widetilde B|^2D^-+2\operatorname{Re}(e^{ih\Theta_R}V_h)\) for the single-mode slice form \(D^-\). Its fast differentiated amplitude \(ih\Theta_R' V_h/R\) has derivative \(O(q^3)\). The diagonal and remaining cross-term derivatives before division by \(R\) are \(O(q^3/h)+O(R^{-N})\), with arbitrary fixed \(N\).

For a complex amplitude with \(p\)-Lipschitz constant \(L_h\), subtract its value at \(p_0\) before projecting either sign of \(h\ge2\). The frozen term vanishes over the full winding. The remaining amplitude has size and integrated \(\theta\)-derivative \(O(L_h/R)\). One integration by parts, retaining both endpoints, gives \(O(L_h/[R|\pm h-1|])\). Since each row has \(O(R^2)\) transverse entries, the bottom leakage and remainders total \(O(q^3H_*/R)\). The high leakage and remainders total \(O(q^4/R)\) by the harmonic sum. This argument holds at all winding charges, including lattice resonances. Together with the row-one estimate the error is
\[
 O(R^{-2/3}+q^3H_*/R+q^4/R)=O(R^{-2/3}),
\]
since the latter two terms are \(o(R^{-2/3})\) by the power margins \(1/12\) and \(1/3\). The affine profile derivative adds \(O(H_*/R^2)\) on the bottom rows and \(O(1/R)\) on the cone, from \(b_p=O(1/R)\) and bounded \(zF'(z)\).

## The single proper deadline on the R182 cone

At fixed \(\tau_*\), the event \(x_\tau\) solves \(\int_0^{x_\tau}du/y(p,u)=\tau_*\). The fixed-deadline derivative \(s_{\tau,p}=O(R^{-1})\) for \(s_\tau=\log x_\tau\) follows by implicit differentiation, using \(y_p/y=O(R^{-1})\) and \(y\asymp1\). With \(s_a=\log x_a\), #3279 gives \(s_{a,p}=O(Rq)\), so \(|s_\tau-s_a|\le Cq\) on the winding by equality at \(p_0\). Both events and the interval between them have exponentially small \(x\), and \(\Delta_b=\log b_\tau-\log b_a=O(q/R)\).

Use the R182 Bessel transport in \(\log b\) for \(X=(\sqrt\ell u,u_T/\sqrt\ell)\). Its generator is \((X_2,-(bt)^2 X_1)\) up to superpolynomial error on that interval, by \(dT/d\log b=(L/y)/\ell\) and the small-\(x\) geometry. Thus \(\partial_{\log b} e_L=2\pi(bt)^2|X_1|^2\) to that precision. Subtracting \(G(bt)=btF'(bt)=(\pi^2/2)(bt)^2|H(bt)|^2\), the transported current-one Hankel mixture bounds the difference by \(C W(t)\alpha_h\) plus superpolynomial error, with \(W(t)=t^2(1+|\log t|)^2\) and \(\alpha_h=1\) for \(h<H_*\), \(1/h\) otherwise. This uses \(|B|\le C\alpha_h\), the current identity, and \(|H(bt)|=O(1+|\log t|)\). The sum \(R^{-3}\sum W(t)\alpha_h=O(R^{-1})\) follows from the row count, \(W(h/R)\le C h/R\), and \(H_*^2/R\le C\). Therefore the centered energy difference is \(O(q/R^2)\) in supremum norm. Project its charge derivative by integrating by parts against \(\Theta_R'(p_R)e^{-i\theta}\), including both endpoints. The multiplier is \(O(R)\) with \(\theta\)-derivative \(O(R)\) using \(\Theta_R''/\Theta_R'=O(1)\). The cost is \(O(q/R)\).

For the raw profile, differentiating \(\ell s_a=\log(\ell/(R\lambda))+\ell\log v_R\) gives \(\Delta_b'=s_a(p_0)/R-1/p_0+O(R^{-1})\). The bounded logarithmic derivative \(zG'(z)\), \(b_a=1+O(R^{-1})\), and \(b_\tau=1+O(q/R)\) imply that the derivative of the normalized profile difference is
\[
 \left(\frac{s_a(p_0)}R-\frac1{p_0}\right)R^{-3}\sum_{\rm cone}G(h/R)
   +O(q^2/R).
\]
The displayed term is constant in the winding and its first coefficient is zero. Both clock costs are \(o(R^{-2/3})\).

## Sharp caps and the error envelope

If \(R^2\) is nonintegral, the caps agree. At \(R^2=N\in\mathbb Z\) the signed affine shell contribution before projection is exactly \(2R^{-3}\sum_h d(N-h^2)\partial_p E^c_{h,N-h^2}\) for the selected complete rows with \(h^2\le N\), where \(d(j)=\#\{(m,k):m^2+k^2=j\}\) and \(d(0)=1\). The \(h=1\) shell is empty at even integer \(R\) by reduction mod \(4\). In the full bottom band, \(R=k^2+2\) for even \(k\ge4\) has the \(h=2\) shell point \((2,R-2,2k)\). The row \(h=H_*\) belongs to the high band.

For a fixed affine membership including the complete first row, the two endpoint charges of one winding are both admissible anchors. The measured coefficient is the same at both anchors. Since \(|\Theta_R'|\le3aR\) eventually, their separation is at least \(2\pi/(3aR)\). The target \(c_1(p)=c_1(1)p^{-2}\) has fixed complex direction and radial slope in magnitude at least \(|c_1(1)|/4\) on \([1,2]\). At least one endpoint error is at least \(\pi|c_1(1)|/(12aR)\), and the affine cone bound has the additional factor \(1/16\). The uniform upper exponent and this worst-case affine lower exponent leave a gap. The old equal-\(w\) truncation balance compares two upper errors. An order lower bound requires control of the signed scattering correction.

## Source and replay scope

The proof uses the [affine ray and charge phase](oblique-common-affine-plane.md), [bottom-row matching and Hankel crossover](oblique-low-longitudinal-derivation.md), and [optical transfer estimates](oblique-resonant-low-potential-estimates.md).

Run `python3 -IBS oblique-first-harmonic-rate-check.py` with standard-library Python. The replay invokes the accepted #3279 and #3263 arithmetic programs unchanged, compares their recorded outputs, and checks the rate arithmetic and boundary cases with integers and fractions. The uniform ODE estimates above supply the rate and use unspecified analytic constants and onset radius. Its full-positive-row result concerns the centered first coefficient, and its fixed-proper result concerns one cone at one anchored deadline.
