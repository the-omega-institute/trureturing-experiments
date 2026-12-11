# Joint weak-charge borderline for the oblique affine-null transfer

## Conditional preparation and uniform inputs

Use the prescribed expanding LRS Bianchi I metric
\(-dt^2+b_{\rm geom}^2dX_1^2+a_{\rm geom}^2(dX_2^2+dX_3^2)\), with \(v=b_{\rm geom}a_{\rm geom}^2\) and \(t=0\) at \(v=0\). Fix \(S,\kappa,A,v_*,a_*,\hbar>0\) and test mass \(\mu\ge0\). The radiation density is \(A v^{-4/3}/(3\kappa)\). Either sign of \(J=v\,d\phi/dt\) is allowed. Use
\[
\begin{gathered}
 L^2=S^2+3\kappa J^2/2,\quad \nu=S/L=1-3\ell/2,\quad
 0<\ell=\kappa J^2/[L(L+S)]\le 1/12,\\
 x=v/v_*\in(0,1],\quad y=(L^2+A v_*^{2/3}x^{2/3})^{1/2},\quad
 dt/dx=v_*/y,\quad g=(y+L)/(2L),\quad f=g^\nu,\quad c=a_*/f(1),\\
 a_{\rm geom}=c x^{\ell/2} f,\quad b_{\rm geom}=v_*x/a_{\rm geom}^2,\quad
 d=2-\ell,\quad r=1-\ell/2,\quad \alpha=\ell/r,\quad
 \lambda=c^2/L,\quad m_{\rm ax}=\hbar\kappa/[\pi(L+S)].
\end{gathered}
\]
Average the bare minimally coupled null contraction on coordinate periods \(2\pi\) and match it to \(J^2(k^t)^2/v^2\) on the same ray. Count each signed mode \(n\in\mathbb Z^3\) with \(0<|n|\le R\) once in the Euclidean sphere (\(R\ge2\) real). Each signed pair corresponds to two independent real oscillators of coordinate mean square one, with factor \(\hbar\) per signed entry. For \(h=|n_1|\) and \(K=(n_2^2+n_3^2)^{1/2}\), set
\[
\begin{gathered}
 P=h\lambda,\quad Q=Kv_* /(Lc),\quad U=\mu v_*/L,\quad
 x_0=\max(1,Q)^{-1/r},\quad T=\log(x/x_0)-3\log g,\quad dT/dt=L/v,\\
 u=\sqrt L\,\chi,\quad u''+q u=0,\quad q=q_L+q_T+U^2x^2,\quad
 q_L=P^2x^{2\ell}f^4,\quad q_T=Q^2x^{2r}f^{-2},\\
 (u,u')|_{x=1}=(1,-i w_*)/\sqrt{2w_*},\qquad w_*=\sqrt{q(1)}.
\end{gathered}
\]
Primes use \(T\). Use this instantaneous state at the fixed volume \(v_*\) for all rays, slices and endpoints at each charge. The preparation proper time may vary with charge, and the conserved current is one.

Take the following estimates from landed #3084 and retained #3038, #3049, #3058 and #3069, with constants uniform in the stated charge range at fixed physical data. Let \(S_R^N\) be the unit longitudinal matched sum. Modewise \(u'\to D\) and \(q|u|^2\to0\) at the affine endpoint at fixed \(R,\ell\). Write \(S_R=m_{\rm ax}\sum(\pi/\ell)|D|^2=S_{R,\perp}+S_{R,\mathrm{off}}\), partitioned by \(h=0\) and \(h>0\). Put \(A_R(x)=R x^\ell/\ell\), \(b=\lambda A_R(x)\), \(G_R^j=\sum(\pi/\ell)q_j|u|^2\) and \(E_R=R^{2+\alpha}[\log^2(2+R)+A_R(x)\log(2+R)]\). On \(1\le A_R(x)\le R^{1/4}\) use
\[
\begin{aligned}
 S_{R,\perp}/m_{\rm ax}&=\pi rR^2/\ell+O(R^{9/5}/\ell),\\
 S_{R,\mathrm{off}}/m_{\rm ax}&=4\pi R^3/3+O(R^{2+\alpha}\log^2(2+R)),\\
 (S_R^N-S_{R,\perp})/m_{\rm ax}&=R^3 I(b)+O(E_R),\\
 G_R^L&=R^3 I_L(b)+O(E_R), \qquad 0\le G_R^T=O(R^{-21/2}).
\end{aligned}
\]
Here \(I_L(b)=2\pi\int_0^1(1-v^2)F_L(bv)\,dv\) and \(I(b)\) uses \(F\) in place of \(F_L\), with \(F_L(Z)=(\pi^2/4)Z^2|H_0^{(2)}(Z)|^2\), \(F(Z)-F_L(Z)=(\pi^2/4)Z^2|H_1^{(2)}(Z)|^2\), \(F_L(0)=0\), \(F(0)=1\). For the divergent argument branch the input limits are \(I(b)/b\to\pi^2/2\) and \(I_L(b)/b\to\pi^2/4\).

## Geometric hypotheses

Take \(R\to\infty\), \(\ell\to0\) through positive charges, \(A_+=R^a\) for fixed \(0<a\le1/4\), \(x(D)=(\ell D/R)^{1/\ell}\), \(x_1=x(1)\) and \(x_+=x(A_+)\). Use a future affine tangent \(k=d/d\xi\) with \(\xi=0\) at \(x=0\) and conserved momenta \(p_1=b_{\rm geom}^2 k^1\), \(p_\perp=a_{\rm geom}^2(k^2,k^3)\) on each ray. Across rays fix \(P_\perp=|p_\perp|>0\) and assume \(0<m=|p_1|\le P_\perp\beta(x_+)\) eventually, where \(\beta=b_{\rm geom}/a_{\rm geom}=(v_*/c^3)x^\nu f^{-3}\). Write \(z=P_\perp\beta/m\), \(W(z)=\sqrt{1+z^2}\), \(w=z^2/(1+z^2)\). Then \(k^t=mW(z)/b_{\rm geom}\) and
\[
 d\xi=\frac{d\xi_0}{mW(z)},\qquad
 \frac{d\xi_0}{dx}=\frac{v_*^2}{c^2L}x^{d-1}(L/y)f^{-2},
\]
where \(\xi_0\) is the affine distance on the unit longitudinal ray. Compare rays at the same \(x\), using each ray's own affine distance. The slow slices are exactly \([x_1,x_+]\).

## Balance and domain

Since \(d\log\beta/d\log x=\nu L/y>0\), the unique balance \(\beta(x_c)=m/P_\perp\) lies in \((0,x_+]\). Set \(A_c=A_R(x_c)\), \(T_R=x_+/x_c\), \(u_R=\log(P_\perp\beta(x_+)/m)\), and \(\varepsilon_R=x_+^{2/3}\le\ell^8R^{-6}\). The exact balance equations are
\[
 \log T_R=\frac{u_R+3\log(f(x_+)/f(x_c))}{\nu},
 \qquad \log A_c=a\log R-\frac{\ell}{\nu}u_R-\frac{3\ell}{\nu}\log\frac{f(x_+)}{f(x_c)}.
\]
The final term in \(\log A_c\) lies in \([-C\ell\varepsilon_R,0]\) since \(f\) increases from 1 and \(f(x)=1+O(x^{2/3})\) uniformly. With \(m=\rho_R P_\perp\beta(x_+)R^{-q_R}\), \(\rho_R>0\), set
\[
 q_*=\frac{a\nu}{\ell},\qquad
 \Delta_R=\frac{\ell}{\nu}\big[(q_*-q_R)\log R+\log\rho_R\big].
\]
Hence \(A_c\to\infty\) iff \(\Delta_R\to+\infty\). Inclusion is exactly \(P_\perp\beta(x_1)\le m\le P_\perp\beta(x_+)\). At \(q_R=q_*\) the lower inequality is \(\rho_R\ge C_R\), where \(C_R=[f(x_+)/f(x_1)]^3>1\) and \(C_R\to1\). A fixed \(\rho>0\) at equality gives \(A_c\to1\) and \(x_c/x_1\to\rho\). Indeed \(\log(x_c/x_1)=\log A_c/\ell=(\log\rho)/\nu+O(\varepsilon_R)\). The exact lower boundary uses \(\rho_R=C_R\).

For \(\tau=x/x_c\) the slow domain is exactly \([A_c^{-1/\ell},T_R]\), and \(A_R(x)=A_c\tau^\ell\). Define
\[
 H_\ell(\tau)=\int_0^\tau \frac{u^{d-1}}{W(u^\nu)}\,du,\qquad \zeta=\xi(x)/\xi(x_c).
\]
The affine measure above, \((L/y)f^{-2}=1+O(\varepsilon_R)\), and \(z(x_c\tau)=\tau^\nu[1+O(\varepsilon_R)]\) give \(\zeta=H_\ell(\tau)/H_\ell(1)[1+O(\varepsilon_R)]\) for \(0<\tau\le T_R\). The multiplicative error is uniform since \(|d\log W/d\log z|\le1\). For \(0<u\le\tau\), \(1\le W(\tau^\nu)/W(u^\nu)\le(\tau/u)^\nu\), so the logarithmic derivative of \(H_\ell\) lies in \([d-\nu,d]\). Every compact subinterval of \(0<\zeta<\infty\) is eventually in the slow domain iff \(\log A_c/\ell\to+\infty\) and \(u_R\to+\infty\). On fixed admissible positive labels, and uniformly on compact intervals eventually admissible, dominated convergence to \(H_0(\tau)=\sqrt{1+\tau^2}-1\) and the logarithmic derivative bounds give
\[
 Y=1+(\sqrt2-1)\zeta,\qquad z\to\sqrt{Y^2-1},\quad
 w\to 1-Y^{-2},\quad A_R(x)/A_c\to1 .
\]
For fixed \(\rho\) at \(q_R=q_*\), the lower slow label tends to \((\sqrt{1+\rho^{-2}}-1)/(\sqrt2-1)\) and the upper label tends to infinity. Thus the compact profile at fixed positive \(\rho\) holds on compact intervals strictly above that lower label. The moving lower boundary itself uses \(\tau=A_c^{-1/\ell}\).

## Mixed limit at finite Hankel argument

Signed reflections and transverse interchange yield the exact transfer \(S_R^{\rm ray}=S_R^N+m_{\rm ax}w(G_R^T/2-G_R^L)\). The averaged raw null sum \(N_R^{\rm ray}\) satisfies \(\mathcal W_R=\xi^2N_R^{\rm ray}=J^2G^2S_R^{\rm ray}\), where \(G=\xi k^t/v\) and \(J^2m_{\rm ax}=\hbar L\ell/\pi\). Substitution of \(xu\) in the affine integral gives, uniformly on slow slices,
\[
 G=\frac{1+O(\varepsilon_R)}{L}\int_0^1u^{d-1}\frac{W(z)}{W(zu^\nu)}\,du,
 \qquad G_0=\frac{1+O(\varepsilon_R)}{Ld}.
\]
The integrand is bounded by \(u^{d-1-\nu}\). At \(z\to z_0\) finite, the integral tends to \(B_0(z_0)=W(z_0)/(1+W(z_0))\) by direct integration at \(d=2,\nu=1\). Thus the same-slice affine-weighted ratio is \(Q_R=(G/G_0)^2 S_R^{\rm ray}/S_R^N\).

Since \(\alpha\le2/23\), \(E_R/R^3=O(R^{-61/92}\log^2(2+R))=o(1)\). The transfer and planar estimate give
\[
 S_R^{\rm ray}/m_{\rm ax}=\pi rR^2/\ell+R^3[I(b)-w I_L(b)]+O(R^{9/5}/\ell+E_R).
\]
For \(b\to b_0>0\), \(z\to z_0\) finite, \(\ell R\to\eta\in[0,\infty)\) and \(w_0=z_0^2/(1+z_0^2)\), this gives
\[
 \lim\frac{\mathcal W_R}{R^2}=\frac{\hbar}{S}B_0(z_0)^2
     \left[1+\frac{\eta}{\pi}\big(I(b_0)-w_0 I_L(b_0)\big)\right],\qquad
 P:=\lim\frac{S_R^{\rm ray}}{S_R^N}=1-\frac{\eta w_0 I_L(b_0)}{\pi+\eta I(b_0)},\qquad
 \lim Q_R=4 B_0(z_0)^2 P.
\]
The Hankel Wronskian gives \(I_L(b_0)>0\) and \(I(b_0)-I_L(b_0)>0\). For \(w_0>0\) the matched ratio is strictly decreasing in \(\eta\) on the compactified half-line, with values from \(1\) to \(1-w_0 I_L(b_0)/I(b_0)\). Thus a strictly intermediate limit requires and follows from a positive finite limit of \(\ell R\). For the weighted value the coefficient of \(\ell R\) stays positive, giving precisely the same condition for a finite limit strictly above the planar value. If \(\ell R\to\infty\), division by the bulk scale gives the indicated last matched value, and the \(R^2\)-normalized weighting diverges.

## Rational witnesses

Take \(S=v_*=a_*=\hbar=1,\ \kappa=1/2,\ A=3,\ \mu=0,\ p_\perp=(1,0)\), and \(p_1=m>0\). At \(L=S=1\), \(g(1)=3/2\), so \(\lambda\to\lambda_0=4/9\). For rational \(s>0\) with \(3s^2/4<1\) put \(L=(1+3s^2/4)/(1-3s^2/4)\) and \(J=2s/(1-3s^2/4)\). They give \(L^2=1+3J^2/4\) and \(\ell=4s^2/(4+3s^2)\).

Use integers \(j\ge2\), \(R=j^4,\ a=1/4,\ s=j^{-2}\). This gives \(\ell=4/(4R+3)\), \(\nu/\ell=R-3/4\), \(J=8j^2/(4R-3)\), \(q_*=R/4-3/16>1\), and \(\ell R\to1\). On this fixture, \(g(x)\le1+3x^{2/3}/4\) and \(1\le f(x)\le g(x)\). Since \(\varepsilon_R\le1/4\), \(1<C_R\le(19/16)^3<2\). Both \(m=2\beta(x_+)R^{-q_*}\) and \(m=\beta(x_+) R^{-(q_*-1)}\) are inside the slow balance interval, by comparing their respective factors \(2\) and \(R\) to \(C_R\) and using \(q_*>1\).

For the exact exponent \(q_R=q_*\), with \(\rho=2\), \(A_c\to1\), \(x_c/x_1\to2\), and \(z(x_c)=1\) exactly. Write \(I_0=I(4/9)\), \(I_{L,0}=I_L(4/9)\). At \(x=x_c\) the borderline moment and ratios are
\[
 \lim\frac{\mathcal W_R}{R^2}=\frac{2}{(1+\sqrt2)^2}
       \left[1+\frac{I_0-I_{L,0}/2}{\pi}\right],\qquad
 P=1-\frac{I_{L,0}}{2(\pi+I_0)},\qquad
 \lim Q_R=\frac{8P}{(1+\sqrt2)^2}.
\]
The exact boundary choice \(m=\beta(x_1)\) gives the same center values. For the affine-first order, at fixed \(R\) and \(m>0\), \(z\to0\), \(S_R^{\rm ray}\to S_R\), and \(G\to1/(Ld)\). Using the endpoint plane and off-plane estimates gives \(\lim_{R\to\infty}\lim_{\zeta\downarrow0}\mathcal W_R/R^2=7/12\) on the exact-exponent path.

For the counterexample take \(\rho=1,\ q_R=q_*-1\). Here \(\Delta_R=\log R/(R-3/4)\to0\), \(A_c\to1\), and \(\log A_c/\ell=(\log R)/\nu+O(\varepsilon_R)\to+\infty\). Also \(u_R\to\infty\), so every compact positive inner affine interval is eventually slow. On these intervals \(b\to4/9\). The momentum tends to zero with \(m/\beta(x_+)\to0\), while
\[
 \log[m/\beta(x_+)^2]
  =(\nu/\ell)[-\log\ell+(1-2a)\log R]+\log R+O(1)\to+\infty.
\]
Thus strict subcriticality and the two momentum inequalities still leave a finite Hankel argument. In #3094 at the recorded head, the strict exponent rule is stated for fixed charge and the weak-charge result assumes \(A_c\to\infty\) explicitly. The witness rules out using strict subcriticality to discharge that weak-charge hypothesis.

For the relative-borderline divergent branch, use \(j\ge3\), \(R=j^{4j}\), \(s=j^{-2j-1}\), \(\rho=1\) and \(q_R=(\nu/\ell)(1/4-1/(2j))\), with the same fixed data. Then \(q_R/q_*=1-2/j\), \(\Delta_R=2\log j\), \(A_c\sim j^2\), \(\ell R A_c\to1\), and both ends of the inner affine chart open. Using \(I/b\to\pi^2/2,\ I_L/b\to\pi^2/4\) in the same transfer gives the center weight \(2(1+\pi/6)/(1+\sqrt2)^2\), the matched ratio \((1+\pi/6)/(1+2\pi/9)\), and \(Q_R\) tending to \(8/(1+\sqrt2)^2\) times that matched ratio. For \(\mathcal W_R/R^2\) the affine-first value is \(1/4\) since \(\ell R\to0\). In the cutoff-first value at positive \(\zeta\), the weight is \([Y/(1+Y)]^2[1+(\pi/9)(1+Y^{-2})]\), whose \(\zeta\downarrow0\) limit is \(1/4+\pi/18\).

## Arithmetic replay

Save the supplied oblique-borderline-check.py and run `python3 -IB oblique-borderline-check.py`. The Fraction checks cover the powers, rational charge fixtures, boundary bounds and coefficients. The proof above treats the finite-argument Hankel integrals analytically.
