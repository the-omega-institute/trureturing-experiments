# Bare stress along a moving spherical cutoff

## Statement

Fix the physical data in the next section. Use real \(R\ge2\), \(0<\ell\le1/12\), and \(0<x\le1\). Write \(S_R\) for the common endpoint bare ratio sum at fixed \(R,J\), and \(S_R^{\mathrm C}(x),S_R^{\mathrm N}(x)\) for the comoving and longitudinal affine-null bare ratio sums on the slice \(x\). Set
\[
 \alpha=\ell/r,\quad m_{\rm ax}=\frac{\hbar\kappa}{\pi(L+S)},\quad
 H_R=\frac{4\pi}{3}R^3+\frac{\pi r}{\ell}R^2,\qquad
 \Psi(s)=s^2(1+\log(1/s))^2\quad(0<s\le1),\quad \Psi(0)=0.
\]
There are positive constants depending only on the fixed physical data such that
\[
 S_R\asymp m_{\rm ax}(R^3+R^2/\ell),\qquad
 \frac{S_R}{m_{\rm ax}}=H_R+
 O\big(R^{2+\alpha}\log^2(2+R)+R^{9/5}/\ell\big).
\]
Choose a sufficiently large fixed \(B\ge1\), and let \(Z=BRx^\ell/\ell\), \(V=BRx^r\). Whenever \(Z\le1\), for \(A\in\{\mathrm C,\mathrm N\}\),
\[
 \frac{|S_R^A(x)-S_R|}{m_{\rm ax}}
 \le C\left[
 R^3\Psi(Z)+\frac{R^{2+\alpha}}{\ell}\Psi\!\big(Z\min(1,C_0R^{\alpha-1})\big)
 +\frac{R^2}{\ell}\Psi(V)\right]
 \le C'(R^3+R^2/\ell)\Psi(Z).
 \tag{1}
\]
The comoving difference is nonnegative. The lower bound for the denominator in (1) is on the **endpoint sum**. Individual slopes \(D\) are nonzero, and a positive uniform lower bound for \(|D|/\sqrt\ell\) fails over the entire lattice.

In particular, along \(R\to\infty\), \(Rx^\ell/\ell\to0\) gives \(S_R^A(x)/S_R\to1\) in both components. It is necessary for the comoving convergence if \(\liminf\ell R>0\). When \(\ell R\to0\), eventual \(Z\le1\) suffices for both components, including bounded \(Z\) away from zero. For absolute error, \((R^3+R^2/\ell)\Psi(Z)\to0\) suffices, as does the vanishing of the finer right-hand side in (1).

## Geometry, state and stress ratios

The metric is the expanding prescribed LRS Bianchi I metric
\(-dt^2+b^2dX_1^2+a^2(dX_2^2+dX_3^2)\), with \(v=ba^2\), \(t=0\) at \(v=0\), and fixed \(S=v(H_b-H_a)>0\). Fix \(\kappa,A,v_*,a_*,\hbar>0\) and the minimally coupled test mass \(\mu\ge0\). Radiation has density \(A v^{-4/3}/(3\kappa)\). The homogeneous massless scalar has conserved nonzero \(J=v\dot\varphi\), with
\[
 L^2=S^2+\tfrac32\kappa J^2,\qquad
 \ell=\tfrac23(1-S/L)=\frac{\kappa J^2}{L(L+S)},\qquad r=1-\ell/2.
\]
Write \(x=v/v_*\), \(y=\dot v=\sqrt{L^2+Av_*^{2/3}x^{2/3}}\),
\(g=(y+L)/(2L)\), \(f=g^{S/L}\), \(c=a_*/f(1)\),
\(a=cx^{\ell/2}f\), \(b=v_*x/a^2\). The preparation is at \(x=1\), with \(a=a_*\) and \(b=v_*/a_*^2\). Hold these physical data fixed as the charge and modes vary.

Use coordinate periods \(2\pi\), and sum signed lattice points \(n\in\mathbb Z^3\) with \(0<|n|\le R\). Each pair \(\{n,-n\}\) corresponds to one real sine and one real cosine oscillator, both with spatial mean square one. The bare expectation sums the independent oscillator contributions with the per-real-oscillator factor \(\hbar\). Write \(h=|n_1|\), \(K=\sqrt{n_2^2+n_3^2}\), \(\Omega^2=h^2/b^2+K^2/a^2+\mu^2\), and \(\Pi=v\dot\chi\). The states solve \(\dot\Pi=-v\Omega^2\chi\) with \(\chi_*=(2v_*\Omega_*)^{-1/2}\) and \(\Pi_*=-iv_*\Omega_*\chi_*\).

Define the dimensionless equation by
\[
 P=hc^2/L,\quad Q=Kv_*/(Lc),\quad U=\mu v_*/L,\quad
 x_0=\max(1,Q)^{-1/r},\quad p=Px_0^\ell,\quad
 T=\log(x/x_0)-3\log g,\quad u=\sqrt L\,\chi .
\]
Differentiation gives \(d\log g/d\log x=(y-L)/(3y)\), hence \(dT/d\log x=L/y\) and \(dT/dt=L/v\). Primes denote \(T\) derivatives. With \(w=v\Omega/L\), \(q=w^2\) and \(q_L=P^2x^{2\ell}f^4\), the equation, current and data are
\[
 u''+q u=0,\qquad i(\bar u u'-\bar u'u)=1,\qquad
 (u,u')_*=(1,-iw_*)/\sqrt{2w_*}.
\]
For \(\beta=\min(1,Q)\) one has the two expressions
\[
 q=q_L+Q^2x^{2r}f^{-2}+U^2x^2
   =g^4(p^2e^{2\ell T}+\beta^2e^{2rT})+U^2x_0^2g^6 e^{2T}.
 \tag{2}
\]
The second follows from \(x=x_0e^Tg^3\) and \(S/L=1-3\ell/2\). Each term there is nondecreasing in \(T\). Also \(S\le L\le8S/7\), \(23/24\le r<1\), \(\alpha\le2/23\), and \(g,f,c,y/L\) and their reciprocals are uniformly bounded. The logarithmic \(x\)-derivatives of \(g\) and \(f\) through order two are \(O(x^{2/3})\). In particular \(|w'|+|w''|\le Cw\) by (2) and \(D_T=(y/L)D_{\log x}\).

Comoving energy for one averaged real mode is \(\hbar(|\dot\chi|^2+\Omega^2|\chi|^2)/2\), and the background scalar energy is \(J^2/(2v^2)\). For a longitudinal affine-null vector choose \(k^t=b^{-1}\), \(k^1=\pm b^{-2}\), \(k^2=k^3=0\). These components follow from the conserved longitudinal spatial momentum and the null condition. The trace term of the minimally coupled stress vanishes in the null contraction. For a periodic real spatial basis function \(Y\), \(\langle Y\partial_1Y\rangle=\tfrac12\langle\partial_1(Y^2)\rangle=0\). Thus the averaged test null contraction is \(\hbar b^{-2}(|\dot\chi|^2+h^2|\chi|^2/b^2)\), and its background counterpart is \(b^{-2}J^2/v^2\). The factor \(b^{-2}\) cancels. Using \(\dot\chi=(\sqrt L/v)u'\) gives the exact normalized ratios
\[
 M_{\mathrm C}=\frac{\pi}{\ell}(|u'|^2+q|u|^2),\qquad
 M_{\mathrm N}=\frac{\pi}{\ell}(|u'|^2+q_L|u|^2).
 \tag{3}
\]
Both \(M_A\) are ratios divided by \(m_{\rm ax}\). The affine direction, the matched homogeneous charge component, minimal coupling and spatial averaging are used in (3).

At each fixed finite mode and positive \(\ell\), \((1+T^2)q\) is integrable at \(-\infty\) with exponentially decaying tails. In the free basis \((1,T)\), variation of constants has coefficient norm \(O((1+T^2)q)\). The coefficient flow and its inverse converge, with exponentially small polynomially weighted tails. Hence \(u=C_n+DT+o(1)\), \(u'=D+o(1)\). The real solution \(F\) with affine data \((1,0)\) satisfies \(D=W(F,u)=Fu'-F'u\). The current equals \(i(\bar C_nD-\bar D C_n)=1\), so \(D\ne0\) for each mode. Since \(q|u|^2\to0\), the two limits in (3) equal \(M=\pi|D|^2/\ell\). Only now take the finite sum, \(S_R=m_{\rm ax}\sum_{0<|n|\le R}M\).

## Uniform oscillator inputs for the endpoint

The conjugate WKB columns \(a_w e^{\mp i\int w\,dT}\), \(a_w=(2w)^{-1/2}\), have constant determinant of modulus one. Their residual is \(a_w''/a_w\) times the respective column. In this basis the transfer matrix has norm at most \(C|a_w''/a_w|/w\le C/w\), using the derivative estimates after (2). At preparation the instantaneous state differs in coefficients from the positive WKB wave, up to a unit phase, by \(O(1/w_*)\), from the amplitude derivative. The Bessel inputs below are the order-zero Wronskian, the logarithm at the origin, the power series, and the fixed-order real positive argument asymptotics for values and first derivatives. [DLMF Wronskians](https://dlmf.nist.gov/10.5) · [Limiting forms](https://dlmf.nist.gov/10.7) · [Power series](https://dlmf.nist.gov/10.8) · [Large arguments](https://dlmf.nist.gov/10.17)

**Large \(p\).** For \(Q>1\) and \(x\ge x_0\), \(w\gtrsim\max(p,(x/x_0)^r)\), and \(dT\le d\log x\). The WKB integral is \(O((1+\log p)/(rp))\) for \(p\ge1\) by splitting the logarithmic variable at \((\log p)/r\). For \(Q\le1\), \(x_0=1\) and the interval has length zero. In both cases \(w_*\gtrsim p\).

On \(x\le x_0\), use \(d\eta=dt/b\), \(\eta(0)=0\), and \(\psi=a\chi\). If \(P_0=L/c^2\), \(F_g=(y/L)f^{-2}\), \(s=\log x\), then
\[
 D_\eta=P_0x^{-\ell}F_gD_s,\qquad
 \eta=\frac{x^\ell}{P_0\ell}E_g,\qquad
 E_g=\ell x^{-\ell}\int_0^x z^{\ell-1}F_g(z)^{-1}\,dz .
\]
Here \(E_g\asymp1\), and \(E_g-1=O(\ell x^{2/3}/(\ell+2/3))\) by integration. Put \(m_f=D_s\log f\), \(n_g=D_s\log F_g\). Direct differentiation gives
\[
 a_{\eta\eta}/a=P_0^2x^{-2\ell}F_g^2
 [-\ell^2/4+D_sm_f+m_f^2+n_g(\ell/2+m_f)] .
\]
The \(-\ell^2/4\) term cancels to leading order with \(1/(4\eta^2)\) since both \(F_g^2\) and \(E_g^{-2}\) equal \(1+O(x^{2/3})\). Thus the equation for \(\psi\) has potential \(h^2+1/(4\eta^2)+\mathcal R\), with \(\mathcal R=K^2b^2/a^2+\mu^2b^2-(a_{\eta\eta}/a+1/(4\eta^2))\). Each term integrates against \(d\eta\) with respective powers \(x^{2r-\ell-1},x^{2-\ell-1},x^{2/3-\ell-1}\). All three exponent denominators stay bounded away from zero. Using \(Qx_0^r\le1\) and \(U x_0\le C\) gives
\[
 h^{-1}\int_0^{\eta(x_0)}|\mathcal R|\,d\eta
 \le C/h+(C/P)(Q^2x_0^{2r-\ell}+U^2x_0^{2-\ell})\le C/h+C/p .
\]
For \(z=h\eta\), the reference columns for \(W=\sqrt h\,\psi\) are
\(G_-=(\sqrt\pi/2)\sqrt z H_0^{(2)}(z)\), \(G_+=\overline{G_-}\). They have determinant of modulus one and bounded values on \(z>0\), including at zero where they are \(O(\sqrt z(1+|\log z|))\). Consequently the coefficient integral has norm \(O(1/h+1/p)\). For the match at \(x_0\) use
\[
 W=\sqrt{w_L}\,u,\qquad W_z=w_L^{-1/2}(u'+(\log a)'u),\qquad w_L=\sqrt{q_L}.
\]
Here \(w_L\asymp p\), \(w/w_L=1+O(p^{-2})\), and \(z\gtrsim p\). These relations and the large-\(z\) Hankel estimates give \((1,0)+O((1+\log p)/p)\) in Hankel coefficients at \(x_0\), up to a unit phase. Variation of constants gives bounded coefficients throughout \(x\le x_0\) and a limiting pair \(d_-,d_+\) at \(z=0\) with the additional error \(O(1/h+1/p)\). Since \(\sqrt{L\eta}/a\to1/\sqrt\ell\) and \(\log z=\ell T+O(1)\) at the fixed-mode endpoint, the logarithmic Hankel coefficient gives \(D=-i\sqrt{\ell/\pi}(d_--d_+)\). This proves
\[
 |M-1|\le C((1+\log p)/p+1/h).
 \tag{4}
\]
Because \(p\le C h\), one fixed sufficiently large threshold \(p_B\) gives \(c_1\ell\le |D|^2\le C\ell\) throughout \(p\ge p_B\). The earlier coefficient bound also controls \(|u|\) on that sector.

**Bounded \(p\).** Put \(T_c=\min(0,T_*)\) and \(x_c=x(T_c)\). For \(T_c=T_*\), the lattice gap and the fixed preparation radii give \(w_*\ge c_1>0\) and (2) gives \(w_*\le C\). For \(T_*>0\), one has \(Q>1\), \(w\ge e^{rT}\) on \([0,T_*]\), \(1\le w(0)\le C\), and \(\int_0^{T_*}dT/w\le1/r\). The preparation and WKB estimates yield \(|u(T_c)|+|u'(T_c)|\le C\) in both cases.

For the regular solution compare to \(F_L=J_0((p/\ell)e^{\ell T})\) for \(p^2e^{2\ell T}\), including \(F_L=1\) when \(p=0\). Let \(N=(1+p/\ell)^{-1/2}\). At zero the Bessel bounds give \(|F_L(0)|\le CN\), \(|F_L'(0)|\le CpN\). Its monotone oscillator energy controls \(|F_L'|\le CpN\), so \(|F_L(T)|\le CN(1+p|T|)\) for \(T\le0\). The retarded Green kernel in the source variable has zero value and derivative of modulus one at \(s=T\). Backward energy bounds that derivative by one, and hence \(|G(T,s)|\le T-s\). Integrating the target equation gives \(|\partial_TG(T,s)|\le1+p_B^2(T-s)^2/2\) for \(s\le T\le0\). By (2), \(V_L=q-p^2e^{2\ell T}=O(e^{2T/3})\) on \(T\le T_c\). The exact regular solution obeys \(F(T)=F_L(T)-\int_{-\infty}^T G(T,s)V_L(s)F(s)\,ds\), by the regular affine past data. Divide by \(1+|T|\) to use the integrable Gronwall majorant \(C(1+|s|)^2e^{2s/3}\). This gives \(|F(T)|\le CN(1+|T|)\). The derivative kernel controls \(F'(T_c)\), and \(-3\log g_*\le T_c\le0\). Thus
\[
 |F(T_c)|+|F'(T_c)|\le C N,\qquad
 |D|\le C N,\qquad M\le C/(\ell+p).
 \tag{5}
\]

**Plane at large \(K\).** When \(h=0\), \(Q>1\), put \(w_0=e^{rT}\) and \(H=\sqrt\pi H_0^{(2)}(e^{rT}/r)/(2\sqrt r)\). It has current one and past derivative \(-i\sqrt{r/\pi}\). For \(q_0=w_0^2\), (2) gives
\[
 |q-q_0|\le C(x_0^{2/3}e^{(2r+2/3)T}+x_0^2 e^{2T}).
\]
For \(T\le0\), the regular free Volterra equations use kernels \((T-s)q(s)\) and \((T-s)q_0(s)\), with uniformly integrable bounds \((-s)q(s)\) and \((-s)q_0(s)\). Subtraction, Gronwall and differentiation bound the state difference at zero from the pure regular solution \(J_0(e^{rT}/r)\) by \(O(x_0^{2/3})\). On the future side take \(T_m=\frac14\log(1/x_0)\in(0,T_*)\) for sufficiently large \(K\). The actual WKB and pure Hankel positive states at \(T_m\) agree up to phase and error \(O(e^{-rT_m}+|(q/q_0-1)(T_m)|)\) in the norm \(w_0^{1/2}|u|+w_0^{-1/2}|u'|\). The residual \(e^{-rT_m}\) controls the preparation transfer and the large-argument error, and \(|q/q_0-1|\) controls the amplitude and phase-derivative mismatch. On \([0,T_m]\) the transfer in \(H,\bar H\) costs at most \(C\int_0^{T_m}|q-q_0|e^{-rT}dT\), since the determinant has modulus one and \(|H|\le Ce^{-rT/2}\). The integral is \(O(x_0^{2/3-(r+2/3)/4}+x_0^{2-(2-r)/4})\). These powers, the power \(r/4\) from the WKB part, and the relative frequency powers \(1/2,\,2-(2-2r)/4\) each exceed \(1/5\) on the full range of \(r\). Taking the two states' Wronskian at \(T=0\) therefore gives
\[
 |D|^2=r/\pi+O(x_0^{1/5}),\qquad
 M=r/\ell+O(K^{-1/5}/\ell).
 \tag{6}
\]
The last bound extends to bounded nonzero \(K\ge1\) by (5).

## Denominator and modewise obstruction

For \(h\ge1\) the fixed-geometry comparisons give \(c_1 h R^{-\alpha}\le p\le C h\). Bounds (4) and (5) give \(|M-1|\le C R^\alpha\log(2+R)/h\), using \(1+C/(\ell+p)\le C'/p\) for bounded positive \(p\). There are \(O(R^2)\) signed points per positive \(h\), so the summed error is \(O(R^{2+\alpha}\log^2(2+R))\). Unit cells bound ball lattice counts between the volumes at radii \(R\pm\sqrt d/2\) for \(d=2,3\). The off-plane count is \(4\pi R^3/3+O(R^2)\), and the nonzero plane count is \(\pi R^2+O(R)\). On the plane the dyadic annuli give \(\sum K^{-1/5}=O(R^{9/5})\). Equation (6) gives the claimed endpoint error and hence the uniform relative error against \(m_{\rm ax}H_R\),
\[
 O(R^{-21/23}\log^2(2+R)+R^{-1/5}).
 \tag{7}
\]
This proves the two-sided denominator comparison for all sufficiently large \(R\), uniformly in charge.

For \(2\le R\le R_0\) with fixed \(R_0\), use the retained mode \(n=(0,1,0)\). Let \(\tau=T-T_*\). The exact relation \(x=e^\tau(g/g_*)^3\le e^\tau\) gives \(q\le C e^{(23/12)\tau}\) for this mode. On \(\tau\le-A_0\) choose a fixture-dependent \(A_0\) so that the free regular Volterra kernel has supremum integral at most \(1/3\). Its equation yields \(\sup |F-1|\le1/2\) there. On \([-A_0,0]\) the state transfer and its inverse are bounded independently of \(\ell\), since the interval and potential are bounded. Thus the norm of \((F,F')_*\) is bounded below. The exact instantaneous Wronskian gives
\[
 |D|^2=\tfrac12(w_* F_*^2+F_*'^2/w_*)\ge c_1>0 .
\]
The mode alone contributes \(c_2/\ell\) in \(S_R/m_{\rm ax}\). On this bounded \(R\) interval it bounds a fixed multiple of \(R^3+R^2/\ell\) from below.

To see why a blanket \(|D|\gtrsim\sqrt\ell\) fails, hold \(h\ge1\) fixed and choose any positive root \(j\) of \(J_0\). For example, the alternating series gives \(J_0(2)>0>J_0(3)\), with rational bounds checked by the companion script. As \(\ell\downarrow0\), the real \(K\) solving \(p=\ell j\) is \((Lc/v_*)(P/(\ell j))^{r/\ell}\). It tends to infinity faster than any power of \(1/\ell\). Rounding it to an integer for a mode \((h,K,0)\) changes \(p\) by a relative \(O(\alpha/K)\), so \(p/\ell=j+O(\ell)\). Consequently \(F_L(0)=O(\ell)\), \(F_L'(0)=O(\ell)\), and the monotone energy gives \(|F_L(T)|\le C\ell(1+|T|)\) for \(T\le0\). The same Volterra estimate used in (5) now gives state norm \(O(\ell)\) at \(T_c\) for \(F\). The bounded preparation transfer for \(u\) gives \(|D|=O(\ell)\) along these actual lattice modes, with \(R\) chosen to retain them.

## Moving-volume estimate

Let \(E=|u'|^2+q|u|^2\). Then \(E'=q'|u|^2\ge0\) and \(E(-\infty)=|D|^2\). In the volume coordinate this yields
\[
 \frac{\ell}{\pi}(M_{\mathrm C}(x)-M)=\int_0^x |u(s)|^2\,dq(s),\qquad
 M_{\mathrm N}(x)-M=M_{\mathrm C}(x)-M-\frac{\pi}{\ell}(q-q_L)(x)|u(x)|^2 .
 \tag{8}
\]
If \(q(s)\le C Q_0 s^{2\nu}\) and \(|u(s)|\le A_0(L_x+\nu\log(x/s))\) for \(0<s\le x\), use the positive Stieltjes measure \(dq(s)\). Integrating the squared majorant by parts, the lower boundary vanishes and the remaining integral reduces by \(z=\nu\log(x/s)\) to \(2\int_0^\infty e^{-2z}(L_x+z)dz=L_x+1/2\). Thus the integral and the endpoint contribution \(q(x)|u(x)|^2\) are bounded by \(C A_0^2 Q_0 x^{2\nu}(L_x^2+L_x+1/2)\) for \(L_x\ge1\), uniformly in \(\nu>0\).

Choose \(B\) to dominate the fixed upper comparison for \(\max(1,Q)/R\) and to ensure \(h\eta(s)\le B h s^\ell/\ell\). In the regime \(Z\le1\), \(r/\ell\ge1\) gives \(x^r\le1/(BR)\), so \(x\le x_0\le x_c\) and \(V\le Z\). Here \(x_c\asymp x_0\) follows from \(x=x_0e^Tg^3\) at \(T_c=0\), and from \(1\le x_0g_*^3\) if \(T_c=T_*\le0\). For \(s\le x\), \(r-\ell\ge\ell\) implies \(R s^{r-\ell}\le\ell/B\). Hence \(q(s)\le C h^2 s^{2\ell}\) for \(h\ge1\), and \(q(s)\le C K^2 s^{2r}\) for \(h=0\), where \(K\ge1\).

For \(h\ge1\), put \(z_h(s)=B h s^\ell/\ell\). When \(p\ge p_B\), the bounded Hankel coefficients on \(s\le x_0\), \(h\eta\asymp z_h(s)\), and \(\sqrt{L\eta}/a\le C/\sqrt\ell\) give \(|u(s)|\le C\ell^{-1/2}(1+\log(1/z_h(s)))\). Applying (8) with \(\nu=\ell\) proves \(|M_A-M|\le C\Psi(z_h(x))\) in both components.

For \(h\ge1,\ p\le p_B\), the bounded state at \(T_c\) and the energy give \(|u'|\le C\) on \(T\le T_c\). Put \(\xi=(\ell/(Bh))^{1/\ell}\), and take the anchor at \(\min(\xi,x_c)\ge x\). If \(\xi\le x_c\), then \(w(\xi)\ge w_L(\xi)\ge c_1\ell\), so energy gives \(|u(\xi)|\le C/\ell\). Otherwise \(|u(x_c)|\le C\). Integrating the derivative bound with \(dT/d\log s\le1\) gives \(|u(s)|\le C\ell^{-1}(1+\log(1/z_h(s)))\). This gives \(|M_A-M|\le C\Psi(z_h(x))/\ell\).

For \(h=0\) the same bounded state and energy give \(|u(s)|\le C(1+\log(x_c/s))\). Since \(x_c\asymp K^{-1/r}\) also for \(Q\le1\) with \(K\ge1\), this is at most \(C(1+\log(1/(BKs^r)))\) for \(s\le x\). Use \(\nu=r\) to obtain \(|M_A-M|\le C\Psi(BKx^r)/\ell\).

There are \(O(R^3)\) large-\(p\) modes and \(O(R^2)\) plane modes. Bounded \(p\) off the plane implies \(h\le C_0 R^\alpha\), giving \(O(R^{2+\alpha})\) such modes and \(z_h(x)\le Z\min(1,C_0 R^{\alpha-1})\). The derivative of \(\Psi\) is \(2s(1+\log(1/s))\log(1/s)\ge0\) for \(0<s\le1\). This proves the first inequality in (1). The only additional factor needed to obtain the second is \(R^\alpha/(1+\ell R)\), which is bounded since \((\ell R)^\alpha\le1+\ell R\) and \(\ell^{-\alpha}\le\exp(24/(23e))\) by \(\ell\log(1/\ell)\le1/e\).

## Consequences and comoving necessity

The relative error against \(m_{\rm ax}H_R\) is at most \(C\Psi(Z)\) plus (7). If \(Rx^\ell/\ell\to0\), then in either component the three crossover limits are \(S_R^A/(m_{\rm ax}R^3)\to4\pi/3\) when \(\ell R\to\infty\), \(S_R^A/(m_{\rm ax}R^3)\to4\pi/3+\pi/d\) when \(\ell R\to d\in(0,\infty)\), and \(\ell S_R^A/(m_{\rm ax}R^2)\to\pi\) when \(\ell R\to0\). In the last regime, eventual \(Z\le1\) also suffices. Divide the three fine terms by \(R^2/\ell\). They are bounded respectively by \(O(\ell R)\), \(O(R^{3\alpha-2}\log^2(2+R))\) for sufficiently large \(R\), and \(O(\Psi(\ell))\) since \(V/Z=\ell x^{r-\ell}\le\ell\). For fixed \(\ell\) and \(\delta>0\), the volume bounds \(x\le R^{-(1+\delta)/\ell}\) and \(x\le R^{-(5/2+\delta)/\ell}\) give the relative and absolute criteria, respectively. In general the relative criterion is \(-\ell\log x-\log(R/\ell)\to+\infty\), and \(t=(v_*/L)x(1+O(x^{2/3}))\) by integration of \(dt=v_*dx/y\).

For necessity in the comoving component, if \(Z\) fails to tend to zero, choose a subsequence \(Z\ge\varepsilon\) with \(0<\varepsilon\le1\). Compare to \(x_\varepsilon=(\varepsilon\ell/(BR))^{1/\ell}\le x\). For all real \(R\ge8\) the box with \(R/2\le |n_1|\le3R/4\), \(|n_2|,|n_3|\le R/4\) contains at least \(R^3/64\) points and lies inside the ball by \(9/16+2/16=11/16\). For each sign of \(n_1\) the longitudinal interval has at least \(R/4-1\ge R/8\) integers, and each transverse interval has at least \(R/2-1\ge R/4\). Each such mode satisfies \(p\gtrsim R^{1-\alpha}\), hence \(p\ge p_B\) for large \(R\). Its endpoint \(|D|^2\le C\ell\) and its large-\(p\) tail estimate give \(E(x_\varepsilon)\le C\ell\). Throughout the earlier interval, \(|u'|^2\le C\ell\), so current one gives \(|u|^2\ge1/(4|u'|^2)\ge c_1/\ell\). Also \(q(x_\varepsilon)\ge q_L(x_\varepsilon)\ge c_2\ell^2\varepsilon^2\). Integrating (8) gives \(M_{\mathrm C}(x_\varepsilon)-M\ge c_3\varepsilon^2\) per such mode. The sum is monotone, and its relative discrepancy at \(x\) is at least \(c_4\varepsilon^2\ell R/(1+\ell R)\) using the endpoint upper bound. This precludes relative convergence when \(\liminf\ell R>0\). In the null comparison the term subtracted in (8) gives an upper error bound by its absolute size. A corresponding null necessity and the sharp plane-dominated threshold are outside the verified claims.

## Replay

Run the rational input checks with Python 3.11 or later.

    python3 -IB moving-check.py

The checks cover the charge identity, tail moments, lattice box count and two alternating-series bounds for the first Bessel zero used in the proof. The estimates in this appendix also use the oscillator bounds in [the endpoint calculation](README.md) and the normalization in [the directional model](../radiation-charged-joint-directional/README.md).
