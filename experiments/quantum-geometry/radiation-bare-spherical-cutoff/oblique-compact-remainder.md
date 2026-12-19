# Compact finite-Hankel remainder (extension of #3104)

Use the prescribed metric, signed unweighted Euclidean lattice sphere with real \(R\ge2\), bare minimal same-ray null matching and fixed-volume instantaneous oscillator preparation of oblique-borderline.md, lines 5–28, at #3104 (head 3338e166578bf27fe2060488cfd6e9a0090bc041, landed d1049bbfd488da50c8d9f811832ded9977cde998). Fix \(S,\kappa,A,v_*,a_*,\hbar,P_\perp>0,\ \mu\ge0\). Either charge sign is permitted, with \(0<\ell=\kappa J^2/[L(L+S)]\le1/12\), \(L^2=S^2+3\kappa J^2/2,\ \nu=1-3\ell/2,\ r=1-\ell/2,\ d=2-\ell,\ \alpha=\ell/r\). Use the definitions of \(y,f,c,\lambda,m_{\rm ax},q,u\) there, in particular the same state at \(x=1\) for all rays and slices at each charge.

Fix \(0<a\le1/4\), \(A_R(x)=Rx^\ell/\ell,\ x(D)=(\ell D/R)^{1/\ell}\), \(x_1=x(1),\ x_+=x(R^a)\). Require \(0<m=|p_1|\le P_\perp\beta(x_+)\), where \(\beta=(v_*/c^3)x^\nu f^{-3}\). Put \(z=P_\perp\beta/m,\ W(z)=\sqrt{1+z^2},\ w=z^2/(1+z^2)\). The unique center \(x_c\in(0,x_+]\) satisfies \(z(x_c)=1\). Use \(\xi(0)=0,\ \zeta_R(x)=\xi(x)/\xi(x_c),\ b_c=\lambda A_R(x_c)\) and \(b=\lambda A_R(x)\). Fix positive compact intervals \(B,K=[k_-,k_+]\subset(0,\infty)\) for \(b_c\) and labels, respectively, and \(b_*\in B\). Require
\[
 b_c\in B,\qquad \zeta_R(x_1)\le k_-\le k_+\le\zeta_R(x_+).
\]
Use the exact inverse slice \(x=x_R(\zeta)\), \(\zeta\in K\). R139's stronger hypothesis \(\zeta_R(x_1)+\sigma\le k_-\) for a fixed \(\sigma>0\) implies this premise. Exact inclusion permits equality. All premises may hold eventually.

Let \(I,I_L\) be the integrals in #3104 line 39, \(p=\ell R,\ e=R^{-1/5},\ D_R=R^{-1+\alpha}\log^2(2+R),\ \varepsilon=x_+^{2/3},\ g_R=\ell+\varepsilon,\ \Delta_b=|b_c-b_*|\). Set \(Y=1+(\sqrt2-1)\zeta,\ w_0=1-Y^{-2},\ B_0=Y/(1+Y)\). For reference product \(\eta>0\), define
\[
 M_*=\frac{\hbar}{S}B_0^2[1+\eta(I(b_*)-w_0 I_L(b_*))/\pi],\quad
 P_*=1-\frac{\eta w_0 I_L(b_*)}{\pi+\eta I(b_*)},\quad Q_*=4B_0^2P_* .
\]
The finite observables are \(M_R=\mathcal W_R/R^2,\ P_R=S_R^{\rm ray}/S_R^N,\ Q_R=(G/G_0)^2P_R\) with \(G=\xi k^t/v\), \(G_0\) the unit longitudinal value at the **same slice**. For sufficiently large \(R\), uniformly on \(K\) and the allowed charges,
\[
\begin{split}
 |M_R-M_*|&\le C[e+pD_R+(1+p)g_R+p\Delta_b+|p-\eta|],\\
 |P_R-P_*|&\le C E_P,\qquad |Q_R-Q_*|\le C(g_R+E_P),\\
 E_P&=\frac{p(D_R+g_R+\Delta_b)}{1+p}+
       \frac{pe}{(1+p)^2}+
       \frac{|p-\eta|}{(1+p)(1+\eta)} .
\end{split}
\]
The constants depend on fixed data, compact intervals and uniform estimate constants. They are independent of the product \(p\), the reference \(\eta\), and any extra margin \(\sigma\) above the moving lower label.

## Proof

The uniform inputs are exactly #3104 lines 30–39 and 77–86 (the inherited estimates on \(1\le A_R\le R^{1/4}\)):
\[
 S_{R,\perp}/m_{\rm ax}=\pi rR^2/\ell+O(R^{9/5}/\ell),\quad
 (S_R^N-S_{R,\perp})/m_{\rm ax}=R^3 I(b)+O(E_R),\quad
 G_R^L=R^3I_L(b)+O(E_R),\quad 0\le G_R^T=O(R^{-21/2}),
\]
with \(E_R=R^{2+\alpha}[\log^2(2+R)+A_R\log(2+R)]\). In particular, the subtracted plane is the exact planar endpoint contribution. Let \(\tau=x/x_c\). The affine measure and its reduction in #3104 lines 45–48 and 66–68 give
\[
 \zeta_R(x)=H_\ell(\tau)/H_\ell(1)\,[1+O(\varepsilon)],\qquad
 H_\ell(t)=\int_0^t u^{d-1}/W(u^\nu)\,du .
\]
Indeed \(z(x_c u)=u^\nu[1+O(\varepsilon)]\), \((L/y)f^{-2}=1+O(\varepsilon)\), and \(|d\log W/d\log z|\le1\). The logarithmic derivative of \(H_\ell\) lies in \([d-\nu,d]\subset[1,2]\). Thus for \(\tau\le1\), \(\tau^2\le H_\ell(\tau)/H_\ell(1)\le\tau\), and for \(\tau\ge1\), \(\tau\le H_\ell(\tau)/H_\ell(1)\le\tau^2\). Once the multiplicative error is at most \(1/2\), \(\min(1,2k_-/3)\le\tau\le\max(1,2k_+)\). This uses \(k_->0\) and exact admissibility only.

The logarithmic \(\ell\)-derivative of the integrand of \(H_\ell\) is \((-1+3u^{2\nu}/[2(1+u^{2\nu})])\log u\). On \(u\le1\) the differentiated integrand is dominated by a constant times \(u^{11/12}|\log u|\); on bounded \(u\ge1\) it is bounded. Therefore \(H_\ell(t)=H_0(t)+O_K(\ell)\) uniformly on the requisite compact interval including \(t=1\). The formula \(H_0(t)=\sqrt{1+t^2}-1\) has inverse with bounded derivative on compact positive labels. Hence \(\tau=\sqrt{Y^2-1}+O_K(g_R)\), \(w=w_0+O_K(g_R)\), and \(b=b_c\tau^\ell=b_c+O_{B,K}(\ell)\). Since \(\lambda=c^2/L\) is bounded above and away from zero, \(b\) stays in an enlarged positive compact interval and \(A_R=O(1)\). It follows that \(E_R/R^3=O(D_R)\).

#3104 line 79 gives \(LG=B_\ell(z)[1+O(\varepsilon)]\), \(LG_0=[1+O(\varepsilon)]/d\), where \(B_\ell(z)=\int_0^1 u^{d-1}W(z)/W(zu^\nu)\,du\). On bounded \(z\) the \(\ell\)-derivative has the same integrable majorant as above up to a constant, and the \(z\)-derivative is bounded by an integrable function. Evaluation at \(\ell=0\) gives \(W(z)/(1+W(z))\). Thus \(LG=B_0+O_K(g_R)\), \(G/G_0=2B_0+O_K(g_R)\), and \(1/L=1/S+O(\ell)\).

The retained derivative identities in slow-hankel.md and oblique-null.md give \(F'(Z)=(\pi^2/2)Z|H_0^{(2)}(Z)|^2\), and \(F_L'(Z)=O(Z(1+|\log Z|^2))\) at zero. Both kernels are Lipschitz on bounded arguments, so \(I,I_L\) are Lipschitz on the enlarged compact band. The Wronskian gives strict positivity of \(F'\) for \(Z>0\); from \(F(0)=1\) we obtain \(I(b)\ge4\pi/3\). Also \(0\le I_L\le I\).

With the common normalization \(\ell/(m_{\rm ax}R^2)\), write
\[
 D=\pi r+pI(b)+d_D,\qquad N=pw I_L(b)+d_N,\qquad
 P_R=1-N/D .
\]
Here \(D\) is the longitudinal sum and \(N\) its difference from the ray sum. The exact signed transfer in line 77 yields \(d_D=O(e+pD_R)\), \(d_N=O(pD_R)\). The transverse remainder costs \(O(pR^{-27/2})\), absorbed by \(O(pD_R)\). Since \(r\ge23/24\), \(I\ge4\pi/3\), the unperturbed denominator \(D_0=\pi r+pI(b)\ge2(1+p)\). Also \(\alpha\le2/23\), so \(D_R\le R^{-21/23}\log^2(2+R)\to0\) uniformly. For sufficiently large \(R\), \(|d_D|\le1+p\), hence \(D\ge1+p\). The exact difference identity, with \(N_0=pwI_L(b)\), is
\[
 P_R-(1-N_0/D_0)=-d_N/D+N_0d_D/(D_0D).
\]
It bounds the absolute difference by \(C[pD_R/(1+p)+p(e+pD_R)/(1+p)^2]\). Use \(p^2/(1+p)^2\le p/(1+p)\). Replacing \(w,r,b\) by \(w_0,1,b_*\) costs at most \(Cp(g_R+\Delta_b)/(1+p)\), by the same quotient identity and Lipschitz bounds. For the product replacement,
\[
 \frac{p}{\pi+pI(b_*)}-\frac{\eta}{\pi+\eta I(b_*)}
 =\frac{\pi(p-\eta)}{(\pi+pI(b_*))(\pi+\eta I(b_*))}.
\]
This proves the matched estimate and, since \(P_R,P_*\) stay bounded, the estimate for \(Q_R\).

From line 77, \(J^2m_{\rm ax}=\hbar L\ell/\pi\), and therefore
\[
 M_R=\frac{\hbar}{\pi L}(LG)^2\{\pi r+p[I(b)-w I_L(b)]+O(e+pD_R)\}.
\]
Its bracket is \(O(1+p)\). Replacing the geometric factors costs \(O((1+p)g_R)\), replacing \(b\) costs \(O(p(\ell+\Delta_b))\), and replacing \(p\) costs \(O(|p-\eta|)\). This proves the first estimate.

## Domain and joint regime

The exponent bounds give \(\varepsilon\le\ell^8R^{-6}\). Since \(R^\alpha=\exp[p\log R/(rR)]\), for \(p\le H\) with \(H\) fixed, \(R^\alpha\le2\) once \(R\ge(48H/23)^2\) (use \(\log R\le\sqrt R\) and \(e^t\le1/(1-t)\) for \(0\le t<1\)). For \(p\to\eta\in(0,\infty)\), \(b_c\to b_*>0\), all three errors are
\[
 O\big(R^{-1/5}+\log^2(2+R)/R+|p-\eta|+|b_c-b_*|\big).
\]
The finite inequalities also apply with \(\eta=p,b_*=b_c\). The quotient proof extends to \(\eta=0\) (planar limit), and the absolute weight estimate retains its \(p\)-dependent factors for unbounded \(p\). In the same compact finite-argument regime the leading ray bracket is bounded below by \(c(1+p)\) for large \(R\), using \(w\le w_{\max}<1\) on the compact inverse band. Thus an unbounded product cannot converge to a finite weight along a subsequence where \(p\to\infty\). At fixed positive label and \(b_c\to b_*>0\), the strict intermediate limits in #3104 require a positive finite limit of \(p\).

On the fixed-data witness of #3104 lines 99–103 with \(R=j^4,\ j\ge2,\ \ell=4/(4R+3),\ \rho=2,\ q_R=q_*\), one has \(p=1-3/(4R+3)\). Its exact balance gives \(1\le A_c\le2^{\ell/\nu}\) since the lower boundary factor is \(C_R<2\). In this fixture \(\lambda=\nu g(1)^{-2\nu}\) with \(g(1)=(1+\sqrt{1+3\nu^2})/2\). For \(7/8\le\nu\le1\), \(1\le g(1)\le3/2,\ 0\le \partial_\nu g(1)\le3/2\). Using \(\log(3/2)\le1/2\), \(|d\lambda/d\nu|\le8/7+1+3<6\). Hence \(|\lambda-4/9|\le9\ell\). Moreover \(0\le A_c-1\le2(8/7)\ell\) from \(0\le(\ell/\nu)\log2<1/2\). Thus \(|b_c-4/9|\le12\ell\). The lower label tends to \(\zeta_{\rm low}=(\sqrt5/2-1)/(\sqrt2-1)\in(1/4,3/10)\); the upper label tends to infinity. In particular \(K=[1/3,2]\) has a fixed eventual margin \(\sigma=1/32\). The three errors to the \((1,4/9)\) profile are \(O(R^{-1/5})\), using \(\log^2(2+R)/R\le(25/2)R^{-1/5}\) for \(R\ge2\).

A fixed gap above the limiting lower label is sufficient to infer eventual lower inclusion from #3104 line 73. At equality with a limiting label one must verify the actual moving-boundary inequality. As an example with zero exact margin, take \(m=P_\perp\beta(x_1)\) on the same charge fixture. Here \(x_c=x_1,\ A_c=1,\ \zeta_R(x_1)=1\), and \(K=[1,2]\) is exactly admissible for all sufficiently large \(R\), with the same estimates.

The separate positivity of \(k_-\) controls \(|\log\tau|\) and the replacement of \(b\) by \(b_c\). It cannot be discarded uniformly over labels tending to zero. On the same charge fixture, choose \(m=P_\perp\beta(x(2))\), so \(A_c=2\) in the slow window. At \(x_1\), \(\tau=2^{-1/\ell}\), \(\zeta_R(x_1)\to0\), \(w\to0\), \(b=\lambda\to4/9\), while \(b_c\to8/9\). The normalized finite weight tends to \((\hbar/(4S))[1+I(4/9)/\pi]\) by lines 77–86; the candidate compact profile evaluated at these labels with \(\eta=1,b_*=8/9\) tends to \((\hbar/(4S))[1+I(8/9)/\pi]\). Strict increase of \(I\) separates them. This is an admissible moving-slice obstruction to uniform extension down to zero labels with the compact rate.

## Replay

Run the companion oblique-compact-remainder-check.py using python3 -IB and compare its output byte-for-byte with oblique-compact-remainder-check.txt. The fraction checks cover the rational powers, uniform denominator margins and signed quotient bounds, the joint-product suppression factors, and the rational label/charge witness. The uniform estimates of #3104 and the analytic integral arguments above supply the analytic premises of this transfer.
