# Critical Hankel profile for the bare comoving cutoff

## Statement

Use the geometry, instantaneous state and signed spherical lattice of accepted #3038 at head `0ef41c50254347d16feba59b2b9ec9b3e40f2688`. This addition uses the R124 audit of the R123 critical-profile proof and the oscillator estimates from #3038. See the [accepted moving-cutoff proof](moving-cutoff.md). Let \(R\to\infty\) through real values \(R\ge2\), \(0<\ell\le1/12\), \(0<x\le1\), and \(A_R=Rx^\ell/\ell\in[A_-,A_+]\subset(0,\infty)\). Constants are uniform for these ranges and may depend on the fixed physical data and interval. Let \(S_{R,\perp}\) be the exact \(h=0\) contribution to the endpoint sum \(S_R\). Write \(b_R=\lambda(\ell)A_R\), \(\lambda=c^2/L\), and define
\[
 F(z)=\frac{\pi^2}{4}z^2\left(|H_0^{(2)}(z)|^2+|H_1^{(2)}(z)|^2\right),\qquad F(0)=1,
 \qquad I(b)=2\pi\int_0^1 (1-t^2) F(bt)\,dt .
\]
Here \(H_\nu^{(2)}=J_\nu-iY_\nu\) for real positive arguments. The uniform critical law and the two plane estimates are
\[
 \begin{aligned}
 (S_R^{\rm C}(x)-S_{R,\perp})/m_{\rm ax}
   &= R^3 I(b_R)+O(R^{2+\alpha}\log^2(2+R)),\\
 (S_R^{\rm C}(x)-S_R)/m_{\rm ax}
   &= R^3[I(b_R)-4\pi/3]+O(R^{2+\alpha}\log^2(2+R)),\\
 S_{R,\perp}/m_{\rm ax}
   &= \pi rR^2/\ell+O(R^{9/5}/\ell),\\
 0\le (S_{R,\perp}^{\rm C}(x)-S_{R,\perp})/m_{\rm ax}
   &= O(R^{-19}\log^2(2+R)).
 \end{aligned} \tag{1}
\]
Here \(S_{R,\perp}^{\rm C}(x)\) denotes the moving \(h=0\) sum, \(r=1-\ell/2\), \(\alpha=\ell/r\le2/23\), and \(m_{\rm ax}=\hbar\kappa/[\pi(L+S)]\). Combining the first and third estimates gives the relative remainder \(O(R^{-21/23}\log^2(2+R)+R^{-1/5})\) on the scale \(R^3+R^2/\ell\).

## Crossover limits

If \(A_R\to a>0\) and \(\ell R\to d\in(0,\infty)\), then
\[
 \frac{S_R^{\rm C}(x)}{m_{\rm ax}R^3}\to I(\lambda_0a)+\frac{\pi}{d},\qquad
 \frac{S_R^{\rm C}(x)}{S_R}\to
 \frac{I(\lambda_0a)+\pi/d}{4\pi/3+\pi/d}>1 ,
 \quad \lambda_0=\frac{a_*^2}{Sg_0^2},\quad
 g_0=\frac{\sqrt{S^2+Av_*^{2/3}}+S}{2S}.
\]
The letter \(d\) for the crossover limit distinguishes it from the volume coordinate \(x=v/v_*\). If \(\ell R\to0\) through \(\ell>0\), then
\[
 \frac{\ell S_R^{\rm C}(x)}{m_{\rm ax}R^2}\to\pi,\qquad
 \frac{S_R^{\rm C}(x)}{S_R}\to1,\qquad
 \frac{S_R^{\rm C}(x)-S_R}{m_{\rm ax}R^3}\to I(\lambda_0a)-4\pi/3>0 .
\]
In this case the unscaled difference grows cubically, since \(m_{\rm ax}\to\hbar\kappa/(2\pi S)>0\). The full moving sum divided by \(m_{\rm ax}R^3\) tends to \(+\infty\), and the ratio excess divided by \(\ell R\) tends to \([I(\lambda_0a)-4\pi/3]/\pi\). Thus a strict limiting ratio above one at \(d=0\), an absolute endpoint agreement there, and a claim at the exact point \(\ell=0\) are all excluded. At \(J=0\) the charge-energy denominator vanishes, and for modes with \(h>0\) the limiting past longitudinal potential is nonzero. The endpoint affine construction used here requires nonzero charge. When \(\ell R\to\infty\), the cubic moving expression is \(I(b_R)+o(1)\). The endpoint sum in the same units tends to \(4\pi/3\). The moving expression tends to \(I(\lambda(\ell_\infty)a)\) if \(\ell\to\ell_\infty\), with \(\lambda\) extended continuously to zero.

## Physical domain and oscillator inputs

The prescribed expanding LRS Bianchi I metric is \(-dt^2+b_{\rm geom}^2dX_1^2+a_{\rm geom}^2(dX_2^2+dX_3^2)\), with \(t=0\) at \(v=0\). The background has \(v=b_{\rm geom}a_{\rm geom}^2\), fixed \(S=v(H_b-H_a)>0\) and fixed \(\kappa,A,v_*,a_*,\hbar>0\), minimally coupled test mass \(\mu\ge0\), radiation density \(Av^{-4/3}/(3\kappa)\) and homogeneous scalar charge \(J=v\dot\varphi\ne0\). Put \(L^2=S^2+3\kappa J^2/2\), \(\ell=\tfrac23(1-S/L)=\kappa J^2/[L(L+S)]\), \(y=\sqrt{L^2+Av_*^{2/3}x^{2/3}}\), \(g=(y+L)/(2L)\), \(f=g^{S/L}\), \(c=a_*/f(1)\), \(a_{\rm geom}=cx^{\ell/2}f\), \(b_{\rm geom}=v_*x/a_{\rm geom}^2\). The preparation slice has \(v=v_*\) and \(a_{\rm geom}=a_*\). The physical data other than \(J\) are held fixed as \(R\) varies. Both signs of \(J\) are allowed, with \(\ell>0\) equivalent to \(J\ne0\) and \(\ell\le1/12\) equivalent to \(\kappa J^2\le 10 S^2/49\).

Use coordinate periods \(2\pi\), one term for each signed \(n\in\mathbb Z^3\) with \(0<|n|\le R\), representing two real mean-square-one oscillators for each \(\pm n\) pair. With \(h=|n_1|\), \(K=(n_2^2+n_3^2)^{1/2}\), set
\[
 P=h\lambda,\quad Q=Kv_*/(Lc),\quad U=\mu v_*/L,\quad
 x_0=\max(1,Q)^{-1/r},\quad p=Px_0^\ell,\quad
 T=\log(x/x_0)-3\log g,\quad dT/d\log x=L/y.
\]
The instantaneous state at \(x=1\) is \((u,u')_*=(1,-iw_*)/\sqrt{2w_*}\), \(u=\sqrt L\chi\), prime denoting \(d/dT\), with \(u''+qu=0\) and \(w=\sqrt q\). The potential is
\[
 q=q_L+Q^2x^{2r}f^{-2}+U^2x^2,\qquad q_L=P^2x^{2\ell}f^4.
\]
It is nondecreasing from zero, as follows from \(q=g^4[p^2e^{2\ell T}+\min(1,Q)^2e^{2rT}]+U^2x_0^2g^6 e^{2T}\). The per-mode spatial mean of the bare comoving energy is \(\hbar(|\dot\chi|^2+\Omega^2|\chi|^2)/2\), where \(\Omega^2=h^2/b_{\rm geom}^2+K^2/a_{\rm geom}^2+\mu^2\). Its physical denominator is the homogeneous scalar charge energy \(J^2/(2v^2)\). With \(\dot\chi=\sqrt L u'/v\), the bare ratio is \(m_{\rm ax}M_{\rm C}\). The mode ratios in units of \(m_{\rm ax}\) are \(M_{\rm C}=(\pi/\ell)(|u'|^2+q|u|^2)\) and \(M=(\pi/\ell)|D|^2\) for the affine past slope \(D=\lim_{T\to-\infty}u'\). The state obeys \(i(\bar u u'-\bar u'u)=1\), where \(\bar u'=d\bar u/dT\). Take that endpoint at each finite \(R\) and positive \(\ell\) before summing. Thus \(S_R=m_{\rm ax}\sum M\), \(S_R^{\rm C}(x)=m_{\rm ax}\sum M_{\rm C}(x)\), and the planar sums restrict the same lattice to \(h=0\). The energy derivative gives
\[
 M_{\rm C}(x)-M=\frac{\pi}{\ell}\int_0^x |u(s)|^2\,dq(s)\ge0. \tag{2}
\]

The quantitative inputs are in the large-\(p\), bounded-\(p\), transverse plane, and denominator sections of the retained accepted #3038 moving-cutoff proof. For \(h>0\), \(c_1 hR^{-\alpha}\le p\le C h\). The large-\(p\) section gives, on \(0<x\le x_0\), the integrated conformal residual \(h^{-1}\int_0^{\eta(x_0)}|\mathcal R|\,d\eta\le C(1/h+1/p)\), where \(d\eta=dt/b_{\rm geom}\) and \(\eta(0)=0\). The residual bound is valid for all \(h>0,p>0\). In the #3038 conformal equation for \(a_{\rm geom}\chi\), the transverse, mass and geometric terms integrate with powers \(x^{2r-\ell-1},x^{2-\ell-1},x^{2/3-\ell-1}\), respectively. This gives
\[
 \frac{1}{h}\int_0^{\eta(x_0)}|\mathcal R|\,d\eta
 \ \le\ \frac C h+\frac C P\left(Q^2x_0^{2r-\ell}+U^2x_0^{2-\ell}\right)
 \ \le\ \frac C h+\frac C p
\]
using \(Qx_0^r\le1\), \(Ux_0\le C\) and uniformly positive integrability exponents. Only the preparation match to a pure traveling Hankel state needs \(p\ge p_B\) for a sufficiently large fixed \(p_B\). It gives coefficients \((e^{i\theta},0)+O((1+\log p)/p)\) at \(x_0\) for \(\theta\) real. The bounded-\(p\) section gives \(q(T_c)+|u(T_c)|+|u'(T_c)|\le C\) for \(T_c=\min(0,T_*)\), \(x_c=x(T_c)\asymp x_0\) with \(x_c\ge x_0\), and \(M\le C/(\ell+p)\). The plane estimate is \(M=r/\ell+O(K^{-1/5}/\ell)\) for \(K\ge1\). The denominator section gives the off-plane endpoint sum \(4\pi R^3/3+O(R^{2+\alpha}\log^2(2+R))\) in units of \(m_{\rm ax}\). It uses no uniform pointwise lower bound on \(|D|/\sqrt\ell\) over all modes.

The #3038 moving estimate for both components requires \(Z=BA_R\le1\), with a fixed \(B\ge1\), and its comoving necessity of \(A_R\to0\) assumes \(\liminf\ell R>0\). The critical argument uses the #3038 oscillator and endpoint controls. The #3038 small-tail hypothesis is used only in its modewise form on sectors whose own Hankel arguments tend uniformly to zero. In particular \(BA_+\le1\) is unnecessary here. This proof concerns the comoving component.

## Finite-argument energy before taking the endpoint

Since \(x^\ell=A_R\ell/R\) and \(r/\ell\ge23/2\), for large \(R\) uniformly,
\[
 x\le(A_+\ell/R)^{12},\quad x^{2/3}/\ell=O(R^{-8}),\quad
 R^2x^{2r}/\ell^2=O(R^{-21}),\quad
 Rx^{r-\ell}=O(R^{-19/2}),\quad
 Rx^r\le C\ell^{23/2}R^{-21/2}.
\]
In particular \(x\le x_0\le x_c\) since \(x_0\ge c_2 R^{-24/23}\). Integration of the exact \(\eta\) relation gives \(z=h\eta=b_R(h/R)E_g\) with \(E_g=1+O(x^{2/3})\). Put \(\rho=f^2/E_g\), \(w_L=\sqrt{q_L}=\ell z\rho\), and \(m=(\log a_{\rm geom})'=\ell/2+O(x^{2/3})\).

The conformal state \(W=\sqrt{w_L}\,u\) satisfies \(W_z=w_L^{-1/2}(u'+mu)\). In the state matrix with columns \((G_\pm,\partial_zG_\pm)\), \(G_-=(\sqrt\pi/2)\sqrt z H_0^{(2)}(z)\), \(G_+=\overline{G_-}\), the determinant has modulus one. In variation of constants the perturbation is in the derivative row, so the matrix norm is bounded by \(C|\mathcal R|/h^2\) using just the bounded values of \(G_\pm\). Integration in \(z\) and Gronwall propagate the matching coefficients to every \(0<z\le z(x_0)\) with error \(O((1+\log p)/p+1/h)\) for \(p\ge p_B\).

At the slice let \(H=d_-H_0^{(2)}+d_+H_0^{(1)}\), with \(H_z\) formed by differentiating only the basis. Then
\[
 u=\frac{\sqrt\pi}{2\sqrt{\ell\rho}}H,\qquad
 \frac{u'}{\sqrt\ell}=\frac{\sqrt\pi}{2\sqrt\rho}
       \left[\rho z H_z+(\rho/2-m/\ell)H\right],\qquad
 \frac{q|u|^2}{\ell}=\frac{\pi}{4}
       \left[\rho z^2+(q-q_L)/(\ell^2\rho)\right]|H|^2 .
\]
This state formula accounts for the varying coefficients and the derivative cancellation. On the slice \(c_3/R\le z\le C\), \(|H_0^{(j)}|\le C(1+\log R)\) and \(|z H_0^{(j)}|+|z\partial_z H_0^{(j)}|\le C\). Since \(|\rho/2-m/\ell|=O(x^{2/3}/\ell)\) and \((q-q_L)/\ell^2=O(R^{-21})\), the pure Hankel state gives the leading \(F(z)\) in both energy terms. The coefficient error and geometry bounds yield
\[
 |M_{\rm C}-F(b_R h/R)|\le C\big[(1+\log p)/p+1/h+R^{-8}\log^2(2+R)\big].
\]
Here \(F\) is locally Lipschitz up to \(0\). Indeed \(zH_1^{(2)}\to 2i/\pi\), \(H_0'=-H_1\), and the order-zero equation yields \(F'(z)=(\pi^2/2)z|H_0^{(2)}(z)|^2\). The \(J_0,Y_0\) Wronskian implies this is positive for \(z>0\), and the zero-argument log bound makes the derivative bounded on compact intervals. Thus \(I(b)>I(0)=4\pi/3\) for \(b>0\). The Bessel inputs are the standard real-argument [Wronskians](https://dlmf.nist.gov/10.5), [derivatives](https://dlmf.nist.gov/10.6), [limiting forms](https://dlmf.nist.gov/10.7), and [large-argument formulas](https://dlmf.nist.gov/10.17).

## Bounded \(p\) and the transverse endpoint

For the positive measure \(dq\), let \(q(s)\le C Q_0 s^{2\nu}\) and \(|u(s)|\le U_0[L_x+\nu\log(x/s)]\) for \(s\le x\), \(\nu>0\) and \(L_x\ge1\). Stieltjes integration by parts of the squared majorant bounds (2) by \(C U_0^2Q_0x^{2\nu}(L_x^2+L_x+1/2)/\ell\). The lower boundary vanishes, and the two moments for the derivative term are \(\int_0^\infty e^{-2t}dt=1/2\), \(\int_0^\infty te^{-2t}dt=1/4\). Write \(\Psi(t)=t^2(1+\log(1/t))^2\) on \((0,1]\), extended by zero at zero. It is increasing there.

For bounded \(p\) off the plane, \(h\le C R^\alpha\) and \(b_h(s)=Bh s^\ell/\ell\) has \(b_h(x)\le C R^{\alpha-1}\le1\) eventually. For \(s\le x\), \(q(s)\le Ch^2s^{2\ell}\) by the bound on \(Rx^{r-\ell}\). Monotone energy gives \(|u'|\le C\) before \(T_c\). At the anchor \(\min(x_c,(\ell/(Bh))^{1/\ell})\ge x\), either the state bound applies or \(w_L\ge c_4\ell\) gives \(|u|\le C/\ell\). Integrating \(|u'|\) with \(dT/d\log s\le1\) yields \(|u(s)|\le C\ell^{-1}(1+\log(1/b_h(s)))\). Hence \(M_{\rm C}-M\le C\Psi(b_h(x))/\ell\). With \(O(R^2)\) points per \(h\), the bounded-\(p\) endpoint part costs \(O(R^{2+\alpha}\log(2+R))\) by \(M\le C/p\). If \(\ell R\ge1\) the entire extra tail costs \(O(R^{3\alpha}\log^2(2+R)/\ell)=O(R^{1+3\alpha}\log^2(2+R))\), within the error in (1).

For \(0<\ell R\le1\), \(R^\alpha\le \exp(24/(23e))\), by \(\alpha\le(24/23)\ell\) and \(\log R/R\le1/e\). In particular \(p\ge c_5 h\) and there are only \(O(R^2)\) bounded-\(p\) off-plane modes. At \(x_0\), monotone energy bounds \(|u|+|u'|\) because \(w_L(x_0)\asymp p\ge c_5\). Both \(W,W_z\) are bounded there since \(p\le p_B\). The Hankel state matrix has bounded inverse on \(z\ge c_6>0\) by the Wronskian and the fixed-order large-argument bounds including derivatives. At the match \(z(x_0)\asymp p/\ell\ge c_6\). Thus the initial coefficients are bounded. Gronwall with the same integrated residual keeps them bounded down to the evaluation slice, even if the residual is of order one. The exact state formula then gives \(M_{\rm C}=O(1)\). This proves an \(O(R^2)\) contribution here and avoids a spurious cubic-scale \(1/\ell\) error at \(\ell R\to0\).

On the plane \(h=0\), use the endpoint estimate in \(K\) and sum over the nonzero lattice disk. Its count is \(\pi R^2+O(R)\) by unit squares, and \(\sum K^{-1/5}=O(R^{9/5})\) by dyadic annuli. On the slice, \(q(s)\le CK^2s^{2r}\) and the bounded state at \(x_c\asymp K^{-1/r}\) gives \(|u(s)|\le C[1+\log(x_c/s)]\). For \(BRx^r\le1\) this is bounded by \(C[1+\log(1/(BKs^r))]\). The same Stieltjes calculation yields \(0\le M_{\rm C}-M\le C\Psi(BKx^r)/\ell\). With the retained \(\ell\) power in \(BRx^r\le C\ell^{23/2}R^{-21/2}\), monotonicity of \(\Psi\) yields
\[
 \Psi(BRx^r)/\ell \ \le\ C\ell^{22} R^{-21}(1+\log R+|\log\ell|)^2
 \ \le\ CR^{-21}\log^2(2+R).
\]
The summed plane discrepancy is \(O(R^{-19}\log^2(2+R))\). This control compares slice energy to the exact finite-\(R\) planar endpoint. The planar leading term \(\pi rR^2/\ell\) can leave a remainder larger than \(R^3\) in a cubic-scale subtraction.

## Signed lattice summation

For the high-\(p\) error use \(p\ge c_1 hR^{-\alpha}\), \(p\le Ch\) and \(\sum_{h\le R}1/h=O(\log(2+R))\). With \(O(R^2)\) points per \(h\) this costs \(O(R^{2+\alpha}\log^2(2+R))\). Adding the bounded profile values on the omitted bounded-\(p\) modes costs \(O(R^{2+\alpha})\). The profile lattice sum over \(h>0\) is \(R^3 I(b_R)+O(R^2)\) by rescaled unit cubes, the uniform Lipschitz bound and the \(O(1/R)\)-thick ball boundary layer. Plane and origin omissions cost \(O(R^2)\). The slice normal to \(n_1\) has area \(\pi(1-t^2)\) in the rescaled unit ball, and evenness doubles it. Combine this sum, the actual planar endpoint and its slice discrepancy, then subtract the audited off-plane endpoint sum to obtain (1).

## Cutoff paths and replay

One set of physical parameters for all three paths is \(S=\kappa=A=v_*=a_*=\hbar=1\) and \(\mu=1/5\). For real \(R\ge12\), set \(A_R=2\) and choose \(\ell=1/12\), \(1/R\), or \(1/R^2\). These give \(d=\infty,1,0\), respectively. Reconstruct the charge magnitude and the evaluation slice by
\[
 L=\frac{S}{1-3\ell/2},\qquad |J|=\sqrt{\frac{2(L^2-S^2)}{3\kappa}},\qquad
 \log x=\frac{\log(A_R\ell/R)}{\ell}.
\]
Working with \(\log x\) defines the slice even when \(x\) would underflow in a floating-point implementation. Every path has \(J\ne0\) and \(x>0\) at each finite \(R\). A choice of positive \(A_R\) in a fixed compact interval gives the law above without a global small-argument restriction.

The cubic comparisons are diagnostics of cutoff dependence in the bare ratio. In the \(d=0\) path the full moving sum in cubic units diverges, and the comparison to the exact bare endpoint leaves a positive cubic discrepancy. The theorem covers the comoving component of this prescribed model. Longitudinal affine-null critical profiles, zero charge, unbounded \(A_R\), changes of state or cutoff, stress renormalization and backreaction are outside its scope.

From this experiment directory, run the following with Python 3.8 or newer and its standard library.

```sh
python3 -IB critical-check.py
```

The replay checks exact charge and crossover arithmetic, the exponent bounds used in the proof, the Stieltjes moments, and the spherical normalization. Its finite lattice checks use rational radii and polynomial weights to exercise the signed counting convention. The Hankel identity, oscillator estimates, uniform errors and limits come from the analytic proof. The replay is an algebra and lattice check. See the [expected stdout](critical-check.txt).
