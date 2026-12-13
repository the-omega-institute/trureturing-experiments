# Joint rectangle and fourth exterior power bounds at trial 14.29

Let \(G\) be Hermitian PSD on \(\mathbb C^5\otimes\mathbb C^5\), with product expectation at most one on every complex unit product. Assume its leading five eigenvalues sum to \(\tau\ge1429/100\). Use one PSD top-five truncation and pad its factor to one complex trilinear contraction of dimensions \((5,5,5)\). Choose a slot \(i\) of minimum \(h_i=\|H_i-mI\|_F^2\) among the three marginals, with \(m=\tau/5\) and a fixed tie choice. Put \(m_0=1429/500,\ a=3-m,\ A=71/500,\ y^2=4h_i/5,\ \Delta=h_j+h_k-2h_i\ge0\). Let \(P\) be the resulting homogeneous complex-linear square pencil. For a unit direction \(w\) let \(x_1\ge\cdots\ge x_5=f\) be its squared singular values and \(T=\sum x_s=w^*H_iw\). Put \(z=T-(3-A-y)\), \(F=2e_2-4T+6\) and
\[
Y=[299971,300029]/10^6,\qquad Z=[59642,59700]/10^6,\qquad
B(y)=\tfrac{25}{24}((4A)^2-y^2).
\]

## Matching rectangles and a single Haar budget

The Haar budget is \(C=25\mathbb EF=(50/3)a^2-(25/24)y^2-(5/6)\Delta\le B(y)-(5/6)\Delta\). On \(Y\), the six vertex values of \(F\) on \([201/1000,1]^5\) exceed \(B(\min Y)\), so \(f<201/1000\) in all directions. Here \(F(w)\le C\) follows from \(C=F(w)+24q_F(1/6)\) with \(q_F(t)\) the phase- and perpendicular-Haar average at squared overlap \(t\), since \(F\ge0\) by cube interpolation. The cube inequality \(F\ge2e_4-4e_5\) and \(e_5/e_4\le(201/1000)/(1+4(201/1000))\) for positive squares give \(F\ge\gamma e_4\) with \(\gamma=701/451\), also at zero squares. Put \(S=F+ke_4,\ k=\gamma/54,\ \beta=5\gamma/216\).

Use matching singular frames with \(D=P(w)=\operatorname{diag}(\sqrt{x_s})\). Choose one orthonormal basis \(v_\alpha\) of \(w^\perp\), including any chosen orthogonal rank-drop witnesses from the exchange, and put \(A_\alpha=P(v_\alpha)\). Define \(b_{st}=\sum_\alpha |(A_\alpha)_{st}|^2\) for all matrix entries. For \(s<t\), put \(n_{st}=b_{st}+b_{ts}\) and \(W_{st}=\prod_{\ell\notin\{s,t\}}x_\ell\). The same-basis constraints are
\[
 \sum_{s<t}n_{st}\ge\tau-5,\qquad
 n_{st}\le K(x_s,x_t)=2-2\big(\sqrt{x_sx_t}-\sqrt{(1-x_s)(1-x_t)}\big)_+ .
\]
Indeed \(x_s+b_{ss}\le1\) on the matching coordinate product, while \(\sum_{st} b_{st}=\tau-T\). In the all-radius physical rectangle on indices \(s,t\), the two diagonal output vectors have coefficient-line components \(\sqrt{x_s},\sqrt{x_t}\) and perpendicular squared norms \(b_{ss},b_{tt}\). The two off-diagonal vectors have squared norms \(b_{st},b_{ts}\). Dropping the absolute off-diagonal inner product and applying the reverse triangle inequality to the diagonal inner product gives
\[
 \sqrt{x_sx_t}\le
 \sqrt{b_{ss}b_{tt}}+\sqrt{(1-x_s-b_{ss})(1-x_t-b_{tt})}
 +\sqrt{(1-b_{st})(1-b_{ts})}.
\]
Cauchy–Schwarz bounds the first two terms by \(\sqrt{(1-x_s)(1-x_t)}\), and AM–GM bounds the last. These steps include zero deficits. The cap \(K\) decreases in either square.

Write \(L_\nu\) for the coefficient of \(\zeta^\nu\) in the matrix polynomial \(\Lambda^4(D+\sum_\alpha\zeta_\alpha A_\alpha)\), with four coefficient variables. The phase-averaged term at latitude \(t_0=1/6\) has a sum of nonnegative squared coefficients. Their weights before \(\gamma\) are
\[
 c_\nu=24t_0^{4-|\nu|}(1-t_0)^{|\nu|}
              \frac{3!\,\prod_\alpha\nu_\alpha!}{(3+|\nu|)!}.
\]
This uses the complex Haar distribution of the squared coordinate moduli in dimension four. The terms of degrees zero and one give \(ke_4(x)\) and \(\beta\mathcal D\), with \(\mathcal D=\sum_\alpha\|d(\Lambda^4)_D[A_\alpha]\|_F^2\). Each minor with unequal omitted row and column contributes the squared weight \(W_{st}\) for its single off-diagonal entry. Thus
\[
 S(x)+\beta\sum_{s<t} W_{st}n_{st}
 +\gamma\sum_{2\le|\nu|\le4} c_\nu\|L_\nu\|_F^2\le C .
\]
The higher terms refer to the actual witness matrices when that basis is chosen. For example each chosen witness contributes \(\gamma[(5/108)\|[u^2]\Lambda^4(D+uA_\alpha)\|_F^2+(25/216)\|d(\Lambda^4)_{A_\alpha}[D]\|_F^2+(125/378)e_4(A_\alpha^*A_\alpha)]\). Mixed coefficients can also be retained. The proof discards these nonnegative terms for the numerical fifth-square ceiling. The witness traces themselves obey a common bound. With \(\xi=m-T\), the compression of \(H_i-mI\) to \(w^\perp\) has trace \(\xi\) and its trace-free squared Frobenius norm is at most \((5/4)(y^2-\xi^2)\). Pairing with a rank-two projector minus \(I/2\) gives
\[
 T(v_1)+T(v_2)\ \ge\ 2m+\xi/2-\sqrt{(5/4)(y^2-\xi^2)}.
\]
On \(Y\times Z\) the sum exceeds \(1127/200\) for any two orthogonal witnesses. The arithmetic uses \(m\ge m_0,\ \xi\ge m_0-\max T>0\).

## Strict fifth-square ceiling on the closed central box

On \(Y\times Z\) the trace lies between \(T_-=2617613/10^6\) and \(T_+=2617729/10^6\). Assume \(f\ge d=69/500\). Use \(r=1981/2000\). At fixed trace \(S\) increases under pairwise balancing because the coefficient of the pair product is \(2+ke_2\) of the remaining three entries. If \(x_2\le r\), the ordered vector \((1,r,T-1-r-2d,d,d)\) majorizes \(x\). The caps on the first two entries and the two smallest squares give its four prefix inequalities. The trace slope is positive and its score at \(T_-\) exceeds \(B(\min Y)\). Thus \(x_1\ge x_2>r\). Also \(x_3\ge v=(T_--2)/3\).

For the three pairs wholly in \(\{3,4,5\}\), \(W_{st}\ge W=r^2d\). The pair \((1,2)\) has weight at least \(d^3\) and mass at most \(4(1-r)\). The two pairs from \(\{1,2\}\) to \(3\) have weight at least \(rd^2\) and combined mass at most \(2K(r,v)\). The four pairs from \(\{1,2\}\) to \(\{4,5\}\) have weight at least \(rvd\) and combined mass at most \(4K(r,d)\). Taking \(W(\tau-5)\) and subtracting the three mass ceilings times the deficits of their respective weight floors gives the derivative floor in the replay. The main packed spectrum \((1,1,T-2-2d,d,d)\) majorizes \(x\) and has positive trace slope for \(S\). At \(T_-\), its score plus \(\beta\) times the derivative floor exceeds \(B(\min Y)\) by \(5200496336307622741/40590000000000000000000\). Therefore every actual direction on the entire closed \(Y\times Z\) satisfies \(f<69/500\), improving an earlier ceiling of \(147/1000\) on that box. The scalar control at \(T=2617671/10^6\) uses that same packed spectrum and four fifth-index masses \((5/4,5/4,77/125,0)\). They satisfy the separate rectangle caps and the fifth-index marginal lower bound used in the single-column comparison at \(a=A,\Delta=0,y=3/10\). Their exact four-pair score minus budget is negative. The extra inequality uses the total mass and both groups of rectangles in the same derivative.

## A joint obstruction to the scalar spectrum model

Any bilinear contraction from \(\mathbb C^2\times\mathbb C^3\) into \(\mathbb C^4\) has squared Frobenius mass \(N\le7-\sqrt5<24/5\). Write its two slices as \(A_0,A_1:\mathbb C^3\to\mathbb C^4\). Put \(D_j=I-A_j^*A_j\succeq0\) and \(d_j=\operatorname{tr}D_j\). For every unit \(u\in\mathbb C^3\), the Gram of \(A_0u,A_1u\) is bounded by \(I_2\). Integrating the determinant inequality for its complement with the complex three-dimensional Haar second moment gives
\[
 \|A_0^*A_1\|_F^2+|\operatorname{tr}A_0^*A_1|^2
 \le d_0d_1+\operatorname{tr}(D_0D_1)\le2d_0d_1.
\]
Positivity of the trace of \((I-A_0 A_0^*)(I-A_1 A_1^*)\) gives \(\|A_0^*A_1\|_F^2\ge N-4\). Thus \(N-4\le(6-N)^2/2\), with \(N\le6\), proving the stated bound.

At any rank-three direction \(w\), split its physical indices into top three and bottom two in matching frames and remove the coefficient line \(w\). Each of the two off-diagonal physical blocks in the remaining coefficient space is such a \((2,3,4)\) bilinear contraction, since domain restriction and output projection preserve the cap. The squared mass in the top \(3\)-by-\(3\) block is bounded by \(\sum_{s=1}^3(1-x_s)+\sum_{1\le s<t\le3}K(x_s,x_t)\). Hence the squared mass in the bottom \(2\)-by-\(2\) block is at least \(\tau-T\) minus these three block ceilings. The rank-three fourth derivative has exact total squared norm \(x_1x_2x_3\) times this bottom-block mass. Each of the four potentially nonzero minor derivatives uses all three top rows, all three top columns and one bottom entry.

Use the [scalar model's coordinates](README.md) \(t=|w_1|^2,\ s=|w_2|^2\) on the unit sphere. At \(w=e_3\) its cubic has \(K=p=0\), giving the spectrum \((9999/10000,9999/10000,2333/2500,0,0)\) and trace \(2933/1000\). Its homogenized elementary polynomial is
\[
 e_4(w)=\frac{778812314169681}{10^{16}}|w_1|^4\,N(w)
                         \left(|w_1|^2+\frac{N(w)-|w_1|^2}{10}\right),
 \qquad N(w)=\|w\|^2.
\]
If these scalar data came from one linear pencil, \(\|\Lambda^4P(e_3+h v)\|_F^2=O(|h|^4)\) for each fixed \(v\), by this polynomial and homogeneity. Every first minor derivative at \(e_3\) would vanish. In contrast the rectangle and block ceilings give \(\mathcal D\ge89986783846567179033/62500000000000000000>143/100\) there. This rules out every capped linear pencil realizing the displayed scalar spectra. The argument uses the spectrum itself and applies to any possible fourth-minor representation of its \(e_4\). The scalar identities and the crossing localization hold independently of this joint realization obstruction.

Run the [joint exact replay](joint-replay.py) with Python 3 and assertions enabled.

    python3 -IBS joint-replay.py

The all-radius rectangle inequality is frozen in Lean. [Trureturing PR #43870](https://github.com/the-omega-institute/trureturing/pull/43870)
