# An asymmetric all-trace exclusion joined to the low-fifth central region

Let \(P:\mathbb C^5\to M_5(\mathbb C)\) be complex linear and satisfy \(\|P(v)\|_{\rm op}\le\|v\|_2\). Assume tensor squared Frobenius mass \(\tau\ge1429/100\). Write \(m=\tau/5\), \(m_0=1429/500\), and \(h_s=\|H_s-mI\|_F^2\) for the actual marginal Grams \(H_C,H_L,H_R\) in the chosen coefficient slot and the two physical slots. Assume \(\Delta=h_L+h_R-2h_C\ge0\). A least-spread coefficient slot, including ties, satisfies this condition. For a unit slice write \(1\ge x_1\ge\cdots\ge x_5\ge0\) for the squared singular values, and \(T=\sum_i x_i\).

The following closed regions are excluded. Define \(y=\sqrt{4h_C/5}\). The two central rows use \(y\in[147/500,153/500]\), \(z\in[11/200,13/200]\) and \(T=1429/500-y+z\). In the table, \(\delta=2-x_1-x_2\).

| Trace guard | Head guard | Fourth square | Fifth square | Closed cells | Margin floor on the \(15A_C\) scale |
|---|---|---|---|---:|---:|
| All traces | \(1-x_2\le1/16384\) | \(x_4\in[0,1/200]\) | \(x_5\le1/2000\) | 70 | \(63/15625\) |
| Central | \(\delta\le1/5000\) | \(x_4\in[0,11/200]\) | \(x_5\le1/250\) | 176 | \(1091/10^6\) |
| Central | \(\delta\le1/10000\) | \(x_4\in[1/20,67/1000]\) | \(x_5\le1/250\) | 172 | \(41/40000\) |

All rows include \(x_5=0\) and preserve the order \(x_5\le x_4\). The all-trace row includes the allowed \(x_3=1\) face. The all-trace row meets the #3716 \(1-x_2\le1/16384,\ x_4\le1/529\) box, and the second and third rows link it to both #3718 low-fifth central panels with positive-width overlaps.

## All-trace directed residual

In matching singular frames at a unit slice \(w\), put \(D=P(w)=\operatorname{diag}(d_i)\) with \(d_i=\sqrt{x_i}\). Let \(p_{ij}\) be the vector of entries in an orthonormal basis of coefficient directions perpendicular to \(w\), \(b_{ij}=\|p_{ij}\|^2\), and \(N=\sum_{ij}b_{ij}=\tau-T\). Set \(x=x_3\), \(g=1-x\), \(\eta=1/16384\), \(d=\sqrt\eta=1/128\), \(k=1+3d/5\), \(\rho=k^2-1\), \(Q=(1+\eta/\rho)/(k(k+1-\eta)/2)\), and \(a_0=4\eta/(2-\eta)\). Denote the sums of leading deficits and last two squared values by \(\alpha=2-x_1-x_2\) and \(\beta=x_4+x_5\). Then \(s=\beta-\alpha\) and \(T=2+x+s\).

Define \(U=\sum_{i,j\le2}b_{ij}\), \(M=\sum_{i,j\ge4}b_{ij}\), \(A=\sum_{i\le2}(b_{i3}+b_{3i})\) and \(B=\sum_{i\le2,j\ge4}(b_{ij}+b_{ji})\). The scalar and rectangle bounds give \(b_{ii}\le1-x_i\), \(U\le6\eta\), and \(A\le4(1-\sqrt{x})+a_0\sqrt{x}+4d\sqrt g\). The last bound follows by expanding the rectangle inequality or by minimizing the two reciprocal terms of the phase-averaged paired cap. Each transverse \(3\times2\) or \(2\times3\) cross block has mass at most \(7-\sqrt5\) by the determinant comparison in the double-zero proof. Thus
\[
 M\ge\tau-20+2\sqrt5+4\sqrt x-x-b_{33}-s-U-a_0\sqrt x-4d\sqrt g .
\]
For a unit transverse slice \(V\), the cap gives positivity of \(L\pm\sqrt{\rho}S_\zeta\) for each fourth root of unity \(\zeta\), where \(L=\left(\begin{smallmatrix}kI&-D\\-D&kI\end{smallmatrix}\right)\) and \(S_\zeta=\left(\begin{smallmatrix}0&\zeta V\\\bar\zeta V^*&0\end{smallmatrix}\right)\). Squaring the Hermitian contraction after conjugation by \(L^{-1/2}\) gives \(L-\rho S_\zeta L^{-1}S_\zeta\succeq0\). Test on \((e_i,e_i)/\sqrt2\) and average over \(\zeta\). For each \(i\le2\) the resulting sum of \(|V_{ij}|^2+|V_{ji}|^2\) has coefficient \(k(k+d_i)/(2(k^2-x_j))\) and upper bound \((k^2-x_i)/\rho\). Summing over the heads and the four transverse basis slices gives
\[
 \frac{A}{g+\rho}+\frac{B}{1+\rho}+\frac{2U}{\rho+\eta}\le8Q,\qquad
 A+gB\le8(g+\rho)Q-\frac{2(g+\rho)}{\rho+\eta}U .
\]
These estimates use \(k>1\) and include \(x=1\).

Let \(G=\|\sum_i d_ip_{ii}\|\), \(r_H=\sum_{i\le2}d_i\sqrt{b_{ii}}\), \(r_Z=\sum_{i\ge4}d_i\sqrt{b_{ii}}\), and \(r=r_H+r_Z\). The triangle inequality gives \(xb_{33}\le(G+r)^2\). Use the score \(F(w)=2e_2(x)-4T+6\) and the mixed coefficient \(K_D\) of the double-zero Haar average. In \(2\mathbb E_vK_D\), the diagonal cross terms give \(G^2-\sum_i x_i b_{ii}\). Combining with the entry weights then gives
\[
 \begin{split}
 2\mathbb E_vK_D
 &=24-8T+G^2+\sum_{ij}(T-2-x_i-x_j)b_{ij}\\
 &=24-8T+G^2+(x-2)U-A-gB-xb_{33}+xM+sN+W ,
 \end{split}
\]
where \(W=\sum_{ij}(\alpha_i+\alpha_j-\beta_i-\beta_j)b_{ij}\), with \(\alpha_i=1-x_i\) on the heads, \(\beta_i=x_i\) on the last two indices, and each extended by zero. The reference weights in the second equality come from \((1,1,x,0,0)\). The Haar moments give \(15\mathbb EF\ge F(w)+2\mathbb E_vK_D\) and
\[
 15\mathbb EF=10(3-m)^2-\tfrac58 y^2-\tfrac12\Delta,\qquad
 L_C=\tfrac58 y^2-\tfrac58(T-m)^2-G^2\ge0.
\]
The upper mass bound \(m\le3\) and the Gram-column inequality follow from the same Haar and trace identities. Substituting the mass and dilation estimates gives
\[
 \begin{split}
 x(\tau-20+2\sqrt5+4\sqrt x-x)+\tfrac58(T-m)^2
       +\tfrac12\Delta+L_C+F(w)
 \le{}&10(3-m)^2+j(x)+D_{\rm err}(x)+ps-W\\
 &+4rG+2r^2-\frac{2(g-\eta)}{\rho+\eta}U ,
 \end{split}
 \tag{1}
\]
where \(j(x)=x(a_0\sqrt x+4d\sqrt{1-x})\), \(D_{\rm err}(x)=8((g+\rho)Q-g)\), and \(p=8+x-N\). The \(G^2\) term cancels when the actual Gram identity is used. [Double-zero Haar and transverse bounds](least-spread-double-zero.md)

In the all-trace region use
\[
 \beta_*=\frac1{200}+\frac1{2000},\quad Z_*=\sqrt{1/200}+\sqrt{1/2000},\quad R=2d+Z_* .
\]
The diagonal terms satisfy \(r_H\le\min(2d,\sqrt{2U})\) and \(r_Z\le\sqrt{x_4}+\sqrt{x_5}\le Z_*\) by the scalar diagonal caps and Cauchy–Schwarz. Each of the four transverse basis slices is a contraction, so the transverse mass per row or column is at most four and \(-W\le8\beta\). For \(p=10+2x+s-\tau\), the bounds \(x\ge569/2000>\eta\) and \(\tau\le15\) give \(p\ge-5\). Also \(p\le12+\beta_*-1429/100<0\). Thus
\[
 ps-W\le(-p)\alpha+(8+p)\beta
 \le 10\eta+(20+\beta_*-1429/100)\beta_*.
\]
This step retains separate budgets for \(\alpha\), \(\beta\), and \(r_Z\).

Set \(m_0=1429/500\), \(Y_*=4(3-m_0)\), \(c_0=m_0-2-\beta_*\), and \(t(x)=(c_0-x)_+\). The Haar bound gives \(y\le Y_*\) and the actual off-diagonal coefficient Gram column has norm \(G\) with \(G^2\le(5/8)(Y_*^2-t(x)^2)\). Also \(x\ge c_0-Y_*=569/2000\). These estimates use \(m-T\ge c_0-x\) whenever \(c_0-x\ge0\).

In (1), discard the nonnegative terms \(F(w)\), \(L_C\), and \(\Delta/2\). Bound \(2r^2\le2R^2\). For the remaining term \(4rG-2(g-\eta)U/(\rho+\eta)\) use
\[
 4RG+\frac{12\eta(\eta-g)_+}{\rho+\eta}.
\]
When \(g>\eta\), the alternative obtained by completing the square in \(\sqrt{U}\) is
\[
 4Z_*G+\frac{4(\rho+\eta)G^2}{g-\eta}.
\]
On a closed \(x\)-interval \([\ell,h]\), use \(g\ge1-h\) and \(t(x)\ge(c_0-h)_+\). For the leading \(x(1429/100-20+2\sqrt5+4\sqrt x-x)\), lower-bound the parenthesis using \(\ell\) in its radical and \(h\) in the subtracted term, and take the lesser endpoint product. Bound \(x(a_0\sqrt x+4d\sqrt{1-x})\) above using \(h\) for both factors of \(x\) or \(\sqrt x\) and \(\ell\) in \(\sqrt{1-x}\). The dilation error \(8((g+\rho)Q-g)\) is affine in \(x\) and takes its maximum over the interval at an endpoint. The replay bisects in \(x\) and tests the resulting rational lower bound directly. The first cross-term estimate includes \(x=1\).

## Central residual with the actual Gram column

Use the same-pencil directional residual and phase charge, with the actual Gram bound for the mixed head contribution. Put \(a=x_3,\ b=x_4,\ c=x_5,\ u=b+c\), and write \(p_{ij}\) for the transverse coefficient vectors in the matching frame. Let \(v_H=\sqrt{x_1}p_{11}+\sqrt{x_2}p_{22}\) and
\[
 v_G=v_H+\sqrt a\,p_{33}+\sqrt b\,p_{44}+\sqrt c\,p_{55}.
\]
Scalar caps give \(\|v_H\|^2\le H=(2-\delta)\delta\). The actual Gram column satisfies \(\|v_G\|^2\le Q_C=(5/8)z(2y-z)\le7111/320000\). This uses the trace of the other four diagonals of the centered Gram and \(m-T\ge y-z>0\). The mixed head term is at least \(-2(H+\sqrt{HQ_C})\), by the actual Gram argument. [Directional residual](adjacent-central-continuity.md) · [Mixed head bound](actual-coefficient-gram-panel.md)

The central residual uses a lower bound on the last three coordinates' contribution \(R_{\rm tail}\) to the mixed minors. The standard bound reserves \(\theta M\) and charges \(\theta u(1-a)/(a-\theta)\), where \(M\) is the transverse mass of the \(4,5\) block. To use the actual Gram column in this completion, let \(t=(\sqrt b,\sqrt c)^{\mathsf T}\). Substitute for \(p_{33}\) in the pair of principal vectors for \(34,35\):
\[
 \begin{pmatrix}\sqrt a\,p_{44}+\sqrt b\,p_{33}\\
                 \sqrt a\,p_{55}+\sqrt c\,p_{33}\end{pmatrix}
 =\left(\sqrt a I-\frac{tt^{\mathsf T}}{\sqrt a}\right)
       \begin{pmatrix}p_{44}\\p_{55}\end{pmatrix}
   +\frac{t}{\sqrt a}(v_G-v_H).
\]
The real symmetric matrix has eigenvalues \(\sqrt a\) and \((a-u)/\sqrt a\) for \(t\ne0\), and equals \(\sqrt a I\) for \(t=0\). Include the \(45\) off-diagonal vectors with coefficient \(\sqrt a\) in the same direct sum. The leading term \(X\) has squared norm at least \(\sigma^2 M\), with \(\sigma^2=(a-u)^2/a\) since \(a>u\). The perturbation \(Y'\) has squared norm at most \((u/a)(\sqrt{Q_C}+\sqrt H)^2\). For \(0\le\theta<\sigma^2\), completion of the square gives \(\|X+Y'\|^2\ge(\theta/\sigma^2)\|X\|^2-\theta\|Y'\|^2/(\sigma^2-\theta)\). The \(45\) principal term is nonnegative. Thus one may use the alternative penalty
\[
 \operatorname{pen}_{G}(\theta)=
 \frac{\theta u(\sqrt{Q_C}+\sqrt H)^2}{(a-u)^2-a\theta}.
\]
The replay takes the smaller of this penalty and the standard penalty whenever the displayed denominator has a positive lower bound.

The directional necessary inequality is
\[
 F_0+8(3-T)-\delta(6+\tau-T)-2(H+\sqrt{HQ_C})
 +r(\tau-3-2\delta-u)-2((r-b)_++(r-c)_+)
 +(\theta-r)M_*-\operatorname{pen}(\theta)-U_p\le 15A_C .
\]
Here \(0\le r\le\theta<a\), \(F_0=2e_2(x)-4T+6\), and \(M_*=(\tau-3-2\delta-u-14+2\sqrt5-V_3)_+\). The dual charge is \(U_p=pE+\sum_{j=3}^5(3-T+x_j+r-pc_j)_+V_j\) for \(p\ge0\), with \(E=(3+(\sqrt{1+\rho_C^2}-\rho_C)^2)(2+\delta/(k^2-1))\), \(\rho_C=\sqrt c/k\), and \(c_j=k(k+\sqrt{x_2})/(2(k^2-x_j))\) as in #3711. Derive a summed rectangle cap with the total head deficit using \(\sum_{i=1}^2\sqrt{1-x_i}\le\sqrt{2\delta}\) and \(x_i\ge1-\delta\). One valid choice is
\[
 V_j=4-2\left(2\sqrt{(1-\delta)x_j}-\sqrt{2\delta(1-x_j)}\right)_+ .
\]
Indeed the sum of two positive parts is at least the positive part of their sum. The bound decreases in \(x_j\) and increases in \(\delta\). The inherited bounds on the transverse tail mass and the rank-sensitive charge hold at \(c=0\), where the harmonic charge factor is 4.

The budget is \(15A_C=10(3-\tau/5)^2-(5/8)y^2-\Delta/2\le59047/400000\). The replay uses the full affine trace range \([2607/1000,2629/1000]\). It encloses \(a\) by \(T_\ell-2-b_h-c_h\) and \(T_h-2+\delta_*-b_\ell-c_\ell\) after imposing \(c\le b\), where \(\delta_*\) is the row's head-deficit ceiling. The lower enclosure \(a_\ell\) exceeds \(u_h=b_h+c_h\) throughout. If \((a_\ell-u_h)^2-a_\ell\theta>0\), the true denominator is bounded below by that value. At \(u=u_h\) the derivative with respect to \(a\) is \(2(a-u_h)-\theta>0\) for \(a\ge a_\ell\), since \(a_\ell-u_h>\sqrt{a_\ell\theta}\ge\theta\). Decreasing \(u\) increases the denominator further.

The replay lower-bounds \(F_0\) by \(2e_2(a,b,c)\), as the omitted terms are \(2\delta(1-a-b-c)+2(1-x_1)(1-x_2)\ge0\). It uses the upper trace in \(8(3-T)\), the lower trace in the subtracted error, \(\tau\ge\tau_0\) in the positive mass terms and \(\tau\le15\) in the subtracted head error. It lowers the charge costs and raises the budget and caps before applying the dual price. The third price weight uses \(3-T+a+r=1+\delta-b-c+r\). For each passing closed cell the replay retains a single \(r,\theta,p\), using a fixed \(k\) per row. The two children from each bisection contain their shared face. The replay verifies all admissible corners and the volume of the root boxes.

## Overlap and strictly new tests

The earlier boxes and panels used in the overlap calculation have the following exact guards.

| Earlier guard | Minimum second square | Fourth square | Fifth square |
|---|---:|---|---|
| All-trace asymmetric box | \(1-1/16384\) | \([0,1/529]\) | \([0,x_4]\) |
| Central adjacent-head panel | \(9999/10000\) | \([3/100,137/1000]\) | \([7/2000,11/1000]\) |
| Central higher-head panel | \(99999/100000\) | \([1/20,137/1000]\) | \([1/1000,1/250]\) |

The two #3718 central panels use the same \(y,z,T\) guards as the two new central rows. The #3716 asymmetric box contains fifth squares above \(1/2000\). The widened fourth ceiling of the new all-trace row and its smaller fifth ceiling therefore give a strict enlargement when joined to the #3716 box.

In \((x_1,\ldots,x_5,y,z)\), each row and each earlier box or panel is a convex set given by linear inequalities, with the affine trace relation imposed where required. The replay gives five positive-width overlap boxes. The sequence from the old asymmetric all-trace box to the new all-trace row, then through the two new central rows, reaches either old central panel. For example, the new all-trace row meets the first new central row with \(x_4\in[3/1000,1/250]\) and \(x_5\in[1/5000,1/2500]\). The two central rows meet on \(x_4\in[1/20,11/200]\) and \(x_5\in[1/1000,1/500]\) with \(2-x_1-x_2\le1/10000\). The farther central row meets the #3718 adjacent-head panel with \(x_4\in[1/20,67/1000]\), \(x_5\in[7/2000,1/250]\), and head squares strictly above its floor. The two old central panels each meet the farther central row, so all six regions form a closed, path-connected numerical guard union. The old symmetric box and the earlier public boxes also have contacts with the bridge. In particular, the farther central row meets the public higher-head low-fourth box at the face \(x_4=1/20\).

The all-trace sample \((99999/100000,19999/20000,1/2,1/200,1/2000)\) has trace \(15659/6250\), below the central trace range, and its fourth square exceeds \(1/529\) and \(1/3969\). The directed margin at this sample is at least \(140981/10^6\). The ratio of the new fourth-square ceiling to the #3716 asymmetric ceiling is \(529/200\) on the new fifth-square range.

At \(y=153/500,z=11/200\) the rank-four spectrum \((99999/100000,19999/20000,27053/50000,33/500,0)\) is beyond both #3711 low-fourth boxes and below their fifth-square strips and the #3718 central panels. The fourth product is below \(1/25\), compatible with the older rank-four upper bound in #3702. The new directed margin is at least \(17617/10^6\), using \(k=201/200\), \(r=33/500\), \(\theta=9/25\) and \(p=9225900000/20049499987\). The replay's finite search with the standard penalty alone gives a negative lower bound at this profile and fixed \(k\), so the comparison is limited to that search. A second interior central sample has \(x_2=49991/50000<9999/10000\), \(x_4=6/125\), \(x_5=1/1000\) and margin at least \(57653/500000\).

## Exact replay

Run from this directory with Python 3.10 or later and assertions enabled.

    python3 -IBS asymmetric-connected-bridge.py | cmp - asymmetric-connected-bridge.json

The replay uses the sibling directional and Gram routines for the radical brackets, order restriction, phase charge, dual loss, tail mass and head interference. It retains the bridge's own weighted partition and candidate selection. The receipt records the ordered leaf digests, exact minima, overlap coordinates and comparison profiles. All three new rows are exclusions under the joint cap, mass and spread hypotheses. The full central latitude and the global 14.29 mass bound remain open. [Exact receipt](asymmetric-connected-bridge.json) · [Earlier rank-four bound](https://github.com/the-omega-institute/trureturing-experiments/pull/3702)
