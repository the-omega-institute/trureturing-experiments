# Closed tail bounds at trial 14.29

Use one capped complex five-slice trial tensor of mass \(\tau\ge1429/100\), a fixed least-spread coefficient slot, and the actual physical Grams. In any matching singular frame let \(1\ge x_1\ge\cdots\ge x_5\ge0\), \(y^2=4h_C/5\), and \(\sum_j x_j=1429/500-y+z\). Impose
\[
 y\in[147/500,153/500],\qquad z\in[11/200,13/200],\qquad x_4\le137/1000.
\]
The excluded closed union consists of \(x_5\ge113/1000\) for every \(x_2\), together with the six conditions \((x_2\ge r,\ x_5\ge f)\) below. The computational panels terminate at \(x_5=57/500\), where the [landed fifth-square bound](wide-tail-extension.md) supplies the rest.

| \(r\) | \(f\) | Radius \(k\) | Closed cells | Lower bound on \(L\) gap |
|---:|---:|---:|---:|---:|
| \(1\) | \(37/500\) | \(10001/10000\) | 8 | \(243/1000000\) |
| \(99999/100000\) | \(19/250\) | \(501/500\) | 17 | \(353/500000\) |
| \(9999/10000\) | \(41/500\) | \(1007/1000\) | 14 | \(19/500000\) |
| \(1999/2000\) | \(47/500\) | \(203/200\) | 13 | \(257/1000000\) |
| \(999/1000\) | \(13/125\) | \(51/50\) | 14 | \(1/5000\) |
| \(1997/2000\) | \(14/125\) | \(103/100\) | 8 | \(161/200000\) |

The union contains the [charged three-plane box](charged-three-plane.md) and the [landed fifth-square bound](wide-tail-extension.md). The order and trace guards at \(y=3/10,\ z=3/50,\ x=(1,9999/10000,3981/10000,11/100,11/100)\) certify strict enlargement of their union as numerical guards. The residual region has \(x_5<113/1000\) and satisfies \((x_2<r)\lor(x_5<f)\) for every row.

## Exact three-join cell test

Let \(B=\frac43(3-\tau/5)^2-y^2/12\) be the sum of the two physical Haar means. The cap gives \(\tau\le15\) and \(B\ge0\). In a cell with lower latitude \(\ell_y\), set
\[
 B_*=\tfrac43(3-1429/500)^2-\ell_y^2/12,\quad
 \gamma_*=2-\tfrac4{25}(3+\tfrac{25}{2}B_*),\quad
 \lambda_*=\tfrac1{10}+\gamma_*/180 .
\]
Then \(B\le B_*\). The one-plane quadrature gives \(T_s(v)\le3+(25/2)B_*\) in either physical slot. The [physical two-plane quadrature](charged-three-plane.md) therefore gives \(A_s\ge\lambda_*(p_s-6)_+\) for every physical two-plane of trace \(p_s\). In each of the three joins, the two physical three-planes use indices \(1,2,j\) for \(j=3,4,5\). Each pooled trace \(U_j\) is at least \(2\tau-12-B_*/\lambda_*\), by applying the projection to its complementary two-planes. If \(L\) is the pooled trace on indices 1 and 2, then \(\sum_{j=3}^5 U_j=2L+2\tau\). Consequently
\[
 L\ge 2\tau-18-\frac{3B_*}{2\lambda_*}
   \ \ge\ C_*:=\frac{529}{50}-\frac{3B_*}{2\lambda_*}. \tag{1}
\]

Use transverse entry masses \(b_{ij}\) in one orthonormal basis of \(w^\perp\), \(n_{ij}=b_{ij}+b_{ji}\) for \(i<j\), \(Z=n_{12}\), and \(N_j=n_{1j}+n_{2j}\) for \(j=3,4,5\). The leading diagonals satisfy \(b_{ii}\le1-x_i\), giving \(L\le4+2Z+\sum_j N_j\). A cell supplies \(Z\le Z_*\), \(N_j\le V_j\) from the directed rectangle ceilings at its lower square endpoints. It also uses \(Z_*\le2(2-\ell_1-\ell_2)\) by taking the minimum of that bound and the rectangle. Set \(\ell_3=1429/500-u_y+\ell_z-u_1-u_2-u_4-u_5\) by the trace identity, and bound \(u_3\) by the opposite endpoints. With \(h=k^2-1>0\), the charged budget of the two leading rows gives
\[
 \sum_{j=3}^5 c_jN_j\le E,\qquad
 c_j=\frac{k(k+\underline{\sqrt{\ell_2}})}{2(k^2-\ell_j)},\qquad
 E=\left(3+\big(\overline{\sqrt{1+\rho^2}}-\rho\big)^2\right)
     \left(2+\frac{2-\ell_1-\ell_2}{h}\right),
 \quad \rho=\underline{\sqrt{\ell_5}}/k. \tag{2}
\]
This uses the second-exterior lower bound on the tail harmonic from the six paired transverse columns. The exact factor \(3+(\sqrt{1+\rho^2}-\rho)^2\) decreases for \(\rho\ge0\), so the directed evaluations in (2) preserve the upper bound. Its extension at \(\rho=0\) follows from the even bound. The discarded leading harmonic is paid for by the discarded leading even trace in the inherited proof.

For \(p\ge0\), entry caps and (2) yield \(L\le 4+2Z_*+pE+\sum_{j=3}^5(1-pc_j)_+ V_j\). The checker considers \(p\in\{0,1/c_3,1/c_4,1/c_5\}\). Every new near-saturation leaf closes with \(p=1/c_3\), certifying
\[
 C_*-4-2Z_*-\frac{E}{c_3}
          -\frac{\ell_3-\ell_4}{k^2-\ell_4}V_4
          -\frac{\ell_3-\ell_5}{k^2-\ell_5}V_5>0. \tag{3}
\]
Smaller \(x_5\) weakens the harmonic credit in (2). Larger head deficit \(2-x_1-x_2\) raises the radius cost through \((2-\ell_1-\ell_2)/h\). The listed head and fifth endpoints are sufficient rational cover choices.

## The strip for every \(x_2\)

On \(113/1000\le x_5\le57/500\), the replay uses the [landed score and derivative comparison](wide-tail-extension.md). For each cell let \(H\) bound the coefficient-slot score allowance \(B_{\rm coeff}(y)-S(x)\), and \(R\) bound the zero-derivative radicand
\((3/2)y^2+(18/25)(B_{\rm coeff}(y)-S(x))\). Here \(S=F+(71/(46\cdot54))e_4\), \(F=2e_2-4T+6\), \(B_{\rm coeff}(y)=(25/24)((71/125)^2-y^2)\), and \(\beta=5(71/46)/216\). For \(H\) and \(R\), the ordered packet at the cell's leading-square upper and trailing-square lower endpoints majorizes the spectrum at fixed trace. The code checks its order at both trace endpoints, and the packet's score increases with \(T\). The Haar inequality reads \(S+\beta\mathcal D_4+(5/6)\Delta\le B_{\rm coeff}\) with \(\Delta=h_L+h_R-2h_C\ge0\).

The replay first checks \([0,24/25]\) in one score comparison. For the four intervals above \(24/25\), each leaf uses a certified lower \(D\le\mathcal D_4\) and upper \(\bar L_{\rm cap}\ge L/2\). It closes by \(H<\beta D\) or by
\[
 2(1429/500)-\bar L_{\rm cap}>0,\qquad
 \big(2(1429/500)-\bar L_{\rm cap}\big)^2>R-(18/25)\beta D .
\]
The derivative and trace bounds use the landed even and second-exterior budgets with the exact radius list in the replay. The routine reads the pinned local generator to use its scalar functions. The all-head strip has 3,113 closed leaves above \(24/25\) and includes both fifth-square endpoints. In both replays closed bisections retain midpoint faces and order restriction drops only strictly empty cells.

## Limiting direction at the double-zero face

At \(y=3/10,\ z=3/50,\ x=(1,1,309/500,0,0)\), the head deficit and \(\rho\) both vanish. For every \(k>1\) the rectangle and pooled charged tests admit \(Z=N_3=0,\ N_4=N_5=4\), since \(c_4=c_5=(k+1)/(2k)<1\) and \(E=8\). The tested leading-two upper bound is at least 12 at every radius. The \(1/c_3\) upper bound converges to \(4+8(1-309/500)+8(309/500)=12\) as \(k\downarrow1\). Thus its infimum over all radii is 12 in the rectangle and charge relaxation.

The same face admits a stronger scalar feasibility control. In both physical slots use the formal diagonal \((529/200,529/200,3,3,3)\). Its plane traces satisfy \(p_s(E)\le3\dim E\) for every plane. Its pooled leading-two and three join traces are \(L=529/50\) and \(U_3=U_4=U_5=829/50\), and the three-join lower bound in (1) is strictly below \(529/50\). Set \(b_{14}=b_{15}=b_{24}=b_{25}=329/400\), \(b_{33}=191/500\), \(b_{34}=b_{35}=1\), and \(b_{45}=71/200\), with symmetry and other masses zero. These give the entry-mass identities and rectangle inequalities. A formal coefficient Gram has eigenvalues \(m-y,m+y/4,m+y/4,m+y/4,m+y/4\), where \(m=1429/500\). A base vector with weight \(21/25\) on the first eigenspace has trace \(T=1309/500\). The coefficient spread \(9/80\) is smaller than either physical spread \(15123/100000\).

The four incident tail columns at either head can be chosen orthogonal with squared norm \(329/400\). The only incident tail masses have \(d_j=0\), so the harmonic is zero and the even trace is
\[
 (329/100)\frac{k+1}{2k}\le329/100<4
 \qquad (k>1).
\]
One assignment for both heads uses \(W(v)=\sqrt{329/400}\left(\begin{smallmatrix}v_1&v_2\\v_3&v_4\end{smallmatrix}\right)\) and \(X(v)=\operatorname{adj}W(v)\) on the two head and zero-tail blocks. The identity \(WW^*+X^*X=\operatorname{tr}(WW^*)I_2\) gives the same even cap after any matching head rotation. The remaining scalar Haar allowance at \(\mathcal D_4=21939/50000\) and \(\Delta=3873/50000\) is \(5368409/33120000>0\). The control concerns the projection, mass, and charge inequalities. The [double-zero exclusion](saturated-double-zero.md) rules out a globally capped trial tensor at this projected point.

## Replay

Run the two [closed panel](closed-tail-cover.py) and [strip](closed-tail-strip.py) commands from this directory with Python and assertions enabled.

    python3 -IBS closed-tail-cover.py
    python3 -IBS closed-tail-strip.py

The scripts recompute the rational margins and compare each full report against its verified digest. The strip uses the locally pinned [score and charged bounds](wide-tail.py).
