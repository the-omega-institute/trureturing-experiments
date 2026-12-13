# Pooled physical marginal trace at trial 14.29

Use the complex contraction pencil, top-five truncation of mass \(\tau\ge1429/100\), and fixed least-spread slot of the [latitude extension](wide-tail-extension.md). Write \(x_1\ge\cdots\ge x_5\) for the squared singular values at a unit direction \(w\). Put \(m_0=1429/500\), \(T=\sum_i x_i\), \(y^2=4h_{\rm slot}/5\), and \(z=T-m_0+y\).

If \(y\in[147/500,153/500]\) and \(z\in[11/200,13/200]\), the sum \(U\) of the two physical marginal traces on their respective leading three singular directions satisfies
\[
 U>4013/250.
\]
This holds for every matching singular frame, including a tie across the cut. The bound applies to one latitude and trace region of the 14.29 trial.

## Pooled spread charge

Let \(m=\tau/5\), \(s=x_4+x_5\), and \(F_0=2e_2-4T+6\). In matching singular frames let \(D=P(w)=\operatorname{diag}(d_i)\), \(d_i=\sqrt{x_i}\). Complete \(w\) to an orthonormal basis of the slot and let \(A_\alpha\) be the four transverse slices. Write
\(\mathcal D_4=\sum_\alpha\|[t]\Lambda^4(D+tA_\alpha)\|_F^2\) and \(\beta=355/9936\). The inherited [Haar bound](wide-tail.md) gives
\[
 F_0+\frac{71}{2484}e_4+\beta\mathcal D_4+
  \frac56(h_L+h_R-2h_{\rm slot})
 \le \frac{25}{24}((71/125)^2-y^2).
\]
Here \(h_L,h_R\) are the squared Frobenius spreads of the two physical marginals about \(mI\). The six leading diagonal entries have centered sum \(U-6m\), and the four trailing entries have centered sum \(6m-U\). Cauchy–Schwarz gives \(h_L+h_R\ge (1/6+1/4)(6m-U)^2\).

Suppose \(U\le U_0=4013/250\). Then \(6m-U\ge 6m_0-U_0>0\). With \(y_+=153/500\), dropping \(e_4\) gives
\[
 F_0+\beta\mathcal D_4\le
 R=\frac{25}{24}((71/125)^2+y_+^2)-\frac{25}{72}(6m_0-U_0)^2.
\]
The trace satisfies \(T_-\le T\le T_+\), with \(T_-=2607/1000\) and \(T_+=2629/1000\).

## Three strict comparisons

Put \(r=97/100\) and \(s_0=3/80\).

1. If \(x_2\le r\), the vector \((1,r,T-1-r,0,0)\) majorizes \(x\) by its partial sums. Since \(F_0=T^2-\sum_i x_i^2-4T+6\), this yields \(F_0\ge 2(1-r)(2+r-T_+)>R\).
2. Suppose \(x_2>r\) and \(s\ge s_0\). With \(a_i=1-x_i\) for \(i=1,2\), the identity \(F_0=2[(a_1+a_2)(1-x_3-s)+a_1a_2+x_3s+x_4x_5]\) gives \(F_0\ge2x_3s\), since \(1-x_3-s\ge1+2r-T_+>0\). For \(s\le1/4\), use \(x_3\ge T_--2-s\) and the increase of \(s(T_--2-s)\) up to \(1/4\). This gives \(F_0\ge 2s_0(T_--2-s_0)>R\). For \(s\ge1/4\), ordering gives \(x_3\ge s/2\) and \(F_0\ge1/16>R\).
3. Suppose \(x_2>r\) and \(0\le s\le s_0\). Use the four trailing fourth-minor derivatives below.

For the third comparison write \(p_{ij}=((A_\alpha)_{ij})_\alpha\), \(E=\sum_{i,j\le3}\|p_{ij}\|^2\), and \(J=\sum_{i\le3}\|p_{ii}\|^2\). The transverse mass in the trailing two by two block is \(G+E\), where \(G=\tau+T-U-2s\). Indeed the pooled mass counts the base diagonal twice on the leading block, each transverse entry with a leading index once, and each transverse entry with two leading indices twice. Comparing with the total transverse mass \(\tau-T\) gives the identity.

Consider the four fourth minors with one trailing row and one trailing column deleted. Their derivatives have the form \(X+Y\). The leading contribution \(X\) is the four trailing entry vectors weighted by \(d_1d_2d_3\). The correction \(Y\) appears in the two principal minors and has components \(d_4p,d_5p\), where
\[
 p=d_2d_3p_{11}+d_1d_3p_{22}+d_1d_2p_{33}.
\]
Set \(a=x_1x_2x_3\) and \(b=s(x_1x_2+x_1x_3+x_2x_3)\). Then \(\|X\|^2=a(G+E)\) and \(\|Y\|^2\le bJ\). For \(0<b<a\), apply
\(\|X+Y\|^2\ge(1-b/a)\|X\|^2-(a/b-1)\|Y\|^2\).
It gives \(\mathcal D_4\ge(a-b)(G+E-J)\ge(a-b)G\). For \(b=0\), the correction \(Y\) vanishes and the same bound follows directly.

The trace and order give \(x_3\in[T_--2-s,T_+-2r]\), so
\[
 a-b\ge a_0-a_1s>0,\qquad G\ge g_0-2s>0,
\]
where \(a_0=r^2(T_--2)\), \(a_1=r^2+1+2(T_+-2r)\), and \(g_0=1429/100+T_--U_0\). Consequently
\[
 \begin{aligned}
 F_0+\beta\mathcal D_4
 &\ge 2(T_--2-s)s+\beta(a_0-a_1s)(g_0-2s)\\
 &\ge\beta a_0g_0+
   \big[2(T_--2-s_0)-\beta(2a_0+a_1g_0)\big]s
 >R.
 \end{aligned}
\]
The bracket is positive. The [exact replay](pooled-trace.py) checks the rational margins for all three comparisons, including the two subintervals of the second comparison.

The rank-three spectrum \((1,1,T_--2,0,0)\) has \(F_0=e_4=0\). At \(y=y_+\) and \(\tau=1429/100\), assigning each physical marginal the diagonal with three entries \(U_0/6\) and two entries \((2\tau-U_0)/4\) attains the spread lower bound. These scalar data retain the positive degree-zero reserve \(R\). The first derivative supplies the strict contradiction there.

Run the exact arithmetic from this directory with

    python3 -IBS pooled-trace.py

The script checks the landed [latitude hypotheses](wide-tail-extension.md), the three strict comparisons, and the scalar control at zero tail squares.
