# A closed spectral connection to the outer latitude endpoint at trial 14.29

Let \(P:\mathbb C^5\to M_5(\mathbb C)\) be complex linear and satisfy \(\|P(v)\|_{\rm op}\le\|v\|_2\) for every complex \(v\). Its squared Frobenius mass is \(\tau\ge\tau_0=1429/100\). Set \(m=\tau/5\), \(m_0=1429/500\), and \(h_s=\|H_s-mI\|_F^2\) for the actual tensor marginals in the coefficient slot and the two physical slots. Use one unit direction in a matching singular frame and its ordered singular squares \(1\ge x_1\ge\cdots\ge x_5\ge0\). The trace-dependent rows below impose
\[
y=\sqrt{4h_C/5},\qquad
z\in[11/200,13/200],\qquad T=\sum_i x_i=m_0-y+z.
\]
Put \(b_*=14340243/40000000\). Every interval in the table is closed and intersects the singular-square order condition.

| Comparison | \(y\) | \(x_2\) | \(x_4\) | \(x_5\) | Radius \(k\) |
| --- | --- | --- | --- | --- | --- |
| Gram, low fifth | \([611/2000,b_*]\) | \([9999/10000,1]\) | \([1/20,7/100]\) | \([7/2000,1/25]\) | \(1007/1000\) |
| Gram, middle fifth | \([611/2000,b_*]\) | \([2497/2500,1]\) | \([1/20,17/200]\) | \([7/200,2/25]\) | \(51/50\) |
| Gram, outer fifth | \([611/2000,b_*]\) | \([2497/2500,1]\) | \([2/25,1/8]\) | \([3/40,113/1000]\) | \(51/50\) |
| Pooled physical traces | \([7/20,b_*]\) | \([2497/2500,9989/10000]\) | \([x_5,137/1000]\) | \([1117/10000,113/1000]\) | \(41/40\) |

The Gram rows use \(\Delta=h_L+h_R-2h_C\ge0\). The pooled row applies in any fixed coefficient slot and uses both actual physical marginal Grams. Fix a least-spread slot, resolving ties once, to apply all four rows together with the R450/R451 fixed outer guard, the two #3718 low-fifth panels and the #3720 asymmetric bridge. The bridge’s all-trace row uses \(\Delta\ge0\), \(1-x_2\le1/16384\), \(x_4\le1/200\) and \(x_5\le1/2000\), for every slice trace. The bridge’s central rows use the narrower latitude interval \([147/500,153/500]\) and their stated total head-deficit caps. The #3718 statement uses the fixed least-spread slot and the narrower central latitude interval. [Central low-fifth panels](central-remaining-connected-guard.md) · [Asymmetric bridge](asymmetric-connected-bridge.md)

## Why the new Gram rows close

The #3718 directional residual derives from the full complex pencil cap, mixed minors, and the actual coefficient Gram. For \(a=x_3\), \(b=x_4\), \(c=x_5\), \(u=b+c\), \(\delta=2-x_1-x_2\), \(H=(2-\delta)\delta\), and \(Q_C=(5/8)z(2y-z)\), its necessary inequality reads
\[
\begin{aligned}
&2e_2(x)-4T+6+8(3-T)-\delta(6+\tau-T)-2(H+\sqrt{HQ_C})\\
&\quad +r(\tau-3-2\delta-u)-2((r-b)_++(r-c)_+)
+(\theta-r)M_*-\operatorname{pen}(\theta)-U_p\\
&\hspace{30mm}\le 15A_C=10(3-m)^2-\tfrac58y^2-\tfrac12\Delta .
\end{aligned}
\]
Here \(0\le r\le\theta<a\), \(p\ge0\) is a dual price, and
\[
M_*=(\tau-3-2\delta-u-14+2\sqrt5-V_3)_+,\qquad
U_p=pE+\sum_{j=3}^5(3-T+x_j+r-pc_j)_+V_j.
\]
The quantities \(V_j\) are the summed two head-to-tail rectangle caps. The retained charge bound has budget \(E=(3+(\sqrt{1+\rho^2}-\rho)^2)(2+\delta/(k^2-1))\), \(\rho=\sqrt c/k\), and costs \(c_j=k(k+\sqrt{x_2})/(2(k^2-x_j))\). For \(a>u\) and \((a-u)^2-a\theta>0\), the asymmetric bridge gives the actual-Gram penalty
\[
\frac{\theta u(\sqrt{Q_C}+\sqrt H)^2}{(a-u)^2-a\theta}.
\]
This follows by substituting the actual Gram column for the \(33\) entry in the two \(34,35\) principal mixed minors and completing the square at squared singular floor \((a-u)^2/a\). The replay also allows the original \(\theta u(1-a)/(a-\theta)\). The hypotheses of the residual and penalty proof extend to these rows since \(y>z>0\), \(m-T\ge y-z\), \(\tau\le15\) by the inherited Haar bound, and the cell checks below enforce the spectral order and positive denominators. [Directional residual](central-remaining-connected-guard.md) · [Gram completion](asymmetric-connected-bridge.md#central-residual-with-the-actual-gram-column)

The three new rows subdivide \((T,b,c)\). A cell clips the order hull to \(c\le b\) and encloses the latitude in
\[
y_\ell=\max(611/2000,m_0+11/200-T_h),\qquad
y_h=\min(b_*,m_0+13/200-T_\ell).
\]
Its budget is bounded above by \(10(3-m_0)^2-(5/8)y_\ell^2\). Its \(Q_C\) is bounded above by \((5/8)(13/200)(2y_h-13/200)\), since \(z<y\) makes \(Q_C\) increasing in each variable. This updates both uses of the Gram column and the budget at the new latitude. Using \(\bar\delta=2(1-\inf x_2)\), the cell bounds \(a\) below by \(a_\ell=T_\ell-2-b_h-c_h\) and above by \(T_h-2+\bar\delta-b_\ell-c_\ell\). The replay checks \(T_h-2+\bar\delta<1\), so \(2e_2(x)-4T+6\ge2e_2(a,b,c)\) by the nonnegative head correction. It uses \(\tau_0\) in positive mass terms and 15 in the subtracted error. The first price weight uses \(3-T+a+r=1+\delta-b-c+r\).

Write \(\bar u=b_h+c_h\). If \(a_\ell>\bar u\) and \((a_\ell-\bar u)^2-a_\ell\theta>0\), then \((a_\ell-\bar u)>\sqrt{a_\ell\theta}\ge\theta\). Consequently \(2(a-\bar u)-\theta>0\) throughout the cell, so the bridge denominator is bounded below by its evaluation at \(a_\ell,\bar u\). If this test fails the original penalty remains available. Costs are bounded below and the rectangle and harmonic budgets above before evaluating the dual formula at the selected nonnegative price. Each accepted cell has a single choice of \(k,r,\theta,p\) and a strictly positive lower reserve on the \(15A_C\) scale.

## Pooled row and the upper endpoint

For the pooled row the #3707 charged three-join comparator applies cellwise. In any fixed coefficient slot the physical Haar means are separately nonnegative by the cap, and their sum is \(A_L+A_R=(4/3)(3-m)^2-y^2/12\). It is at most \(B_\ell=(4/3)(3-m_0)^2-y_\ell^2/12\) on a cell. Its one-plane and two-plane bounds give \(L\ge 2\tau_0-18-3B_\ell/(2\lambda_\ell)\) for the pooled leading-two trace \(L\), with \(\lambda_\ell=1/10+(38/25-2B_\ell)/180\). Against it the directed rectangles and second-exterior charge give \(L\le4+2Z_*+pE+\sum_{j=3}^5(1-pc_j)_+V_j\), where \(Z_*\) bounds the transverse head pair. The comparator uses the trace identity to enclose \(x_3\), four nonnegative dual prices, and the fixed radius \(41/40\). This proof gives a pointwise same-pencil exclusion on the displayed row. The published R417 marked crossing starts at \(b_*\). This is contact in latitude. The R417 direction retains its own crossing, rank-drop and packing hypotheses. [Charged comparison](closed-tail-union.md) · [R417 panel](../upper-continuations-1429/README.md)

The old R450/R451 pooled guard uses \(y\in[147/500,b_*]\), \(x_2\in[2497/2500,9989/10000]\) and \(x_5\in[111/1000,1119/10000]\) with the same \(z\) interval and fourth ceiling. The geometry replay recertifies this fixed guard with 64 equal closed latitude intervals using the same charged comparator, with reserve at least \(697/10^6\) on the \(L\) scale. The new pooled row reaches \(113/1000\) above \(y=7/20\). The lift at \(y=71/200,\ z=3/50\), and \((x_1,x_2,x_4,x_5)=(1249/1250,19977/20000,273/2000,1129/10000)\) has \(x_3=6311/20000\) in strict spectral order and \(x_4+x_5=1247/5000\). The fifth square lies strictly between \(1119/10000\) and \(57/500\), and the tail sum exceeds the strict cutoff \(493139544675106328682343529/1979274929705196282880000000\) of the R451 affine comparison. [Exact lift](central-outer-connected-guard-geometry.json)

## Closed joins and exact replay

The order, affine trace, and each piece's intervals or head-sum guard describe convex sets in the numerical coordinates \((y,z,x_1,x_2,x_4,x_5)\) after substituting for \(x_3\). The #3720 replay verifies the all-trace attachment to its broader-head central row. Four positive-volume boxes join the two central bridge rows and both #3718 rows to the low Gram row, the low row to the middle row, the middle row to the outer Gram row, and the outer Gram row to both pooled guards. All 64 vertices of each box meet the corresponding affine constraints. Hence the union of these numerical exclusion guards is closed and path connected. The replay also gives strict sample lifts beyond the old central latitude, including a low fifth square of \(3/500\) at \(y=8/25\). The sample lifts witness numerical guard nonemptiness. Coverage of the full central latitude, coverage of the pencil’s direction space, and the global trial bound remain open. [Exact geometry](central-outer-connected-guard-geometry.json)

| New row | Passing closed cells | Directed margin floor |
| --- | ---: | ---: |
| Gram, low fifth | 486 | 1063/1000000 |
| Gram, middle fifth | 70,195 | 1/1000 |
| Gram, outer fifth | 385 | 571/500000 |
| Pooled physical traces | 2 | 2553/200000 |

The three Gram floors are on the \(15A_C\) scale. The pooled floor is on the \(L\) scale. The 71,068 passing cells exclude 13 leaves discarded by the spectral order. [Exact cell receipt](central-outer-connected-guard.json)

Run both replays from this directory with Python 3.10 or later and assertions enabled. The cell replay reuses the #3720 bridge’s Gram and directional routines and the #3707 pooled comparator. The geometry replay reads the #3718 and #3720 receipts to verify the joins. Both use standard-library rational arithmetic with directed root brackets checked by squaring. Closed midpoint bisection preserves both children’s common face. Order trimming only removes points that violate singular-square order, and the coverage receipt checks the corner set, total box volume, and ordered leaf digests.

```sh
set -o pipefail
python3 -IBS central-outer-connected-guard.py | cmp central-outer-connected-guard.json -
python3 -IBS central-outer-connected-guard-geometry.py | cmp central-outer-connected-guard-geometry.json -
```
