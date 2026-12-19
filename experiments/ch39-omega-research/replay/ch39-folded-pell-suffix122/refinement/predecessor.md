# Predecessor bounds through retention 0.819203874850

The predecessor cover proves strict rooted suffix-122 safety over the two closed bands from 0.819200 to 0.819203874850. The main proof gives the full scope, band joins and exact replay. [Main proof and replay](README.md)

## Predecessor bounds

Let \(e=(1-c)/(1+c)\), \(\phi(z)=(e+z)/(1+ez)\), \(M=3/200\), and \(p=\phi(M)^2\). Write the squared plus radius and share as \(R=u^2+v^2\) and \(y=v^2/R\), assigning a share arbitrarily at zero radius. The minus chart is \((t,h)\), with \(t\ge0\). At a side pinch of sign \(\sigma=+1\) for row 1 or \(-1\) for row 2, the minus coordinates become \(J=\phi(t)\), \(G=\phi(\sigma h)\). The squared radius \(s\) and share \(x\) of the pinched plus coordinates satisfy \(0\le s,x\le1\) by PSD. Squaring preserves \(x\) and gives
\[
F(s)=\frac{4s}{(1+s)^2},\qquad T=\frac{J^2+sG^2x}{1+s},\qquad H=\sigma JG.
\]
A row-3 pinch preserves the minus chart, multiplies the second plus axis by \(c\), and uses the positive sign in the square formula. These are the same chart and score transfer as in the pinned proof. [Rooted interval certificate](../reachable.md)

The seed has \(R=1,y=9/25,t=h=0\). The interval checks give \(p<M<e\), \(M^2<p\), and \(\phi(-M)>0\). On \(0\le t\le M,\ |h|\le M\), a side gives \(e^2/2\le T\le p\) and \(e\phi(-M)\le |H|\le p\), with the sign of its row. Row 3 bounds both outgoing magnitudes by \(M^2\). Induction therefore supplies the box to every finite prefix.

The incoming edges of tag 0 force a nonempty prefix to end in \(21\) or \(31\). The empty prefix and the short words \(31,3131,3231\) are evaluated directly. In ending \(21\), row 2 starts at 0 or 7. At 0 its input \(h\ge0\), and at 7 it follows row 3 with \(|h|\le M^2\). Thus \(G\le\phi(M^2)\), yielding the root bound \(|H|\le\phi(M)\phi(M^2)\). Putting \(J\ge e,\ G\ge\phi(-M)\) into the square formula gives a trace floor \((e^2+\phi(-M)^2 x)/2\), since \((e^2+s\phi(-M)^2 x)/(1+s)\) decreases for \(s\in[0,1]\).

For the remaining \(31\) prefixes, the last row 3 starts at tag 0 or 8. Tag 0 is reached by a recent row 1 from 2 or 3. Tag 8 is reached by a recent row 2 from 3 or 13. At 2 and 13 the incoming side sign opposes the recent side. At 3, the earlier row 3 starts at 0 or 8. If it starts at the seed the prefix is \(3131\) or \(3231\), already evaluated. Otherwise its source fixes the prior side sign. This gives six longer \(31\) cases. The earlier side in each case starts with \(0\le t\le p\) and \(-p\le\sigma h\le M^2\) by the incoming edges and the invariant. For the last row 3, its input comes from a side whose trace is at least \(e^2/2\). Its square therefore gives trace at least \(e^4/8\), trace and relative magnitude at most \(p^2\), and the sign of that side.

## Covering boxes

Use box coordinates \((e,r,x,t_0,h_0)\) at the final prefix row-1 pinch, with \(r,x\) after the pinch and \(t_0,h_0\) before it. For a side pinch of sign \(\sigma\) define \(a=(1-e)^{-2}\), \(b=(1+e\sigma h)^{-2}\), and \(\Pi_k(x)=kx/(1-x+kx)\). Undoing the individual plus-axis gains gives
\[
 R_{\rm in}=s(1+et)^2[(1-x)a+xb],\qquad y_{\rm in}=\Pi_{b/a}(x).
\]
At row 3 the inverse factors are \(R_{\rm in}=s(1-x+c^{-2}x)\) and \(y_{\rm in}=\Pi_{c^{-2}}(x)\).

For each longer \(31\) case the checker inverts the shares back through the recent row 3 and side and, where present, the earlier row 3. The forward radius bounds start from PSD at the entrance to this segment. Divide an input ceiling by a positive lower endpoint of the inverse factor, cap at one, and apply \(F\). The reverse radius bounds start with the lower radius required before the final row 1. Since \(F\) is increasing on the PSD interval \([0,1]\), bisection keeps a lower grid point only when the outward upper endpoint of \(F\) there is at most the required radius. Multiplication by a positive lower bound of the inverse pinch factor propagates the lower radius bound backward. Disjoint required and possible intervals exclude the box.

On the resulting radius and share intervals, propagate the minus chart from the earlier side, using \(\phi([0,p])\) and \(\phi([-p,M^2])\) and the square formulas. Propagate through the earlier row 3 when present, carrying the sign into the recent side. Refine the inverse shares and ceilings with this tighter chart. At the last row 3, let \(q,\eta\) be the pinched radius squared and share. If \(T,H\) are its incoming trace and signed relative coordinate, then
\[
 t_0=\frac{T^2+q H^2\eta}{1+q},\qquad h_0=TH .
\]
Intersect the box with the lower \(t_0\) endpoint, both \(h_0\) endpoints, and the upper compatible \(r\) from \(F(q)\) and the inverse final row-1 gain. Each step uses necessary inequalities for the same predecessor trajectory.

The terminal squared positive arm score after the suffix is \(16r_fC/(A+Dr_f)^2\), with \(A=1+J_f^2\), \(D=1+G_f^2x_f\), and \(C=1+2\sqrt{x_f(1-x_f)}\) at the last pinch. The native quotient check bounds all tag-10 arm forms in absolute value by this arm score before squaring. The center form has absolute value at most 2 by PSD. The direct comparison uses lower \(A,D\), upper \(C\), and the maximum attained at \(A/D\) clipped to the radius interval. The centered comparison evaluates \((2799/1000)^2(A+Dr_f)^2-16r_fC\) at a box center and adds interval first derivatives times the coordinate displacements. It uses the smooth rational score formulas before any PSD clipping. A positive lower margin proves strict safety.

The checker uses an outward grid of spacing \(2^{-41}\) and closed halves. The independently approved increment closes 28,490 leaves in 56,973 boxes across seven trees. Its maximum depth is 64 and its smallest accepted centered margin is one grid unit. [Checker](cover41.cpp)
