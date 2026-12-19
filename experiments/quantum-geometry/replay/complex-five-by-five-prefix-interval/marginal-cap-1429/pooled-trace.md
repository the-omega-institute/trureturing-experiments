# Pooled physical marginal trace at trial 14.29

Use the capped trilinear pencil, truncation mass \(\tau\ge1429/100\), and fixed least-spread coefficient slot of the [latitude extension](wide-tail-extension.md). Put \(m=\tau/5\). Let \(H_C,H_L,H_R\) be the three slot marginals and \(h_s=\|H_s-mI\|_F^2\), with \(y^2=4h_C/5\).

For any two physical two-planes, let \(U\) be the sum of the marginal traces over their respective three-dimensional complements. Then
\[
 U\ge 2\tau-12-\frac{40}{3}(3-m)^2+\frac56 y^2.
\]
In particular, at \(y\in[147/500,153/500]\) the lower bound is at least \(4914953/300000>819/50\). Choosing the trailing two-planes in any matching singular frame gives the leading-three trace bound even at zero squares or singular-value ties. On the [closed central latitude box](wide-tail-extension.md), every surviving pencil therefore has \(U>819/50\). The 14.29 trial remains open globally.

## Principal-minor bound in any slot

Fix a physical slot \(s\) and an arbitrary two-plane \(E\) in that slot. A unit vector \(v\) in \(s\) gives a contraction slice \(P_s(v)\) by the trilinear cap. If a choice of coordinates makes this slice conjugate-linear, conjugate the coordinates, including \(E\). This preserves the following trace identities.

Write \(S=P_s(v)^*P_s(v)\), \(T_s(v)=\operatorname{tr}S=v^*H_sv\) and \(F_s(v)=2e_2(S)-4T_s(v)+6\). The eigenvalues of both \(S\) and \(K=I-S\) lie in the unit cube. On the cube \(F_s(v)\ge0\) by multiaffine interpolation, since its value at a vertex with \(j\) ones is \((j-2)(j-3)\). The sum \(e_2(K)\) of its order-two principal minors satisfies \(e_2(K)\ge\operatorname{tr}K-1\). The difference is multiaffine and takes values \((j-1)(j-2)/2\) on vertices. Expanding \(e_2(I-S)\) gives
\[
 F_s(v)-2(T_s(v)-3)=2(e_2(K)-\operatorname{tr}K+1)\ge0.
\]

Let \(q(t)\) be the mean of \(F_s(\sqrt t\,a+\sqrt{1-t}\,b)\) for independent complex Haar unit vectors \(a\in E\) and \(b\in E^\perp\). Homogenize \(F_s\) to bidegree \((2,2)\) on the ambient space. Independent phases remove the terms with unequal holomorphic and antiholomorphic degrees in either block. Thus \(q\) has degree at most two. For a complex Haar unit vector in dimension five, \(t=\|\Pi_Ev\|^2\) has mean \(2/5\) and second moment \(1/5\). The weighted evaluation with mass \(1/10\) at \(1\) and \(9/10\) at \(1/3\) reproduces these two moments and the constant. In particular,
\[
 10\mathbb E_s F_s\ge q(1)\ge \operatorname{tr}(\Pi_EH_s)-6.
\]

## Summing the physical constraints

For distinct slots \(s,j,k\), the complex Haar fourth-moment pairings give
\[
 \mathbb E_s T_s=m,\qquad
 \mathbb E_s T_s^2=\frac{\tau^2+\operatorname{tr}H_s^2}{30},\qquad
 \mathbb E_s\operatorname{tr}S^2=\frac{\operatorname{tr}H_j^2+\operatorname{tr}H_k^2}{30}.
\]
For the last identity the two pairings in the four slice coefficients contract the indices into the two other marginal Gram squares. In particular, for \(s=C\), the cap implies \(\mathbb E_C\operatorname{tr}S^2\le m\), while the two physical Gram squares sum to at least \(10m^2\). Hence \(m\le3\).

Substitute \(2e_2(S)=T_s^2-\operatorname{tr}S^2\) and \(\operatorname{tr}H_s^2=5m^2+h_s\) into the whole-slot mean. This gives
\[
 25\mathbb E_s F_s=\frac{50}{3}(3-m)^2-\frac56(h_j+h_k-h_s).
\]
For the physical slots \(L,R\), the spreads \(h_L,h_R\) cancel when the two inequalities are added. The two plane traces sum to \(2\tau-U\). This gives the stated lower bound on \(U\), increasing in \(m\) on \([1429/500,3]\) and in \(y\ge0\).

The [standard-library replay](pooled-trace.py) checks the cube vertices, quadrature, and endpoint gap \(953/300000\) above \(819/50\). Run from this directory with

    python3 -IBS pooled-trace.py
