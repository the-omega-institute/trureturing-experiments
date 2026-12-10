# The fifth spectral prefix of a real flat Gram

Let \(C\) be a real positive semidefinite Gram on \(\mathbb R^5\otimes\mathbb R^5\), with identity quadratic values on all real products. Write \(\lambda_1\ge\cdots\ge\lambda_{25}\) for its raw eigenvalues and \(p_5=\sum_{i=1}^5\lambda_i\). The trace is 25. The bounds below are
\[
 p_5<\frac{19243}{1000},\qquad
 p_5\le\frac{95681}{5019}\quad\text{when }\lambda_1=\lambda_2 .
\]
The trace-one bounds divide both quantities by 25. The proof applies to the real product-flat positive semidefinite class. The octonion Gram has leading eigenvalues \(5,4,4,4,2\), so it attains \(p_5=19\). This leaves a gap to the upper bound. [Frozen octonion spectrum](https://github.com/the-omega-institute/trureturing/pull/42442)

## A singular direction in the leading plane

Factor \(C=G^{\mathsf T}G\), using \(G=\sqrt C\), and set \(A=GG^{\mathsf T}\). Let \(F(x,y)=G(x\otimes y)\) and \(M_w\) be the real matrix with bilinear form \(x^{\mathsf T}M_w y=\langle w,F(x,y)\rangle\). The given product law says \(\|F(x,y)\|=\|x\|\|y\|\). It gives \(\|M_w\|_{\rm op}\le 1\) for unit \(w\).

The determinant of \(M_w\) changes sign when \(w\) changes sign. On the connected unit circle of the top two eigendirections of \(A\), some unit \(w\) gives a singular slice. Orthogonal input changes preserve product flatness and \(A\). By singular value decomposition and permutation assume \(M_w=\operatorname{diag}(d_1,d_2,d_3,d_4,0)\), with \(0\le d_i\le1\). Put
\[
 Q_i=F(e_i,e_i),\quad z_i=Q_i-d_iw,\quad
 a_i=1-d_i^2,\quad a=\max_i a_i,\quad
 \Delta=\sum_{i=1}^4a_i,\quad
 \delta=4-\lambda_2,\quad g=\lambda_1-\lambda_2 .
\]
For the four indexed cells, \(\|z_i\|^2=a_i\). Expanding covariance on the aligned slice gives \(m=\langle w,Aw\rangle=4-\Delta\) and
\(Aw-mw=\sum_i d_i z_i\). In the leading two-plane the squared norm of the latter is \((\lambda_1-m)(m-\lambda_2)=(g-\delta+\Delta)(\delta-\Delta)\). This follows by expanding \(w\) in the two orthonormal eigenvectors and applies also at a tie. In particular \(\Delta\le\delta\).

For each \(i\), triangle and Cauchy–Schwarz give
\[
 d_i\sqrt{a_i}
 \le\sqrt{3(\Delta-a_i)}+\sqrt{g(\delta-\Delta)}
 \le\sqrt{(3+g)(\delta-a_i)}.
\]
The first bound uses the three remaining \(d_j^2\le1\) and the squared residual. Squaring gives \(a_i(4+g-a_i)\le(3+g)\delta\). Hence
\[
 \lambda_1 a=(4+g-\delta)a\le(3+g)\delta .
\]

## The fifth eigenvalue and the symmetric border

The leading five-dimensional output space intersected with \(w^\perp\) has dimension four. Apply the rank-two skew selection to the alternating slice map on that four-dimensional space. There is a unit \(v\) in the space for which the alternating part \(K\) of \(M_v\) has rank at most two. If the slice map has a kernel, a unit vector in that kernel also works. Since \(\|M_v\|_{\rm op}\le1\), its alternating part has operator norm at most one and Frobenius square at most two. The symmetric part is \(S=(M_v+M_v^{\mathsf T})/2\). The two parts are Frobenius-orthogonal, and \(\|M_v\|_{\rm F}^2=\langle v,Av\rangle\ge\lambda_5\). [Rank-two skew selection](https://github.com/the-omega-institute/trureturing/blob/5eda707dd2903f9d491b66e51a09c8b33c798928/D5/S3/LinearAlgebra/Matrix/SkewFiveRankTwo.lean#L251)

Write \(e=e_5\), \(W=e^\perp\), \(H=F(e,e)\), \(b=\|P_W S e\|\), and \(c=\langle v,H\rangle\). For any unit \(x\in W\), set \(U=F(x,e)\), \(V=F(e,x)\), and \(Q=F(x,x)\). Single-factor polarization gives \(U,V\perp H\). Applying it in both factors gives \(\langle U,V\rangle=-\langle Q,H\rangle\). We have \(w\perp H\) and \(\langle w,Q\rangle\ge\sqrt{1-a}\). Bessel on \(w,H\) now gives \(\langle U,V\rangle\le\sqrt a\). In particular \(\|U+V\|^2\le2(1+\sqrt a)\).

When \(b>0\), take \(x=P_WSe/b\), so \(\langle v,U+V\rangle=2b\). Cauchy–Schwarz on \(v-cH\) and \(U+V\) gives \(2b^2\le(1-c^2)(1+\sqrt a)\). The same inequality holds at \(b=0\), so \(2b^2+c^2\le1+\sqrt a\). In an orthonormal eigenbasis \(x_j\) of \(P_W S|_W\) the diagonal readouts satisfy
\[
 \langle v,F(x_j,x_j)\rangle^2
 \le 1-\langle w,F(x_j,x_j)\rangle^2
 \le 2(1-\langle w,F(x_j,x_j)\rangle).
\]
Sum, and use \(1-d_i=a_i/(1+d_i)\le a_i/(1+\sqrt{1-a})\), to bound the compressed symmetric square by \(2\Delta/(1+\sqrt{1-a})\). Adding the border and alternating contributions proves
\[
 \lambda_5\le3+\sqrt a+\frac{2\Delta}{1+\sqrt{1-a}} .
\]

## Exact scalar verification

Use the established spectral estimates \(\lambda_1\le5\), \(\lambda_2\le4\), and \(\lambda_5\le4-2\sqrt{\lambda_1-4}\) for \(\lambda_1\ge4\). Also \(p_5\le\lambda_1+3\lambda_2+\lambda_5\) by ordering. [Lean source](https://github.com/the-omega-institute/trureturing/blob/5eda707dd2903f9d491b66e51a09c8b33c798928/D5/S3/Quantum/Information/GramGeometry/RealFiveByFiveLeadingSpectrum.lean#L520)

Put \(r=\sqrt\delta\). If \(\lambda_1\le4\), ordering gives \(p_5\le19\) for \(r\ge1/2\). For \(r\le1/2\), use \(a\le r^2\) and \(\sqrt{1-a}\ge6/7\) to get \(p_5\le19+r-25r^2/13\le19+13/100\).

If \(\lambda_1>4\), put \(s=\sqrt{\lambda_1-4}\le1\). For \(s\ge1/2\) the inherited fifth estimate gives \(p_5\le20+s^2-2s\le19+1/4\). When \(s\le1/2\) and \(r\ge1/2\), ordering gives \(p_5\le20+s^2-4r^2\le19+1/4\).

In the remaining region, the coupled estimate gives
\(a\le r^2(13+4r^2)/17\). On each interval below the symmetric border correction \(\sqrt a+2\Delta/(1+\sqrt{1-a})\) is bounded by \(H=kr+cr^2\). The replay checks the rational conditions for these comparisons. Since \(H<1\), the crossing at \(s=(1-H)/2\) maximizes \(s^2+\min(3+H,4-2s)\) on \([0,1/2]\). Thus \(p_5\le19+(1+H)^2/4-3r^2\). The same replay bounds this by the quadratic \(19+1/4+kr/2-qr^2\).

| Interval for \(r\) | \(k\) | \(c\) | \(q\) | Maximum \(kr/2-qr^2\) |
|---|---:|---:|---:|---:|
| \([0,1/8]\) | \(22/25\) | \(101/100\) | \(56/25\) | \(121/5600\) |
| \([1/8,1/4]\) | \(53/60\) | \(61/60\) | \(43/20\) | \(83/3840\) |
| \([1/4,1/2]\) | \(91/100\) | \(14/13\) | \(19/10\) | \(-1/200\) |

The largest bound is \(19+1/4+83/3840=74003/3840\).

At a leading tie, \(g=0\), and the coupled estimate gives \(a\le3r^2/(4-r^2)\) for \(r^2<1/5\). At \(r^2\ge1/5\) ordering gives \(p_5\le19\). For \(r\le1/4\), bound \(a\le16r^2/21\) and \(2/(1+\sqrt{1-a})\le81/80\). Then \(p_5-19\le\sqrt{16/21}\,r-(4-81/80)r^2\le320/5019\). For \(1/4\le r\le\sqrt{1/5}\), use \(a\le15r^2/19\), \(\sqrt{15/19}\le8/9\) and the bound \(21/20\) on the same reciprocal. The resulting quadratic \(8r/9-59r^2/20\) decreases on this interval. Its maximum \(109/2880\) is below \(320/5019\). This gives the tied cap \(19+320/5019=95681/5019\).

## The squared-trace improvement

When \(\lambda_1\ge4\), put \(s=\sqrt{\lambda_1-4}\). Align the slice of a unit leading eigendirection with an input diagonal \(D\) whose five entries lie in \([0,1]\). The entries have square sum \(4+s^2\), so each entry is at least \(s\) and \(\operatorname{tr}D\ge4+s\). Indeed \((1+s)(1-d)\le1-d^2\) for each entry \(d\). In an eigenbasis of a symmetric section of the rank-two alternating mate, its symmetric eigenvalues \(b_i\) and the diagonal readouts \(a_i\) of \(D\) satisfy \(a_i^2+b_i^2\le1\). Cauchy–Schwarz gives \(\sum_i b_i^2\le5-(\operatorname{tr} D)^2/5\). The alternating part contributes at most two. Hence \(\lambda_5\le7-(4+s)^2/5\). [Lean candidate](https://github.com/the-omega-institute/trureturing/pull/42657)

The \(\lambda_1\le4\) branch above gives \(p_5\le1913/100\). For \(s\ge9/20\), the squared-trace estimate and \(\lambda_2\le4\) give \(p_5-19\le(4/5)(1-s)^2\le121/500\). For \(s\le9/20\) and \(r\ge1/2\), ordering gives \(p_5-19\le81/400\). It remains to bound the range \(0\le s\le9/20\), \(0\le r\le1/2\).

Use \(H=kr+cr^2\) with the same three pairs \((k,c)\) as above. The tangent to \(7-(4+s)^2/5\) at \(s=21/50\) is \(3+\alpha-\beta s\), where \(\alpha=10441/12500\) and \(\beta=221/125\). For all three intervals, \(H\le\alpha\) and \(z=(\alpha-H)/\beta\) lies in \([0,\beta/2]\). If \(s\le z\), then \(s^2+\lambda_5\le z^2+3+H\) by the border bound. If \(s\ge z\), the same follows from the tangent and the decrease of \(s^2-\beta s\) on \([0,\beta/2]\). Consequently \(p_5-19\le H+z^2-3r^2\). For an interval with right endpoint \(u\), put \(\gamma=1-2\alpha/\beta^2\) and \(q=3-\gamma c-(k+cu)^2/\beta^2\). Then \(H+z^2-3r^2\le\alpha^2/\beta^2+\gamma kr-qr^2\). The replay checks the maximum of each quadratic on its interval. The largest gives \(p_5\le1524728518555351367/79238676490870000<19243/1000\).

The replay also checks a residual obstruction for an aligned slice with \(d_1^2=63/64\), \(d_2=d_3=d_4=1\), and \(Q_2=Q_3=Q_4=w\). This slice gives \(m=255/64\) and squared residual \(63/4096\). Assigning \(w\) to an eigendirection of \(A\) with eigenvalue \(m\) would require the residual to be zero.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-fifth-prefix.py
~~~
