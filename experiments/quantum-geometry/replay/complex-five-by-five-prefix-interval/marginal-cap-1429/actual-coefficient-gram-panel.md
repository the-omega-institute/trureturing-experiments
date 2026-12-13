# A coefficient-Gram bound for the R449 diagonal cross term

Assume the adjacent central continuity hypotheses. The complex-linear map
\(P:\mathbb C^5\to M_5(\mathbb C)\) satisfies
\(\|P(v)\|_{\rm op}\le\|v\|_2\), the squared tensor mass satisfies
\(\tau\ge1429/100\), and \(C\) is a fixed least-spread slot, including ties.
Write \(h_s=\|H_s-(\tau/5)I\|_F^2\) for the actual marginal Grams,
\(y^2=4h_C/5\), \(\Delta=h_L+h_R-2h_C\), and put
\(D=P(w)=\operatorname{diag}(\sqrt{x_i})\) in matching singular frames at
a unit vector \(w\). The squares are ordered in \([0,1]\), and
\[
 y\in[147/500,153/500],\quad z\in[11/200,13/200],\quad
 T=\sum_i x_i=1429/500-y+z.
\]
Use \(\delta=2-x_1-x_2\), \(s=x_3+x_4+x_5\) and the remaining R449
notation. [Directional inequality and notation](adjacent-central-continuity.md)

## Refined directional inequality

Let \(p_{ii}=((P(v_\alpha))_{ii})_\alpha\) for an orthonormal basis of
\(w^\perp\), and \(d_i=\sqrt{x_i}\). Write
\[
 a=\sum_{i=1}^2d_i p_{ii},\qquad b=\sum_{i=3}^5d_i p_{ii},\qquad
 H=(2-\delta)\delta .
\]
The mixed leading-to-trailing principal minors in the R449 first-minor
expansion have cross term \(2\Re\langle a,b\rangle\). Because
\(H_C\) is the Gram of the full slices, its column from \(w\) to
\(w^\perp\) has squared norm \(\|a+b\|^2\). This follows by expanding
the Frobenius inner products with \(P(w)=D\), with the possible
conjugation determined by the convention for matrix coordinates.

Put \(m=\tau/5\). The trace of the compression
\(H_{C,\perp}-mI_4\) is \(m-T\). Taking the squared Frobenius norm of
the blocks, and applying trace Cauchy–Schwarz in dimension four, gives
\[
 h_C\ge\tfrac54(T-m)^2+2\|a+b\|^2,\qquad
 \|a+b\|^2\le Q_\tau:=\tfrac58\bigl(y^2-(T-m)^2\bigr)
 \le Q(y,z):=\tfrac58(2yz-z^2).
\]
Here \(m-T\ge y-z\ge229/1000\) by the central guards and mass lower bound.
In particular \(Q_\tau\ge0\) for any actual tensor. The diagonal cap
\(b_{ii}\le1-x_i\) gives \(\|a\|^2\le H\). Consequently
\[
 2\Re\langle a,b\rangle
 =2\Re\langle a,a+b\rangle-2\|a\|^2
 \ge -2\bigl(H+\sqrt{H Q_\tau}\bigr).
\]
The R449 bound comes from \(\|b\|^2\le s(3-s)\). Taking both
estimates, R449 (1) holds with
\[
 \mathcal E^\sharp=6\delta+\delta(\tau-T)+
 2\min\{\sqrt{Hs(3-s)},\,H+\sqrt{H Q_\tau}\}
\]
in place of \(\mathcal E\). The cap and charge calculations of R449
(2)–(3) apply to this inequality. The new estimate uses the coefficient
Gram before estimating the mixed term, at the point where the existing
argument bounded the two diagonal sums individually.

Direct substitution of the exact four-dimensional Haar formula was
rejected. Put \(m'=\tau-T\),
\(W=\sum_i x_i((H_L)_{ii}+(H_R)_{ii})\) and \(Q_0=\|a+b\|^2\).
The mixed term in R449 (4) is
\(G=(T-2)m'-W+2\sum_i x_i^2+Q_0\).
In \(20\mathbb E_{w^\perp}F\), the variable terms involving the direction
are \(2W-2\sum_i x_i^2-2Q_0-T^2\) after retaining \(m'\) and the full Gram
purities separately. This follows from
\(\operatorname{tr}H_{C,\perp}^2=\operatorname{tr}H_C^2-T^2-2Q_0\)
and the physical compressions \(H_L-D^2,H_R-D^2\).
On substitution into (4), \(W\) and \(Q_0\) cancel. The new bound leaves
the nonnegative transverse Haar term available and sharpens the estimate
of \(G\) through a separate block constraint.

## Closed panel

With the same cap, mass, least-spread and latitude assumptions, exclude
\[
 x_2\in[1999/2000,4999/5000],\qquad
 x_4\in[1/25,137/1000],\qquad
 x_5\in[1/50,1/25],\qquad x_1\in[x_2,1],
\]
where \(x_3\) follows from the trace and the singular squares remain
ordered. All endpoints are included, including \(x_1=x_2\), \(x_1=1\)
and the edge \(x_4=x_5=1/25\). The panel lies in the residual row
\(1999/2000\le x_2<9999/10000,\ x_5<1/20\) of the previous cover.
The smallest fifth threshold of the closed tail union is \(37/500>1/25\).
Both adjacent boxes and the first two strips require \(x_2\ge9999/10000\).
The remaining three strips require \(x_5\ge1/20\). In that residual row,
the new complement additionally requires \(x_2>4999/5000\),
\(x_4<1/25\), \(x_5<1/50\), or \(x_5>1/25\). The global trial-14.29
bound remains open. [Closed tail union](closed-tail-union.md)
· [Previous residual](adjacent-central-continuity.md#residual-of-the-combined-cover)

The function \(Q(y,z)\) increases with both \(y\) and \(z\) on these
guards, giving \(Q(y,z)\le7111/320000\). The replay also uses
\(15A_C\le59047/400000\) and \(k=509/500\).
For each closed cell in \(T,x_4,x_5\), evaluate the refined directional
left side using rational enclosures and a fixed \(r,\theta,p\) chosen
within that cell. Bound \(T\) on the enclosing interval
\([2607/1000,2629/1000]\) and \(\delta\le1/1000\). The upper \(x_2\)
endpoint sharpens the lower third-square bound to
\(T_\ell-1-4999/5000-x_{4,h}-x_{5,h}\). The upper third-square
bound is \(T_h-2(1999/2000)-x_{4,\ell}-x_{5,\ell}\).
The monotone root enclosure for the #3707 charge uses its lower
\(\rho\), the upper square root at that argument, and lower costs.
All other enclosures are on the side that lowers the exclusion margin.
The exact replay gives 2,096 closed cells, maximum depth 15 and minimum
margin at least \(1001/100000\) on the \(15A_C\) scale.
The new cross-term bound alone reduces the error by at least \(39/1000\)
over the panel. Indeed \(\delta\in[1/5000,1/1000]\),
\(\sqrt H>.0199\), \(\sqrt H<.045\), \(\sqrt{Q(y,z)}<.15\) and
\(\sqrt{s(3-s)}>1.2\), with the decimal constants interpreted as rationals.

## Comparison at a common numerical direction

At \((y,z,\tau)=(147/500,3/50,1429/100)\) take
\(x=(1999/2000,1999/2000,21/40,2/25,1/50)\).
For the older scalar relaxations take
\[
 (N_3,N_4,N_5)=(87/200,59/20,88/25),\quad
 M=497/1000,\quad n_{12}=0,\quad\Delta=0.
\]
The three #3707 rectangle ceilings, pooled charge for every \(k>1\),
and pooled leading-two comparison admit these masses with the scalar
leading trace \(L=2181/200\). The pooled lower bound is
\(15059316887/1461047650\). The all-radius check uses \(1/k\in[0,1]\)
and 13 closed interval enclosures, with charge slack at least
\(709/100000\) in the interior. The same values satisfy \(M\ge M_*\)
and the original R449 (1) for every \(0\le r\le\theta<x_3\).
For the latter check, set
\(\alpha=\tau-3-2\delta-u-\sum_jN_j-M\in(2,4)\).
The separate function \(r\alpha-2((r-x_4)_++(r-x_5)_+)\) has its
unrestricted maximum at \(r=x_4\). With \(U=u(1-x_3)\), the separate
\(\theta\) function is bounded above by \(x_3 M+U-2\sqrt{x_3 UM}\)
by AM–GM on \(x_3-\theta>0\). This gives an upper bound
\(63967/500000<59047/400000\) on the original left side.
Since the sample satisfies the scalar charge for all \(k\), using any
of those charges through the price bound \(U_p\) cannot exclude this
sample with the original error. The refined inequality excludes the
numerical direction with margin at least \(52147/1000000\) using
\(k=509/500, r=1/8, \theta=3/10, p=(3-T+x_3+r)/c_3^{\rm lower}\).
The comparison is at the level of the stated scalar constraints.
The tensor exclusion uses the actual coefficient Gram for every
direction in the displayed panel. [#3707](https://github.com/the-omega-institute/trureturing-experiments/pull/3707)

## Exact replay

Run from this directory with Python 3.10 or later and assertions enabled.
The replay shares the directed arithmetic and closed bisection with
the adjacent central replay. The leaf digest records each closed cell
with its exact margin and selected \(r,\theta,p\).

    python3 -IBS actual-coefficient-gram-panel.py > actual-coefficient-gram-panel.actual.json
    cmp actual-coefficient-gram-panel.json actual-coefficient-gram-panel.actual.json

The expected stdout SHA-256 is
`5ffb8f850c1038a1fcb7010fef392c129042f68fad2deee71e64ccd5b989676e`.
[Replay](actual-coefficient-gram-panel.py) · [Exact stdout](actual-coefficient-gram-panel.json)
