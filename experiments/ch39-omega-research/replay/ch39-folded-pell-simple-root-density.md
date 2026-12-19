# Simple threshold crossings at arbitrarily large Pell depths

Fix the definite-sheet Pell seed \((2,1,1,-2)\), the 64 native addresses,
positive pinching followed by normalized squaring, and the fixed readout
\(B=ZZ+ZX+XZ-XX\). The strength is \(\eta=1-c\), where the same retention
\(c\in[16257/20000,203233/250000]\) is used on every beat. For an accepted
row word choose a positive Bell realization and write \(L_w\) for its score.
Put \(H_w=L_w^2\), \(H_*=196/25\). Let \(U\) be the interior-band strengths
where the maximum accepted depth-tail squared score exceeds \(H_*\).
Depth-tail points are limits of accepted words of unbounded depth at the
specified strength. The all-tags theorem identifies the positive-ratio
profiles in the fixed-strength and joint versions of this tail.
[Native language](ch39-folded-pell-native-language.md) ·
[All-tags guide](ch39-folded-pell-all-tags-closure.md)

**Theorem.** For every open interval meeting \(U\), there is a closed
subinterval \(J\) inside the intersection, a fixed suffix \(b\), and a
parity of \(m\) such that every sufficiently large \(m\) of that parity
admits a word \(w_m=3^n1^mb\) with even \(n\). One strength-independent
native address sequence for \(w_m\) has an ascending and a descending
simple crossing of \(14/5\) in \(J\). Every equality of that word on \(J\)
is simple. The selected accepting tag is 4 for final row 1 and 10 for
final row 2. The conclusion holds above each prescribed depth cutoff.

## Finite guides and differentiation in strength

Write \(x=\log R\), \(z=(s,t,h)\), \(P=R^2/(1+R^2)\). The physical inlet
has \(z=0,\ R=3/4\). A row takes \(x\) to \(y=x+\kappa(z,\eta)\) and
\(z\) to \(F(P,z,\eta)\). Row 3 has \(\kappa=\log c\). Row 1 has
\(\kappa=\log((1+eh)/(1-e))\), where \(e=\eta/(2-\eta)\).
Use the signed rectangle \(|s|\le1/4,\ 0\le t\le M,\ |h|\le M\),
\(M=137/10000\), and the maximum norm with induced matrix norm. The
archived bounds used here are
\[
 \|F_z\|\le\alpha=16/25,\quad \|F_\eta\|,\|F_P\|\le2,\quad
 \|F_x\|\le4R^2,\quad \|\kappa_z\|\le\gamma=11/100,\quad
 |\kappa_\eta|\le5/4.
\]
Each side multiplier is in \([11/10,6/5]\), and each row multiplier is
at least \(4/5\). For row 1 the absolute cap for each component Hessian
entry of \(F\) in \((P,s,t,h,\eta)\), and for
\(\kappa_{\eta h}\) and \(\kappa_{hh}\), is 2. The curvature result gives
the finite guide bound \(\|g_x\|\le w=146/1000\), a depth-independent
bound on \(g_{xx}\), and for nonempty words
\(\partial_x^2\log H_w\le-1/50\) on \(1/2\le R\le2\). Here the guide
starts on \(z=0\) with any real inlet \(x\) and is written \(z=g(x,\eta)\)
at each cut in its own output ratio coordinate. The pure inlet preserves
\(s\ge0\). [Matched recurrence](ch39-folded-pell-fixed-retention.md) ·
[Guide curvature](ch39-folded-pell-profile-curvature.md)

Set \(A=1+\kappa_zg_x\), which belongs to \([49/50,51/50]\). Bounded
increments and positive \(A\) give a smooth increasing bijection of
the log-ratio line at each cut. Differentiating the guide gives
\[
 \widetilde g_y=\frac{F_x+F_zg_x}{A},\qquad
 \widetilde g_\eta=F_\eta+F_zg_\eta
                    -\widetilde g_y(\kappa_\eta+\kappa_zg_\eta).
\]
In the second identity the new ratio is held fixed. The zero inlet
derivative and \(2+(5/4)w+(\alpha+\gamma w)7<7\) give
\(\|g_\eta\|\le7\) at every cut. The log score \(f=\log H\), with
\[
 H(R,z)=\frac{4(1+R)^2}{1+R^2}\frac{1-s^2}{(1+t)^2},
\]
therefore satisfies \(|f_\eta|_{x\ {\rm fixed}}\le266/15<18\).
Along the physical orbit the log-ratio derivative \(v=dx/d\eta\)
instead satisfies \(v_{\rm out}=Av_{\rm in}+\beta\), where
\(\beta=\kappa_\eta+\kappa_zg_\eta\) and \(|\beta|<3\).

At \(P=0\) row 1 has a unique smooth fixed point \(z_*(\eta)\) with
\(\|z_*'\|\le2/(1-\alpha)<6\). Its coordinate \(h_*\) is nonnegative
and nondecreasing in \(e\). On the nonnegative rectangle at \(P=0\),
\(Z=(1-s^2)((1-e)/(1+et))^2\) decreases in each argument, so the
\(s\) update \(2/(1+Z)-1\) increases. The numerator of the \(t\)
update is \(((e+t)/(1+et))^2\), and both nonnegative Möbius factors of
the \(h\) update increase. Iteration from the zero inlet proves the
monotonicity.

Define \(D=-\log c\), \(a_*=\kappa_1(z_*,\eta)\), and
\(\Theta=a_*/D\). With \(h\in[0,M]\) held fixed, set
\(N(e)=\log((1+eh)/(1-e))\) and \(D(e)=\log((1+e)/(1-e))\).
For \(r=N'/D'\) in the \(e\) coordinate,
\(r'=(1-h^2)/(2(1+eh)^2)>1/3\) and \(2\le D'\le3\) on
\([0,1/9]\). Since \(N(0)=D(0)=0\), the derivative of \(N/D\) is
\[
 \frac{D'(e)}{D(e)^2}\int_0^e (r(e)-r(u))D'(u)\,du \ \ge\ 2/27.
\]
The \(h\) partial is nonnegative, \(e_\eta\ge1/2\) and \(D>1/5\), so
\(D\Theta'(\eta)\ge1/135\). For \(\eta_0\in U\), set
\(\lambda=\Theta(\eta_0)>0\) and choose even \(n\) with
\(|n-\lambda m|\le1\). Choose \(J\) about \(\eta_0\) with
\(|\Theta-\lambda|\le1/1000\). For \(m\ge1000\) the per-row drift obeys
\[
 \Delta_m=a_*-(n/m)D,\qquad
 \Delta_m'=D\Theta'+D'(\Theta-n/m)\ge53/10800>1/270 .
\]
Here \(D'\) is in strength and is at most \(5/4\). At the left and
right ends of \(J\), \(\Delta_m\) is eventually bounded strictly
away from zero with negative and positive signs, respectively.

## Uniform weighted error along the prefix

Index the row-1 run by \(j=0,\ldots,m\), with \(j=0\) after \(3^n\).
Fix a side exit bound \(R_m\le K\). With \(q=(10/11)^2\),
\[
 R_j^2\le K^2q^{m-j},\qquad
 \sum_{j<m}R_j^2\le S=K^2q/(1-q).
\]
Write \(W_j=\|g_{j,x}(x_j,\eta)\|\) at the orbit point. In the center
run \(A=1\), \(R=(3/4)c^i\), and the next slope is at most
\(\alpha W+4R^2\). Starting from the global cap \(w\) halfway
through \(3^n\) bounds \(W_0\) by
\[
 w\alpha^{n-\lfloor n/2\rfloor}
 +4(3/4)^2c_{\max}^{2\lfloor n/2\rfloor}/(1-\alpha).
\]
In particular \(mW_0\le1\) eventually, uniformly in strength. In
the side run \(W_{j+1}\le(2/3)W_j+5R_j^2\).
Summing the unrolled recurrence with weights \(m-j\) bounds
the inlet term by \(3mW_0\) and the forcing at \(i\) by
\(15(m-i)R_i^2\). Consequently
\[
 \sum_{j<m}(m-j)W_j\le V=3+15K^2q/(1-q)^2,\qquad
 \sum_{j<m}W_{j+1}\le V+w .
\]
The bound is for slopes evaluated on the orbit. The global bound
\(\|g_{j,x}\|_\infty\le w\) is used separately.

Let \(d_j=\|z_j-z_*\|\) and
\(u_j=\|\partial_\eta g_j(x_j,\eta)-z_*'\|\), with the partial
at fixed ratio. Then \(d_{j+1}\le\alpha d_j+2R_j^2\), \(d_0\le1/2\),
so \(\sum_{j<m}d_j\le T=(1/2+2S)/(1-\alpha)\). In the strength
derivative subtract \(z_*'=F_\eta(0,z_*)+F_z(0,z_*)z_*'\).
Each changed Jacobian entry costs at most \(2(R_j^2+3d_j)\).
There is one strength partial and three state partials multiplied
by coordinates of \(z_*'\) of magnitude below 6. The output-guide
correction costs at most \(3W_{j+1}\). Hence
\[
 \begin{aligned}
 u_{j+1}&\le\alpha u_j+38(R_j^2+3d_j)+3W_{j+1},\\
 \sum_{j<m}u_j&\le E=\frac{13+38(S+3T)+3(V+w)}{1-\alpha}.
 \end{aligned}
\]
The two row-1 \(\kappa\) derivative caps give
\(|B_{1,j}-a_*'|\le\gamma u_j+(2+2\cdot6)d_j\).

Put \(\Pi_i=\prod_{j<i} A_j\), starting at the side inlet.
Since \(|\log A_j|\le2\gamma W_j\), every product and reciprocal
is at most \(Q=\exp(2\gamma V)\). Each reciprocal increment equals
\((1-A_j)/\Pi_{j+1}\). It affects the sum of reciprocal differences
at indices \(j+1,\ldots,m\), giving
\[
 \sum_{i=1}^{m}|\Pi_i^{-1}-1|\le Q\gamma V.
\]
The center-run derivative \(v_0=n(\log c)'\) is exact. Dividing the
affine recurrence by its product and summing gives the uniform error
\[
 \left|\frac{v_m}{\Pi_m}-m\Delta_m'\right|
 \le \gamma E+14T+3Q\gamma V=:C(K).
\]
For fixed suffix \(b\) of length \(k\), write \(X_m\) for the final
log ratio and \(P_m\) for the full word's product of the \(A\)'s.
On \(R_{\rm term}\le2\) take \(K=2(5/4)^k\). The center product is
1 and the suffix Jacobians are in \([49/50,51/50]\). Iterating the
recurrence through the suffix yields, for large \(m\),
\[
 X_m'\ge(49/50)^k Q^{-1}(m/270-C(K))-3k(51/50)^k .
\]
Also \(X_m'/P_m=m\Delta_m'+O(1)\) on every compact interval of
terminal ratios, by the same argument with its upper ratio in
place of 2.

## A strict pin and two finite simple crossings

At \(\eta_0\) take a strict accepted tail profile, and choose
a log ratio \(x_0\) of strict excess in \((-\log2,\log2)\). The disk
bound already places any strict point in this chart. The all-tags
guide matches the profile and any full pure guide with the same last
\(k\) rows to the pure guide of that suffix at \(x_0\). Each comparison
costs at most \(5(7/10)^k\) in squared score. Fix a sufficiently long
suffix \(b\), including the threshold terminal side row. Continuity
of the suffix guide then gives \(f_w(x_0,\eta)-\log H_*\ge\mu>0\)
uniformly for these full guides after shrinking \(J\). A squared-score
margin \(\delta\) gives \(\mu=\delta/8\) because \(H\le8\). The same
matching and continuity for the original admissible profile give
openness of \(U\) and allow \(J\) to lie inside \(U\).
[All-tags matching](ch39-folded-pell-all-tags-closure.md) ·
[Threshold suffix restriction](ch39-folded-pell-periodic-attainment.md)

For even \(n\ge4\) the center run ends at state 14. Row \(1^m\)
leaves state 9 for odd \(m\) and 4 for even \(m\).
Each row of the terminal component exchanges \(\{4,14\}\) with
\(\{9,10\}\). Select the parity so that the last row 1 enters from
\(\{9,10\}\) and ends at 4, or the last row 2 enters from
\(\{4,14\}\) and ends at 10. This retains the whole suffix even
when its source profile belonged to tag 0 or 2. Positive
Bell realization depends only on the row itinerary and native
frame transitions. [Native automaton](ch39-folded-pell-native-language.md)

Until the first hit \(R\ge1\) in the side run inclusive, the boundary
log-ratio prediction \(\log(3/4)+n\log c+j a_*\) has absolute
error at most \(\gamma(1/4+2/(1-q))/(1-\alpha)=10879/3024<4\).
Indeed the pre-hit squares sum to at most \(1/(1-q)\) backward
from the last ratio below 1, and the contraction for \(d_j\)
sums the error in \(\kappa_1-a_*\). The bound \(1/4\) uses the
nonnegative radial coordinate at both the pure orbit and the
boundary fixed point. The left endpoint prediction at \(j=m\)
tends to \(-\infty\) and dominates all earlier predictions, excluding
a hit. At the right endpoint the prediction at \(j=m-d\) tends
to \(+\infty\) for each fixed \(d\), forcing a hit by \(m-d\).
The side growth implies \(R_m\to0\) and \(R_m\to\infty\) at the
two endpoints. The fixed suffix preserves these limits. The disk
bound now gives strict endpoint deficits. Continuity of \(X_m\)
gives an interior hit of \(x_0\) and the corresponding strict excess.
[Two-ended sweep](ch39-folded-pell-unbounded-crossings.md)

At every equality \(H_w=H_*\), the disk bound gives
\(R\in[3/4,4/3]\) by \((4R-3)(3R-4)\le0\). Concavity and
the strict pin give \(|f_{w,x}|\ge\mu/|x-x_0|>\mu/2\),
positive below \(x_0\) and negative above. For large \(m\), the
terminal slope at every equality exceeds \(36/\mu\).
Thus \(d(\log H_w)/d\eta=f_{w,x}X_m'+f_{w,\eta}\) has the strict
sign of \(f_{w,x}\). Squaring the positive readout and taking its
log preserve simplicity and orientation. The two endpoint deficits
and the strict interior excess give both crossings for each word.
As \(m\) can be arbitrarily large on the chosen parity, this proves
the claimed density above every depth cutoff.

## Rescaled slope at a common terminal ratio

On a compact terminal log-ratio interval \(I\) containing
\([-\log2,\log2]\), the fixed suffix bounds \(x_m\), and
\[
 x_m=\xi+m\Delta_m+\sum_{j<m}(\kappa_1(z_j,\eta)-a_*),
 \qquad \left|\sum_{j<m}(\kappa_1-a_*)\right|\le\gamma T ,
\]
where \(\xi=\log R_{\rm in}\). Thus \(m\Delta_m=O(1)\), and the
drift derivative bound and even rounding give \(\eta-\eta_0=O(m^{-1})\).
In particular \(v_m/(m\Pi_m)=d_*+O(m^{-1})\), where
\(d_*=D(\eta_0)\Theta'(\eta_0)>0\). The same estimate holds for
\(X_m'/(mP_m)\). These estimates are uniform for pure inlet log
ratios in any fixed compact interval, by bounding the inlet
contribution with its maximum ratio and its maximum \(|\xi|\).

By the opposite endpoint limits, each level \(x\in I\) occurs on the
physical strength curve. Its derivative is positive at every
occurrence for all sufficiently large \(m\). Each such zero of
\(X_m(\eta)-x\) is isolated, and the zero set is compact and misses
the endpoints. Two consecutive upward crossings would force a
third zero between them. There is therefore a unique smooth inverse
\(\eta_m(x)\) on \(I\).

For each fixed number \(r\) of final side steps, the cut guides of
those steps and of \(b\) share arbitrarily long last-row strings
as \(m\) increases. Matching at common ratio and strength makes
their values uniformly Cauchy. With a common second derivative cap,
a forward difference quotient with step \(\delta\) estimates the
difference of their first derivatives by
\(2\|g-g_{\rm other}\|_\infty/\delta+O(\delta)\) on compact ratio
intervals. This gives locally uniform convergence of \(g_x\).
The cut ratios along \(\eta_m(x)\) converge uniformly by backward
inversion of these finitely many row maps, using bounded increments
and \(A\ge49/50\). Joint continuity of the finite guides and uniform
convergence justify evaluation at \(\eta_m(x)\to\eta_0\).
It follows that the product over these final rows converges
uniformly in \(x\). For all omitted side rows the absolute sum of
\(\log A_j\) is at most \(2\gamma V/r\), by the weights \(m-j\).
Taking \(r\) large gives a uniform limit of the full products,
denoted by \(P_\infty(x)>0\), with a continuous representative.
Thus
\[
 m^{-1}X_m'(\eta_m(x))\ \longrightarrow\ d_* P_\infty(x)
\]
uniformly on \(I\). The fixed terminal ratio and limiting last rows
determine \(P_\infty\), so this slope limit is independent of the
pure inlet on compact inlet intervals. At finite \(m\),
\(\partial_\xi X_m=P_m\) at fixed strength. Consequently the
strength of a fixed terminal level has inlet derivative
\(-P_m/X'_m=-1/(md_*)+O(m^{-2})\). At a finite simple score root the
same leading term follows from implicit differentiation, using
the strength partial bound and \(|f_{w,x}|>\mu/2\).

The matched log score in the \(x\) chart converges in \(C^1\)
to the \(\cdots111b\) profile at \(\eta_0\). The ratio partial
convergence follows from the same guide comparison, and the
additional chain-rule term \(f_{w,\eta}\eta_m'\) tends uniformly
to zero. The itinerary is admissible at the selected terminal
tag since its finite suffixes stabilize along the accepted words.
The limiting score has the pin excess, endpoint deficits at
\(\pm\log2\), and the inherited strict concavity. Its two roots are
nondegenerate by the chord bound. In the strength coordinate centered
at the pin, the change of variables is
\[
 m(\eta_m(x)-\eta_m(x_0)) \ \longrightarrow\
 \int_{x_0}^{x}[d_*P_\infty(u)]^{-1}\,du
\]
in \(C^1\). Its positive derivative preserves nondegeneracy.
An uncentered phase limit at \(\eta_0\) would require control of
even rounding and the bounded drift remainder as well as the inlet
term.

## Exact finite examples

Each open interval below contains a unique simple equality of its
specified word. Derivative brackets enclose \(dH_w/d\eta\) on the
whole corresponding closed interval.

| Tag | Rows | Depth | Ascending strength bracket and derivative | Descending strength bracket and derivative |
| --- | --- | ---: | --- | --- |
| 10 | \(3^{2228}1^{4190}32132\) | 6423 | \((0.18706965070,\ 0.18706965079)\), \([2.561253,\ 2.597882]\) | \((0.18710048652,\ 0.18710048660)\), \([-2.597209,\ -2.564480]\) |
| 4 | \(3^{2038}1^{3767}2^{66}31231\) | 5876 | \((0.18706944470,\ 0.18706944480)\), \([2.192526,\ 2.226586]\) | \((0.18710097161,\ 0.18710097170)\), \([-2.226076,\ -2.195272]\) |

Run the dependency-free Python arithmetic using the neighboring native
language source.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-simple-root-density.py

It propagates rational decimal intervals with outward rounding and
first strength derivatives through the physical recurrence. Opposite
endpoint signs and a derivative interval excluding zero certify each
root. It also certifies the matched profile \(\cdots11132132\) as
strict throughout \([0.187068100,0.187101080]\), containing all four
brackets. The pure suffix guide \(1^{66}32132\) uses inlet
\(R=0.0007583762650,\ z=0\) and its own terminal ratio at each strength.
The replay bounds its strength derivative above by \(-1.6489\) on this
interval using subintervals, and gives the positive lower bound
\(3.0722067361\cdot10^{-8}\) for its upper-end excess. The guide to
profile allowance is at most \(5.0226261\cdot10^{-11}\).
The full density statement follows from the uniform estimates for
arbitrarily large prefixes.

The earlier two-ended sweep proves sign-changing roots, and the
archived 86,867-row tag-10 certificate already gives one simple
descending root. The present port supplies the uniform derivative
argument for both orientations at arbitrary depth in \(U\).
Same-tag density at 0 and 2, density in either tag 4 or 10 throughout
all of \(U\), joint equalities across tags, a uniform depth cutoff across
\(U\), and cofinality or attainment at the global critical strength
remain open here. Hardware use requires verifying common retention
and accounting for readout uncertainty.
