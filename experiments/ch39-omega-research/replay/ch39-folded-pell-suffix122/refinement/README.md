# Rooted suffix 122 through retention 0.819203874918221100

Fix one common retention \(c\) throughout a history from the native seed \((2,1,1,-2)\). Take any finite addressed prefix ending at quotient tag 0, including the empty prefix, and append any addressed realization of the chronological rows \(122\) along \(0\to1\to5\to10\). Every such history satisfies \(|S_{\rm lab}|<2799/1000\) at every \(c\) in the closed band \([0.819160,0.819203874918221100]\). The coefficient chart takes real \(c\). Rational \(c\) gives native integer weights \((\operatorname{den}(c),\operatorname{num}(c))\) for the diagonal and off-diagonal entries, since a positive common scale cancels after the normalized square.

The first-failure infimum over retentions starting at \(0.819160\) lies in
\[
[0.819203874918221100,\ 0.8192038749182213398].
\]
This bracket holds separately for the real coefficient chart and rational native model. Its exact width is \(1199/5000000000000000000=0.0000000000000002398\). The upper endpoint is a rational failure with a 396-beat prefix and three suffix beats. The previous proof's trial through \(0.819203874918221250\) reached its subdivision depth limit.

## Reduction to closed interval covers

The pinned native calculation verifies the Pauli block recurrence coefficientwise and enumerates 64 native gates, 576 cumulative frames, 36,864 addressed transitions and 24 reachable subsets. In each frame exactly one row is diagonal and the other rows have zero diagonal. Pulling the laboratory pinch back through the frame therefore gives the co-moving chart pinch. For positive coefficients \((w,a,b,z)\) at tag 10, the absolute coefficient patterns are \((2,1,1,0),(0,1,1,0),(1,0,0,1)\). The first two forms are bounded by the positive arm sum \(2w+a+b\). The last is bounded by 2 from PSD and the unit Pauli operator norms. The executable enumerates these forms independently and compares the incoming edges at tags \(0,2,3,7,8,13\) to the actual native quotient. [Pinned interval proof](../reachable.md) · [Source pins](base-blobs.txt)

The pinned baseline and the five extension covers tile a single closed interval. Each right endpoint is the next cover's left endpoint.

| Closed retention band | Dyadic grid | Tail limit |
| --- | ---: | ---: |
| \([0.819160,0.819200]\) | Pinned Python certificate | |
| \([0.819200,0.819203862]\) | \(2^{-41}\) | |
| \([0.819203862,0.819203874850]\) | \(2^{-41}\) | |
| \([0.819203874850,0.819203874918220000]\) | \(2^{-57}\) | 14 |
| \([0.819203874918220000,0.819203874918220900]\) | \(2^{-60}\) | 18 |
| \([0.819203874918220900,0.819203874918221100]\) | \(2^{-60}\) | 18 |

The incoming edges of tag 0 force every nonempty prefix to end in \(21\) or \(31\). The empty prefix and \(31,3131,3231\) start from the exact seed and are checked directly. A longer \(31\) prefix has a last row 3 leaving tag 0 or 8. The side entering that tag starts from 2 or 3 for entry into 0, or 3 or 13 for entry into 8. Each time the side starts from 3, its preceding row 3 starts at 0 or 8. This yields six longer \(31\) cases and one \(21\) case. The inherited predecessor inequalities bound each case by undoing the shares and propagating the radius and the signed minus coordinates through the required edges. [Predecessor proof](predecessor.md) · [Predecessor checker](cover41.cpp)

## Correlated trace and relative coordinate

Let \(e=(1-c)/(1+c)\), \(\phi(z)=(e+z)/(1+ez)\), \(F(s)=4s/(1+s)^2\), and \(m(s)=s/(1+s)\). For a side pinch of sign \(\sigma\) with squared radius \(s\) and share \(y\), write \(J=\phi(t)\) and \(G=\phi(\sigma h)\). Its square returns trace coordinate \(T=(1-m(s))J^2+m(s)yG^2\) and signed relative coordinate \(\sigma H\) with \(H=JG\). At a following row 3, the plus weights are \(1,c^2\), so its pinched radius and share are
\[
a=1-y+c^2y,\qquad q=aF(s),\qquad \eta=c^2y/a,\qquad a^{-1}=1-\eta+c^{-2}\eta .
\]
The row-3 square returns \(R_0=F(q)\), \(t_0=(1-m(q))T^2+m(q)H^2\eta\), and \(h_0=\sigma TH\). Setting \(L=J/G\) gives
\[
V=T/H=(1-m(s))L+m(s)y/L,\qquad
t_0/|h_0|=(1-m(q))V+m(q)\eta/V .
\]
For each affine mean, enclose the value by evaluating the endpoints of its mixing interval with the corresponding lower or upper endpoints of the terms. The resulting positive interval \(K\) for \(t_0/|h_0|\) allows intersecting \(t_0\) with \(K|h_0|\) and \(h_0\) with \(\sigma t_0/K\). Both intersections use the same predecessor side pinch. At \(s=21/25\), \(y=2/5\), \(c=0.819203874918220000\), and \(J,G\in[1/10,11/100]\), the independent trace and magnitude intervals admit a corner whose trace is below \(0.000042624345887358755720296630\). The ratio forces its trace above \(0.000059592694894452031689912393\) at that magnitude. The replay verifies this separation with rational arithmetic. [Joint contractor](joint.inc) · [Exact replay data](certificate.json)

Set \(M=3/200\) and \(p=\phi(M)^2\). The checker verifies \(p<M<e\). From \(0\le t\le M\) and \(|h|\le M\), a side square gives \(0\le t\le p\) and \(|h|\le p\) with the sign of that side. A row-3 square after a side bounds both by \(p^2\). Starting from the seed also satisfies these bounds. The pinch gain \(s/R\) is at least
\[
\gamma=\min\{c^2,(1-e)^2/(1+eM)^2\}.
\]
PSD supplies the upper radius 1, and \(F\) increases on \([0,1]\). The outward test \(F((94/100)\gamma)\ge94/100\) gives squared post-square radius \(R\in[94/100,1]\) by induction. These bounds supply the inlet boxes. In particular \(G,J,T>0\). All interval-division lower endpoints are checked positive, and the independent quotient replay measures their minima on the last closed band.

The joint contractor applies to the two \(3231\) tails starting at tag 0 or 8 and ending at tag 0. It undoes the share odds backwards and then intersects the forward radius computed from incoming share with the radius obtained from the same outgoing share used in the square. It propagates the two minus coordinates and applies the ratio cut to any adjacent side and row 3 in the sweep. When these necessary constraints leave a live box, it extends the tail backwards along every incoming edge. A tag-0 inlet can be the seed, which is checked as an additional singleton before requiring a nonempty predecessor. Reaching the tail limit with a live box returns control to closed subdivision of the original box. This recursion and the exhaustive incoming edges cover finite prefixes of arbitrary length.

For the final suffix pinch \((r_f,x_f,J_f,G_f)\), let \(A=1+J_f^2\), \(D=1+G_f^2x_f\), and \(C=1+2\sqrt{x_f(1-x_f)}\). The squared positive arm score is \(16r_f C/(A+Dr_f)^2\). The direct test takes upper \(C\) and positive lower \(A,D\), then maximizes over the radius interval using the derivative sign \(A-Dr_f\). The centered test bounds \((2799/1000)^2(A+Dr_f)^2-16r_f C\) by an outward center value plus interval derivatives times the box displacements. Its gradient covers the whole convex box using the smooth formulas before PSD clipping. Strictly positive lower bounds certify strict safety.

Each accepted leaf either excludes the box by necessary bounds or proves the strict comparison. Every split uses closed halves. For the last band the critical \(3231\) branch with tag-0 inlet visits 31,399 boxes at depth 107 and closes 12,799 leaves with the joint contractor. Its minimum reported top-level centered acceptance is 114 units of \(2^{-60}\) for the squared margin divided by 16. The alternative quotient implementation reproduces the cover and verifies that the smallest interval divisor lower endpoint is \(99669777573183085\) units of \(2^{-60}\). [Cover checker](cover.cpp) · [Alternative quotient implementation](instrument.py)

## Addressed failure and continuity

The 399 fixed address pairs use indices \(0,\ldots,7\) of the sorted signed-quaternion sites. Each cumulative frame is checked against the specified chronological row. The final seven transitions follow tags \(0,3,8,3,0,1,5,10\), and the terminal frame preserves the laboratory Bell operator. Two independent integer-interval implementations rotate, pinch, square, normalize and contract the matrix on grids of scale \(10^{1050}\). At \(c=0.8192038749182213398\) the integer weights are \((5000000000000000000,4096019374591106699)\). The signed score minus the cap lies in
\[
[0.000000000000000000013437673153294359574737665,\
 0.000000000000000000013437673153294359574737666].
\]
The same word has negative excess at \(0.8192038749182213397\), and the audit's original upper endpoint \(0.819203874918221340\) also has a strict positive excess. [Address data](witness.json) · [Outward witness intervals](certificate.json)

For a fixed addressed word the pinch \(Y=cU+(1-c)\operatorname{diag}(U)\) of a rotated trace-one PSD state is trace-one PSD on \(c\in[0,1]\). Its normalized square has denominator \(\operatorname{tr}(Y^2)\ge1/4\) by Cauchy–Schwarz. Hence the final score is continuous in \(c\), and the nearby negative and positive samples enclose a real crossing for this word. The uniform closed-band proof and the strict rational failure give the first-failure bound over all histories in scope.

## Replay

From the extracted archive root or the patched experiments root, use Python 3.10 or later and GCC with C++17, 128-bit integers and UBSan. The launcher writes temporary compiler inputs and binaries in the working directory and verifies each receipt against the pinned digest. The longest stage is the pinned baseline Python cover.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-suffix122/refinement/replay.py
~~~

The baseline also runs independently. To reuse a freshly generated baseline receipt, invoke the launcher with `--baseline-receipt reachable-interval.txt`.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-suffix122/certify_reachable.py > reachable-interval.txt
~~~

The pinned source is experiments #3806 at `195717e155f4abaa7c856dcc9f7b1692f47f3f7d`. The two \(2^{-41}\) covers come from the completed R547 port. The higher-grid checker and joint contractor are the R546 sources reproduced in the R547 independent audit. The audit also supplies the alternative quotient and second laboratory replay. The witness fixture retains the R544 address sequence and chronological prefix. [Replay launcher](replay.py) · [Independent laboratory arithmetic](native_audit.py)

## Extension through retention 0.819203874918221250

Two adjoining closed covers on the \(2^{-61}\) grid, with predecessor horizon 19, extend the strict bound through \(0.819203874918221250\). Both the real chart and the rational native model have first-failure infimum in \([0.819203874918221250,0.8192038749182213398]\), with width \(0.0000000000000000898\). The addressed failure above supplies the upper endpoint.

| Closed retention band | Boxes | Maximum subdivision depth |
| --- | ---: | ---: |
| \([0.819203874918221100,0.819203874918221200]\) | 96,341 | 111 |
| \([0.819203874918221200,0.819203874918221250]\) | 128,077 | 119 |

Both incoming edges at tag 8 are row 2. Its predecessor is tag 3, where the preceding row 3 leaves \(|h|\le p^2\), or tag 13, where the incoming row 1 leaves \(h>0\). In both cases \(-h\le p^2\). For outgoing share \(y\) and row-2 pinched squared radius \(s\), undoing the gain and using \(t\ge0\) and PSD yields
\[
1\ge R_{\mathrm{old}}
\ge s\left[\frac{1-y}{(1-e)^2}+\frac{y}{(1+ep^2)^2}\right].
\]
With \(s\le1\), the increasing function \(F\) gives an upper bound for the tag-8 radius. The contractor intersects this bound with the inlet radius after narrowing the share, using outward interval arithmetic. The endpoint derives from the full closed cover.

Run the same launcher with `--extend-lower-endpoint`. It completes the landed replay and then compiles temporary copies of the pinned C++ inputs with the tag-8 bound added. It checks the two new receipts in ordinary and UBSan builds. [Source transformation](extend_cover.py) · [Exact extension data](extension.json)

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-suffix122/refinement/replay.py --extend-lower-endpoint
~~~
