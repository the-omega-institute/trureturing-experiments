# Recovering an absolute shell label from projectively transformed arc readings

Register the octant rays of \(v_n=(1,1,n)\) for nonnegative integers \(n\), with their usual Euclidean inner product. At each neighboring pair measure the short central angle \(\theta_n\) and return an unknown, fixed real projectivity of its cotangent. The same transformation in \(\mathrm{PGL}_2(\mathbb R)\) applies to all measurements and either orientation is allowed. The instrument records a projective point, so an infinite chart value is admissible. The lower shell index and the unit-step traversal direction are initially hidden. Four consecutive arc readings determine the smallest of their four shell indices. Five consecutive readings determine both the smallest index and which direction was traveled. Each number is minimal when there are at least two possible lower indices. The model uses exact relative angles, unit pitch and their shared projective calibration. [Registered octant geometry](chair-contact-shells.md)

## The information in four and five successive arcs

The dot product of \(v_n,v_{n+1}\) equals \(Q_n=n^2+n+2\), and their vector product has components \((1,-1,0)\). Thus \(\cot\theta_n=Q_n/\sqrt2\). Since a positive common scaling is itself a projectivity, use the projective coordinate \([Q_n:1]\). For four distinct readings define
\[
R(a,b,c,d)=\frac{[c,a][d,b]}{[c,b][d,a]}, \qquad [p,q]=p_1q_2-p_2q_1 .
\]
Scaling a homogeneous representative and applying a common invertible matrix to all four points preserve this ratio. Substitution of four consecutive \(Q\)'s gives
\[
r_n=R(Q_n,Q_{n+1},Q_{n+2},Q_{n+3})
  =\frac{(4n+6)(4n+10)}{(2n+4)(6n+12)}
  =\frac43-\frac1{3(n+2)^2}.
\]
The strictly increasing \(r_n\) identifies the lower anchor exactly. Reversing all four arguments preserves the cross-ratio. Any two ordered triples of distinct projective points are related by a unique real projectivity. With the first three mapped, the fourth is fixed by the cross-ratio, since the latter is a fractional linear coordinate on possible fourth points. Hence both directions of the same four-arc window produce identical records for suitable fixed calibrations. Three arcs admit every anchor and both directions by the same triple transitivity.

For five readings take \(R\) on the first four and on the last four. The ordered pair is \((r_n,r_{n+1})\) in the forward direction or \((r_{n+1},r_n)\) in reverse. Its order determines the traversal, and its lesser entry \(r\) yields \(n=(4-3r)^{-1/2}-2\). In the forward record the first arc and starting ray have index \(n\). In the reverse record the first arc has index \(n+4\) and the starting ray has index \(n+5\). Every identified positive index specifies its own von Mangoldt weight. An observer can likewise compute the ordered list of normalized shell arcs \(A_i=\sqrt2\,\theta_i\) from this model after registering the five arcs. Reported colored Chair44 labels are an alternative means of calibration. [Root frame and shell angles](chair-contact-shells.md)

## Resolution in the invariant readout

Suppose \(0\le n\le N\), both directions are possible, and each of the two computed cross-ratios may subsequently incur an independent bounded additive error in the sense of a full error box. Let \(g_n=r_{n+1}-r_n>0\). These gaps strictly decrease by strict convexity of \(t\mapsto t^{-2}\) on \(t>0\). All distinct ordered pairs are separated in the maximum norm by at least \(g_N\), since at least one coordinate differs and the list \(r_0,\ldots,r_{N+1}\) has minimum spacing \(g_N\). At anchor \(N\) the two directions attain this spacing. Nearest-pair decoding therefore succeeds uniformly for errors strictly below
\[
\frac{g_N}{2}=\frac{2N+5}{6(N+2)^2(N+3)^2}\sim\frac1{3N^3}.
\]
At equality the midpoint of the two final codes is compatible with either direction. The bound measures error after the invariant has been computed. In an affine chart a projectivity \(z\mapsto\epsilon z\) can make raw finite readings arbitrarily close as \(\epsilon\downarrow0\), so calibrations without a conditioning bound give zero uniform tolerance in that raw voltage scale.

The ray positions themselves illustrate why observing a relation changes the problem. On their projective line use the axial chart \(v_n\mapsto n\). If only an arbitrary fixed projectivity of this chart is observed, replacing the starting index by \(n+c\) can always be absorbed by a translation of the chart. Every finite record admits that ambiguity at feasible nonnegative starts. The Euclidean angle channel measures the relation of two successive rays and yields the quadratic sequence \(Q_n\). Its four-point invariant varies with the absolute shell index.

Two strict OmegaMath roots replay the constant squared cross-product length and the cleared cross-ratio identity over integers, through 166 declarations with zero axioms. The transitivity argument and the metric resolution proof are given above. The rational checker tests both directions for 256 lower anchors under four projectivities, including an observed point at infinity, and independently enumerates minimum gaps on five finite ranges. [Integer roots](OmegaChairProjective.lean) · [Fresh-kernel replay](ReplayChairProjective.lean) · [Exact finite checks](chair-projective-arcs.py)
