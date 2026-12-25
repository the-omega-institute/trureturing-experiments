# Which metric remains hidden after projective shell registration?

Let a straight shell column have axial pitch \(h>0\), a fixed transverse displacement \(p\ne0\), and axial heights \(h(s+j)\) relative to the common ray origin, where \(s\ge0\). The normalized transverse radius is \(d=\|p\|/h>0\). Scaling all vectors by \(1/h\), the neighboring directions are represented in a Euclidean plane by \((d,s+j)\), \((d,s+j+1)\). The unknown detector applies one fixed real projectivity to each measured angle's cotangent. Cross-ratios recover the dimensionless starting height from these records. All possible positive normalized radii belong to the same observation fiber. Two independent, metrically calibrated cotangents at distinct registered arc indices recover the radius. [Projective registration of shell angles](chair-projective-arcs.md)

For lower endpoint \(u=s+j\), put \(a(u)=u(u+1)\). Dot and wedge give
\[
C_d(u)=\cot\theta^{d}(u)=\frac{a(u)+d^2}{d},\qquad
\theta^{d}(u)=\int_u^{u+1}\frac{d}{t^2+d^2}\,dt .
\]
Given another positive radius \(e\), the complete cotangent stream for \(e\) equals the affine transform \(C_e=(d/e)C_d+(e^2-d^2)/e\) of the same stream for \(d\). An unknown projectivity can absorb this transformation. Conversely the four-point formula \(r(u)=4/3-1/(3(u+2)^2)\) is strictly increasing on \(u\ge0\). With five consecutive arcs the ordering of successive ratios recovers the traversal direction. Thus an exact oriented stream determines the lower dimensionless height, and for each such height the entire set of positive radii is compatible. A common spatial rotation or a change of length units leaves these normalized calculations invariant.

## Metric information in one or two genuine angles

Suppose an additional sensor gives the actual cotangent \(c=C_d(u)\) at a known index. Its positive-radius equation is \(d^2-cd+a(u)=0\). For \(u>0\) the possible radii are \(d\) and \(a(u)/d\), merging when \(d^2=a(u)\). At \(u=0\) the one positive solution is \(c\). For example \(u=2\) yields the same actual cotangent five at radii two and three. At \(u=3\) they give eight and seven respectively. More generally, for distinct registered \(u,v\ge0\),
\[
d=\frac{a(v)-a(u)}{C_d(v)-C_d(u)}.
\]
A second genuine metric angle breaks the reciprocal-radius ambiguity. The exact OmegaMath integer model proves the two branches and the uniqueness from any two distinct registered products after clearing denominators. Its two roots replay through 192 declarations with zero axioms. The real positive-radius argument uses the same factorization \((e-d)(a-de)\) over the reals. [Exact classification](OmegaChairRadius.lean) · [Replay](ReplayChairRadius.lean)

## The prime tail retains a smaller metric difference

Use the integer heights \(u=n\) and keep \(n\equiv1\bmod8\) with weights \(\Lambda(n)\). The native Chair44 experiment supplies this progression at its original fixed radius \(\sqrt2\). At other radii the following comparison uses explicitly assigned progression marks. It makes no assertion about native Chair44 cell labels on other columns. Define the radius-normalized tail
\[
P_d(x)=\sum_{n>x,\,n\equiv1\bmod8}\Lambda(n)\frac{\theta^d(n)}d.
\]
For \(d,e>0\),
\[
P_d(x)-P_e(x)=\frac{e^2-d^2}{12x^3}+o_{d,e}(x^{-3}).
\]
Indeed the integrand difference equals \((e^2-d^2)/((t^2+d^2)(t^2+e^2))\). Its integral from \(n\) to \(n+1\) is \((e^2-d^2)n^{-4}+O_{d,e}(n^{-5})\). The unconditional prime number theorem in the fixed progression and partial summation give \(\sum_{n>x,\,n\equiv1(8)}\Lambda(n)n^{-4}\sim1/(12x^3)\). The weighted remainder contributes \(O_{d,e}(x^{-4})\) by Chebyshev. Writing \(D P(x)=P(x)-3P(2x)+2P(4x)\) for the adjacent finite-window contrast yields
\[
(D P_d)(x)-(D P_e)(x)=\frac{7(e^2-d^2)}{128x^3}+o_{d,e}(x^{-3}).
\]
The multiplier on \(x^{-3}\) is \(1-3/8+2/64=21/32\). Since the Chair44 reference tail using \(A_n=\sqrt2\,\theta^{\sqrt2}(n)\) equals \(2P_{\sqrt2}(x)\), each \(P_d\) has main term \(1/(4x)\) and the same two individual one-sided \(x^{-3/2}\log^2(2x)\) critical-line tests after centering. The measured normalized tails carry the displayed third-order radius difference even though the projective angle records can agree exactly. [Arithmetic criterion and weights](https://github.com/the-omega-institute/trureturing-experiments/blob/b1927cf4950bb3652204d45cecdfdd9ddb225e4e/experiments/ch39-omega-research/replay/native-axis-order/chair-column-characters.md) · [Finite-window observable](https://github.com/the-omega-institute/trureturing-experiments/blob/c84fb82f8f997b347a848a2ab3a6ac0d2efcfb47/experiments/ch39-omega-research/replay/native-axis-order/chair-dyadic-contrast.md)
