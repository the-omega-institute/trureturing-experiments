# Strength monotonicity for the Pell threshold tail

Use the definite-sheet Pell seed \((2,1,1,-2)\), the 64 native J.5
addresses, normalized squaring after pinching and the fixed sheet-blind Bell
readout. Each history uses a common retention \(c=1-\eta\) in the closed band
\(C=[16257/20000,203233/250000]\). The accepting tags are \(0,2,4,10\).
Write \(R=v/u>0\), \(x=\log R\), \(e=(1-c)/(1+c)=\eta/(2-\eta)\) and
\(z=(s,t,h)\). Use the signed auxiliary box
\(\mathcal D=[-1/4,1/4]\times[0,M]\times[-M,M]\), where \(M=137/10000\).
A guide starts with \(z=0\) at a variable positive inlet ratio. The squared
positive Bell-arm score is
\[
 H(R,z)=\frac{4(1+R)^2(1-s^2)}{(1+R^2)(1+t)^2}.
\]
[Native language](ch39-folded-pell-native-language.md) ·
[Signed box and row map](ch39-folded-pell-fixed-retention.md#recurrence-and-terminal-matching)

## Derivatives at matched ratio

Write a guide as a transverse graph \(z(e,x)\). One row gives
\(x'=x+\log F(e,z)\) and \(z'=T(e,x,z)\), using the row multiplier \(F\)
and transverse map \(T\). On the right of the following identities, each
derivative holds the other input variable fixed and differentiates through
the input graph:
\[
 z'_{x'}=\frac{\partial_x T}{1+\partial_x\log F},
 \qquad
 z'_e\big|_{x'}=\partial_e T-z'_{x'}\,\partial_e\log F .
\]
For \(p=R^2/(1+R^2)\), these input derivatives use \(p_x=2p(1-p)\) and
\(p_e|_x=0\). Along a fixed native word, the terminal ratio varies with
strength and its motion contributes an additional score derivative term.

The rational ratio audit establishes the absolute \(x\)-derivative caps
\((23/100,9/500,1/200)\) by induction from zero. In the row notation of
the signed-box proof, differentiate \(Z,Y\) and the two Möbius factors.
The radial derivative is bounded by \(2|Z'|/(1+Z)^2\), where \(Z'\)
denotes its derivative at fixed \(e\) with respect to input \(x\).
The side-row ratio speed is at least \(1-(11/100)(1/200)>0\) and the
row-3 speed is one. The ratio displacement in \(x\) is bounded, so the
map is onto and has a smooth inverse. For the \(t\) numerator
\(J^2+G^2Y\), the derivative bound uses
\(2|JJ'|+2|GG'|Y+G^2|Y'|\). The product \(JG\) gives the \(h\) bound.

The same audit localizes every side-ending guide maximizer to
\([5/6,6/5]\). The disk bound gives \(H\le36/5\) outside \([1/2,2]\), while
\(H(1,z)\ge(15/2)/(1+M)^2>36/5\). On \([1/2,5/6]\), the ratio-only
log-score derivative
\(\phi(R)=2R(1-R)/[(1+R)(1+R^2)]\) is at least \(\phi(5/6)\).
Indeed, subtracting \(\phi(5/6)\) gives numerator
\((5-6R)(10R^2+242R-12)\) over \(671(1+R)(1+R^2)\).
The reciprocal identity \(\phi(1/R)=-\phi(R)\) handles the upper
interval. The side-row transverse correction is smaller than
\(\phi(5/6)\) by a uniform strict margin.

An outward integer-grid certificate bounds the absolute \(e\)-derivatives
at fixed \(x\) by \((37/10,3/5,1/2)\), also by induction from zero. Each
row is checked on a closed \(32\times32\) cover of
\((s,p)\in[-1/4,1/4]\times[0,1]\) with the full \(t,h,e\) ranges.
The first identity bounds the output \(x'\) derivative used in the second
one. Every output \(e\)-derivative bound is strictly within its cap.
The mirror exchanges rows 1 and 2 and sends \(h\) to \(-h\), preserving
\(R,s,t\) and \(H\).

## Strict decay on the two terminal cylinders

For the chronological suffix 132 the ratio multiplier through the three
rows is \((1+e h_0)(1-e h_2)/(1-e^2)\), where \(h_0\) and \(h_2\) are
the signed coordinates at the two side-row inlets. The same bounds hold
under the mirror for 231. A terminal ratio in \([5/6,6/5]\) therefore
requires an inlet ratio in \([79/100,61/50]\). Propagate a closed
\(64\times64\) cover in inlet \(s,R\), carrying the full remaining state
and derivative ranges. Clip intermediate enclosures by the signed box
and the verified derivative caps. Discard a cell only when its terminal
ratio enclosure is strictly disjoint from \([5/6,6/5]\).

For 132 there are 3,584 remaining cells. The mirror gives the same bound
for 231. At matched terminal ratio the log squared score derivative is
\[
 -\frac{2s\,s_e}{1-s^2}-\frac{2t_e}{1+t}.
\]
Its certified enclosure has endpoints
\(-4210358683727946/10^{16}\) and \(-4025604056088360/10^{16}\), strictly
inside \((-43/100,-2/5)\).

The all-tag profile theorem gives uniform matched-guide convergence,
with squared-score error at most \(5(7/10)^n\) for the last \(n\) rows.
The score has a shared positive lower bound on compact positive ratio
intervals, so the log scores also converge uniformly there. Integrate
the strength bound on finite guides before taking the limit. For each
admissible profile in either cylinder and every \(R\in[5/6,6/5]\),
\[
 \log H(e_2,R)\le\log H(e_1,R)-(2/5)(e_2-e_1)
 \qquad(e_2\ge e_1).
\]
Integrating the strict ratio slope margins before passage to the limit
also retains the guide maximizer window for the profiles. The two
accepting cylinders and this ratio interval form a common compact
domain independent of strength. Joint profile continuity gives a
continuous maximum \(M_{\rm res}(\eta)\) over that domain. Taking maxima
preserves the integrated inequality. Since
\(de/d\eta=2/(2-\eta)^2>0\), the restricted envelope strictly decreases
with strength. [All-tag closure and matched scores](ch39-folded-pell-all-tags-closure.md#suffix-profiles-and-a-finite-depth-score-envelope)

## Endpoint implications

Put \(B_*=196/25\), the squared threshold. Axis limits are subthreshold.
The strict structural exclusion margins hold on the closed comparison
band, including positive depth-tail limits. A threshold-reaching tail
has suffix 132 at tag 2 or 10, or 231 at tag 0 or 4. The full tail
maximum and \(M_{\rm res}\) therefore have the same signs relative to
\(B_*\). The native unbounded-depth witnesses give a strict tail excess
at a strength in \([0.18710108,0.18710108001]\) by positive joint
compactness and the fixed-strength profile theorem. The strict revised
ceiling comparisons give a deficit on the closed tail at
\(467799/2500000\). Thus the full tail has a unique envelope threshold
\(\eta_T\) in the comparison band.
[Unbounded-depth witnesses](ch39-folded-pell-unbounded-crossings.md) ·
[Revised ceiling](ch39-folded-pell-threshold.md#revised-uniform-ceiling)

Let \(\eta_{\sup}\) be the global supremum of strict finite excess
strengths. A strict tail excess gives a finite strict excess by
fixed-strength approximation, and that finite word stays strict at
some slightly greater strength by continuity. Thus
\(\eta_T\le\eta_{\sup}\). On the comparison band the supremum over
nonempty accepted words is continuous. It is uniformly approximated
by the maximum of the full tail and the finitely many words of depth
below \(n\), with error at most \(5(7/10)^n\). The strict tail deficit
and the strict finite ceiling at \(467799/2500000\) give a neighborhood
without excess there. The ceiling at higher strengths and the lower
strict witness consequently place \(\eta_{\sup}\) in the interior of
the comparison band. Its nonempty supremum equals \(B_*\) by continuity.

If \(\eta_T=\eta_{\sup}\), strict tail strengths are cofinal below the
endpoint. Apply the native prefix sweep in disjoint subintervals of
this strict-tail region tending to \(\eta_{\sup}\). The proof of the native prefix sweep supplies this local construction.
[Simple threshold crossings](https://github.com/the-omega-institute/trureturing-experiments/pull/3779) At a strict-tail
strength and in any sufficiently small neighborhood of it, it gives
one accepted word of arbitrarily large depth with strict deficit at
two bracket endpoints and strict excess between them. The rightmost
strict-excess endpoint inside the bracket is a descending
sign-changing crossing. Conversely, a sequence of finite threshold ties
with depths tending to infinity and strengths tending to
\(\eta_{\sup}\) forces a tail tie. The matched error tends to zero and
the full tail is continuous. A strict tail excess at
\(\eta_{\sup}\) would give a strict finite word that survives at a
higher strength.

If \(\eta_T<\eta_{\sup}\), continuity and the uniform matching error
bound the depths of all threshold-reaching nonempty words on a
neighborhood of \(\eta_{\sup}\). A member of this finite family has
strict excess along a sequence approaching \(\eta_{\sup}\) from below.
For a positive native lift its threshold sign is the sign of
\(5(2X+A+B)-14D\) in the homogeneous Pauli numerators
\((X,A,B,Z)\) and positive denominator \(D\). Each is a polynomial
in \(c\). At \(c=0\) the first row leaves support in a single side
coordinate or in \((X,Z)\). That support is preserved thereafter and
the Bell score is at most 2. Hence this polynomial is nonzero for
every nonempty word. Isolation of its roots gives a descending
sign-changing active crossing for the selected word at
\(\eta_{\sup}\). Equality of the two strengths, and finite active
attainment in the equality case, remain open.
[Native score recurrence](ch39-folded-pell-native-language.md#exact-bell-scores)

## Conditional depth cutoff above the tail threshold

Let an accepted word of depth \(n\ge3\) reach the squared threshold at
\(\eta>\eta_T\) in the comparison band. The structural restriction
forces suffix 132 or 231. All-tag closure extends the whole word at
its exact tag, and the word-to-profile error at its actual terminal
ratio is at most \(E_n=5(7/10)^n\). The profile score is at most
\(M_{\rm res}(\eta)\) even when the word's ratio lies outside the
maximizer window. Writing \(e_T=e(\eta_T)\) gives
\[
 B_*\le B_*\exp(-(2/5)(e-e_T))+E_n .
\]
Since \(0<E_n<B_*\), this implies
\(e-e_T\le(5/2)[-\log(1-E_n/B_*)]\).
Use \(de/d\eta\ge1/2\) and
\(-\log(1-u)\le u/(1-u)\) for \(0\le u<1\) to obtain
\[
 \eta-\eta_T\le\frac{5E_n}{B_*-E_n}.
\]
The right-hand side decreases with \(n\). A certified separation
\(\eta-\eta_T\ge10^{-16}\) excludes all depths \(n\ge107\).
A certified separation of at least \(10^{-20}\) excludes all depths
\(n\ge133\). These examples check strict rational comparisons and
assume the stated separation.

## Replay

Run these commands from the experiments repository root with Python assertions enabled.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-ratio-envelope.py
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-retention-slope.py
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-retention-slope.py --cutoffs
~~~

The second replay loads the adjacent profile-curvature module for the
fixed-grid intervals, jets and closed-cover operations. Its curvature
and narrow optimizer bracket concern variation in \(x\) at fixed
retention. The strength proof uses its own matched \(e\)-derivative
bounds and the coarser ratio audit.
[Profile curvature](ch39-folded-pell-profile-curvature.md)
