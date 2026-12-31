# Simultaneous native Hopf matching on rational planes

For a fixed rational observation plane, exact matching on **every** unit axis is decided by a finite rational convex-hull test. If that test fails, the optimal relative error is of order $`H^{-4}`$ at full integer height $`H`$. The lower bound applies to every original guarded table. The existing fixed table attains the rate at every sufficiently large budget. The same stationary law serves the whole plane and all 23 lags. The arithmetic signed target is preserved exactly.

Use the [original observation model][orientations]. Ordered rows apply the identity or $`G(V)=\ell V\bar r`$, with $`\ell=(1+\alpha)/2`$, $`r=(1+\sigma)/2`$, $`\alpha,\sigma\in\{-1,1\}^3`$ imaginary, followed by a **positive rational** scale. The first integral output fires. Supported full integer states have first-return period at most 41. Conditional on an orbit the phase is uniform. Normalize the signed state as $`x=V/\|V\|`$ and observe $`H_u(x)=xu\bar x`$. At every origin and lag $`s=1,\ldots,23`$, require the actual signed representatives to be shortest: $`\langle x_t,x_{t+s}\rangle\ge0`$. Height bounds the Euclidean norm of every supported full integer state, including its multiplicative phase tag.

Fix $`T\in\mathcal I=[0.059999999,0.060000001]`$ and the exact signed targets

~~~math
d_s(T)=1-K(sT/41)/K(0),\qquad 1\le s\le23.
~~~

Here $`K`$ is the [pinned local kernel][kernel-definition], with $`K(0)>0`$. The local formula applies since $`23T/41<1/20<\log2`$. The [pinned mask certificate][masks-proof] represents these targets by 23 positive binary-mask probabilities and a positive hold probability throughout $`\mathcal I`$. The binary-mask periods are at most 41 and sum to 710. In particular $`d_1(T)>0`$. Write $`d_s^u`$ for the expected Hopf deficit. For a plane $`P=m^\perp`$, $`0\ne m\in\mathbb Z^3`$, let $`E_P(H,T)`$ be the infimum of

~~~math
\sup_{u\in P,\ \|u\|=1}\ \max_{s:d_s(T)>0}
 \left|d_s^u/d_s(T)-1\right|
~~~

over original tables and laws at height at most $`H`$ realizing **all** these signed targets. The infimum of an empty feasible set is $`+\infty`$. Let $`E_P^{\rm fixed}`$ restrict this infimum to the [existing 2,841-row table][height].

**Theorem.** Set $`N=\|m\|^2`$, $`\Pi_P=I-mm^{\mathsf T}/N`$, and

~~~math
W(P)=\{w\in\mathbb Q^3:\ \|w\|=1,\ m\cdot w=0,
                    \ \sigma\cdot w=-1\text{ for some }\sigma\in\{-1,1\}^3\}.
~~~

Exact simultaneous matching is possible if and only if

~~~math
\frac{\Pi_P}{2}\in C(P):=\mathop{\rm conv}\{ww^{\mathsf T}:w\in W(P)\}. \tag{1}
~~~

If (1) holds, one finite-height law on the fixed rows works at each span, with a height bound independent of span. If (1) fails, there are $`c_P,C_P>0`$ and $`H_P<\infty`$, independent of $`T`$, such that

~~~math
\frac{c_P}{H^4}\le E_P(H,T)\le E_P^{\rm fixed}(H,T)
                   \le\frac{C_P}{H^4}
\quad(T\in\mathcal I,\ H\ge H_P). \tag{2}
~~~

The lower bound holds already at lag one, for arbitrary numbers of original rows and arbitrary positive rational scales, and holds for all $`H\ge1`$. Thus the sharp height order at tolerance $`\varepsilon`$ is $`\varepsilon^{-1/4}`$. The constants and height threshold depend on the fixed plane.

For $`m=(1,3,4)`$, $`W(P)=\{\pm v,\pm w\}`$, where

~~~math
v=(2,-2,1)/3,\qquad w=(6,2,-3)/7,\qquad v\cdot w=5/21.
~~~

The least whole-plane relative error among these contact mixtures is $`5/21`$, so the convex hull excludes $`\Pi_P/2`$. To see what a selected pair can achieve, put $`e=(m\times v)/\sqrt{26}`$ and $`a=(v+e)/\sqrt2`$, $`b=(v-e)/\sqrt2`$. These are orthonormal axes in $`P`$, and the single direction $`v`$ has squared projection $`1/2`$ on both. One launch therefore matches this selected pair exactly at every lag.

## Finite contact test

For each of the eight sign triples compute $`h=\sigma\cdot m`$,
$`a=\sigma-hm/N`$, and $`D=2N-h^2`$. If $`a=0`$, there is no contact, since $`\sigma\cdot w=0`$ on $`P`$. If $`D<0`$, there is again no contact. Otherwise the real contacts are

~~~math
w_\pm=\frac{-a\ \pm\ \sqrt D\,(m\times\sigma)/N}{\|a\|^2}. \tag{3}
~~~

Indeed the component along $`a`$ must be $`-a/\|a\|^2`$, and the remaining component is along $`m\times\sigma`$. Imposing unit norm gives (3). Here $`\|a\|^2=(3N-h^2)/N\ge1`$, so its denominator is nonzero. At $`D=0`$ the two contacts coincide and are rational. At $`D>0`$ they are rational exactly when $`D`$ is an integer square. The nonzero vector $`m\times\sigma`$ gives a coordinate with a nonzero radical coefficient. Deduplicate the resulting rational points, or just their moments. This enumerates $`W(P)`$ completely, including empty and tangent cases. There are at most 16 points and eight projective directions.

All matrices in (1) are rational. Solve the six symmetric-entry equations with nonnegative weights summing to one. Since their restriction to $`P`$ has trace one, their affine dimension is at most two, so testing subsets of at most three moments suffices. This is a directly calculable rational feasibility test. The convention for the convex hull of the empty set is empty.

## Exactness and the original rows

For any shortest pair write $`\bar x y=c+z`$, with $`0\le c\le1`$ and $`\|z\|^2=1-c^2`$. Quaternion conjugation gives

~~~math
1-\langle H_u(x),H_u(y)\rangle=2(1-c^2-(u\cdot z)^2).
~~~

For an orthonormal basis of $`P`$ and unit normal $`n=m/\sqrt N`$, the mean Hopf deficit minus the signed deficit is

~~~math
g=c(1-c)+(n\cdot z)^2\ge0. \tag{4}
~~~

At an adjacent nonconstant step, positivity of the row scale gives $`y=Gx`$. Thus

~~~math
c+z=\frac{\bar V G(V)}{\|V\|^2},\qquad
z\cdot\sigma=c-1,\qquad 2G\text{ is integral}. \tag{5}
~~~

The middle identity follows by taking scalar parts of $`(c+z)r=\bar x\ell x`$. The intercept on the half-turn class $`c=0`$ is $`-1`$. An identity row gives $`c=1`$ and no signed deficit.

If every axis matches exactly, use any orthonormal basis in (4). Its expectation is zero, so $`c\in\{0,1\}`$ and $`n\cdot z=0`$ almost surely. Reweight the adjacent-pair probability by $`(1-c)/d_1`$. This is a probability measure because $`d_1>0`$. Its support is in $`c=0`$. Formula (5) makes $`z`$ rational and places it in $`W(P)`$. For every unit $`u\in P`$, exactness now says $`2(1-\mathbb E(u\cdot z)^2)=1`$. Polarization yields $`\mathbb E zz^{\mathsf T}=\Pi_P/2`$, proving necessity of (1).

For sufficiency, use at most three contacts in (1). After replacing $`(w,\sigma)`$ by $`(-w,-\sigma)`$ if needed, every moment uses a sign triple of coordinate product $`+1`$. The fixed rows use

~~~math
X_0=j,\quad Y_0=\sigma_1k,\quad w_0=-\sigma_1i,\quad
z=A+B\sigma,\quad X=X_0z,\quad Y=Y_0z,
\qquad w(A,B)=\bar z w_0z/(A^2+3B^2). \tag{6}
~~~

The nonzero real pairs $`(A,B)`$, modulo scalar multiplication, parametrize the entire circle $`w\cdot\sigma=-1`$ by rotation about $`\sigma`$. Every rational contact admits rational, hence primitive integer, parameters: $`w_0z=zw`$ is a homogeneous rational linear system in $`A,B`$ with a nonzero real solution, hence a nonzero rational solution. This also covers $`A=0`$ or $`B=0`$.

The [fixed-table guard proof][height] applies to **every** such primitive pair. Its distinct odd prime phase tags $`q\equiv2\pmod3`$ do not divide $`A^2+3B^2`$. If they did, either both parameters would be divisible by $`q`$, or $`-3`$ would be a square modulo $`q`$, producing an element of order three in $`\mathbb F_q^\times`$, impossible for $`q\equiv2\pmod3`$. For an earlier foreign row, its denominator prime divides neither numerator tag nor all coordinates of the doubled letter image, whose squared norm is $`4(A^2+3B^2)`$. Thus it fails integrality. The designated row passes and the final hold causes no interference. Distinct phase tags give distinct states. The full-state first return is the designated mask period, even if a binary word has a smaller untagged period. The hold state has norm one and passes no addressed row. Multiple launches can reuse the same addresses.

In each of the 23 masks use the **same** contact probabilities from (1), and multiply its pinned signed-mask probability by them. The original mask probabilities are $`6/5`$ times those in the joint signed/Hopf certificate. The joint mixture across launch families had a mean signed deficit of $`6/5`$ at a mismatch. Equation (6) contributes one unit at a mismatch, so the rescaling preserves the signed target. The predecessor interval certificate bounds the rescaled total mass by $`9/10`$. Put the rest on the hold. At a mismatch the two payloads in (6) are orthogonal and have equal norm, and

~~~math
d_s^u=2d_s(1-u^{\mathsf T}Mu),\qquad
M=\mathbb E ww^{\mathsf T}. \tag{7}
~~~

Matches have zero deficit. Equation (1) proves exactness for all axes and all lags with one law. The finitely many integer launches have a finite maximum full-state height independent of span. All row scales stay fixed and positive.

The period bound also explains the binary structure of any exact law, as in [the orientation classification][orientations]. Every unordered pair of phases is tested in one order because its smaller circular separation is at most 20. Equation (4) forces distinct signed values to have relative imaginary units in $`P`$. Three distinct values would give orthogonal units $`u,v\in P`$ and a third relative unit with imaginary part $`-u\times v`$ perpendicular to $`P`$, a contradiction. This uses the actual signed states, without changing signs at different lags. The necessity argument above needs only the adjacent lag.

## Lower bound over all original tables

Let $`\varepsilon`$ be the maximum whole-plane relative error of any admissible law at height $`H\ge1`$. Reweight adjacent pairs by $`(1-c)/d_1`$ as above. The $`c=1`$ pairs have zero weight. For $`c<1`$ put $`p=z/\sqrt{1-c^2}`$. Under this measure, the relative Hopf deficit and mean excess satisfy

~~~math
f_u(c,p)=2(1+c)(1-(u\cdot p)^2)\in[0,4],\qquad
\mathbb E\{c+(1+c)(n\cdot p)^2\}\le\varepsilon. \tag{8}
~~~

The last inequality follows by averaging the errors on any orthonormal basis of $`P`$ and using (4). It is nonnegative.

Write $`R=\|V\|^2\le H^2`$. By (5), $`2R(c+z)`$ has integer coordinates. Consequently $`c>0`$ implies $`c\ge1/(2H^2)`$. At $`c=0`$, either $`m\cdot z=0`$, giving a rational contact, or

~~~math
(n\cdot z)^2\ge\frac1{4NR^2}\ge\frac1{4NH^4}.
~~~

Thus the reweighted mass $`\delta`$ outside the exact rational-contact class satisfies

~~~math
\delta\le 2H^2\varepsilon+4NH^4\varepsilon
        \le6NH^4\varepsilon. \tag{9}
~~~

This includes arbitrary nonbinary histories, all positive scales, and all original factor pairs. Inequality (9) uses only the adjacent lag.

If $`W(P)=\varnothing`$, $`\delta=1`$, so take $`c_P=1/(6N)`$. Otherwise, when (1) fails, compactness gives the positive, finitely calculable gap

~~~math
\kappa=\min_{M\in C(P)}\|M-\Pi_P/2\|_{\rm op}>0,\qquad \kappa\le1/2.
~~~

If $`\delta<1`$, condition on the contact class to obtain $`M\in C(P)`$. For each axis, (8) and $`|f_u-1|\le3`$ imply
$`(1-\delta)|1-2u^{\mathsf T}Mu|\le\varepsilon+3\delta`$.
Taking the supremum gives $`2\kappa(1-\delta)\le\varepsilon+3\delta`$, hence $`2\kappa\le\varepsilon+4\delta`$. The latter also holds when $`\delta=1`$. By (9),

~~~math
\varepsilon\ge\frac{2\kappa}{25NH^4}. \tag{10}
~~~

This proves the claimed lower bound, including budgets with no feasible law. On the trace-one plane of moments, operator distance is Frobenius distance divided by $`\sqrt2`$, so $`\kappa`$ can be calculated by minimizing a rational quadratic form on a finite simplex.

## All-budget upper bound on the existing fixed rows

First obtain an isotropic mixture of **real** contacts. The [quarter-arc lemma][quarter-arc] states that every closed quarter-arc of the unit circle of $`P`$ meets a real native sign circle. Under $`w=(\cos\theta,\sin\theta)`$ in an orthonormal basis of $`P`$, the traceless part of $`ww^{\mathsf T}`$ has coordinates $`(\cos2\theta,\sin2\theta)/2`$. The contact set is finite and compact by (3). Its doubled-angle images meet every closed semicircle. If their convex hull excluded zero, strict separation would put all images in an open semicircle, leaving the opposite closed semicircle empty. Thus zero is in their convex hull. Planar Carathéodory gives at most three real contacts with moment $`\Pi_P/2`$. This is the real-isotropy argument of [the uniform-height result][uniform].

For completeness, rationality of $`P`$ now improves the interpolation scale. In the four positive-product families (6), direct multiplication gives

~~~math
w(A,B)=\frac{(\sigma_1(B^2-A^2),\ 2\sigma_2B(A-B),\ -2\sigma_3B(A+B))}{A^2+3B^2}.
~~~

The plane equation is the homogeneous integer quadratic

~~~math
UA^2+2VAB+WB^2=0,\qquad
U=-m_1\sigma_1,\quad V=m_2\sigma_2-m_3\sigma_3,\quad
W=m_1\sigma_1-2m_2\sigma_2-2m_3\sigma_3. \tag{11}
~~~

The polynomial is nonzero for every admissible normal because $`U=V=W=0`$ forces $`m=0`$. Choose a bounded chart $`z(t)=1+t\sigma`$ or $`z(t)=t+\sigma`$, $`|t|\le1`$, by taking the larger absolute parameter as denominator. The chart equation is $`U+2Vt+Wt^2=0`$ or $`Ut^2+2Vt+W=0`$. Constant, linear, repeated-root and zero-intercept cases are covered by these equations. A nonzero constant has no root. Infinite slope in one chart is $`t=0`$ in the other. A contact parameter is rational or quadratic irrational. Rational parameters give a fixed exact launch after clearing denominators. Irrational parameters are interior to the chart.

Here is the approximation statement needed for **every** large budget. For a quadratic irrational $`t_*\in(-1,1)`$, let $`F`$ be its irreducible integral quadratic polynomial. For rational $`p/q\in[-1,1]`$, $`F(p/q)\ne0`$ and $`|F(p/q)|\ge q^{-2}`$. A bound for $`|F'|`$ on this interval and the mean value theorem give

~~~math
|t_*-p/q|\ge c/q^2 \tag{12}
~~~

for some $`0<c\le1/2`$. Take the last two regular continued-fraction convergents $`p_{k-1}/q_{k-1},p_k/q_k`$ with denominators at most $`M`$. For all sufficiently large $`M`$ they lie in the chart and bracket $`t_*`$. The recurrence $`p_k=a_kp_{k-1}+p_{k-2}`$, $`q_k=a_kq_{k-1}+q_{k-2}`$ gives determinant of absolute value one. Substitution of the positive remaining continued-fraction tail gives alternating sides and $`|t_*-p_k/q_k|<1/(q_kq_{k+1})`$. Combining this with (12), and $`q_{k+1}>M`$, gives

~~~math
q_k>cM,\qquad q_{k-1}>c q_k>c^2M,\qquad
t_+-t_- =\frac1{q_{k-1}q_k}\lt c^{-3}M^{-2}. \tag{13}
~~~

This argument establishes denominator comparability without assuming an unproved bound on a chosen numerical prefix of partial quotients.

Let $`M(t)=w(t)w(t)^{\mathsf T}`$. In either bounded chart the [derivative calculation][uniform] gives $`\|M''(t)\|_{\rm op}\le72`$. Its hypotheses hold here: $`\|z\|\ge1`$, $`\|z'\|\le\sqrt3`$, and $`z`$ is linear. Specifically, for $`u=z/\|z\|`$ one has $`\|u'\|\le\sqrt3`$, $`\|u''\|\le9`$, hence $`\|w'\|\le2\sqrt3`$, $`\|w''\|\le24`$, and the product rule gives 72 for $`M''`$.

Mix the bracket launches with probabilities $`1-\lambda,\lambda`$, where $`\lambda=(t_*-t_-)/(t_+-t_-)\in(0,1)`$. Taylor's formula at $`t_*`$ cancels the first derivative exactly. Therefore

~~~math
\|(1-\lambda)M(t_-)+\lambda M(t_+)-M(t_*)\|_{\rm op}
 \le36(t_*-t_-)(t_+-t_*)
 \le9c^{-6}M^{-4}. \tag{14}
~~~

The original model permits stationary probability laws with real weights. The launches themselves are primitive integer pairs with $`\max(|A|,|B|)\le M`$. Apply this construction to each irrational contact in the isotropic real mixture, keeping rational contacts exact once their fixed parameter budgets fit. With $`c`$ the minimum of the finitely many constants, the mixed moment has the bound (14). Use the identical direction mixture in every mask. Equation (7) gives error at most $`18c^{-6}M^{-4}`$ on every axis, lag and span, with the signed targets exact.

Let $`Q`$ be the largest tag of the fixed table. Every launched full state has norm at most $`Q\sqrt{A^2+3B^2}\le2QM`$. For any sufficiently large real budget $`H`$, set $`M=\lfloor H/(2Q)\rfloor`$. Then $`M\ge H/(4Q)`$ and all states fit the **same** height budget $`H`$. Thus (2) follows with $`C_P=18c^{-6}(4Q)^4`$, increasing the threshold to include rational launches and initial convergents. If every selected contact is rational, (1) already holds and the construction is eventually exact. At most three circle families, hence at most 2,131 of the existing rows, are needed. The row order, tags and scales are fixed across budgets.

If $`d_s=0`$, nonnegativity of $`1-c`$ forces $`x=y`$ almost surely at that lag, so every Hopf deficit is also zero. If an alternative signed target had $`d_1=0`$, stationarity would force every adjacent normalized state to agree and all lag deficits to vanish. The hold would then match every plane, irrespective of (1). The positive $`d_1`$ hypothesis is essential to the stated criterion.

## The example and the scope of the result

For $`m=(1,3,4)`$, $`N=26`$, the four positive-product sign triples give discriminants $`-12,16,48,52`$. Only 16 is a nonnegative square. Formula (3) gives exactly $`\{\pm v,\pm w\}`$. In the $`\sigma=(1,-1,-1)`$ family, the primitive pairs $`(3,-1)`$ and $`(5,1)`$ give $`-v`$ and $`-w`$. Put $`r=v\cdot w=5/21`$. The eigenvalues in $`P`$ of $`\lambda vv^{\mathsf T}+(1-\lambda)ww^{\mathsf T}`$ are

~~~math
\frac{1\pm\sqrt{r^2+(1-r^2)(2\lambda-1)^2}}2.
~~~

Thus $`\kappa=r/2=5/42`$, attained at $`\lambda=1/2`$. A rational separating certificate is given by $`F=(vv^{\mathsf T}+ww^{\mathsf T})/2-\Pi_P/2`$. Both vertex differences have Frobenius inner product $`r^2/2=25/882`$ with $`F`$. The gap $`5/21`$ is for the mean-matched rational-contact class. The optimum over all tables has the vanishing error in (2).

The [orientation theorem][orientations] classifies a selected pair under exact mean matching. The [fixed-plane result][fixed-plane] proves a Diophantine rate for a specified pair containing an axial direction. The [profile comparison][profile] compares finite optimization with unrestricted tables at rescaled height. The [same-height note][same-height] treats a specified exact pair and a finite height threshold. The [uniform-height theorem][uniform] has a sharp $`H^{-2}`$ worst-plane rate with the plane allowed to move with $`H`$. Here the plane is fixed and rational, the criterion is isotropy on all its axes, and both sides of (2) concern the original exact signed-target model at the same full-height budget.

The convex-hull characterization of scalable tight frames is standard. [Kutyniok–Okoudjou–Philipp, *Scalable Frames and Convex Geometry*, Theorem 3.9][frames] gives its equivalent transformed convex-hull and separation formulations for finite frames in $`\mathbb R^n`$, $`n\ge2`$. Our trace-one planar moment condition is that tight-frame condition after normalizing the nonnegative scaling weights to sum to one. Condition (1) forces the contacts to span the plane, since its target has rank two. The native contact formula, original guard construction and height estimates follow from the arguments above.

## Exact finite replay and evidence

Run, with the four predecessor files outside this experiment:

```sh
python3 -I -B verify.py /path/to/pinned
```

The directory must contain `fixed-height.py`, `verify_joint_match.py`, `hopf24-masks.json` and `stationary-cap41-native.py`. Their SHA-256 hashes are enforced by the replay. Use the pinned Git objects for the [fixed-table functions][height-code], [joint verifier][joint-code], [mask data][mask-data] and [interval kernel][kernel-code]. The replay uses these local copies to construct the table, check the first integral row and verify the outward rational intervals.

The replay enumerates contacts with empty, tangent and parallel-projection cases, solves the rational moment feasibility test, and checks the separating functional and selected pair. It distinguishes rational and quadratic chart equations and verifies a two-sided quadratic bracket and its canceled linear term in $`\mathbb Q(\sqrt5)`$. It checks adjacent integrality by independent quaternion evaluation across all 64 source factor pairs and replays integer launches through the pinned table and mask system. Assertions use integer, rational or quadratic-field arithmetic.

The executed normal set is all primitive $`m\in\{-3,\ldots,3\}^3\setminus\{0\}`$ with first nonzero coordinate positive, together with $`(1,3,4)`$. This gives 146 normals and 1,168 sign cases. These contain 194 empty-sign cases, eight parallel cases, 24 tangencies, 410 rational secants and 532 irrational secants. Of these 146 normals, 69 rational moment hulls pass (1). Adjacent controls use the 80 nonzero states in $`\{-1,0,1\}^4`$, giving 5,120 state/factor cases. The eight table launches are $`(A,B)=(1,0)`$ in all four families, and $`(3,-1),(5,1),(9,4),(38,17)`$ in the $`(1,-1,-1)`$ family. They give 16,131,200 addressed state–row checks and maximum full-height squared 1,519,629,130,639. The quadratic bracket is $`4/9<\sqrt5/5<17/38`$.

The finite run establishes these controls and the inherited interval certificate on the frozen window. Equations (3)–(14), with the checked predecessor hypotheses, supply the universal theorem.

[orientations]: https://github.com/the-omega-institute/trureturing-experiments/blob/9a137bc489c18744173703f47171d960748ab020/experiments/omega-native-hopf-orientations/README.md
[height]: https://github.com/the-omega-institute/trureturing-experiments/blob/018c3a3f94522ddf7c887bf5eca07c1d6069e92e/experiments/omega-native-hopf-height/README.md
[height-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/018c3a3f94522ddf7c887bf5eca07c1d6069e92e/experiments/omega-native-hopf-height/verify.py
[uniform]: https://github.com/the-omega-institute/trureturing-experiments/blob/d2c26144d453dacab4d6eb28f6ab888717c26963/experiments/omega-native-hopf-uniform-height/README.md
[fixed-plane]: https://github.com/the-omega-institute/trureturing-experiments/blob/5565498bfb30a63d783b2b93b8b8a2fce96dc06d/experiments/omega-native-hopf-fixed-plane/README.md
[profile]: https://github.com/the-omega-institute/trureturing-experiments/blob/67526964e0396985173a68cb6504c06acf882888/experiments/omega-native-hopf-profile/README.md
[same-height]: https://github.com/the-omega-institute/trureturing-experiments/blob/5664437eebe16c59f6914798a94287f68f7400b9/experiments/omega-native-hopf-same-height/README.md
[quarter-arc]: https://github.com/the-omega-institute/trureturing-experiments/blob/64f049a50ae918cb3e40b83e51e2e2495ca4ce11/experiments/omega-native-hopf-approximation/README.md#every-quarter-arc-meets-a-real-native-sign-plane
[masks-proof]: https://github.com/the-omega-institute/trureturing-experiments/blob/8deab2a3a865aa1c5cd42f45764c31c914072ae5/experiments/omega-native-shortest-lift-hopf/shortest-lifts.md#an-exact-two-axis-witness
[kernel-definition]: https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean#L80
[joint-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/verify_joint_match.py
[mask-data]: https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/hopf24-masks.json
[kernel-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py
[frames]: https://arxiv.org/html/1310.8107#S3.Thmthm9
