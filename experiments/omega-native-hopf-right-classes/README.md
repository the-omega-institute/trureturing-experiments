# Right-factor classes for whole-plane Hopf matching

In the original **shortest-lift** native model, a single antipodal right-factor
class $`\{\sigma,-\sigma\}`$ can approximate every Hopf axis in a fixed plane
$`P=n^\perp`$, with unit normal $`n`$, arbitrarily well exactly when
$`|n\cdot\sigma|=1`$. It can match
the plane exactly at finite full-state height exactly when, in addition, $`P`$
has a nonzero rational normal. For the reference plane
$`P=\mathrm{span}\{i,(3j+4k)/5\}`$, the minimum number of classes for
exact matching is **two**: every one-class law has whole-plane relative error
strictly greater than $`1/32`$, independently of height, while the construction
below is exact with 1,421 rows and height $`1449\sqrt{13}`$. The predecessor's
one-class witness matches the two displayed axes, but has a nonzero mixed
moment and therefore does not match their whole plane.

The shortest-lift assumption is decisive. If that requirement alone is
removed, one class matches the same signed target and whole reference plane
with 711 rows at height $`725\sqrt{15}`$. The least possible maximum signed
quaternion arc angle is then exactly $`\arccos(-1/15)`$. For a general
plane, the relaxed model has the arc bound (6) below, with a finite-height
attainment classification for rational planes.

## Model and prerequisites

An original row applies the identity or
$`G(V)=\ell V\bar r`$, where $`\ell=(1+\alpha)/2`$ and
$`r=(1+\sigma)/2`$ for imaginary sign triples
$`\alpha,\sigma\in\{-1,1\}^3`$, and then a positive rational scale. The first
row with integer output fires. Identity rows do not count as a right-factor
class. One class permits both right signs $`\sigma,-\sigma`$, all original
left factors, any number of rows, and arbitrary positive rational scales.
Height bounds the Euclidean norm of the **full integer states**, including
phase tags. A stationary law mixes full-state first-return cycles of period
at most 41, with uniform phase on each cycle.

Put $`x=V/\|V\|`$ without changing its sign, and
$`H_u(x)=xu\bar x`$ for a unit imaginary axis $`u`$. At every sampled origin
and lag $`s=1,\ldots,23`$, the main model requires
$`c=\langle x_t,x_{t+s}\rangle\ge0`$. See the explicit
[same-height model][same-model] and [rational-plane model][rational-model].
Write $`d_s=\mathbb E(1-c)`$ and
$`d_s^u=\mathbb E(1-\langle H_u(x_t),H_u(x_{t+s})\rangle)`$.
The frozen target and window are

~~~math
d_s(T)=1-K(sT/41)/K(0),\qquad
T\in[0.059999999,0.060000001],\quad 1\le s\le23.
~~~

Here $`K`$ is the [pinned signed RH kernel][rh-kernel]. Its positive value
$`K(0)`$ is stored in the runtime variable `M`. The [pinned masks][masks] have 23
nonconstant binary words with periods at most 41 and total period 710. If
$`D_{s,j}`$ is their cyclic mismatch matrix, define the **exact** mask
probabilities by $`\mu(T)=D^{-1}d(T)`$. The digest-bound interval replay
checks $`DD^{-1}=I`$, $`\mu_j(T)>0`$ and
$`\sum_j\mu_j(T)<9/10`$ throughout the window, as well as $`d_1(T)>0`$.
It uses outward rational intervals, not midpoint target values. The local
kernel formula applies because $`23T/41<1/20<\log2`$.

The [fixed-family construction][family] supplies a single guarded table for
every primitive integer pair $`(A,B)`$ in a chosen class. Its two orthogonal
payloads have relative direction

~~~math
w(A,B)=\frac{\bar z w_0z}{A^2+3B^2},\qquad
z=A+B\sigma,\quad w_0=-\sigma_1i.
~~~

For nonzero real $`(A,B)`$ this parametrizes the entire circle
$`\|w\|=1,\ \sigma\cdot w=-1`$. Rational parameters are dense. Every rational
point of the circle has rational parameters, since
$`w_0z=zw`$ is a homogeneous rational linear system with a nonzero real
solution. Clear denominators and divide by the gcd. The pinned guard proof
uses distinct odd prime tags congruent to 2 modulo 3, which cannot divide
$`A^2+3B^2`$ for a primitive pair. Thus multiple launches reuse the same
fixed rows. These inherited existence and guard results supply the rational launches
and their common table. The finite reference constructions below use the
explicit replay.

## One class: criterion and obstruction at every height

**Theorem.** Let $`n\in\mathbb R^3`$ be a unit normal and fix an antipodal
class represented by $`\sigma\in\{-1,1\}^3`$. At any span with $`d_1>0`$,
let $`\varepsilon`$ bound the relative error on every unit axis of $`P`$
at lag one. Every original shortest-lift table using this class satisfies

~~~math
\varepsilon\ \ge\ \frac{((n\cdot\sigma)^2-1)^2}{400}. \tag{1}
~~~

There are laws preserving all the frozen signed targets, with whole-plane
error tending to zero on all 23 lags uniformly in span, if and only if
$`|n\cdot\sigma|=1`$. Under that condition a finite-height exact law exists
if and only if $`P`$ is rational. The same fixed one-family table works for
every tolerance, and for the exact case once its finitely many launches are
chosen. For an arbitrary fixed plane, the corresponding one-class existence
criterion is obtained by testing the four antipodal sign classes.

**Proof of the obstruction.** At an adjacent step write
$`\bar xy=c+w`$. Positivity of the row scale cancels it upon normalization.
Taking scalar parts of $`(c+w)r=\bar x\ell x`$ gives
$`w\cdot(\pm\sigma)=c-1`$. An identity step has $`c=1`$ and contributes no
signed deficit. Quaternion multiplication gives, for a unit axis $`u`$,

~~~math
1-\langle H_u(x),H_u(y)\rangle
 =2(1-c^2-(u\cdot w)^2).
~~~

Reweight the adjacent-pair law by $`(1-c)/d_1`$, a probability measure.
Expectations in the rest of this proof use that measure. Constant pairs
have zero weight. Set

~~~math
k=\mathbb E c,\qquad
M=\mathbb E\frac{ww^{\mathsf T}}{1-c},\qquad N_n=n^{\mathsf T}Mn.
~~~

Equivalently the integrand is $`(1+c)pp^{\mathsf T}`$ for
$`p=w/\sqrt{1-c^2}`$. Since $`0\le c<1`$ on its support,

~~~math
M\succeq0,\quad \mathrm{tr}M=1+k,\quad
\sigma^{\mathsf T}M\sigma=1-k,\qquad
\frac{d_1^u}{d_1}=2(1+k-u^{\mathsf T}Mu). \tag{2}
~~~

Averaging the readings on an orthonormal basis of $`P`$ gives
$`1+k+N_n`$. Thus $`0\le k+N_n\le\varepsilon`$, and for every unit
$`u\in P`$,
$`u^{\mathsf T}Mu=1/2+k+e_u`$ with $`|e_u|\le\varepsilon/2`$.
Write $`\sigma=a+tn`$, $`s=t^2`$, and $`A=\|a\|^2=3-s`$.
For $`A>0`$ use $`e=e_{a/\sqrt A}`$ in (2) to get

~~~math
\frac{s-1}{2}=(1+A)k+Ae+2t\,a^{\mathsf T}Mn+sN_n.
~~~

If $`A=0`$, the same identity holds with $`Ae=0`$. Positive semidefiniteness
gives $`|a^{\mathsf T}Mn|\le\sqrt{A(1/2+k+\varepsilon/2)N_n}`$.
Consequently

~~~math
\frac{|s-1|}{2}\le
\left(\max(1+A,s)+\frac A2\right)\varepsilon
+2\sqrt{sA(1/2+3\varepsilon/2)\varepsilon}. \tag{3}
~~~

For $`0\le\varepsilon\le1`$, use $`sA\le9/4`$ and
$`\max(1+A,s)+A/2\le11/2`$ to bound this by
$`(11/2)\varepsilon+3\sqrt{2\varepsilon}\le10\sqrt\varepsilon`$.
Squaring proves (1). If $`\varepsilon>1`$, (1) follows from
$`0\le s\le3`$. No height, period bound or row-count restriction entered
this lower-bound argument.

**Equality and sufficiency.** Zero error in (2) forces $`k=N_n=0`$.
The shortest-lift condition therefore forces $`c=0`$ on every contributing
pair, $`w\in P`$, and $`M=\Pi_P/2`$, where $`\Pi_P=I-nn^{\mathsf T}`$.
The sign identity then forces $`A=2`$, equivalently $`s=1`$.
For $`A=2`$ the sign circle meets $`P`$ at

~~~math
w_\pm=\frac{-a\pm n\times a}{2},\qquad
\|w_\pm\|=1,\quad w_+\cdot w_-=0,\quad
\frac{w_+w_+^{\mathsf T}+w_-w_-^{\mathsf T}}2=\frac{\Pi_P}{2}. \tag{4}
~~~

Approximate each contact by rational directions in its same fixed family,
with weights $`1/2,1/2`$. On every mask use that identical launch mixture.
Orthogonal binary payloads have signed deficit one on mismatches, so all
signed targets remain exact. The Hopf-to-signed ratio is
$`2(1-u^{\mathsf T}M u)`$ on every lag, and the second moments converge
in operator norm to (4). This proves uniform whole-plane convergence for
every real plane satisfying $`s=1`$.

For finite-height exactness every adjacent relative direction is rational:
$`c+w=\bar V G(V)/\|V\|^2`$, and $`2G`$ is integral. Reverse the direction
when necessary to use the chosen representative $`\sigma`$. The two contacts
in (4) are the only possibilities. Both are needed because the target moment
has rank two. Their rational span makes $`P`$ rational. Conversely, write a
rational plane as $`m^\perp`$ for nonzero integral $`m`$, with
$`N=\|m\|^2`$ and $`h=\sigma\cdot m`$. The condition $`s=1`$ says
$`h^2=N`$, so $`\sqrt N=|h|`$ is an integer. Hence $`n=m/|h|`$, $`a`$
and both contacts (4) are rational. The fixed-family construction realizes
them exactly and gives finite height independent of span.

This covers the empty and tangent circle intersections too: if $`A<1`$
there is no contact. If $`A=1`$ there is a single contact and no rank-two
isotropic moment. If $`d_1=0`$, stationarity instead forces all adjacent
normalized signed states to agree and every lag deficit to vanish. A hold
then matches every plane, so the positive $`d_1`$ hypothesis is essential.

## Reference plane: two classes and a fixed exact table

Here $`n=(0,-4,3)/5`$ and every sign triple has
$`s=(n\cdot\sigma)^2\in\{1/25,49/25\}`$. Equation (1) already gives the
height-independent floor $`36/15625`$. Equation (3) improves this to
$`\varepsilon>1/32`$: at $`\varepsilon=1/32`$ its left side minus its
linear term is respectively $`31/100`$ and $`2/5`$. The squares of these
numbers minus the square-root term squared are respectively
$`14081/160000`$ and $`661/32000`$, both positive. The right side of (3)
is increasing in $`\varepsilon`$, excluding all smaller errors as well.
With no nonidentity class, every normalized adjacent state agrees and
$`d_1=0`$, so the positive target excludes that case too.

Use the following scalar-first payloads. The first two are imported from
the predecessor. The third is the new launch. See the
[same-height witness][same-witness].

| Right sign and left sign | $`X`$ | $`Y`$ | Squared norm | Direction in basis $`(i,(3j+4k)/5)`$ | Launch weight |
|---|---|---|---:|---|---|
| both $`(1,-1,-1)`$ | $`(0,0,1,0)`$ | $`(0,0,0,1)`$ | 1 | $`(-1,0)`$ | $`31/350`$ |
| both $`(1,-1,-1)`$ | $`(-2,-2,-2,5)`$ | $`(-2,-5,2,-2)`$ | 37 | $`(12,35)/37`$ | $`1369/2800`$ |
| right $`(-1,-1,1)`$, left $`(1,1,1)`$ | $`(1,-2,-2,2)`$ | $`(2,2,1,2)`$ | 13 | $`(12,-5)/13`$ | $`169/400`$ |

Each displayed forward letter and its inverse belongs to the original
alphabet and is a signed coordinate permutation. Each pair is orthogonal.
The three positive weights sum to one and their exact planar moment is
$`I_2/2`$, including zero off-diagonal entry. For comparison, the
predecessor weights $`1-1369/2450,1369/2450`$ on the first two directions
give diagonal entries $`1/2,1/2`$ but off-diagonal $`6/35`$.
This explains why two selected readings can agree while other axes fail.

Copy the 23 pinned masks twice. The first copy uses the predecessor's
710 phase tags through 725 and carries the first two launches. The second
copy uses consecutive blocks with the 23 starts in `SECOND_STARTS` in
[verify.py](verify.py), through 1449, and carries the third launch. All
1,420 tags are globally distinct integers at least two. Consecutive tags,
including each cyclic wrap, are coprime. For a source tag $`q`$ and successor
$`q'`$, put a row of scale $`q'/q`$ and letter $`G,G^{-1},I`$ according to
whether the next bit minus the current bit is $`1,-1,0`$. Sort these rows
by decreasing $`q`$ and append an unscaled identity hold.

For any of the three payload pairs, the image under **any letter in this
table** is primitive, because those letters are signed permutations. A row
with tags $`q,q'`$ passes on a state $`xV`$ exactly when
$`q\mid xq'`$, hence exactly when $`q\mid x`$. Every earlier row has
$`q>x`$ and fails. The intended row fires. The same argument puts the
untagged unit hold on its final row. Distinct tags give distinct phases
within a launch. Different launches have squared norms in the distinct
square classes 1, 37 and 13, so their tagged states cannot collide. Thus
full-state first returns are the mask periods, even for a word with a
smaller untagged bit period.

Assign mask $`j`$ mass $`\mu_j(T)`$ times the indicated launch weights
and put the remaining mass on the hold. This defines one stationary law at
each span. At every lag, matches have zero deficit, mismatches have signed
deficit one, and their mixed Hopf deficit is one for every unit axis in the
plane. Every sampled pair has $`c=0`$ or $`c=1`$, so the law satisfies
the original shortest-lift requirement. The table, tags and launch weights
are fixed throughout the span interval.

There are 1,421 rows including hold and 2,131 supported full states including
hold. Their maximum squared height is $`13\cdot1449^2=27294813`$.
The largest first-copy squared height is $`37\cdot725^2`$, which is smaller.
The [all-table two-axis obstruction][same-obstruction] implies the inherited
lower bound $`22\sqrt{37}`$ for any exact whole-plane construction. Hence
the unrestricted minimum exact height lies in
$`[22\sqrt{37},1449\sqrt{13}]`$. The upper endpoint is a
construction bound.

The tag 1449 is minimal **within two fixed mask copies with globally distinct
tags at least two and coprime cyclic neighbors**. Each copy has 710 phases
and 14 odd cycles, so needs at least 362 odd tags: a cycle of length $`p`$
needs at least $`\lceil p/2\rceil`$ odd tags because adjacent even tags
are forbidden. Two copies need 724 distinct odd tags starting at three.
The 724th is 1449, attained here. This tag statement concerns that schema.
Unrestricted height and row count remain separate optimization questions. The minimum palette
of two concerns this reference plane, not every observation plane.

## Relaxed lifts: the sharp signed-quaternion arc threshold

Retain every native rule and target above, but permit negative overlaps of
the actual signed representatives. With the single right class represented
by $`\sigma=(-1,-1,1)`$ and left sign $`(1,1,1)`$, the original letter is

~~~math
G(a,b,c,d)=(-b,-c,a,d).
~~~

Take the two binary pairs

~~~math
(3,1,-1,2)\longmapsto(-1,1,3,2),\qquad
(1,3,1,-2)\longmapsto(-3,-1,1,-2).
~~~

Both have squared norm 15 and mismatch scalar $`c=-1/15`$. Their Hopf
deficit quadratic forms on the reference plane, divided by their signed
mismatch deficit $`1-c=16/15`$, are

~~~math
F_1=\begin{pmatrix}2/3&-4/5\\-4/5&4/3\end{pmatrix},\qquad
F_2=\begin{pmatrix}4/3&4/5\\4/5&2/3\end{pmatrix},\qquad
\frac{F_1+F_2}{2}=I_2.
~~~

Use the first tag layout through 725, the letter $`G`$, its inverse and
the identity. Both launches share its 710 addressed rows. Give each launch
on mask $`j`$ mass $`(15/32)\mu_j(T)`$ and put the remainder on the hold.
Since $`2(15/32)(16/15)=1`$, both signed and whole-plane Hopf targets are
exact on every lag and span. The total nonconstant probability is
$`(15/16)\sum_j\mu_j(T)<27/32`$. Signed permutations preserve primitivity,
so the same first-passing proof applies. There are 711 rows, 1,421 states
including hold, and full height $`725\sqrt{15}`$. Zero nonidentity classes
would give $`d_1=0`$, so **one** is the minimum in this relaxed model.

For the general bound, use the loss-weighted definitions (2) at lag one
without assuming $`c\ge0`$. The form
$`M=\mathbb E[ww^{\mathsf T}/(1-c)]`$ is defined on contributing pairs
$`c<1`$. Pairs with $`c=1`$ have zero weight, and the native sign identity
excludes $`c=-1`$. Exact whole-plane matching forces, with $`\nu=-k`$,

~~~math
N_n=\nu,\qquad M|_P=(1/2-\nu)I_P,\qquad
0\le\nu\le1/2,\qquad \sigma^{\mathsf T}M\sigma=1+\nu.
~~~

Indeed (2) gives the planar scalar $`1/2+k`$, and taking the trace gives
$`N_n=-k`$. Put $`b=|n\cdot\sigma|`$, $`s=b^2`$ and $`A=3-s`$.
Substitute $`\sigma=a+tn`$ in the last invariant. The cross term is
$`2t\,a^{\mathsf T}Mn=(s-1)/2+(4-2s)\nu`$.
Positive semidefiniteness bounds its square by
$`4s(a^{\mathsf T}Ma)N_n=4s(3-s)(1/2-\nu)\nu`$. Thus

~~~math
\left(\frac{s-1}{2}+(4-2s)\nu\right)^2
\le4s(3-s)(1/2-\nu)\nu,
~~~

or, after expansion,

~~~math
(16-4s)\nu^2-4\nu+(s-1)^2/4\le0. \tag{5}
~~~

Its discriminant is $`4s(3-s)^2`$. Since $`0\le b\le\sqrt3<2`$,
the smaller root is

~~~math
\nu_*(b)=\frac{2-b(3-b^2)}{4(4-b^2)}
        =\frac{(b-1)^2}{4(2-b)},\qquad
\mathop{\rm ess\,sup}\arccos(c)\ \ge\ \arccos(-\nu_*(b)). \tag{6}
~~~

The angle is measured on the signed unit quaternion sphere. To obtain (6),
use $`k=-\nu\le-\nu_*`$: an almost-sure strict lower bound on $`c`$
above $`-\nu_*`$ would contradict its loss-weighted mean. If the angle
bound is attained, $`c\ge-\nu_*`$ and the mean inequality force
$`\nu=\nu_*`$ and $`c=-\nu_*`$ on every contributing pair. These arguments
apply to arbitrary real observation planes.

**Rational-plane attainment.** For a rational unit normal $`n`$, choose the
representative of the antipodal class so that $`b=n\cdot\sigma>0`$.
Put

~~~math
a=\sigma-bn,\qquad C=\frac{3-b}{4(2-b)},\qquad c=-\nu_*,\qquad
w_\pm=C\bigl(-a\pm n\times a+(1-b)n\bigr),\qquad q_\pm=c+w_\pm. \tag{7}
~~~

These are rational. To check their unit norms and sign identity, use
$`\|a\|^2=3-b^2`$, $`a\perp n\times a`$ and

~~~math
1+\nu_* =\frac{(3-b)^2}{4(2-b)},\qquad
1/2-\nu_* =\frac{3-b^2}{4(2-b)}.
~~~

Then $`w_\pm\cdot\sigma=C(b-3)=c-1`$ and
$`\|w_\pm\|^2=C^2(2(3-b^2)+(1-b)^2)=1-c^2`$.
Moreover $`aa^{\mathsf T}+(n\times a)(n\times a)^{\mathsf T}
=(3-b^2)\Pi_P`$. Equal mass on the two directions therefore gives
$`M|_P=C^2(3-b^2)/(1+\nu_*)I_P=(1/2-\nu_*)I_P`$ and
$`N_n=C^2(1-b)^2/(1+\nu_*)=\nu_*`$. Equation (2) gives exact
whole-plane Hopf matching.

Both quaternions in (7) are realized by one original left factor
$`\ell=1/2+L`$ and $`r=(1+\sigma)/2`$. The sign identity gives
$`\mathrm{Re}(qr)=1/2`$. Write $`qr=1/2+U`$, where
$`\|U\|=\|L\|=\sqrt3/2`$. If $`X=L+U\ne0`$, then
$`LX=XU`$ because $`L^2=U^2`$. If $`L+U=0`$, any nonzero rational
imaginary $`X\perp L`$ instead satisfies $`LX=-XL=XU`$.
Thus $`\ell X=Xqr`$, and $`Y=Xq=\ell X\bar r`$. Jointly clear the
rational denominators of each pair $`(X,Y)`$ to obtain integral payloads
of equal norm.

Use forward, inverse and identity mask letters with globally distinct odd
prime phase tags avoiding both integral squared payload norms. Both launches
share these rows. To justify first passing even for letters with half-integral
entries, an unintended row of scale $`p'/p`$ on a state $`tV`$ could pass
only if $`p`$ divided all coordinates of $`2G(V)`$: the row prime
$`p`$ differs from both $`t`$ and $`p'`$, so $`p\nmid tp'`$. This would imply
$`p\mid4\|V\|^2`$, excluded by the choice of tags. The intended row
maps its payload to the next integral payload. The same argument excludes
all addressed rows on a unit hold. Distinct phase tags cannot give equal
states, since their prime factors avoid the payload norms. At the same tag,
the two launches cannot coincide: proportional initial payloads would give
the same $`q`$, whereas $`q_+\ne q_-`$. Hence first returns are the mask
periods. Divide each fixed positive mask mass by $`1+\nu_*`$, split it
equally between the launches, and put the remaining mass on the hold.
All mismatches then have signed deficit $`1+\nu_*`$ and signed angle
$`\arccos(-\nu_*)`$. This gives a fixed finite table and finite height,
with exact targets and threshold attainment throughout the span window.

For completeness, a rational unit vector perpendicular to a sign triple
cannot exist. After sign changes and clearing denominators, it would give
integers $`a,b,d`$, with no common divisor, satisfying
$`d^2=2(a^2+ab+b^2)`$. First $`d`$ is even, so $`a^2+ab+b^2`$ is even. Reduction modulo two
then forces both $`a,b`$ even, a contradiction. Thus $`b=0`$ is impossible
for rational unit $`n`$. The endpoint $`b=\sqrt3`$ also has irrational
unit normal, but its plane is rational: $`n=\sigma/\sqrt3`$.
Here $`\nu_*=1/2`$, $`q=-r`$, $`\ell=\bar r`$, $`X=2`$ and
$`Y=(-1,-\sigma)`$ give an integral lift. Its moment is
$`M=nn^{\mathsf T}/2`$, so the same prime-tag construction attains the bound.

These cases classify finite-height attainment of (6) on every rational
plane. Write $`P=m^\perp`$ for nonzero integral $`m`$.
If $`b>0`$ is rational, then
$`\|m\|=|m\cdot\sigma|/b`$ is rational, so $`n`$ is rational and
(7) applies. If $`0< b<\sqrt3`$ is irrational, then $`b^2`$ is rational
and
$`\nu_*=[2-(3-b^2)b]/[4(4-b^2)]`$ is irrational. Threshold equality
would force $`c=-\nu_*`$ on every contributing adjacent pair, whereas
$`c=\mathrm{Re}(\bar V G(V))/\|V\|^2`$ is rational for every native
row. At $`b=0`$, equality would require a rational $`w`$ with
$`w\cdot\sigma=-9/8`$ and $`\|w\|^2=63/64`$. But
$`(w+3\sigma/8)/(3/4)`$ would be a rational unit vector perpendicular
to $`\sigma`$, contradicted above. Therefore attainment holds exactly
for rational unit normals and for $`P=\sigma^\perp`$. Existence of exact
matching laws and sharpness of the bound in the nonattaining cases remain
open here.

On the reference plane the two possible $`s`$ values have roots
$`(4/45,9/55)`$ and $`(1/15,36/85)`$, respectively. Thus any exact
one-class law has loss-weighted scalar mean $`k\le-1/15`$. Some
contributing adjacent pair has $`c\le-1/15`$. Equivalently the essential
supremum of $`\arccos(c)`$ over sampled signed pairs is at least
$`\arccos(-1/15)`$. Both displayed launches have $`c=-1/15`$ at every
mismatch and $`c=1`$ at every match, at **every** sampled lag. They attain
the lower bound, including its weighted-mean form, uniformly in span.

This is the great-circle distance between the actual signed unit quaternions,
an excess $`\arcsin(1/15)`$ over $`\pi/2`$. These launches belong to the
relaxed model because their mismatches have negative signed overlap.

## Exact replay and scope

Run with the three predecessor files outside this experiment:

```sh
python3 -I -B verify.py /path/to/pinned
```

The directory must contain `verify_same_height.py`,
`stationary-cap41-native.py` and `hopf24-masks.json`. The replay enforces
their SHA-256 digests in `PINS`; the bytes were compared with the immutable
[same-height verifier][same-code], [interval runtime][kernel-code] and
[mask object][masks]. No predecessor data are copied into this experiment.
The same-height verifier supplies its original payloads, first layout,
interval-weight check and lower-height arithmetic prerequisites.

The deterministic run checks all 64 factor pairs on the four quaternion basis
vectors by an independent scalar/vector product; 49 primitive normals in
$`\{-2,\ldots,2\}^3`$ up to sign, including 48 sign-class equality cases;
the exact moment identities, strict error-floor residuals and both relaxed
quadratic root pairs; 56 rational-normal/sign controls of (6)–(7), their integral
lifts, and the parallel-normal endpoint; the interval target certificate; and every supported
state against every addressed row, including the hold as a source. The
shortest table has **3,026,020** such comparisons and the relaxed table
**1,008,910**. The latter includes 710 comparisons from the hold; its
nonconstant sources account for 1,008,200. Actual first-passing outputs,
distinct states, coprime cyclic tags and full heights are asserted.

The finite replay certifies these constructions and pinned numerical
prerequisites. The arguments above establish the universal one-class
obstruction, the real and rational criteria, the schema-specific tag minimum
and the relaxed-model arc bound and rational-plane attainment classification. The
inherited unrestricted height lower bound remains distinct from the new
height-independent one-class obstruction. This experiment continues Experiments #4697 and #4685 under Books #3967,
using their frozen target and original alphabet.

[same-model]: https://github.com/the-omega-institute/trureturing-experiments/blob/5664437eebe16c59f6914798a94287f68f7400b9/experiments/omega-native-hopf-same-height/README.md#the-finite-observation-model
[same-witness]: https://github.com/the-omega-institute/trureturing-experiments/blob/5664437eebe16c59f6914798a94287f68f7400b9/experiments/omega-native-hopf-same-height/README.md#a-smaller-exact-witness-with-composite-tags
[same-obstruction]: https://github.com/the-omega-institute/trureturing-experiments/blob/5664437eebe16c59f6914798a94287f68f7400b9/experiments/omega-native-hopf-same-height/README.md#an-obstruction-at-the-same-height-budget
[same-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/5664437eebe16c59f6914798a94287f68f7400b9/experiments/omega-native-hopf-same-height/verify.py
[rational-model]: https://github.com/the-omega-institute/trureturing-experiments/blob/6c5c6ff9531448ddf596d7287e5d1b4549a889ef/experiments/omega-native-hopf-rational-planes/README.md#exactness-and-the-original-rows
[family]: https://github.com/the-omega-institute/trureturing-experiments/blob/018c3a3f94522ddf7c887bf5eca07c1d6069e92e/experiments/omega-native-hopf-height/README.md#keeping-the-letters-fixed
[rh-kernel]: https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean#L80
[kernel-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py
[masks]: https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/hopf24-masks.json
