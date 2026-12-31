# How the two Hopf observation axes change the shortest-lift lag set

For the original guarded quaternion alphabet, the orientation of two observation axes determines both whether they can match a signed shortest lift and the sharp error when their mean already matches. We classify the full set of signed and two-axis lag deficits in that mean-matched class. Rotating two axes within one plane can change exact matching from impossible at every nonzero target to feasible on the entire cyclic binary mismatch hull. On a frozen arithmetic interval the rotated pair matches 24 stations using 711 rows.

## The observation model

Identify the imaginary quaternions with $`\mathbb R^3`$, using the basis $`i,j,k`$. A native table has ordered rows. Each row applies the identity or the map $`Gx=\ell x\bar r`$ with $`\ell=(1+\alpha)/2`$, $`r=(1+\sigma)/2`$, and $`\alpha,\sigma\in\{-1,1\}^3`$ imaginary. It scales the result by a positive rational number. The first row with integral output fires on the current nonzero integer quaternion. The letters are orthogonal, and all $`2G`$ have integer entries. The full integer state includes the phase tags. Its period on a supported orbit is at most 41.

Fix orthonormal imaginary unit axes $`a,b`$, and let $`P=\operatorname{span}(a,b)`$. Start with a stationary probability law on these periodic histories. Conditional on an orbit, the start is uniform among its phases. The same history provides the normalized signed state $`x`$ and the Hopf observations $`H_a(x)=xa\bar x`$ and $`H_b(x)=xb\bar x`$. At each origin and each of the first 23 lags, require that the signed pair $`x,y`$ use a shortest lift. Equivalently, $`\langle x,y\rangle\ge0`$. The signed deficit $`d_s`$ at lag $`s`$ is the expected $`1-\langle x,y\rangle`$. Write $`d^a_s,d^b_s`$ for the corresponding expected Hopf deficits. The mean-matching condition is $`(d^a_s+d^b_s)/2=d_s`$ for every $`s`$.

For a cyclic binary word $`u=(u_0,\ldots,u_{p-1})`$ of length $`1\le p\le41`$, its lag column $`m(u)`$ has entries $`m_s(u)=p^{-1}\#\{t:u_t\ne u_{t+s}\}`$, with cyclic indexing. Let $`B`$ be the finite convex hull of these columns, including zero. The following finite set records the available half-turn axes in the observation plane:
~~~math
W(P)=\{w\in\mathbb Q^3\cap S^2\cap P:\ w\cdot\sigma=-1
                 \ \text{for some }\sigma\in\{-1,1\}^3\}.
~~~
For each $`\sigma`$, the affine plane $`w\cdot\sigma=-1`$ cannot coincide with $`P`$. Their intersection meets the unit sphere in at most two points. Thus $`W(P)`$ has at most 16 elements, and replacing $`w,\sigma`$ by $`-w,-\sigma`$ preserves membership.

## Exact lag set and sharp error

Under mean matching, the exact set of triples $`(d,d^a,d^b)`$ is the convex hull of zero and the columns
~~~math
 \bigl(m(u),\,2(1-q)m(u),\,2q\,m(u)\bigr),
 \qquad q=(w\cdot a)^2,\quad w\in W(P).
~~~
The hull ranges over stationary laws and native tables. Every finite mixture can be realized within a single table. When $`W(P)`$ is empty, the only triple is zero.

Suppose $`W(P)`$ is nonempty and let $`J`$ be the closed interval from the smallest to the largest value of $`(w\cdot a)^2`$ on $`W(P)`$. Every prescribed signed vector $`d\in B`$ is attainable under mean matching. Each separate Hopf error satisfies
~~~math
 |d_s^a-d_s|=|d_s^b-d_s|
       \ \ge\ \gamma d_s,\qquad \gamma=2\,\operatorname{dist}(1/2,J).
~~~
One law attains this bound at all 23 lags for any prescribed $`d\in B`$. Consequently, the common signed and two-axis lag set is $`B`$ if $`1/2\in J`$, and is $`\{0\}`$ otherwise, including when $`W(P)`$ is empty.

### The binary support

Write $`\bar x y=c+w`$ for real $`c`$ and imaginary $`w`$. The difference between the mean of the two Hopf deficits at this pair and the signed deficit is
~~~math
c(1-c)+(w\cdot n)^2,
~~~
where $`n`$ is a unit normal to $`P`$. This follows by averaging the [quaternion conjugation formula](https://github.com/the-omega-institute/trureturing-experiments/blob/8deab2a3a865aa1c5cd42f45764c31c914072ae5/experiments/omega-native-shortest-lift-hopf/shortest-lifts.md#the-distinction-between-two-and-three-axes). Both terms are nonnegative because $`0\le c\le1`$. Mean matching forces them to vanish almost surely at every tested pair. There are finitely many lags and, conditional on an orbit, each phase has strictly positive mass. Hence for almost every orbit the restriction holds at all its tested pairs. Every unordered phase pair is covered because the smaller circular separation is at most 20. Distinct signed values on the same orbit therefore have a purely imaginary relative unit in $`P`$.

If three distinct values $`x,y,z`$ occur, let $`u=\bar x y`$ and $`v=\bar x z`$. Both are imaginary units in $`P`$, and $`\bar y z=u\cdot v-u\times v`$. Since its real part is zero, $`u,v`$ are orthogonal. Their cross product then has unit length and is perpendicular to $`P`$, a contradiction. A nonconstant orbit thus uses two signed values and its signed deficit is the corresponding mismatch column.

### The native directions

On a nonconstant binary orbit there is an adjacent change from one signed value $`x`$ to the other $`y`$, so $`y=Gx`$ for an original nonidentity letter. Write $`x=v/\|v\|`$ for an integer state $`v`$. Then $`w=\bar x y=\bar v Gv/\|v\|^2`$ is rational. From $`wr=\bar x\ell x`$, its real part is $`1/2`$, which is equivalent to $`w\cdot\sigma=-1`$. Thus its direction belongs to $`W(P)`$.

Conversely, for $`w\in W(P)`$ take the right factor $`r`$ from the sign triple in its definition. Write $`wr=1/2+u`$, where $`u`$ is rational and imaginary, with $`u^2=-3/4`$. Choose a left factor $`\ell=1/2+v_0`$ with $`v_0\ne-u`$. Put $`X=v_0+u`$, $`Y=Xw`$. The equality $`v_0^2=u^2`$ gives $`v_0X=Xu`$, so $`\ell X\bar r=Y`$. The inverse letter is in the alphabet because both conjugate factors have permitted sign triples. Clearing the denominators of $`X,Y`$ by the same positive integer gives integer payloads of the same nonzero norm. Their normalized relative unit is $`w`$; the reverse change has relative unit $`-w`$. Unchanged bits use the identity.

To realize any finite mixture of words and directions in one table, assign a different odd prime $`q_t`$ to every phase of every word, excluding all primes dividing four times the squared norms of the payloads. A source phase has state $`q_t X_t`$; its designated row uses the gate from $`X_t`$ to $`X_{t+1}`$ and scale $`q_{t+1}/q_t`$. A foreign row's denominator tag divides neither of the two numerator tags, and cannot divide all entries of $`2GX_t`$ because its squared norm is $`4\|X_t\|^2`$. Thus only the designated addressed row passes. Distinct tagged states cannot coincide, since equality would force one tag to divide the other state's payload. The identity is appended last and gives one untagged constant orbit from the unit integer quaternion, which passes no addressed row by the same norm test. Each designated cycle has its specified full-state first return.

### From orbit columns to the optimum

At a mismatch, conjugation by the relative imaginary unit $`w`$ is the half-turn fixing $`w`$ and negating its perpendicular plane. Its correlations on the two axes are $`2q-1`$ and $`1-2q`$, where $`q=(w\cdot a)^2`$. This supplies the displayed triple for any orbit, and the finite set of triples absorbs any stationary mixture, including laws on infinitely many possible histories. The tag construction supplies the converse.

For a lag with $`d_s>0`$, reweight the mixture by each orbit's probability times its mismatch fraction at that lag. After division by $`d_s`$, the reweighted average of $`q`$ is some $`\bar q_s\in J`$. The two signed deviations relative to $`d_s`$ are $`1-2\bar q_s`$ and $`2\bar q_s-1`$, times $`d_s`$. This proves the bound. If $`d_s=0`$, each positive-mass orbit has zero mismatch at that lag and both Hopf deficits vanish. For attainment, take any finite binary mixture for $`d`$, and use for each word the same convex combination of one or two available directions whose squared projections give the point of $`J`$ nearest $`1/2`$. The same reweighted mean is then used at every positive-deficit lag. Any weight on the zero column uses the hold.

## A fixed plane with a variable error

Let $`e=(j+\sqrt2\,k)/\sqrt3`$, so $`P=\operatorname{span}(i,e)`$. A rational vector in $`P`$ must have zero $`j,k`$ components, because the ratio of the two components is $`\sqrt2`$ whenever they are nonzero. Therefore $`W(P)=\{\pm i\}`$. Set
~~~math
 a_\theta=(\cos\theta)i+(\sin\theta)e,\qquad
 b_\theta=-(\sin\theta)i+(\cos\theta)e .
~~~
For this family $`J=\{\cos^2\theta\}`$ and the sharp relative error is $`|\cos 2\theta|`$. At $`\theta=0`$, the separate deficits are $`0`$ and $`2d_s`$. At $`\theta=\pi/4`$, both are $`d_s`$ for every $`d\in B`$. The pair $`j,k`$ has relative direction $`-i`$, so one copy of each of the [23 frozen masks](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/hopf24-masks.json) suffices for every $`\theta`$. Their periods sum to 710 and one hold makes 711 rows.

The known seven-pair construction uses lag columns $`6m(u)/5`$. Multiplying each of its probabilities by $`6/5`$ gives the probabilities for the single-pair table. Their sum is less than $`9/10`$, and all are positive on $`T\in[0.059999999,0.060000001]`$ at spacing $`T/41`$. Thus the signed vector and the mean of the Hopf vectors match the frozen arithmetic Gram there for every $`\theta`$; at $`\pi/4`$ the separate Hopf vectors also match. [Pinned interval argument](https://github.com/the-omega-institute/trureturing-experiments/blob/8deab2a3a865aa1c5cd42f45764c31c914072ae5/experiments/omega-native-shortest-lift-hopf/shortest-lifts.md#an-exact-two-axis-witness)

For every orientation satisfying $`1/2\in J`$, the first positive exact matching span for that arithmetic target is the same as for the coordinate pair $`i,j`$, since both orientations have exactly the hull $`B`$ at every span. It is attained and lies strictly in $`(\tau_{24}+10^{-9},0.059999999)`$, with $`\tau_{24}\in(0.006212,0.006214)`$. The exact first span and the minimum row count for the rotated construction remain open. [Coordinate lag-set and separation proof](https://github.com/the-omega-institute/trureturing-experiments/blob/8deab2a3a865aa1c5cd42f45764c31c914072ae5/experiments/omega-native-shortest-lift-hopf/README.md)

For almost every plane $`P`$, $`W(P)`$ is empty. Indeed, its unit normal must lie on one of countably many great circles $`w^\perp\cap S^2`$ to admit a rational native direction $`w`$. This measure-zero statement concerns the original integral alphabet.

## Exact replay

Save the [joint verifier](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/verify_joint_match.py) and [mask data](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/hopf24-masks.json) in the same directory, and obtain the [frozen kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py). Run from this experiment directory:

    python3 -I -B verify.py /path/to/verify_joint_match.py /path/to/stationary-cap41-native.py

The replay binds the inputs by SHA-256, reuses the rational interval verification of the 23 probabilities, builds the smaller table with the frozen first-passing guard and checks both endpoints of the orientation example and an intermediate value. The proofs of the lag set and the error bound apply to all axes in the stated model; the finite replay checks the arithmetic example.
