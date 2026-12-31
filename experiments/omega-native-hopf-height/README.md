# Fixed native Hopf tables and the cost of precision

One table of 2,841 original guarded rows works for every pair of orthogonal Hopf axes and every positive tolerance on the frozen 24-station arithmetic interval. It preserves the signed lag vector exactly. Only the integer launch states and the stationary mixture vary. A 711-row subtable, on an explicit irrational observation plane, has a sharp fourth-root height law within a specified family of launches. Row count and the size of the integer states therefore control different aspects of precision.

Use the [original guarded model](https://github.com/the-omega-institute/trureturing-experiments/blob/f169d580a16f24ce2ad23e99a54c4be0c60537d0/experiments/omega-native-hopf-orientations/README.md#the-observation-model), with tagged period at most 41, one stationary law, and a shortest signed representative at every sampled origin and lag 1 through 23. The signed deficit $`d_s`$ and two Hopf deficits $`d_s^a,d_s^b`$ are one minus the expected correlations at lag $`s`$. Write $`\Delta_s=(d_s^a+d_s^b)/2-d_s`$. Height means the maximum Euclidean norm of a full integer state on the supported orbits, including its tag. Let $`\mathcal I=[0.059999999,0.060000001]`$ be the arithmetic window at spacing $`T/41`$. The [pinned proof and replay](https://github.com/the-omega-institute/trureturing-experiments/blob/8deab2a3a865aa1c5cd42f45764c31c914072ae5/experiments/omega-native-shortest-lift-hopf/shortest-lifts.md#an-exact-two-axis-witness) give a positive mixture of 23 binary masks and the constant hold for the signed target throughout $`\mathcal I`$. The mask periods sum to 710.

## One table for every axis pair and tolerance

For all orthonormal imaginary axes $`a,b`$ and $`0<\varepsilon\le1`$, the same 2,841-row table realizes the signed target on $`\mathcal I`$ and satisfies, at every sampled lag,
~~~math
 |d_s^a-d_s|,\ |d_s^b-d_s|\le\varepsilon d_s,\qquad
 0\le\Delta_s\le\frac{\varepsilon^2}{16}d_s.
~~~
The supported states can be chosen with height $`O(\varepsilon^{-1})`$, uniformly in the axes and $`T`$. The positive rational row scales are fixed. For each pair of axes, a subtable of at most 1,421 rows, fixed for that pair, suffices for every tolerance.

### Keeping the letters fixed

Choose the four sign triples $`\sigma=(\sigma_1,\sigma_2,\sigma_3)`$ with coordinate product $`+1`$, one from each antipodal pair. Read a triple as an imaginary quaternion. Put $`r=(1+\sigma)/2`$, $`X_0=j`$, $`Y_0=\sigma_1 k`$, and $`w_0=\bar X_0Y_0=-\sigma_1 i`$. The quaternion $`w_0r`$ has scalar part $`1/2`$ because $`w_0\cdot\sigma=-1`$. Its other entries are $`\pm1/2`$, since left multiplication by a signed coordinate unit permutes coordinates up to sign. Hence $`\ell=X_0(w_0r)\bar X_0`$ is an allowed left factor. The letter $`G(v)=\ell v\bar r`$ carries $`X_0`$ to $`Y_0`$, and the inverse letter uses both conjugate factors.

For coprime integers $`A,B`$ put $`z=A+B\sigma`$ and $`N=\|z\|^2=A^2+3B^2`$. Because $`z`$ commutes with $`r`$, the same letters carry $`X=X_0z`$ to $`Y=Y_0z`$ and back. The two payloads have norm $`\sqrt N`$, are orthogonal, and have normalized relative unit
~~~math
 w=\bar z\,w_0\,z/N .
~~~
For real $`A,B`$ with $`N>0`$, write $`z/\sqrt N=\cos t+(\sigma/\sqrt3)\sin t`$. The conjugation rotates through angles $`-2t`$ about $`\sigma`$, so these directions fill the unit circle cut by $`w\cdot\sigma=-1`$. Replacing a direction and sign triple by their negatives leaves the squared Hopf projections unchanged.

### Keeping the addresses fixed

Choose distinct odd tags $`q\equiv2\pmod3`$. Such a prime never divides $`A^2+3B^2`$ for coprime $`A,B`$. If $`B\ne0\bmod q`$ and the norm were zero modulo $`q`$, then $`-3`$ would have a square root and $`x^2+x+1`$ would have a root other than 1 modulo $`q`$. That would give an element of order 3 in a group of order $`q-1`$. If $`B=0\bmod q`$, divisibility forces $`A=0\bmod q`$, also impossible. There are infinitely many primes in the chosen class. If a finite list contained them all, it would include 2; three times their product minus one would be an odd integer congruent to 2 modulo 3 with a prime factor of that class outside the list.

For each of the four letters make one copy of the 23 masks. Assign distinct tags to all 2,840 phases. A phase uses the forward letter, its inverse, or the identity according to its bit and the next bit, with scale $`q_{\rm next}/q_{\rm source}`$. Append one identity hold. For any launch in the specified family the intended row takes its tagged state to the intended successor. At a foreign row the odd denominator prime divides neither numerator tag. It cannot divide all coordinates of the doubled letter image of the payload: their squared norm is $`4N`$, coprime to the prime. Thus the intended row is first to pass. The untagged unit state passes only the final hold. Distinct tags give distinct states by the same norm exclusion, so each phase cycle has its specified first return. At the same phase, distinct launches give distinct states because left multiplication by its fixed basis quaternion is invertible. Therefore a stationary mixture can use multiple launches of the very same mask and rows.

### Approximating with bounded height

The [quarter-arc argument](https://github.com/the-omega-institute/trureturing-experiments/blob/64f049a50ae918cb3e40b83e51e2e2495ca4ce11/experiments/omega-native-hopf-approximation/README.md#every-quarter-arc-meets-a-real-native-sign-plane) gives at most two real native circle directions in the plane of $`a,b`$ whose squared projections onto both axes average to $`1/2`$ with the same probabilities. Use signs from the four selected circles, and represent each direction by a real pair $`(A_*,B_*)`$ of Euclidean norm one. Round the coordinates of $`L(A_*,B_*)`$ to the nearest integers for $`L\ge2`$, then divide by their common divisor. The division leaves the direction unchanged. Rescaling the rounded quaternion by $`1/L`$ gives an error at most $`\sqrt3/L`$ before unit normalization; the unrounded quaternion has norm at least one. Normalization increases this bound by at most two, since $`\|u/\|u\|-v/\|v\|\|\le2\|u-v\|/\|u\|`$ for nonzero $`u,v`$. Conjugation on the unit sphere contributes another factor of two. Thus the relative half-turn direction differs from its ideal value by at most $`4\sqrt3/L`$. Take $`L=\lceil16\sqrt3/\varepsilon\rceil`$. The payload norm is $`O(L)`$, and its tag belongs to the fixed list.

Use the same one- or two-direction mixture for every mask. The signed deficit is unchanged, since it is one on a mismatch and zero on a match for either launch. How far a squared projection moves is at most twice the direction error. The Hopf deficit on a mismatch is twice one minus the squared projection, so its error is at most $`\varepsilon`$. The mean excess on a mismatch is the square of the normal component, at most $`(\varepsilon/4)^2`$. Averaging over masks and phases gives the bounds including zero-deficit lags. A fixed pair uses at most two circle families, and their preassigned row scales work for every tolerance and span.

## Sharp height exponent in a 711-row launch family

Let $`e=(j+\sqrt2\,k)/\sqrt3`$ and use the axes $`i,e`$. The only rational unit directions in their plane are $`\pm i`$, so the exact common lag set is zero by the [orientation theorem](https://github.com/the-omega-institute/trureturing-experiments/blob/f169d580a16f24ce2ad23e99a54c4be0c60537d0/experiments/omega-native-hopf-orientations/README.md#a-fixed-plane-with-a-variable-error). Use only the 711 rows for $`\sigma=(1,-1,-1)`$. There are stationary laws with the signed target exact, the $`i`$ readout exact, and relative $`e`$ deficit excess at most $`\varepsilon`$ throughout $`\mathcal I`$, at height $`O(\varepsilon^{-1/4})`$.

Conversely, consider the launch family consisting of the hold and the coprime $`(A,B)`$ launches defined above for these 711 rows. If both separate relative errors are at most $`0<\varepsilon\le1/4`$ at any sampled lag with positive deficit, its height must satisfy $`H\ge(1296\varepsilon)^{-1/4}`$. The exponent $`1/4`$ is sharp in this family.

### Pell launches for the upper bound

Direct multiplication using $`z=A+B(i-j-k)`$ and $`w=\bar z(-i)z/N`$ gives
~~~math
 w_i=\frac{B^2-A^2}{N},\qquad
 w_j=\frac{2B(B-A)}{N},\qquad
 w_k=\frac{2B(B+A)}{N}.
~~~
For $`A>0`$ and $`t=B/A`$, the direction lies in the observation plane when $`w_k=\sqrt2\,w_j`$. Besides the solution $`B=0`$, this gives $`t_*=3+2\sqrt2`$. At $`t_*`$ the squared $`i`$-projection is less than $`1/9`$, since $`0<(t_*^2-1)/(1+3t_*^2)<1/3`$.

Take $`p_m+q_m\sqrt2=(1+\sqrt2)^m`$ for $`m\ge1`$, and $`(A,B)=(q_m,3q_m+2p_m)`$, reducing by their common divisor. The identity $`p_m^2-2q_m^2=(-1)^m`$ gives
~~~math
 |B/A-t_*|=\frac{2}{q_m^2(p_m/q_m+\sqrt2)}.
~~~
Also $`q_{m+1}=p_m+q_m\le3q_m`$, and the denominators increase without bound. For the unit normal $`n=(k-\sqrt2\,j)/\sqrt3`$, the component $`w\cdot n`$ is $`O(q_m^{-2})`$ by the displayed rational formula, whose denominator has no zeros on the real $`t`$ axis. Write $`q=w_i^2<1/2`$ for the Pell launch. Mix it with the base $`A=1,B=0`$ launch with weight $`\lambda=1/(2(1-q))`$ on the Pell launch. The $`i`$-projection square now averages to $`1/2`$, and the relative $`e`$ deficit excess is $`2\lambda(w\cdot n)^2=O(q_m^{-4})`$. Choose the first denominator above a constant times $`\varepsilon^{-1/4}`$; the growth bound yields height $`O(\varepsilon^{-1/4})`$. Both launches use the same letters and tags, and the same mixture on every mask makes the relative excess independent of the lag and span.

### Lower bound for mixtures of the allowed launches

At a positive-deficit lag, reweight the law by each orbit's probability times its mismatch fraction and divide by $`d_s`$. Under this probability law, $`d_s^i/d_s=2(1-\mathbb E q)`$. Thus $`\mathbb E q\le5/8`$, and the fraction with $`q\le3/4`$ is at least $`1/6`$. On that subset $`w_i\ge-\sqrt3/2>-7/8`$. Using $`w_i=-1+4B^2/N`$ then gives $`B^2\ge N/32`$.

Put $`U=(A+B)+\sqrt2(A-B)`$. Its algebraic norm is a nonzero integer for every nonzero integer pair. The conjugate has absolute value at most $`3\sqrt N`$, so $`|U|\ge1/(3\sqrt N)`$. The displayed formula for $`w`$ gives $`w\cdot n=2BU/(\sqrt3 N)`$. In particular,
~~~math
 (w\cdot n)^2\ge \frac{1}{216N^2}\ge \frac{1}{216H^4}
 \quad\text{on the subset }q\le3/4 .
~~~
Here every positive-mass launch has $`\sqrt N\le H`$ because its integer tag is at least one. The squared normal component is the mean excess on a mismatch. Hence $`\Delta_s/d_s\ge1/(1296H^4)`$, while the two required relative errors imply $`\Delta_s/d_s\le\varepsilon`$. This proves the height bound. The optimal exponent among arbitrary native tables is open.

## A height obstruction for arbitrary native tables

In the plane with unit normal $`n=(1,\sqrt2,\sqrt3)/\sqrt6`$, every stationary law in the original shortest-lift model at height $`H\ge1`$ satisfies
~~~math
 \Delta_s\ge \frac{d_s}{1296H^{16}}
 \qquad(1\le s\le23).
~~~
For integer states $`v,u`$ representing a pair, set $`D=\|v\|\,\|u\|\le H^2`$. The scalar and vector parts of $`\bar x y=c+w`$ have integer numerators over $`D`$. For $`c>0`$, $`c\ge H^{-2}`$, so the pair's mean excess $`c(1-c)+(w\cdot n)^2`$ is at least $`(1-c)/H^2`$. For $`c=0`$, the imaginary numerator vector $`(r_1,r_2,r_3)`$ has norm $`D`$. The algebraic integer $`r_1+r_2\sqrt2+r_3\sqrt3`$ is nonzero by rational linear independence. Its conjugates have a nonzero integer product. The other three have absolute value at most $`\sqrt6D`$, so division by $`\sqrt6D`$ gives $`|w\cdot n|\ge1/(36D^4)`$. This pair has signed deficit one. Its mean excess is therefore at least $`1/(1296H^{16})`$. These two cases cover all sampled pairs, including $`c=1`$ where the signed deficit is zero. Averaging proves the claim independently of row count.

## Exact replay

Save the [joint verifier](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/verify_joint_match.py) beside its [mask data](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/hopf24-masks.json), and obtain the [frozen kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py). Run from this directory:

    python3 -I -B verify.py /path/to/verify_joint_match.py /path/to/stationary-cap41-native.py

The replay binds the three inputs by SHA-256, reuses the rational interval verification of the 23 weights, checks the fixed table and its addresses, and verifies the Pell examples with outward rational enclosures. The universal quantifiers and the height exponents follow from the arguments above.
