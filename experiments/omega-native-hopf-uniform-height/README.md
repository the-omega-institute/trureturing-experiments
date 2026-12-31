# Sharp uniform height for two Hopf readings

At tagged period at most 41, the same 2,841-row guarded quaternion table matches the signed 24-station arithmetic target exactly and approximates two orthogonal Hopf readings to relative error ε at full integer height of order ε⁻¹⁄². The upper bound is uniform in the axes. The matching worst-plane lower bound holds for every native table and stationary law satisfying the shortest-lift condition, already at lag one. One stationary law can also approximate every Hopf axis in a designated observation plane, at the same height order.

Fix the [original model and the four launch families](https://github.com/the-omega-institute/trureturing-experiments/blob/018c3a3f94522ddf7c887bf5eca07c1d6069e92e/experiments/omega-native-hopf-height/README.md#keeping-the-letters-fixed). Each family copies the same 23 binary masks of total tagged period 710. An orbit in the family for the sign triple $`\sigma`$ uses the orthogonal quaternion payloads $`X=jz`$ and $`Y=\sigma_1kz`$, with $`z=A+B\sigma`$ for coprime integers $`A,B`$. The signs have coordinate product +1. The table's fixed tags and positive rational scales let every such launch follow its assigned mask. The last row is the hold. The height $`H`$ bounds the Euclidean norm of each supported full state, including the tag.

Let $`d_s`$ be the signed deficit and $`d_s^u`$ the Hopf deficit on the unit imaginary axis $`u`$ at lag $`s`$. The [pinned arithmetic comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/8deab2a3a865aa1c5cd42f45764c31c914072ae5/experiments/omega-native-shortest-lift-hopf/shortest-lifts.md#an-exact-two-axis-witness) gives the positive mask mixture for the exact signed target at every span in $`[0.059999999,0.060000001]`$. At a mismatch in a mask the relative quaternion is a unit imaginary vector $`w`$ or $`-w`$, so the signed deficit is 1 and the Hopf deficit is $`2(1-(u\cdot w)^2)`$. At a match both deficits are zero. The pairwise signed representatives are shortest at every sampled origin and lag because the two payloads are orthogonal. Mixing the same law on launch directions within every mask makes the relative Hopf deficit depend only on the second moment of the directions.

## Second-order interpolation with the rows fixed

The [quarter-arc lemma](https://github.com/the-omega-institute/trureturing-experiments/blob/64f049a50ae918cb3e40b83e51e2e2495ca4ce11/experiments/omega-native-hopf-approximation/README.md#every-quarter-arc-meets-a-real-native-sign-plane) gives, for each orthonormal pair $`a,b`$, a mixture of at most two real unit directions in their plane from the native sign circles. Each squared projection onto $`a,b`$ averages to $`1/2`$. A direction can be negated without changing its second moment, so the four selected sign triples suffice.

For either chosen direction, use the chart $`z(t)=1+t\sigma`$ or $`z(t)=t+\sigma`$, with $`-1\le t\le1`$, according to whether $`|A|\ge|B|`$ or $`|B|\ge|A|`$ in a nonzero real parameter pair. Put $`u(t)=z(t)/\|z(t)\|`$, $`w(t)=\bar u(t)w_0u(t)`$ with $`w_0=-\sigma_1 i`$, and $`M(t)=w(t)w(t)^{\mathsf T}`$. For either chart $`\|z\|\ge1`$ and $`\|z'\|\le\sqrt3`$. With $`r=\|z\|`$, differentiation gives $`|r'|\le \|z'\|`$, $`0\le r''\le\|z'\|^2/r`$, $`\|u'\|\le\|z'\|/r`$ and $`u''=-(2u'r'+ur'')/r`$. Thus
~~~math
 \|w'\|\le2\sqrt3,\qquad \|w''\|\le24,\qquad
 \|M''\|_{\rm op}\le 2\|w''\|+2\|w'\|^2\le72.
~~~
The bounds follow from the product rule and multiplicativity of quaternion norms, then the operator norm of a rank-one matrix.

Choose an integer $`m\ge1`$. If $`t`$ is a grid point with denominator $`m`$, keep that launch. Otherwise write $`t=(1-\lambda)t_-+\lambda t_+`$ between adjacent points of the grid in $`[-1,1]`$. Use the two launches at $`t_-,t_+`$ with those probabilities. Taylor's formula about $`t`$ cancels the linear term exactly, and the average squared distance to $`t`$ is $`\lambda(1-\lambda)/m^2\le1/(4m^2)`$. Consequently the interpolated second moment differs from $`M(t)`$ in operator norm by at most $`9/m^2`$. The grid launches have primitive integer parameters of size at most $`m`$ after dividing by their gcd. If $`Q`$ is the largest fixed tag, the full state height is at most $`2Qm`$.

Use these probabilities within each selected direction and distribute the resulting mixture over every mask. This keeps the signed target exact. For both axes at every lag,
~~~math
 |d_s^a-d_s|,\ |d_s^b-d_s|\le \frac{18}{m^2}d_s .
~~~
For the mean excess $`\Delta_s=(d_s^a+d_s^b)/2-d_s`$, the mismatch contribution is $`(n\cdot w)^2`$, where $`n`$ is a unit normal to the plane. Each original real direction lies in the plane, so $`|n\cdot w(t_\pm)|\le 2\sqrt3|t_\pm-t|`$. Averaging the squares gives $`0\le\Delta_s\le3d_s/m^2`$. These estimates multiply the mismatch probability, so they include zero-deficit lags. The same at most 1,421 rows suffice for a fixed pair and every $`m`$, since each grid bracket reuses its family's rows. Taking $`m=\lceil\sqrt{18/\varepsilon}\rceil`$ proves the uniform upper bound.

### One law for all axes in a plane

Fix a plane $`P`$. Its real native circle directions meet every closed quarter-arc of its unit circle. Write a projective direction in an orthonormal basis of $`P`$ at angle $`\theta`$ with angles taken modulo $`\pi`$. The second moment restricted to $`P`$ equals $`I/2`$ plus a traceless part with coordinates $`(\cos 2\theta,\sin 2\theta)/2`$. The doubled-angle images meet every closed semicircle. Their convex hull is compact and contains zero, because a strict separating linear functional would place the images in an open semicircle. By the planar convex-hull theorem of Carathéodory, at most three directions therefore have second moment $`\Pi_P/2`$, where $`\Pi_P`$ is orthogonal projection onto $`P`$. Apply the same interpolation to each of those directions. The operator error bound gives $`|d_s^a-d_s|\le18d_s/m^2`$ for every unit axis $`a`$ in $`P`$ under a single stationary law, using at most 2,131 of the fixed rows. No basis inside $`P`$ needs to be distinguished.

## Worst-plane lower bound for arbitrary native tables

The lower bound only needs the first lag. On an adjacent pair let $`V`$ be the nonzero integer source state, let $`x=V/\|V\|`$, and let $`y`$ be the normalized successor. The row scale is positive, so an identity row gives $`y=x`$ and any other row gives $`y=\ell x\bar r`$. Write $`\bar x y=c+w`$, with scalar $`c`$ and imaginary part $`w`$. The shortest-lift condition is $`c\ge0`$. For orthonormal $`a,b`$ with unit normal $`n`$, the pair's contribution to their mean excess over the signed deficit is
~~~math
 g=c(1-c)+(w\cdot n)^2 .
~~~
Indeed the signed deficit is $`1-c`$ and the Hopf deficit on $`a`$ is $`2(1-c^2-(a\cdot w)^2)`$; use $`\|w\|^2=1-c^2`$ to average over $`a,b`$. An identity row has zero signed deficit and zero excess.

For a nonidentity row, $`2G`$ is integral, where $`G:V\mapsto\ell V\bar r`$. Hence $`c=\langle V,GV\rangle/\|V\|^2`$ has a half-integer numerator over $`\|V\|^2`$. If $`c>0`$ then $`c\ge1/(2H^2)`$ at height at most $`H`$, and $`g\ge(1-c)/(2H^2)`$ for any normal.

When $`c=0`$, the relative quaternion is the unit imaginary vector $`w`$. Since $`wr=\bar x\ell x`$ has scalar 1/2 and $`r=(1+\sigma)/2`$, it follows that $`w\cdot\sigma=-1`$. The two directions on this circle with $`w_k=0`$ are $`w^{(1)}=-\sigma_1 i`$ and $`w^{(2)}=-\sigma_2 j`$. For either endpoint $`w^{(e)}`$,
~~~math
 \|w-w^{(e)}\|=\frac{\|\ell V - V w^{(e)}r\|}{\|V\|}.
~~~
This follows from $`\ell V=Vwr`$ and norm multiplicativity. The numerator vector has half-integer coordinates, since $`\ell`$ and $`w^{(e)}r`$ do and $`V`$ is integral. Unless $`w`$ is that endpoint the norm on the left is therefore at least $`1/(2H)`$.

To turn this into a normal-coordinate bound, put $`p_j=-\sigma_j w_j`$ for the three spatial coordinates. Then $`\sum_j p_j=\sum_j p_j^2=1`$, so $`p_1p_2=-p_3(1-p_3)`$. If $`0<|p_3|\le1/4`$, the larger of $`|p_1|,|p_2|`$ is at least $`|1-p_3|/2`$, and the smaller is at most $`2|p_3|`$. The larger coordinate differs from 1 by at most $`3|p_3|`$, by the sum identity. The corresponding coordinate endpoint is therefore within $`\sqrt{14}|p_3|\le4|w_k|`$ of $`w`$. It follows that $`|w_k|\ge1/(8H)`$. For $`|p_3|>1/4`$ the same bound follows from $`H\ge1`$. If $`p_3=0`$, the sum and product identities give exactly the two axis directions named above.

Now fix $`H`$ and tilt the plane by choosing the unit normal
~~~math
 n_H=\frac{k+t(i+j)}{\sqrt{1+2t^2}},\qquad t=\frac1{32H}.
~~~
At either coordinate endpoint, $`|n_H\cdot w|=t/\sqrt{1+2t^2}\ge1/(64H)`$. At any other $`c=0`$ direction, $`|w_k|\ge1/(8H)`$ and the perturbation of the numerator is at most $`\sqrt2t\le1/(16H)`$. Since the denominator is at most 2, this case also gives $`|n_H\cdot w|\ge1/(64H)`$. Combining the $`c=0`$ and $`c>0`$ cases gives a pointwise excess of at least $`(1-c)/(4096H^2)`$ on every adjacent shortest pair, including constant pairs. Taking expectations gives, for every orthonormal basis $`a,b`$ of the tilted plane,
~~~math
 \max(|d_1^a-d_1|,|d_1^b-d_1|)\ \ge\ \Delta_1\ \ge\ \frac{d_1}{4096H^2}.
~~~
This uses every actual original letter and does not bound the number of rows or their rational scales. At each span in the frozen interval the lag-one signed deficit is positive, because the positive masks are nonconstant. Since a uniform prescription must work for this plane at budget $`H`$, the fixed-table upper bound and this lower bound give the sharp worst-plane exponent 1/2 over all original tables. More generally, for separate relative tolerance ε and relative mean-excess tolerance η in $`(0,1]`$, the sharp worst-plane height order is $`\max(\varepsilon^{-1/2},\eta^{-1/2})`$. The upper bound follows by taking $`m\ge\max(\sqrt{18/\varepsilon},\sqrt{3/\eta})`$. The lower bound follows because $`\Delta_1/d_1\le\min(\varepsilon,\eta)`$ is necessary. In particular, for relative mean excess at most ε²/16 the worst-plane height order is ε⁻¹. The [first-order construction](https://github.com/the-omega-institute/trureturing-experiments/blob/018c3a3f94522ddf7c887bf5eca07c1d6069e92e/experiments/omega-native-hopf-height/README.md#approximating-with-bounded-height) attains that stronger requirement at the same order. The tilted plane depends on the height budget. A single fixed plane can have a different cost, as the earlier Pell plane illustrates.

## Exact replay

Run `python3 -I -B verify.py` from this directory. The script checks both interpolation charts at rational test directions with an exact two-axis ideal mixture and checks the tilted-plane lower bound for finitely many initial states and all 64 nonidentity native factor pairs. The replay uses exact rational and integer arithmetic, including independent quaternion evaluation of every factor pair in the scan. The proof above covers the universal estimates; the original table, its guard replay and the arithmetic certificate are inherited at the linked revisions.
