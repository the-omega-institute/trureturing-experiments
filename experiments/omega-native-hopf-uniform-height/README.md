# Sharp uniform height for two Hopf readings

At tagged period at most 41, the same 2,841-row guarded quaternion table matches the signed 24-station arithmetic target exactly and approximates two orthogonal Hopf readings to relative error ε at full integer height of order ε⁻¹⁄². The upper bound is uniform in the axes. The matching worst-plane lower bound covers all stationary mixtures of the table's four specified launch families. One stationary law can also approximate every Hopf axis in a designated observation plane, at the same height order.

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

## Worst-plane lower bound for all mixtures of the four families

Fix a height budget $`H\ge1`$. Direct multiplication gives the kth coordinate of every mismatch direction in a specified family, up to reversing the sign of the direction, as
~~~math
 w_k=-\frac{2\sigma_3B(A+B)}{N},\qquad N=A^2+3B^2 .
~~~
If $`B(A+B)=0`$, the direction is along $`i`$ or $`j`$. Indeed $`w_k=0`$ and $`w\cdot\sigma=-1`$ cut the unit coordinate circle in exactly $`-\sigma_1 i`$ and $`-\sigma_2 j`$, by squaring the linear equation. Otherwise $`B`$ and $`A+B`$ are nonzero integers. The larger of their absolute values is at least $`\sqrt N/\sqrt7`$, since $`|A|`$ is at most twice that larger value. Their product in absolute value is at least the larger value, so $`|w_k|\ge2/(\sqrt7\sqrt N)\ge1/(2H)`$. The final inequality uses the full-state height bound, which implies $`\sqrt N\le H`$.

Tilt the plane by choosing the unit normal
~~~math
 n_H=\frac{k+t(i+j)}{\sqrt{1+2t^2}},\qquad t=\frac1{8H}.
~~~
For a direction along $`i`$ or $`j`$, $`|n_H\cdot w|=t/\sqrt{1+2t^2}\ge1/(16H)`$. For every other launch, the perturbation of the numerator $`w_k`$ has absolute value at most $`\sqrt2t\le1/(4H)`$. Dividing the remaining lower bound $`1/(4H)`$ by $`\sqrt{1+2t^2}\le2`$ again gives at least $`1/(16H)`$. These pointwise estimates hold for mismatches from any of the four families at that budget, including laws that mix them. Hence for every orthonormal basis $`a,b`$ of this tilted plane and each lag with $`d_s>0`$,
~~~math
 \max(|d_s^a-d_s|,|d_s^b-d_s|)\ \ge\ \Delta_s\ \ge\ \frac{d_s}{256H^2}.
~~~
For the frozen arithmetic interval there is positive signed deficit at lag one because the positive masks are nonconstant. Together with the uniform upper bound this proves the worst-plane exponent $`1/2`$ for the stated launch families. If both separate errors must be at most ε and the relative mean excess at most ε²/16, this lower bound requires worst-plane height of order at least ε⁻¹. The [first-order construction](https://github.com/the-omega-institute/trureturing-experiments/blob/018c3a3f94522ddf7c887bf5eca07c1d6069e92e/experiments/omega-native-hopf-height/README.md#approximating-with-bounded-height) attains that stronger requirement at the same order. The worst plane depends on the height budget. The faster fourth-root law in the earlier fixed Pell plane concerns a single plane; the uniform lower bound here concerns the four stated launch families, leaving the optimal uniform exponent over unrestricted native tables open.

## Exact replay

Run `python3 -I -B verify.py` from this directory. The script checks both interpolation charts at rational test directions with an exact two-axis ideal mixture and checks the tilted-plane lower bound for a finite set of heights across all four families. The replay uses rational arithmetic and checks the coordinate formula against quaternion multiplication. The proof above covers the universal estimates; the original table, its guard replay and the arithmetic certificate are inherited at the linked revisions.
