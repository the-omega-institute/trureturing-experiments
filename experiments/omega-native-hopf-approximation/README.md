# Approximate matching for arbitrary Hopf axes

For almost every pair of orthogonal Hopf observation axes, a native shortest-lift history cannot match both reads to a nonzero signed lag profile exactly. We prove that the same model can approximate both reads to arbitrary accuracy while keeping the signed profile exact. The exact limits of three-way matching are the same for every orientation. A quantitative converse transfers the frozen arithmetic separator to simultaneous readout errors.

Use the original guarded letters, integer states, positive rational row scales, tagged periods at most 41, one stationary law, and pairwise shortest lifts at every origin and lag from 1 through 23, as in the [orientation theorem](https://github.com/the-omega-institute/trureturing-experiments/blob/f169d580a16f24ce2ad23e99a54c4be0c60537d0/experiments/omega-native-hopf-orientations/README.md#the-observation-model). Denote the signed deficit vector by $`d`$, the Hopf deficit vectors for orthonormal axes $`a,b`$ by $`d^a,d^b`$, and the finite cyclic binary mismatch hull by $`B`$. For any axes, any prescribed $`d\in B`$, and any $`\varepsilon>0`$, one native table and one stationary law realize the signed deficit exactly and satisfy, for every sampled lag $`s`$,
~~~math
 |d_s^a-d_s|\le\varepsilon d_s,\qquad
 |d_s^b-d_s|\le\varepsilon d_s,\qquad
 0\le\frac{d_s^a+d_s^b}{2}-d_s\le\frac{\varepsilon^2}{16}d_s.
~~~
For the frozen arithmetic Gram on $`[0.059999999,0.060000001]`$, at most 1,421 rows suffice for each fixed pair of axes and tolerance, with stationary mixture weights allowed to vary with the span.

## Every quarter-arc meets a real native sign plane

Take any orthonormal pair $`u,v`$ of real vectors in $`\mathbb R^3`$. Let $`\sigma_1,\ldots,\sigma_4`$ be the sign triples of product $`+1`$. They sum to zero and satisfy $`\sum_i \sigma_i\sigma_i^{\mathsf T}=4I`$. For the quarter-arc $`w(t)=u\cos t+v\sin t`$, $`0\le t\le\pi/2`$, we show that $`|\sigma_i\cdot w(t)|=1`$ for some $`i,t`$.

Suppose there is no such point. For each $`i`$, the absolute value is then either strictly above 1 throughout the arc or strictly below 1 throughout. Put $`A_i=\sigma_i\cdot u`$ and $`B_i=\sigma_i\cdot v`$. There is an above-1 index by $`\sum_i A_i^2=4`$ and the absence of equality. Each such index has $`A_iB_i>1`$, since its sign cannot change along the arc; every below-1 index has $`A_iB_i>-1`$. The identity $`\sum_i A_iB_i=0`$ forces exactly one above-1 index, since with at least two the sum is strictly positive. Name it $`i=1`$ and simultaneously negate all $`A_i,B_i`$ if needed, so $`A_1,B_1>1`$. For $`i>1`$ the inequality $`(1+A_i)(1+B_i)>0`$ implies
~~~math
 \sum_{i>1} A_iB_i> -3-\sum_{i>1} A_i-\sum_{i>1} B_i
 =A_1+B_1-3.
~~~
It follows that $`\sum_i A_iB_i>A_1B_1+A_1+B_1-3>0`$, a contradiction. An absolute value of 1 supplies a sign triple with dot product $`-1`$, using its negative if necessary.

In the plane spanned by $`a,b`$, apply the quarter-arc result first to $`(a+b)/\sqrt2,(a-b)/\sqrt2`$ and then to $`(a+b)/\sqrt2,(-a+b)/\sqrt2`$. The first arc gives a real unit direction with squared projection onto $`a`$ at least $`1/2`$; the second gives one with squared projection at most $`1/2`$. Thus choose one or two real directions in the plane satisfying the real native sign condition, with a probability mixture averaging the squared projection to $`1/2`$. Since both are in the plane, the squared projections onto $`b`$ average to $`1/2`$ as well.

## Rational approximation and a uniform row count

Each real direction lies on a circle $`w\cdot\sigma=-1`$, $`\|w\|=1`$ with a rational point $`w_0=-\sigma_i e_i`$ and a rational affine plane. Rational points are dense on this circle. To see this, intersect lines through $`w_0`$ with the circle. For a rational direction $`h`$ in the linear plane $`\sigma^\perp`$, the second point is
~~~math
 w_0-\frac{2\,w_0\cdot h}{\|h\|^2}\,h .
~~~
Rational line directions are dense using any rational basis of $`\sigma^\perp`$. The second-intersection formula is continuous on unit directions. Every circle point other than $`w_0`$ occurs along its chord from $`w_0`$, and $`w_0`$ itself is rational. Approximate each of the one or two chosen directions within Euclidean distance $`\delta=\varepsilon/4`$, preserving its sign plane but allowing it to leave $`P`$.

The native rational half-turn construction supplies integer endpoints for each approximating direction. Use the same direction mixture for every binary word of a finite representation of $`d`$. The endpoints remain orthogonal on mismatches, so the signed deficit is exactly the binary mixture and all pairs remain shortest. For either unit axis $`z`$, if the ideal and approximating directions are $`w,\tilde w`$, then
~~~math
 \left| (z\cdot\tilde w)^2-(z\cdot w)^2\right|\le2\delta.
~~~
The Hopf deficit differs by at most $`4\delta`$ per mismatch, and both ideal mixture deficits equal the signed one. Also $`|\tilde w\cdot n|\le\delta`$ for the normal $`n`$ to $`P`$. On a mismatch, the excess of the average Hopf deficit over the signed deficit is $`(\tilde w\cdot n)^2`$. This gives the claimed linear separate error and quadratic mean excess after multiplying by the mismatch probabilities. A zero lag contributes zero to each observation.

Distinct global prime phase tags realize the finite mixture on one native table. For the frozen arithmetic family use the 23 certified masks of total period 710 and the same direction mixture for all of them. There are at most two copies of each mask and a constant hold, hence at most 1,421 rows. The signed weights from the pinned binary construction apply throughout the interval, so the relative error bounds are uniform in span and lag. The size of integer payloads and tags is allowed to depend on the requested tolerance.

## Converse and the exact diagonal of the closure

Put $`\Delta_s=(d_s^a+d_s^b)/2-d_s`$. For every admissible law there is $`\hat d\in B`$ such that
~~~math
 |d_s-\hat d_s|\le 2\Delta_s+656\sum_{r=1}^{20}\Delta_r
 \qquad(1\le s\le23).
~~~
In particular, $`\operatorname{dist}_\infty(d,B)\le13122\|\Delta\|_\infty`$. This estimate makes no exact mean-matching assumption.

For a signed pair write $`\bar x y=c+w`$, and let $`n`$ be a unit normal to the observation plane. The mean excess for that pair is $`g=c(1-c)+(w\cdot n)^2`$, with $`0\le c\le1`$. On a periodic orbit call a pair good if $`g\le1/16`$. First consider an orbit on which every pair is good. A pair with $`c\ge1/2`$ has $`1-c\le2g`$, so its Euclidean distance is at most $`1/2`$. A chain of two such pairs has endpoint distance at most 1, hence endpoint inner product at least $`1/2`$. Thus the relation $`c\ge1/2`$ is an equivalence relation on the phase values. For any pair in different classes, $`c\le 2g\le1/8`$.

There are at most two classes. If $`x,y,z`$ lie in three different classes, write $`\bar x y=c+u`$, $`\bar x z=c'+v`$. All three pairwise scalar parts are in $`[0,1/8]`$. Therefore $`|u\cdot v|\le1/8`$, using $`\operatorname{Re}(\bar y z)=cc'+u\cdot v`$ and $`0\le cc'\le1/64`$. Both normal components have magnitude at most $`1/4`$. Their planar projections have squared norms at least $`59/64`$ and mutual inner product of absolute value at most $`3/16`$. Consequently
~~~math
 |(u\times v)\cdot n|^2\ge (59/64)^2-(3/16)^2=3337/4096 .
~~~
On the other hand, $`\operatorname{Im}(\bar y z)=cv-c'u-u\times v`$ and its normal component has absolute value at most $`1/4`$. The triangle inequality gives $`|(u\times v)\cdot n|\le1/4+2(1/8)(1/4)=5/16`$, a contradiction. The binary word of class labels has mismatch indicator zero for $`c\ge1/2`$ and one for $`c<1/2`$. Its pointwise discrepancy from $`1-c`$ is at most $`2g`$.

On the remaining orbits use the constant binary word. The signed deficit at any sampled pair is at most one. An orbit in this second class has some unordered pair with $`g>1/16`$. For period $`p\le41`$, one ordering of that pair has lag at most 20, and reversing the pair does not change $`g`$. Thus the indicator of the second class is bounded by $`16\sum_{r=1}^{20}\sum_{t=0}^{p-1}g(t,t+r)`$. Conditional phase averaging turns the inner sum into $`p`$ times the lag mean. Taking expectations gives probability at most $`16\cdot41\sum_{r=1}^{20}\Delta_r`$. Averaging the selected binary columns over all orbits gives $`\hat d\in B`$ and the claimed estimate.

It follows that the closure of attainable lag triples meets the diagonal precisely in $`\{(d,d,d):d\in B\}`$, for every orientation. The approximation gives inclusion in one direction. In the other direction, apply the estimate to any convergent sequence of triples with diagonal limit. Then $`\Delta`$ tends to zero, and $`B`$ is closed. Consequently the first 24-station matching span in this diagonal slice of the closure is the same attained first span as for the coordinate axes. For almost every plane, the only exactly attainable diagonal point is zero. The strict numerical bracket for the first span in the closure is inherited from the [frozen arithmetic separation](https://github.com/the-omega-institute/trureturing-experiments/blob/8deab2a3a865aa1c5cd42f45764c31c914072ae5/experiments/omega-native-shortest-lift-hopf/README.md#an-order-11-leakage-bound-for-the-binary-hull).

If all three readout vectors approximate a target $`v`$ to absolute error at most $`\eta`$ in the maximum norm, then $`\|\Delta\|_\infty\le2\eta`$. The triangle inequality gives $`\operatorname{dist}_\infty(v,B)\le26245\eta`$. In particular any linear functional $`\Lambda`$ nonnegative on $`B`$ with $`\Lambda\cdot v<0`$ gives the common error floor $`-\Lambda\cdot v/(26245\|\Lambda\|_1)`$. This applies to the pinned binary separator at every span where its target pairing is strictly negative.

## One exact axis in a plane with no rational directions

Let $`n=(1,\sqrt2,\sqrt3)/\sqrt6`$ and $`P=n^\perp`$. The three numbers $`1,\sqrt2,\sqrt3`$ are rationally linearly independent. Indeed squaring a relation $`y\sqrt2+z\sqrt3=-x`$ forces $`yz=0`$ by irrationality of $`\sqrt6`$, and the remaining terms then vanish. Thus no nonzero rational vector lies in $`P`$. Choose $`a=(\sqrt2,-1,0)/\sqrt3`$ and $`b=n\times a`$. The plane has no nonzero exact common lag profile under the original guarded model.

Consider rational directions
~~~math
 w_-=\frac{(-72,-136,153)}{217},\qquad
 w_+=\frac{(-15,40,-24)}{49}.
~~~
They are unit vectors, and their respective sign triples $`(-1,1,-1)`$ and $`(-1,-1,1)`$ have dot product $`-1`$ with them. Let $`q_-=(a\cdot w_-)^2`$, $`q_+=(a\cdot w_+)^2`$. Direct rational enclosures of the square roots give $`q_-<1/2<q_+`$. Use the same weights $`1-\lambda,\lambda`$ for the two directions in every mask, where $`\lambda=(1/2-q_-)/(q_+-q_-)`$. This makes axis $`a`$ exact. Because $`(b\cdot w)^2=1-(a\cdot w)^2-(n\cdot w)^2`$, the other axis has a positive relative deficit excess
~~~math
 2\big((1-\lambda)(n\cdot w_-)^2+\lambda(n\cdot w_+)^2\big)
 <\frac{1}{10^6}.
~~~
The interval calculation used rational bounds $`\lfloor10^{18}\sqrt m\rfloor/10^{18}`$ and its one-unit upper endpoint for $`m=2,3`$. It certified $`\lambda`$ between $`0.96052`$ and $`0.96054`$ and the excess between $`1.2576\cdot 10^{-7}`$ and $`1.2578\cdot 10^{-7}`$. These values are uniform over every lag with nonzero signed deficit and every span in the pinned interval. The zero lags are exact on both axes.

Integer endpoints for the two directions are $`(0,64,-72,81)`$, $`(-81,0,-72,-64)`$ and $`(0,25,64,40)`$, $`(-25,-64,0,40)`$. Using both directions with the 23 frozen binary masks and one hold, the original guard replay passed all 1,421 full-state returns. This example achieves small positive errors in a plane where exact equality would force a constant trajectory.

## Exact replay

Save the [joint verifier](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/verify_joint_match.py) and [mask data](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/hopf24-masks.json) side by side, as well as the [frozen kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py). Run from this experiment directory:

    python3 -I -B verify.py /path/to/verify_joint_match.py /path/to/stationary-cap41-native.py

The replay binds all three inputs by SHA-256. It verifies the original guards and phase returns, the positive pinned arithmetic weights, that the exact balancing equation for the first axis has a probability solution, and outward rational bounds on the second axis error. The uniform approximation and lower estimates are proved above.
