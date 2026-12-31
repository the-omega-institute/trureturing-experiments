# Full-state height bounds for exact native Hopf matching

For the axes $`i,(3j+4k)/5`$, a table of 711 original Ω-FRACTRAN rows matches both Hopf Gram matrices and the signed arithmetic Gram matrix at full integer state height $`725\sqrt{37}`$. Every original table of height $`1\le H<16\sqrt{37}`$ realizing the same signed target incurs relative Hopf error at least $`1/(8{,}000{,}000H^4)`$. Both statements hold throughout the frozen 24-station span interval. The lower bound uses the period of two-ray orbits. The upper bound uses first-passing priority to route consecutive composite tags. [Finite convex comparison with rescaled height](https://github.com/the-omega-institute/trureturing-experiments/blob/67526964e0396985173a68cb6504c06acf882888/experiments/omega-native-hopf-profile/README.md#the-finite-optimization-for-any-observation-plane)

## The finite observation model

Use the [original ordered quaternion rows](https://github.com/the-omega-institute/trureturing-experiments/blob/9a137bc489c18744173703f47171d960748ab020/experiments/omega-native-hopf-orientations/README.md#the-observation-model). Each row multiplies by a positive rational scale and applies the identity or $`G(V)=\ell V\bar r`$. The allowed nonidentity factors have scalar part $`1/2`$ and three other coordinates independently in $`\{-1/2,1/2\}`$. The first row producing an integer quaternion fires. Each letter is orthogonal and $`2G`$ has integer entries. The first-return period of a supported full-state orbit is at most 41. A stationary law mixes orbits with a uniform phase on each. Height means the maximum Euclidean norm of the integer quaternions in the support, including their tags.

Write $`x=V/\|V\|`$ for the signed normalized state and $`H_u(x)=xu\bar x`$ for a unit imaginary axis $`u`$. Require that every sampled pair $`(x_t,x_{t+s})`$ have nonnegative inner product, so it represents a shortest lift. The lags are $`s=1,\ldots,23`$. Let $`d_s`$ and $`d_s^u`$ be one minus the respective expected signed and Hopf correlations. Fix the signed target $`d_s=1-K(sT/41)/K(0)`$ on $`T\in[0.059999999,0.060000001]`$. Here $`K`$ is the [frozen local RH kernel](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean#L80). At lags with $`d_s>0`$, the relative error on axis $`u`$ is $`|d_s^u/d_s-1|`$. When $`d_s=0`$, the sampled signed states agree almost surely and their Hopf deficit is zero.

## An obstruction at the same height budget

Put $`a=i`$, $`b=(3j+4k)/5`$ and $`n=(3k-4j)/5`$. For a sampled pair write $`\bar xy=c+w`$, where $`c\in[0,1]`$ and $`w`$ is imaginary. Quaternion multiplication gives $`\langle H_u(x),H_u(y)\rangle=2c^2-1+2(w\cdot u)^2`$. The mean two-axis deficit minus the signed deficit is therefore
~~~math
g=c(1-c)+(w\cdot n)^2 .
~~~
Call an orbit good when $`g=0`$ at every sampled phase and lag. Every unordered pair of its phases is tested in one order because its shorter separation is at most 20. Thus any two different signed states on a good orbit differ by a relative imaginary unit in the plane of the observations. If three signed states $`x,y,z`$ were distinct, the units $`u=\bar xy`$ and $`v=\bar xz`$ would be in that plane. The scalar part of $`\bar yz=u\cdot v-u\times v`$ would force them to be orthogonal, leaving a nonzero normal component. A good nonconstant orbit is consequently binary. Its signed deficits are the cyclic mismatch rates of its two values.

At an adjacent bit change take the right factor $`r=(1+\sigma)/2`$, with $`\sigma=(\sigma_1,\sigma_2,\sigma_3)`$ an imaginary sign triple. The positive row scale cancels, and $`wr=\bar x\ell x`$ has scalar part $`1/2`$. Hence $`w\cdot\sigma=-1`$. Put $`w=A i+B b`$ and $`t=(3\sigma_2+4\sigma_3)/5`$. Solving $`\sigma_1 A+tB=-1`$ and $`A^2+B^2=1`$ gives an axial solution and one other solution
~~~math
 A=\sigma_1\frac{t^2-1}{1+t^2},\qquad B=-\frac{2t}{1+t^2}.
~~~
Since $`|t|`$ is $`1/5`$ or $`7/5`$, the squared $`i`$ projection $`q`$ belongs to $`\{1,\beta,\alpha\}`$, with $`\beta=144/169`$ and $`\alpha=144/1369`$. A binary orbit has the same $`q`$ at every mismatch because its two relative directions are opposites. Call the orbits with $`q=\alpha`$ low. Each of their two signed rays is a source of an adjacent change somewhere in the cycle. For its primitive integer representative $`V`$, the relative unit of that change is $`\bar V G(V)/\|V\|^2`$. Its $`i`$ coordinate has reduced denominator 37, so integrality of $`2G`$ gives $`37\mid\|V\|^2`$. The number of integer states on this signed ray at height at most $`H`$ is at most $`\lfloor H/\sqrt{37}\rfloor`$. This argument applies to both signed rays. For $`H<16\sqrt{37}`$ their first-return period is at most 30.

The mismatch at lag 23 on a binary orbit of period $`p`$ is at most $`\min(23\bmod p,(-23)\bmod p)`$ times the lag-one mismatch. Sum the possible adjacent mismatches along the shorter path and average over the phase. The maximum of that multiplier for $`p\le30`$ is seven. If $`L_s`$ is the contribution of the good low orbits to the signed deficit, then $`L_{23}\le7L_1`$.

To obtain a positive error floor, write $`\varepsilon`$ for the maximum relative error on both axes and all positive-deficit lags. For integer endpoints $`V,W`$, the components of $`c,w`$ have integer numerators over $`D=\|V\|\|W\|\le H^2`$. If $`g>0`$ and $`c=0`$, then $`g\ge1/(25D^2)`$ by the rational normal $`n`$. If $`0<c\le1/2`$, then $`c(1-c)\ge1/(2D)`$. If $`1/2<c<1`$, write $`c=k/D`$. The integer $`D^2-k^2`$ is at least one, giving $`1-c\ge1/(2D^2)`$ and $`g\ge1/(4D^2)`$. The case $`c=1`$ has $`g=0`$. Thus each bad orbit has at least one pair with excess at least $`1/(25H^4)`$ and phase probability at least $`1/41`$. The total mass $`b_*`$ of the bad orbits satisfies
~~~math
b_*\le1025H^4\sum_s\mathbb E[g_s]\le1025H^4\varepsilon\sum_s d_s .
~~~

Write $`G_s`$ for the signed contribution of the good orbits and $`\delta_s`$ for their contribution to the $`i`$-axis deficit minus signed deficit. Since the signed deficit on any pair is in $`[0,1]`$ and the absolute difference of these two deficits is at most two, one has $`d_s-b_*\le G_s\le d_s`$ and $`|\delta_s|\le\varepsilon d_s+2b_*`$. On a good mismatch, the $`i`$-axis deficit is $`2(1-q)`$. The weighted sum of $`q`$ at lag $`s`$ over the good mismatches is $`(G_s-\delta_s)/2`$. Bound this sum below by $`\alpha L_s+\beta(G_s-L_s)`$ and above by $`\alpha L_s+(G_s-L_s)`$. With $`\lambda_-=(\beta-1/2)/(\beta-\alpha)=162911/345600`$ and $`\lambda_+=(1/2)/(1-\alpha)=1369/2450`$, this gives
~~~math
\lambda_-(d_s-b_*)-\frac{\varepsilon d_s+2b_*}{2(\beta-\alpha)}\ \le\ L_s\ \le\ \lambda_+d_s+\frac{\varepsilon d_s+2b_*}{2(1-\alpha)} .
~~~
Use the lower inequality at lag 23 and the upper one at lag one. The pinned interval evaluation below gives $`d_1>0`$, $`d_{23}>9d_1`$ and $`d_s\le10d_1`$ on all 23 lags. Combining these facts with $`L_{23}\le7L_1`$ yields
~~~math
\frac{17797}{53760}d_1
 < \lambda_-d_{23}-7\lambda_+d_1
 \le 11\varepsilon d_1+10b_*
 \le (11+10\cdot1025\cdot230)H^4\varepsilon d_1 .
~~~
Here $`9\lambda_--7\lambda_+=17797/53760`$. The two middle coefficients are bounded by $`10/[2(\beta-\alpha)]+7/[2(1-\alpha)]<11`$ and $`\lambda_-+1/(\beta-\alpha)+7/(1-\alpha)<10`$. The positive rational ratio of $`17797/53760`$ to the last coefficient exceeds $`1/8{,}000{,}000`$. This proves the lower bound for any admissible table at that full-state budget.

## A smaller exact witness with composite tags

Let $`\ell=r=(1+i-j-k)/2`$. The letter with these factors sends $`j`$ to $`k`$ and sends $`(-2,-2,-2,5)`$ to $`(-2,-5,2,-2)`$ in scalar-first coordinates. Both pairs are orthogonal. The first has squared norm one and relative unit $`-i`$. The second has squared norm 37 and relative unit $`(12i+21j+28k)/37`$. These directions lie in the plane. With weight $`\lambda_+`$ on the second launch and $`1-\lambda_+`$ on the first, the squared $`i`$ projection averages to $`1/2`$ and so does the squared $`b`$ projection. A bit change consequently contributes one unit to each of the two mixed Hopf deficits, equal to the signed deficit at that mismatch.

Label each phase of the 23 [fixed binary masks](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/hopf24-masks.json) by a distinct integer $`q\ge2`$. For a transition from tag $`q`$ to $`q'`$ use scale $`q'/q`$ with the forward letter, inverse or identity according to the two bits. Sort the addressed rows by decreasing $`q`$ and place the unscaled identity hold last. The squared norm of any doubled gate image of either payload is 4 or 148. The coordinate gcd of that image therefore divides two, since its square divides the squared norm. For an incoming state of tag $`x`$, integrality in a row with tags $`q,q'`$ implies $`2q\mid xq'\gcd(2G(V))`$, where $`V`$ is the payload. In particular $`q\mid xq'`$. Coprime consecutive tags reduce this to $`q\mid x`$. Every earlier row has $`q>x`$ and fails. The designated row effects the correct transition for both launches. The untagged unit uses the hold by the same criterion. The distinct phase tags give the claimed first-return periods. The two families have squared norms in different square classes, so their tagged states are distinct.

Use disjoint consecutive blocks with starts given in [the verifier](verify.py), and read each block in increasing order around its mask. Successive labels within a block are coprime. The wrap from $`a+p-1`$ to $`a`$ is coprime because the start satisfies $`\gcd(a,p-1)=1`$. The largest tag is 725. This value is optimal among globally distinct integer labels $`q\ge2`$ with coprime consecutive phases on these masks. Each cycle of odd period $`p`$ needs at least $`(p+1)/2`$ odd labels because consecutive even labels are forbidden on the cycle. Each even period needs at least $`p/2`$ odd labels. Thus the 710 phases, including 14 odd-period cycles, need at least 362 distinct odd labels. The 362nd odd integer starting at three is 725.

The exact probabilities of the 23 masks solve the square mismatch system $`D_{\mathrm{mask}}\mu=d`$. The interval replay checks their positivity and total mass less than $`9/10`$ on the whole span interval. Assign the remaining mass to the hold and split each mask's weight between its two launches in the fixed ratio above. Uniform phases give one stationary law at each span. The 710 addressed rows and one hold have tagged period at most 41, shortest lifts on all pairs, and full-state height $`725\sqrt{37}`$. The table and launch ratio are independent of span. At each span the attained heights are square roots of positive integers, and the witness makes that set nonempty. The minimum exact-matching height over all tables lies in $`[16\sqrt{37},725\sqrt{37}]`$.

## Exact replay

Save the [pinned interval kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py) and the [pinned mask data](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/hopf24-masks.json). Run

    python3 -I -B verify.py stationary-cap41-native.py hopf24-masks.json

The program binds both inputs by SHA-256. It evaluates the outward rational enclosures for $`B_s=(K(0)-K(sT/41))/(T/41)`$ using the frozen local kernel identity, which applies since $`23T/41<1/20<\log2`$. The enclosure of $`B_1`$ is strictly positive, that of $`B_{23}`$ lies above nine times the upper endpoint of $`B_1`$, and every upper endpoint is at most ten times the lower endpoint of $`B_1`$. Rescaling by the common positive factor $`(T/41)/K(0)`$ proves the deficit inequalities. The replay also verifies the mask system, the two mixed squared projections, and the sorted first-passing rows on all 1,420 supported tagged states and the hold. The proof above supplies the lower bound over all original tables.
