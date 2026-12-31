# Fixed-plane Hopf error and rational approximation

For a fixed irrational slope α, the least possible relative Hopf error in the plane spanned by $`i`$ and $`j+\alpha k`$ has the order of the squared best rational approximation error to α, with constant rescaling of the height budget. The lower bound holds over all original native tables. The upper bound uses a single 711-row subtable, keeps the signed 24-station arithmetic target exact, and matches the $`i`$ readout exactly. In particular, a quadratic irrational slope has sharp full-state height order ε⁻¹⁄⁴ at separate relative tolerance ε.

Set $`a=i`$, $`b=(j+\alpha k)/\sqrt{1+\alpha^2}`$ and $`n=(k-\alpha j)/\sqrt{1+\alpha^2}`$. The [original guarded model](https://github.com/the-omega-institute/trureturing-experiments/blob/f169d580a16f24ce2ad23e99a54c4be0c60537d0/experiments/omega-native-hopf-orientations/README.md#the-observation-model) applies identity or $`G(V)=\ell V\bar r`$ to the nonzero integer quaternion $`V`$, with $`\ell=(1+\tau)/2`$ and $`r=(1+\sigma)/2`$ for imaginary sign triples $`\tau,\sigma`$. Each row has a positive rational scale and the first integral output fires. Use tagged period at most 41, one stationary law, and shortest signed lifts at each origin and sampled lag. The height bounds the norms of all supported full integer states, including tags. For every span $`T`$ in $`[0.059999999,0.060000001]`$, the [pinned arithmetic comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/8deab2a3a865aa1c5cd42f45764c31c914072ae5/experiments/omega-native-shortest-lift-hopf/shortest-lifts.md#an-exact-two-axis-witness) represents the signed target by 23 positive binary-mask weights and a hold. The periods sum to 710, and the lag-one signed deficit is positive.

Write $`d_s`$ for the signed deficit and $`d_s^u`$ for the Hopf deficit on axis $`u`$. Let $`E_\alpha(H,T)`$ be the infimum, over the original tables and shortest-lift stationary laws of height at most $`H`$ that realize the signed target on all 23 lags, of the maximum of $`|d_s^u-d_s|/d_s`$ over $`u=a,b`$ and lags with $`d_s>0`$. Use infimum $`+\infty`$ if there is no such law. Define
~~~math
 \rho_\alpha(R)=\min_{p\in\mathbb Z,\ 1\le q\le R}|\alpha-p/q|
 \qquad(R\text{ a positive integer}).
~~~
There are positive constants $`c_\alpha,K_\alpha`$ and an integer $`R_\alpha`$, independent of $`T`$, such that
~~~math
 E_\alpha(H,T)\ge c_\alpha\,\rho_\alpha(\lceil14H\rceil)^2
 \quad(H\ge1),\qquad
 E_\alpha(K_\alpha R,T)\le 2\,\rho_\alpha(R)^2
 \quad(R\ge R_\alpha).
~~~
These inequalities compare the errors at constant multiples of the height budget. They retain the rational approximation scale for arbitrary irrational α, including slopes without a fixed power law.

## A linear height bound for every adjacent half-turn

Let $`x=V/\|V\|`$ and let $`y`$ be the normalized successor on a nonidentity row. The positive row scale cancels, so $`y=\ell x\bar r`$. Write $`\bar x y=c+w`$ with $`w`$ imaginary. If $`c=0`$, then $`w`$ is unit and $`wr=\bar x\ell x`$ has scalar $`1/2`$. It follows that $`w\cdot\sigma=-1`$. With $`w_0=-\sigma_1i`$, the entire circle of such $`w`$ is parametrized by
~~~math
 w=\bar z w_0 z/\|z\|^2,\qquad z=A+B\sigma
~~~
for nonzero real parameter pairs $`(A,B)`$, because unit quaternions in this two-dimensional subalgebra rotate about σ through the full circle under conjugation.

In fact one can choose primitive integers $`A,B`$ with $`\max(|A|,|B|)\le7H`$. Define the real-linear map $`L(U)=\ell U-Uw_0r`$. Since $`z`$ and $`r`$ commute, $`\ell V=Vwr`$ implies $`L(V\bar z)=0`$. Thus $`A L(V)=B L(V\sigma)`$. The unscaled vectors $`L(V)`$ and $`L(V\sigma)`$ cannot both be zero. If $`L(V)=0`$, then
~~~math
 L(V\sigma)=V(w_0\sigma-\sigma w_0)r\ne0 ,
~~~
since $`w_0`$ and σ are not parallel and $`V\ne0`$. Both $`2L(V)`$ and $`2L(V\sigma)`$ are integral because $`\ell`$ and $`w_0r`$ are half-integral. Choose a coordinate with values $`u,v`$ respectively that are not both zero. The parameter ratio is then represented by $`(v,u)`$, including the cases when one coordinate vanishes. Dividing by the gcd preserves $`w`$. The norms bounding the two coefficients are $`4\|V\|`$ and $`4\sqrt3\|V\|`$, respectively, because $`\ell,w_0r`$ are unit. This proves the stated linear bound.

For a sign triple of negative coordinate product, replace $`(\sigma,w,B)`$ by $`(-\sigma,-w,-B)`$. This preserves the squared projections and the parameter bound. We may therefore use the four positive-product sign triples when discussing the resulting observations. In these four families direct multiplication gives, for $`N=A^2+3B^2`$,
~~~math
 w_j=2\sigma_2 B(A-B)/N,\qquad
 w_k=-2\sigma_3 B(A+B)/N .
~~~
In particular $`B=0`$ gives the $`i`$ direction up to sign, and when $`w_j\ne0`$ the reduced denominator of $`w_k/w_j`$ is at most $`|A-B|\le14H`$.

## The lower bound over all tables

For any adjacent shortest pair $`c\ge0`$, and the pair's contribution to the mean excess of the two Hopf deficits over the signed deficit is $`g=c(1-c)+(n\cdot w)^2`$. If $`c>0`$, integrality of $`2G`$ gives $`c\ge1/(2H^2)`$ on a nonidentity row. An identity row has $`c=1`$. Thus in this case $`g\ge(1-c)/(2H^2)`$.

Consider $`c=0`$ with $`B\ne0`$. Put $`\gamma=\sigma_3/\sigma_2`$. The coordinate formula gives
~~~math
 |w_k-\alpha w_j|=\frac{2|B|}{N}\,| (\alpha+\gamma)A+(\gamma-\alpha)B | .
~~~
On the compact parameter ellipse $`N=1`$, the last linear form has absolute value $`|\alpha+\gamma|>0`$ at $`B=0`$. There is therefore a sufficiently small $`\delta_\alpha>0`$, valid for both signs of γ, so that for $`|B|/\sqrt N<\delta_\alpha`$ the form has absolute value at least a positive constant times $`\sqrt N`$. Here $`|B|\ge1`$ by integrality, so the normal coordinate has magnitude at least a slope-dependent constant times $`1/\sqrt N`$, which is at least $`1/(14H)`$ before that constant.

On the closed part of the parameter ellipse where $`|B|/\sqrt N\ge\delta_\alpha`$, a zero of $`w_k-\alpha w_j`$ cannot have $`w_j=0`$. Indeed that would give $`A=B`$ and then $`w_k\ne0`$. By compactness there are positive slope-dependent constants such that either $`|w_k-\alpha w_j|`$ is bounded below by one of them or $`|w_j|`$ is bounded below by the other. In the latter case the rational number $`w_k/w_j`$ has denominator at most $`\lceil14H\rceil`$, which gives $`|w_k-\alpha w_j|\ge |w_j|\rho_\alpha(\lceil14H\rceil)`$. The constant bounds here and the $`1/H`$ bounds above also dominate a constant times this approximation error, since $`\rho_\alpha(R)\le1/(2R)`$ by rounding $`R\alpha`$. After squaring and absorbing the normalization of $`n`$, every adjacent pair except the exact $`i`$ half-turns and the zero-deficit pairs has
~~~math
 g\ge \kappa_\alpha(1-c)\rho_\alpha(\lceil14H\rceil)^2
~~~
for some $`\kappa_\alpha>0`$.

Reweight the lag-one law by the signed deficit $`1-c`$ and normalize by $`d_1>0`$. Under this probability law the relative $`i`$ deficit is the expectation of $`2(1-c^2-w_i^2)/(1-c)`$ on $`c<1`$. This function lies in $`[0,4]`$ and is zero at the exact $`i`$ half-turns. Therefore if the relative error of the $`i`$ readout is at most $`1/2`$, at least $`1/8`$ of the reweighted probability is away from those half-turns. The relative mean excess is at least $`\kappa_\alpha\rho_\alpha(\lceil14H\rceil)^2/8`$. It is bounded above by the maximum of the two separate relative errors at lag one. If that maximum is already at least $`1/2`$, the same lower conclusion follows by reducing the constant, since $`\rho_\alpha(R)\le1/2`$. Taking the infimum proves the lower bound.

## The matching construction

Choose a reduced $`p/q`$ attaining $`\rho_\alpha(R)`$. For all sufficiently large $`R`$, $`p/q`$ has the sign of α and $`|p/q|\le|\alpha|+1`$. Choose a positive-product sign triple with $`\gamma=\operatorname{sgn}\alpha`$ and take
~~~math
 A=p-\gamma q,\qquad B=p+\gamma q .
~~~
After primitive reduction these parameters have absolute value at most $`(|\alpha|+2)R`$. They give $`w_k/w_j=p/q`$ and $`|B|>|A|`$. The remaining coordinate $`w_i=\sigma_1(B^2-A^2)/N`$ then has absolute value at most $`1/3`$. Mix this launch with the $`B=0`$ launch using probability $`\lambda=1/[2(1-w_i^2)]`$ on the former. This makes the average squared $`i`$ projection exactly $`1/2`$. The relative $`b`$ deficit excess at each positive lag is $`2\lambda(n\cdot w)^2\le 2\rho_\alpha(R)^2`$, because the base launch has zero normal projection and $`|w_j|\le1`$. Both launches have orthogonal payloads, so zero signed deficit lags also have zero Hopf deficits.

Use this same two-launch mixture within each mask of the [fixed native table](https://github.com/the-omega-institute/trureturing-experiments/blob/018c3a3f94522ddf7c887bf5eca07c1d6069e92e/experiments/omega-native-hopf-height/README.md#keeping-the-addresses-fixed). The signed target, row scales, shortest lifts and the positive hold weight are inherited. One family of 710 rows and the hold suffice for every approximation height at this fixed slope. If $`Q`$ is its largest tag, the full state norms are at most $`2Q(|\alpha|+2)R`$, which gives $`K_\alpha`$.

If α is quadratic irrational, its integral quadratic polynomial is nonzero at every rational $`p/q`$ and has absolute value at least $`q^{-2}`$ there. The polynomial's derivative is bounded near α, giving $`|\alpha-p/q|\ge c/q^2`$ for all rationals after reducing $`c>0`$ to handle those outside a fixed neighborhood. Conversely, placing the fractional parts of $`0,\alpha,\ldots,R\alpha`$ into $`R`$ equal intervals yields $`1\le q\le R`$ and $`|\alpha-p/q|\le1/(qR)`$. Combining the two inequalities gives $`q\ge cR`$. Hence $`\rho_\alpha(R)`$ has order $`R^{-2}`$, the optimal error has order $`H^{-4}`$, and the height has order ε⁻¹⁄⁴. In particular this holds for α=√2 even when all original tables are allowed. The [uniform worst-plane result](https://github.com/the-omega-institute/trureturing-experiments/blob/d2c26144d453dacab4d6eb28f6ab888717c26963/experiments/omega-native-hopf-uniform-height/README.md) permits the plane to vary with the budget and has a different exponent.

## Exact replay

Run `python3 -I -B verify.py` from this directory. The replay uses exact quaternion arithmetic to extract and reconstruct representative adjacent half-turns across all 64 nonidentity factor pairs, including both sign products. It checks rational slope launches and exact squared error enclosures for the √2 example. The finite scan tests the stated identities and construction; the proof supplies the unrestricted height and slope quantifiers.
