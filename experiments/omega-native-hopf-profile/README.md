# A finite convex comparison for native Hopf profiles

The lag-one Hopf readings of any original native law of height $`H`$ can be transferred to one fixed guarded table of height at most a constant times $`H`$. On that table the transferred readings hold at every sampled lag of the exact signed arithmetic target. The transfer error is at most nine times the signed-deficit-weighted mean scalar part of the original relative quaternions. In particular, if each contributing adjacent pair is a half-turn, the entire lag-one directional profile transfers exactly. For two axes in any plane, this yields a finite convex program that bounds the optimal error over all original tables, with constant factors in error and height.

Use the [original guarded quaternion letters](https://github.com/the-omega-institute/trureturing-experiments/blob/9a137bc489c18744173703f47171d960748ab020/experiments/omega-native-hopf-orientations/README.md#the-observation-model) and the [fixed four-family table](https://github.com/the-omega-institute/trureturing-experiments/blob/018c3a3f94522ddf7c887bf5eca07c1d6069e92e/experiments/omega-native-hopf-height/README.md#keeping-the-letters-fixed). The latter has 2,841 rows including the hold. Its four sign triples σ have coordinate product +1. In each family, primitive integers $`A,B`$ give the mismatch direction $`w=\bar z w_0 z/\|z\|^2`$, with $`z=A+B\sigma`$ and $`w_0=-\sigma_1 i`$. Denote by $`D_m`$ the finite set of these directions over the four families with $`\max(|A|,|B|)\le m`$. The largest fixed integer tag is $`Q`$, so every such launch has full-state norm at most $`2Qm`$.

The table uses the [23 pinned masks](https://github.com/the-omega-institute/trureturing-experiments/blob/dd82ec41617ad6b96e6eed440be823e0e381c245/experiments/omega-native-shortest-lift-hopf/shortest-lifts.md#an-exact-two-axis-witness) of total tagged period 710 in each family. Keep tagged period at most 41 and shortest signed lifts at every sampled origin and lag. For every span in $`[0.059999999,0.060000001]`$ the masks and hold realize the frozen signed target $`d_s`$ at lags $`1\le s\le23`$, with $`d_1>0`$. Any probability mixture of directions in $`D_m`$ can be used within each mask without changing its signed mismatch fractions, first return, or table rows. Thus writing $`M=\mathbb E(ww^{\mathsf T})`$ for the mixture moment, one stationary law gives
~~~math
 d_s^u=d_s\,u^{\mathsf T}2(I-M)u
~~~
for every unit imaginary axis $`u`$ and every sampled lag. This includes zero-deficit lags. Multiple launches on the same mask use its existing row addresses.

## Transfer from an arbitrary first lag

Take a source stationary law on original rows of height at most $`H\ge1`$ and positive lag-one signed deficit. It need only satisfy the shortest-lift condition at the first lag for this transfer. For an adjacent normalized pair $`x,y`$, write $`\bar x y=c+w`$ with $`c\ge0`$. Reweight the source once by the signed deficit $`1-c`$ and divide by its expectation. Under this probability measure, pairs with $`c=1`$ have no mass, and $`p=w/\sqrt{1-c^2}`$ is unit. Let $`\kappa`$ be the expectation of $`c`$ under the reweighting. The source's normalized lag-one Hopf deficit on axis $`u`$ is the expectation of
~~~math
 f_u(c,p)=2(1+c)(1-(u\cdot p)^2).
~~~
We show that a probability mixture on $`D_{\lfloor7H\rfloor}`$ gives a single matrix $`2(I-M)`$ whose quadratic forms differ from all these source averages by at most $`9\kappa`$. The resulting table height is at most $`14QH`$.

At $`c=0`$, $`p=w`$ is a half-turn direction. The [integral residual extraction](https://github.com/the-omega-institute/trureturing-experiments/blob/5565498bfb30a63d783b2b93b8b8a2fce96dc06d/experiments/omega-native-hopf-fixed-plane/README.md#a-linear-height-bound-for-every-adjacent-half-turn) gives a primitive pair with $`\max(|A|,|B|)\le7H`$, so its moment is represented exactly. Reversing both an excluded negative-product sign triple and its direction leaves the moment unchanged.

For $`0<c<1`$, the positive rational scale cancels upon normalization, and the firing letter is nonidentity. As $`y=\ell x\bar r`$ with $`r=(1+\sigma)/2`$, the scalar part of $`(c+w)r=\bar x\ell x`$ gives $`w\cdot\sigma=c-1`$. Set $`e=\sigma/\sqrt3`$ and $`s=p\cdot e=-\sqrt{(1-c)/(3(1+c))}`$. Write $`p=s e+\sqrt{1-s^2}\,v`$ with $`v`$ unit perpendicular to $`e`$. Take $`s_0=-1/\sqrt3`$ and $`p_0=s_0 e+\sqrt{1-s_0^2}\,v`$. Then $`p_0\cdot\sigma=-1`$, so $`p_0`$ is on a native sign circle. The map $`t\mapsto t e+\sqrt{1-t^2}\,v`$ has derivative norm at most $`\sqrt{3/2}`$ on $`[-1/\sqrt3,0]`$. Since
~~~math
 0\le s-s_0=\frac{1-\sqrt{(1-c)/(1+c)}}{\sqrt3}\le\frac{2c}{\sqrt3},
~~~
we have $`\|p-p_0\|\le\sqrt2c`$. For any unit $`u`$, the difference of the squared projections is at most $`2\|p-p_0\|`$, while $`0\le1-(u\cdot p)^2\le1`$. Thus
~~~math
 |f_u(c,p)-2(1-(u\cdot p_0)^2)|\le (2+4\sqrt2)c .
~~~
This argument uses the actual right factor of the firing row and places no restriction on its scale or on other rows in the source table.

Use the [second-order interpolation](https://github.com/the-omega-institute/trureturing-experiments/blob/d2c26144d453dacab4d6eb28f6ab888717c26963/experiments/omega-native-hopf-uniform-height/README.md#second-order-interpolation-with-the-rows-fixed) on the sign circle of $`p_0`$. It gives an interpolated second moment of at most two launches in $`D_m`$ within operator norm $`9/m^2`$ of $`p_0p_0^{\mathsf T}`$, reversing the sign triple and direction first when required. Choose $`m=\lceil6H\rceil\le7H`$. Because $`2G`$ is integral, the positive scalar $`c=\langle V,GV\rangle/\|V\|^2`$ is at least $`1/(2H^2)`$. The added error in $`2(1-(u\cdot p_0)^2)`$ is consequently at most $`18/m^2\le1/(2H^2)\le c`$. The total pointwise error is at most $`(3+4\sqrt2)c<9c`$. Averaging the launch mixtures under the reweighted law proves the transfer with error $`9\kappa`$. The same moment on every mask gives the asserted profile at all lags of the frozen signed target.

The scale of this transfer error is intrinsic to half-turn mixtures. Summing $`f_u(c,p)`$ over any orthonormal triple gives $`4(1+c)`$, whereas summing the transferred half-turn profile gives 4. Therefore any half-turn profile differs from the source by at least $`4\kappa/3`$ on some axis of that triple. At $`\kappa=0`$, all the reweighted source pairs have $`c=0`$, and the transfer is exact.

## The finite optimization for any observation plane

For a fixed orthonormal pair $`a,b`$ let $`P_m(a,b)`$ be the distance in maximum norm from $`(1,1)`$ to
~~~math
 {\rm conv}\{(2(1-(a\cdot w)^2),\,2(1-(b\cdot w)^2)):w\in D_m\}.
~~~
Let $`E(H,T)`$ be the infimum of the maximum separate relative error over both axes and all positive-deficit lags, among all original tables and stationary shortest-lift laws at height at most $`H`$ realizing the signed target at span $`T`$. The infimum of the empty set is $`+\infty`$. Then
~~~math
 P_{\lfloor7H\rfloor}(a,b)/10\le E(H,T),
 \qquad E(2Qm,T)\le P_m(a,b).
~~~
For the lower bound take any admissible law, with maximum error ε. Its lag-one relative mean excess on $`a,b`$ is at least $`\kappa`$, since the pointwise mean excess after reweighting is $`c+(1+c)(n\cdot p)^2`$ for the unit plane normal $`n`$. It is also at most ε. The transferred lag-one profile therefore differs from the target $`(1,1)`$ by at most $`\varepsilon+9\kappa\le10\varepsilon`$ in maximum norm. Taking the infimum proves the comparison, including the empty case. For the upper bound, every convex mixture is realizable by the fixed table at all lags using the signed masks. At most three directions are needed by planar Carathéodory, so at most 2,131 fixed rows suffice for the upper witness. The height scaling and the comparison constants do not depend on $`a,b`$ or $`T`$.

The same comparison holds for a single law required to work for **all** unit axes in a plane $`P`$. Replace $`P_m(a,b)`$ by the minimum of $`\|I_P-2M|_P\|_{\rm op}`$ over moments $`M`$ in the convex hull of $`ww^{\mathsf T}`$ for $`w\in D_m`$. Here $`M|_P`$ is the orthogonal compression to $`P`$. The supremum of the absolute quadratic forms of this symmetric operator is its norm. The transfer is uniform in the axes, and the bound $`\kappa\le\varepsilon`$ follows by using any orthonormal basis of $`P`$. The fixed table realizes the upper witness using the same weights for the whole plane. With a separate tolerance ε and a relative mean-excess tolerance η on a pair of axes, the same transfer gives separate errors at most $`\varepsilon+9\eta`$ and mean excess at most $`10\eta`$ at every lag of the target.

## Exact replay

Run `python3 -I -B verify.py` from this directory. The replay checks the scalar relation and circle-projection distance on exact rational adjacent cases across all 64 nonidentity factor pairs. It also computes exact two-axis convex distances for the pair $`i,(3j+4k)/5`$ at several parameter cutoffs. At cutoff 6 the inequality $`1849x+1850y\ge3700`$ holds on all vertices, and an attaining segment meets the diagonal at $`(3700/3699,3700/3699)`$. This gives distance $`1/3699`$; cutoff 7 gives zero. These are finite controls for the transfer and optimization; the universal bounds follow from the proofs above and the frozen construction.
