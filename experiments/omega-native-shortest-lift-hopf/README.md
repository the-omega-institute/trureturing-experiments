# The exact lag set for two-axis matching with pairwise shortest lifts

At tagged-period cap 41, suppose every 24-station comparison uses a pairwise shortest quaternion lift and the signed readout and two orthogonal Hopf reads have the same expected Gram matrix. Then almost every supporting native history uses at most two signed quaternion values. For the coordinate axes $`i,j`$, the exact stationary lag set is the finite convex hull of cyclic binary mismatch columns. This makes the first matching span for the frozen arithmetic target an attained minimum in this class. Its value is strictly between $`\tau_{24}+10^{-9}`$ and $`0.059999999`$, where $`\tau_{24}\in(0.006212,0.006214)`$ is the first Fourier-relaxed span. [Fourier problem and boundary](https://github.com/the-omega-institute/trureturing-experiments/blob/a5c194e4d7ece0efbfa56c20b76a0286957978c6/experiments/omega-native-cap41-fourier-boundary/fourier24.md)

## From pairwise shortest lifts to binary words

For a pair $`(x,y)`$ write $`\bar x y=c+w`$ for real $`c`$ and imaginary $`w`$. For two orthogonal axes $`a,b`$ with normal $`n`$, the difference between the mean Hopf deficit and the signed deficit is $`c(1-c)+(w\cdot n)^2`$. This follows from quaternion conjugation as in the [two-axis proof](shortest-lifts.md). Pairwise shortest means $`c\ge0`$ almost surely for all sampled pairs with lag $`1,\ldots,23`$. Equality of the expected deficits implies these nonnegative differences vanish almost surely. For each origin and lag the possible relative quaternions are therefore $`1`$ and unit imaginary quaternions in the plane spanned by $`a,b`$.

Choose uniform phase starts on each periodic history. For a stationary law the expected correlations at a given lag are unchanged when its origins are averaged over the least common multiple of the possible periods. The shortest-lift restriction is imposed at every origin. In a cycle of period $`p\le41`$ every unordered phase pair has a circular separation at most $`\lfloor p/2\rfloor\le20`$, among the enforced lags. For almost every periodic history the relative quaternion restriction therefore holds for every pair.

If three distinct quaternion values $`x,y,z`$ occur, both $`u=\bar x y`$ and $`v=\bar x z`$ are imaginary units in the same plane. Their relative quaternion is
~~~math
\bar y z=-uv=u\cdot v-u\times v.
~~~
The scalar part must be zero because $`y\ne z`$. Thus $`u,v`$ are orthogonal and the imaginary part is a unit vector perpendicular to the plane. This contradicts the restriction for $`(y,z)`$. Hence every nonconstant history is binary and its signed lag deficit is
~~~math
m_j(w)=p^{-1}\#\{t:w_t\ne w_{t+j}\}.
~~~

Conversely, for the coordinate pair $`i,j`$, any binary word of length $`p\le41`$ can use the two realizations with endpoints $`(j,k)`$ and $`(k,i)`$. Their equal mixture makes the individual $`i,j`$ Hopf deficits equal the signed mismatch fraction at every lag. Choose distinct odd prime tags for every phase of both copies of every word in the finite support, apply the original letters with the phase-tag ratios, and append the identity hold. The integer guard and first return use the squared-norm argument in the two-axis proof. The prime set can be arbitrarily large. The constant orbit supplies the zero column. Taking arbitrary convex combinations proves equality with the finite binary hull. The forward containment holds for every orthogonal axis pair. The converse uses the original native letters for the coordinate pair.

## An order-11 leakage bound for the binary hull

For an order-11 frequency to occur, $`11\mid p`$, so $`p`$ is 11, 22 or 33. Write $`n_t`$ for the number of ones at times congruent to $`t`$ modulo 11. Each $`n_t`$ is in $`\{0,1,2,3\}`$. Let $`A_h=\sum_{t=0}^{10}n_t e^{2\pi i ht/11}`$. Parseval gives
~~~math
\sum_{h=1}^{10}|A_h|^2=11\sum_t n_t^2-\left(\sum_t n_t\right)^2.
~~~
The selected pair at the first Fourier face is $`h=\pm5`$. Reindex by multiplication modulo 11 to shift it to $`h=\pm1`$ without changing the total. Subtract the minimum and rotate that zero entry to the first position. These operations preserve both powers being compared. The exact test then has $`4^{10}-1`$ nonzero cases. The [Rust certificate](binary_order11.rs) bounds the selected power $`2|A_1|^2`$ by $`50/51`$ of the total nonconstant primitive power in every case. It uses upper integers for $`10^9\cos(2\pi h/11)`$, independently verified by outward rational enclosures. The coefficients multiplying the upper cosine bounds are nonnegative count products. Replacing a zero or one by its signed quaternion value multiplies every nonzero Fourier coefficient by the same fixed nonzero difference vector, so the power ratio is preserved. Thus the off-face mass $`e`$ is at least $`s/50`$ for mass $`s`$ on the selected pair. Mixtures preserve this inequality.

Let $`C`$ be the pinned Fourier normal, and $`L`$ the first-22-lag functional that is one on the selected order-11 pair and zero on the other face frequencies. The inherited tests give $`C\cdot U\ge e/250`$ for each nonnegative spectral mixture $`U`$. Also $`L(U)\le s+2\|L\|_1e`$. It follows that
~~~math
\left(C-\frac{L}{250(50+2\|L\|_1)}\right)\cdot U\ge0.
~~~
The [interval replay](verify_binary_interval.py) uses a rational upper enclosure for $`\|L\|_1`$, the pinned lower bound $`L(b(T))>1/100`$, and an upper derivative bound $`100`$ for $`H(T)=C\cdot b(T)`$ on the root bracket. Here $`b_j(T)=(K(0)-K(jT/41))/(T/41)`$. The checks put $`[\tau_{24},\tau_{24}+10^{-9}]`$ inside the root bracket and make the separator strictly negative on $`b(T)`$ throughout that interval. The original Fourier normal excludes smaller positive spans. Multiplication by $`(T/41)/K(0)`$ transfers both conclusions to normalized deficits. Strict negativity at the new right endpoint and continuity exclude a neighborhood to its right.

The [1,421-row construction](shortest-lifts.md) gives positive weights throughout $`[0.059999999,0.060000001]`$. It also gives a neighborhood to the left of its lower endpoint by continuity of those weights and the positive constant mass. The exact coordinate-pair binary hull is compact, and the target is continuous from the positive separation bound to the upper witness. The first matching span in this class therefore exists and lies strictly between the stated bounds. Its exact value remains open.

## Adjacent and pairwise shortest lifts

The condition on all lagged pairs is stronger than the condition on adjacent pairs. On one native table, take three four-period cycles with untagged values $`(1,i,-1,i)`$, $`(1,j,-1,j)`$ and $`(1,i,k,j)`$. Give them probabilities $`1/4,1/4,1/2`$, and start each at a uniform phase. Every adjacent inner product is zero. The signed and both $`i,j`$ Hopf deficit sequences at lags one, two, three and four are $`(1,1,1,0)`$ and repeat with period four. The first two cycles have an antipodal pair at lag two. The [exact replay](verify_adjacent_only.py) checks the original gate alphabet, 12 tagged rows plus one hold, and the correlation identities. This example concerns equality of the observations on its own target.

## Replay

Compile and run the integer enumeration.

    rustc -O binary_order11.rs -o binary-order11
    ./binary-order11

Use the [pinned station directory](https://github.com/the-omega-institute/trureturing-experiments/tree/a5c194e4d7ece0efbfa56c20b76a0286957978c6/experiments/omega-native-cap41-fourier-boundary), [prior order-11 replay](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/verify_order11_leakage.py) and [frozen kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py).

    python3 -I -B verify_binary_interval.py PRIOR STATION_DIR KERNEL
