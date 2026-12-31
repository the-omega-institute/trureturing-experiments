# The cap-41 Fourier boundary and the native stationary cutoff

Let a native integer history use the signed bilateral quaternion letters and positive rational row scales of the original ordered table. Each row passes exactly when its full scaled output is integral. The observation is the signed unit normalization of the state. A stationary law has shift-invariant joint two-point distributions, and every history has full tagged period at most 41. Write $`T=41\Delta`$ for the span, $`M=K(0)`$ for the mass of the pinned arithmetic kernel, and $`u_j=1-K(j\Delta)/M`$ for its lag deficits. The first excluded station count is the least $`n`$ for which no such law has expected Gram matrix $`[1-u_{|i-j|}]_{0\le i,j<n}`$. [Original native guard and stationary model](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md)

There is a uniquely specified $`\tau\in(0.00026590,0.00026595)`$ at which the 23-station arithmetic Gram first enters the Fourier relaxation as $`T`$ increases. The Fourier relaxation matches on 23 stations throughout $`[\tau,0.0003]`$. On $`[\tau,\tau+10^{-8}]`$ the arithmetic Gram has maximum pairwise error greater than $`9\cdot10^{-11}`$ against every native competitor, even in the closure. The first excluded native station count is 23 throughout $`[9.9\cdot10^{-9},\tau+10^{-8}]`$. Throughout $`[0.00084665,3/500]`$ the native first excluded station count is 24. One ordered table of 70 words supplies all the native matches in these two ranges. The first 69 words alone have a first 23-station match at $`s\in(0.00084685,0.0008469)`$. A legal seven-step word violates the supporting inequality for those 69 words and gives an exact match strictly before $`s`$. The 70 listed launch cycles first match at a span between 0.0008465912915 and 0.0008465921027. Allowing every legal integer start under the same 1,584 ordered rows gives a first-match infimum in (0.000788, 0.000790]. The lower endpoint holds on that table's full stationary closure and the upper endpoint has an explicit integer matching law. A second native table matches throughout the closed interval [0.000715, 0.000725], strictly before the original table can match. A finite table for every fixed period cap gives a semidefinite description of the full stationary closure and a rational-direction criterion for boundary attainment. The first matching span over all native tables remains open. [Fixed-table closure and bracket](fixed-gate-table.md) · [Universal table, boundary attainment and interval replay](attainment.md) [Earlier isolated span certificates](https://github.com/the-omega-institute/trureturing-experiments/pull/4572) · [Two wider-span centers](https://github.com/the-omega-institute/trureturing-experiments/pull/4570)

For the full cap-41 native class, stride inequalities exclude the frozen 23-station Gram for every positive span through 0.00026608. A 490-row table matches throughout [0.000675, 0.000685]. The all-table first-match infimum therefore lies in (0.00026608, 0.000675]. [All-period separator and integer witnesses](onset.md)

One fixed 1,760-row table matches 22 stations throughout $`[9.9\cdot10^{-9},0.00026608]`$ and 23 stations throughout $`[0.000675,0.006]`$. The first excluded counts for the full stationary closure on these two windows are 23 and 24, respectively. The replay checks 1,783 full tagged states and uses exact rational bounds to include all four endpoints. [Common table and station-count proof](station-windows.md)

A 1,929-row table extends the 22-station window through 0.000266087888 and the 23-station window to [0.000660, 0.00620]. The full-class first 23-station matching infimum lies in (0.000266087888, 0.000660]. It is strictly larger than the zero of the all-period separator. At spans up to $`5.5\cdot10^{-11}`$, the first excluded count is 22. [Three exact station windows and strict gap](station-thresholds.md)

The 22-station Fourier relaxation matches on the closed span [5.576, 5.578] × 10⁻¹¹ while the native stationary closure has maximum absolute Gram-entry error greater than 10⁻¹⁶. The sharp local two-increment constant gives 23-station exclusion through 0.000266096, extending the 22-station window on the same 1,929-row table. [Explicit native gaps and replays](explicit-native-gaps.md)

Across all legal starts of the same 1,929-row table, the first-match infima lie in (5.43, 5.46) × 10⁻⁹ for 22 stations and (0.0006570, 0.00065715) for 23 stations. Exact matches hold on [5.46 × 10⁻⁹, 0.000266096] and [0.00065715, 0.00620], respectively. The full native stationary closure excludes the next station count on each interval. Over all native tables, the first 23-station matching infimum lies in (0.000266096, 0.00065715). [Fixed-table proof and exact replay](common-table-first-matches.md) · [Earlier matching windows](earlier-native-windows.md)

The Fourier relaxation first matches 24 stations at a unique span between 0.006212 and 0.006214. The full native closure excludes a match through a strictly larger span. The original 1,929-row table matches 23 and excludes 24 through 0.0071. A separate 529-row table matches 24 on [0.0103999, 0.0104001], giving a strict upper bound on the first native 24-station matching infimum. [Fourier crossing and exclusion](fourier24.md) · [Native witness and replay](native24-match.md)

## Arithmetic enclosure

Use $`b_j=(M-K(j\Delta))/\Delta`$, so that $`u_j=(\Delta/M)b_j`$. The pinned cusp gives
```math
 K(t)=M+\tfrac12t\log t+ct+R(t),\qquad
 c=\tfrac12(\gamma_E-1+\log(2\pi)),\qquad |R(t)|\le2t^2
```
for $`0<t\le 1/2`$. The derivative formulas give $`R(0)=R'(0^+)=0`$ and, for positive $`t`$ in the local domain,
```math
 R''(t)=K(t)/4-e^{t/2}+\frac{e^{-t/2}}{e^{2t}-1}-\frac1{2t}.
```
Here $`1/25<M<1/20`$ and $`0<c<1`$, as follows by enclosing $`M=2+\gamma_E-\log(4\pi)`$ and $`c`$. See the exact bounds in the replay. [Pinned cusp and derivatives](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelCusp.lean) · [Pinned mass and second derivative](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean#L88)

For $`0<t\le1/100`$ put $`A=(e^{2t}-1)/(2t)`$ and $`E=e^{-t/2}`$. Taylor's formula gives $`1+t\le A\le1+t+t^2`$ and $`0\le E-(1-t/2)\le t^2/8`$. Indeed, integrating the pointwise remainder of $`e^{2st}`$ over $`0\le s\le1`$ bounds the first tail by $`2e^{2t}t^2/3<t^2`$. Thus
```math
 0\le E-(1-3t/2)A\le13t^2/8,
 \qquad 0\le \frac{E}{e^{2t}-1}-\frac1{2t}+\frac34\le13t/16.
```
Using the cusp bound for $`K(t)-M`$ and $`e^{t/2}-1\le 3t/5`$ yields
```math
 \left|R''(t)-(M-7)/4\right|\le t\left(2+\frac{\log(1/t)}8\right).
```
This bound is integrable at zero. Twice integrating from zero and using $`\int_0^1 s(1-s)\log(1/s)\,ds=5/36`$ gives
```math
 \left|R(t)-(M-7)t^2/8\right|
 \le t^3\left(\frac25+\frac{\log(1/t)}{48}\right).
```
In particular, with $`A_0(\Delta)=\tfrac12\log(1/\Delta)-c`$ and $`a=(7-M)/8`$ we have
```math
 b_j=jA_0(\Delta)-\tfrac12j\log j+a\Delta j^2+e_j.
```
On $`T\in[L,H]`$ the error satisfies $`|e_j|\le j^3(H/41)^2(2/5+\log(41/L)/48)`$. All arguments $`j\Delta`$ used below are positive and at most $`23(3/500)/41<1/250`$. The bound for $`R''`$ also gives $`|R''|\le4`$ there.

## Native matching on intervals

For a cycle of integer payloads $`v_0,\ldots,v_{p-1}`$ with common squared norm $`s`$, the uniform phase has deficit column with entries $`\sum_j\|v_j-v_{j+\ell\bmod p}\|^2/(2ps)`$. For each closed piece use the rectangle of parameters $`(A_0,\Delta)`$ formed by their separate endpoint intervals. At its four corners $`r`$, let $`v^r`$ be the vector of the first $`m`$ terms of the displayed formula for $`b_j`$ with $`e_j`$ omitted, where $`m=21`$ on the lower interval $`[9.9\cdot10^{-9},0.00026595]`$ and $`m=22`$ on $`[0.00084665,3/500]`$. The eight closed pieces of the latter interval meet at $`0.0008469`$, $`0.000847`$, $`0.0008485`$, $`0.00096605`$, $`0.0009661`$, $`0.000967`$, and $`0.001`$. If the actual pair of parameters is represented as a convex combination of corners with weights $`\alpha_r`$, then
```math
 b=\sum_r\alpha_r(v^r+e).
```
The same error vector occurs at every corner. For each corner the supplied word list gives a square rational deficit matrix $`D_r`$. The replay checks its inverse and encloses every coordinate of $`D_r^{-1}(v^r+e)`$ with the bound on $`e_j`$, including arbitrary signs or correlations among these errors. On the lower interval every resulting scaled weight is above $`1/40`$, and its total probability after multiplying by $`\Delta/M`$ is below $`7/500`$. On $`[0.001,3/500]`$ the respective bounds are $`1/500`$ and $`13/100`$. On the four pieces from $`0.0008485`$ through $`0.001`$ they are $`9/100{,}000`$ and $`1/40`$. The first piece uses bases drawn from the extended table, with one choice per corner. The other three pieces use the original 60 words. Words 61 through 69 were found by moving, adding or removing identity holds and by replacing adjacent letters with pairs having the same product. The three pieces from 0.00084665 through 0.0008485 are certified below. Therefore the convex combination of these four probability laws, with remaining mass on a constant path, gives exact matching through lag $`m`$. This proves matching on $`m+1`$ stations at every span in the interval, including the endpoints.

All matrices use one list of 70 words in the original 65-letter alphabet including the identity hold. The first 60 are the preceding table, in the same order. At gate index $`1+8a+b`$, the two sign triples are indexed lexicographically with $`+1`$ before $`-1`$ on each coordinate. Each cycle starts from twice a primitive integer seed. At phase $`j`$ assign a globally distinct odd prime $`q_j`$ and make the intended row's scale $`q_{j+1}/q_j`$, with wrap at the end of the cycle. The replay checks the designated successor and all rows at each tagged state $`q_jv_j`$. The only other passing row at a tagged state is the final scale-one identity. All 1,583 tagged states are distinct, giving exact first returns within the cap. The untagged coordinate-unit launch selects only the final identity. Hence the same single table realizes the probability laws above. At spans in the upper interval, the pinned lag-23 separator is nonnegative on all period-41 Fourier atoms. The rational corner bounds give its pairing with $`b`$ below $`-29{,}000`$ on $`[0.001,3/500]`$ and below $`-3{,}000{,}000`$ on each closed piece of $`[0.00084665,0.001]`$. Thus 24 stations are strictly excluded there. [Pinned lag-23 separator](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py)

## The first match for the 69-word table

Consider stationary laws supported on words 1 through 69 and the constant launch. Shift averaging gives a mixture of uniform phases on these cycles. Let $`D`$ be the matrix of the 22 old deficit columns selected by the verifier, with rows at lags 1 through 22. Let $`y`$ be row 10 of $`D^{-1}`$, using one-based row numbers. The verifier checks exact invertibility and that $`y`$ is nonnegative on all 69 columns. Its value on the constant column is zero. Hence $`H_{69}(T)=y\cdot b(T)\ge0`$ is necessary for a match by these laws.

Set $`A_y=-\sum_{j=1}^{22}j y_j`$. The bound $`|R''|\le4`$ gives $`|tR'(t)-R(t)|\le 2t^2`$ by integration from zero. Differentiating the arithmetic deficit with $`\Delta=T/41`$ gives
```math
 H_{69}'(T)\ge\frac{A_y}{2T}-\frac{2}{41}\sum_{j=1}^{22}j^2|y_j|>0
 \qquad (0<T\le 0.0008469).
```
The replay checks the last strict inequality at the right endpoint, which implies $`A_y>0`$ and gives the inequality throughout the indicated domain. The enclosures $`H_{69}(0.00084685)<-0.001`$ and $`H_{69}(0.0008469)>0.004`$ bracket its unique zero $`s`$ and exclude all smaller positive spans for this support.

On the bracket, the corner bounds for $`D^{-1}b(T)`$ make all coordinates other than the tenth strictly positive. They bound the sum of the coordinates after multiplying by $`\Delta/M`$ by a number less than one. The tenth coordinate is $`H_{69}(T)`$, so it vanishes at $`s`$ and is nonnegative on $`[s,0.0008469]`$. Assign the remaining probability to the constant launch. This proves that the first match is attained at $`s`$.

## A seven-step cycle extends the matching interval

Use seed $`(0,1,0,0)`$ and the gate indices $`(37,21,34,28,28,64,10)`$. Its tagged period is seven. Its deficit column $`d_\star`$ repeats $`(6,6,10,10,6,6,0)/7`$ in increasing lag order. The exact pairing is
```math
 y\cdot d_\star=-\frac{36476255753559648716421605715}{10113744927682684630050524438}.
```
This legal word violates the 69-word supporting inequality.

For $`T\in[0.00084665,0.0008469]`$, put $`u_\star=D^{-1}d_\star`$. At a corner $`r`$, give the new word scaled weight $`q_r=0.038`$ when the logarithmic parameter is at its value for the left endpoint and $`q_r=0.014`$ when it is at its value for the right endpoint. Use the old basis weights $`D^{-1}(v^r+e)-q_r u_\star`$. Multiplying by $`D`$ and adding $`q_r d_\star`$ recovers $`v^r+e`$. The replay verifies that each old weight exceeds $`1/1000`$ and that the total probability, including the added word, is less than $`1/40`$. Interpolate across the rectangle and put the remaining probability on the constant launch. On $`[0.0008469,0.000847]`$ the old square basis gives positive weights at every corner, and on $`[0.000847,0.0008485]`$ the replay uses the old basis at the left logarithmic endpoint and the first previously used basis for the piece starting at 0.0008485 at the right logarithmic endpoint. These three pieces join the original interval.

## The first match for the 70 listed launches

For phase mixtures of the 70 listed launch cycles, the first match occurs at the unique zero $`s_{70}`$ of $`H_{70}(T)=y\cdot b(T)`$ in $`(0.0008465912915,0.0008465921027)`$. Let $`D`$ have the following 22 deficit columns, indexed from zero and listed in order.

    5, 27, 30, 31, 32, 33, 35, 36, 39, 40, 69, 43, 44, 45, 47,
    52, 60, 61, 62, 63, 68, 42

Take the final row of $`D^{-1}`$ and scale it by a positive factor to obtain $`y`$ with $`\sum_{j=1}^{22} j y_j=-1`$. The replay checks $`y\cdot d_k\ge0`$ on every one of the 70 columns, with 24 zero values. Its pairing with the constant launch is zero. The derivative argument for the 69-word table now gives $`H_{70}'(T)>1/(2T)-38>0`$ for $`0<T\le0.00084665`$. The two endpoints of the bracket have strictly opposite signs. The replay evaluates the pinned closed formula for the deficits, collecting the common logarithm and Euler constant before interval evaluation.

At the zero and through $`0.00084665`$, the final coordinate of $`D^{-1}b(T)`$ is nonnegative by monotonicity. Direct interval bounds keep all the other coordinates positive and the total normalized probability of all 22 cycles below $`1/40`$. The remaining mass goes to the constant launch. Thus the listed launches attain their first match at $`s_{70}`$, and the rational upper bracket endpoint is an explicit witness on the full native class. The corresponding positive weights are certified on the original guarded cycles. This supporting facet bounds the first match from below only for laws on those 70 columns and the constant launch. Other integer starts may obey the same ordered rows and yield additional deficit columns.

## The Fourier facet and its crossing

Put
```math
 \Lambda=\{0\}\cup\{h/p:2\le p\le41,\ 1\le h\le p/2,\ (h,p)=1\}.
```
Let $`a(q)=(1-\cos(2\pi jq))_{j=1}^{22}`$. The Fourier relaxation of the normalized 22-lag vector is the convex hull of $`a(q)`$ for $`q\in\Lambda`$. For a stationary native law, average over a common period. Finite Fourier expansion and Parseval then express its deficit vector as a convex combination of these columns. Because $`u=(\Delta/M)b`$, the relaxed constraint on $`b`$ is a nonnegative mixture of the nonconstant columns with total weight at most $`M/\Delta`$.

The following 21 fractions, listed in increasing order, form the nonconstant zero set $`S`$ of the separating functional:
```math
 1/41,\ 2/29,\ 1/14,\ 4/35,\ 3/26,\ 4/25,\ 5/31,\ 8/39,\ 7/34,\ 1/4,\ 10/39,
 \ 5/17,\ 8/27,\ 14/41,\ 13/38,\ 5/13,\ 12/31,\ 3/7,\ 16/37,\ 10/21,\ 11/23 .
```
For $`x_q=\cos(2\pi q)`$ set $`F(x)=(x-1)\prod_{q\in S}(x-x_q)`$. The first fraction in $`S`$ is the least positive fraction in $`\Lambda`$. Each of the ten successive pairs after it consists of neighbors in $`\Lambda`$. The replay verifies these finite ordering facts exactly. Thus $`F(x_q)>0`$ at every other allowed node. In the real Chebyshev basis write $`F=\sum_{j=0}^{22}f_j T_j`$. Since $`F(1)=0`$, its value at $`x_q`$ is $`\sum_{j=1}^{22}(-f_j)a_j(q)`$. Write $`\mathbf c=(c_j)`$ for these coefficients after a positive common scaling to $`\sum_j jc_j=-1`$. The replay uses $`xT_j=(T_{j-1}+T_{j+1})/2`$ for $`j\ge1`$ and $`xT_0=T_1`$ to bound the coefficients, verifies that the scaling exists, and verifies $`2\sum_j j^2|c_j|<1000`$.

Define $`H(T)=\mathbf c\cdot b(T)`$. Its derivative is strictly positive for $`0<T\le0.0003`$. In fact
```math
 (tR'(t)-R(t))=\int_0^t vR''(v)\,dv
```
has absolute value at most $`2t^2`$. Differentiating $`-R(j\Delta)/\Delta`$ with respect to $`T`$ consequently has absolute value at most $`2j^2/41`$. The main logarithm contributes $`1/(2T)`$ to $`H'`$, which dominates the combined error $`1000/41`$ throughout this range. The replay gives $`H(0.00026590)<-29\cdot10^{-6}`$ and $`H(0.00026595)>63\cdot10^{-6}`$. The intermediate value theorem gives exactly one root $`\tau`$ there and strict Fourier exclusion for every $`0<T<\tau`$.

The 21 columns at $`S`$ restricted to the first 21 rows form an invertible matrix $`A`$. Indeed, $`1-T_j(x)`$, $`1\le j\le21`$, form a basis of the degree-at-most-21 polynomials that vanish at 1. If a polynomial in this space vanishes at all 21 distinct nodes $`x_q`$ as well, it has 22 distinct roots and is zero. The rational replay obtains an independent inverse bound by perturbing a rational midpoint matrix within its interval enclosure. At every span in the stated bracket, all coordinates of $`A^{-1}b_{1:21}`$ exceed $`1/200`$, and their normalized sum is below $`1/100`$. At $`T=\tau`$ the 22nd lag also matches because $`H(\tau)=0`$, every used column is annihilated by $`\mathbf c`$, and $`c_{22}\ne0`$ by the degree of $`F`$. Add the remaining probability at $`q=0`$. This gives the exact Fourier law at $`\tau`$.

Add the allowed node $`q=1/22`$ outside $`S`$ and use all 22 rows. The same polynomial argument makes this square system invertible. The new coordinate is $`H(T)/F_c(x_{1/22})`$, where $`F_c`$ is the positively scaled $`F`$. It is nonnegative from $`\tau`$ through $`0.0003`$. The replay encloses the other 21 weights on $`[0.00026590,0.0003]`$ and proves each exceeds $`1/200`$. Their sum including the added weight, after normalization, is less than $`1/100`$. Thus the Fourier relaxation matches on 23 stations throughout $`[\tau,0.0003]`$.

## A lower bound on native spectral mass outside the facet

For a native word of full tagged length $`p`$, let $`W_j`$ be the prefix product of its rational orthogonal letters. The real seed lies in the rational fixed subspace of the return product $`W_p`$. The stack of orthogonal prefix images over one cycle, before unit normalization, thus belongs to a rational subspace $`E\subset\mathbb R^{4p}`$ of dimension $`d\le4`$. For a word with a nonzero order-41 frequency one must have $`p=41`$. Such a word has at least $`\lceil20/d\rceil\ge5`$ order-41 frequency pairs, even with a real seed. To see this, use the real cyclotomic field $`\mathbb Q(\cos(2\pi/41))`$. The paired Fourier projections have entries in this field, since each scalar block of a projector is $`2\cos(2\pi h(j-k)/41)/41`$ times the identity. Restrict $`E`$ by the linear equations that all pairs outside the support of the given vector vanish. Scalar extension of a row-reduced basis gives a vector over the cyclotomic field obeying these support restrictions and having a nonzero order-41 pair. Its Galois conjugates lie in the field extension of $`E`$ and permute the 20 pairs transitively. They collectively contain all 20 pairs. A basis of at most $`d`$ of these conjugates contains their entire support union, because projection is linear. Every conjugate has the same support cardinality, giving the lower bound.

Let $`D:\mathbb R^4\to(\mathbb R^4)^{41}`$ stack the doubled prefix matrices $`2W_j`$ for $`j=0,\ldots,40`$. The native product group gives integer entries for every doubled prefix. Each prefix is orthogonal, so $`\|D\|^2=4\cdot41`$. Let $`P_\perp`$ be the orthogonal projection off the constant mode, and $`P_{\rm out}`$ the projection off the constant mode and the two order-41 frequency pairs in $`S`$. The image of $`P_\perp D`$ on the full real seed space is rational and contains the nonconstant parts of the actual seed images. Put $`r=\operatorname{rank}(P_\perp D)\le4`$. If $`r=0`$ all nonconstant powers vanish. Otherwise choose $`r`$ columns $`D_J`$ whose projections by $`P_\perp`$ form a basis of that image. The matrix $`G=41D_J^{\mathsf T}P_{\rm out}D_J`$ is positive definite. A nonzero vector in its kernel would give a nonzero image under $`P_\perp D_J`$ supported on two pairs, contrary to the support bound just proved on rational subspaces of dimension at most four. [Pinned product group](https://github.com/the-omega-institute/trureturing-experiments/blob/4253fd95cc467baf5aab04678f373e035f3bf17b/experiments/omega-native-exact-tagged-return/README.md#1-model-finite-group-and-exact-target-data)

The entries of $`41P_{\rm out}`$ are algebraic integers. Its temporal entries are sums of powers of a primitive 41st root of unity over complete conjugate pairs. They belong to the real cyclotomic field of degree 20. Each real embedding permutes the frequency pairs, so the conjugate of $`P_{\rm out}`$ remains an orthogonal projection. Every conjugate of $`G`$ has eigenvalues at most $`C=4\cdot41^2`$, using the operator norm of $`D_J`$. The field norm of $`\det G`$ is a nonzero integer. The other 19 factors have absolute value at most $`C^r`$, hence $`\det G\ge C^{-19r}`$. Bounding the product of the other $`r-1`$ eigenvalues by $`C^{r-1}`$ gives
```math
 \lambda_{\min}(G)\ge C^{-(20r-1)}.
```
For every seed $`x`$ choose $`y`$ with $`P_\perp Dx=P_\perp D_Jy`$. Then $`P_{\rm out}Dx=P_{\rm out}D_Jy`$ and $`41\|P_\perp D_Jy\|^2\le C\|y\|^2`$. It follows that
```math
 \|P_{\rm out}Dx\|^2\ge C^{-20r}\|P_\perp Dx\|^2
                         \ge\varepsilon\|P_\perp Dx\|^2 .
```
Write $`\varepsilon=(4\cdot41^2)^{-80}`$ for this general bound. Parseval turns it into the same ratio of Fourier masses. The proof works for any choice of two order-41 pairs.

## A stronger bound for the two frequencies on the facet

The algebraic norm above works for any two order-41 pairs. For the pairs $`h=\pm1,\pm14`$ on the facet, we use the arithmetic of the doubled prefix stack to prove
```math
 \|P_{\rm out}v\|^2\ \ge\ \eta\|v\|^2,\qquad
 \eta=1.6\cdot10^{-16},\qquad v\in\operatorname{im}(P_\perp D).
```
This is more than three and a half times the previous $`4.5\cdot10^{-17}`$. At rank four, the constant squared norm of each doubled prefix row strengthens the determinant estimate. [Previous native determinant certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/6c75d802c35edb2ee44e0559a1c17edfd7fb23ed/experiments/omega-native-cap41-fourier-boundary/README.md#the-native-rank-four-determinant)

Let $`P`$ be the cyclic shift by one position, acting separately on each spatial coordinate, and $`Q_a=\sum_{j=0}^{a-1}P^j`$ for $`2\le a\le20`$. Choose $`b\in\{1,\ldots,40\}`$ with $`ab\equiv1\pmod{41}`$. The integer polynomial $`U_a=\sum_{j=0}^{b-1}P^{aj}`$ satisfies $`Q_a(z)U_a(z)=(1-z^{ab})/(1-z)=1`$ for each nonconstant shift eigenvalue $`z`$. In the filter $`F=(I-P)\prod_{a=2}^{20}Q_a^{k_a}`$, evaluate negative powers as positive powers of $`U_a`$. The resulting filter has integer entries and kills exactly the constants. Use
```math
 (k_2,\ldots,k_{20})=(1,6,0,1,1,1,0,2,-1,0,0,-1,-1,0,-2,-1,-2,-4,-1).
```
The rational replay checks the squared moduli via $`|1-z^a|^2=2-2\cos(2\pi ha/41)`$ at $`z=\exp(2\pi i h/41)`$. It gives the upper bound $`\rho=239/10`$ on every nonconstant mode and $`m=23/500{,}000{,}000`$ on the four selected modes.

As above, take $`r>0`$ and choose columns $`D_J`$ whose projections form a basis of the projected image. Set $`B=FD_J`$, which has rank $`r`$ since $`F`$ is injective off the constant mode. A doubled prefix is either twice a signed permutation matrix or a matrix with every entry in $`\{1,-1\}`$. Hence at any fixed time all four spatial rows of $`D_J`$ have the same parity across rows and columns. The integer time filter preserves this common parity. Its factor $`I-P`$ makes each spatial block of rows sum to zero.

Under these two integer-matrix conditions, the Gram determinant has the sharp bounds
```math
 \det(B^{\mathsf T}B)\ \ge\ d_r,\qquad (d_1,d_2,d_3,d_4)=(8,48,256,1024).
```
If $`B`$ is even, every nonzero $`r\times r`$ minor is divisible by $`2^r`$. For any basis of rows, replacing each selected row in turn by every unselected row and summing the determinants gives minus the original determinant. This follows from the zero total row sum. The replacement row sets for different omitted rows are distinct, so there are at least $`r+1`$ nonzero minors. Cauchy–Binet gives $`(r+1)4^r`$ as a lower bound in this case.

If $`B`$ has an odd entry, all four blocks are nonzero by the common parity at the time of that entry. Subtract the first column from each other column in an $`r\times r`$ minor. Each minor is then divisible by $`2^{r-1}`$. A basis with $`k_a`$ selected rows in block $`a`$ has at least $`\prod_a(k_a+1)`$ nonzero minors with the same distribution of rows. To see this, choose in each block either no omitted row or one of its selected rows to replace. Sum the determinants over the replacements from unselected rows of the corresponding blocks, in the respective omitted slots. In each block their vector sum is minus the sum of its selected rows, and the terms involving retained rows vanish by duplication. By multilinearity the result is the original determinant with sign $`(-1)^s`$ for $`s`$ omissions. At least one replacement determinant is nonzero for each choice. Distinct choices give disjoint sets of row sets, identified by their intersection with the original basis.

Choose a basis occupying the maximum possible number $`t`$ of blocks. For any unused block, expand one of its nonzero rows in the basis. A nonzero coefficient at a row in a block with at least two chosen rows would permit an exchange increasing $`t`$. Thus the row can replace a selected row from a block with one chosen row. This preserves the positive block counts up to order, and different unused blocks give different occupied sets. Including the original set, there are $`5-t`$ distinct occupied sets contributing the same bound. For $`t`$ positive counts summing to $`r`$, the product of $`k_a+1`$ is minimized at $`r-t+1,1,\ldots,1`$. Moving one unit from a smaller count greater than one to a larger count decreases the product. Thus there are at least $`(5-t)(r-t+2)2^{t-1}`$ nonzero minors. Its minimum over $`1\le t\le r`$ is respectively $`8,12,16,16`$ for $`r=1,2,3,4`$. Multiplication by $`4^{r-1}`$ and comparison with the even case yield the displayed bounds.

For sharpness in the integer-matrix class, let $`d^{(a)}`$ have a $`+1`$ and a $`-1`$ at the same two times in spatial block $`a`$ and zero entries elsewhere. Put $`u=\sum_a d^{(a)}`$ and use columns $`u`$ and $`u+2d^{(a)}`$ for $`1\le a\le r-1`$. These satisfy both conditions. After subtracting the first column and extracting the factors of two, the $`d^{(a)}`$ used as columns are orthogonal with squared norm two. The component of $`u`$ perpendicular to them has squared norm $`2(5-r)`$. The original Gram determinant is $`4^{r-1}2^r(5-r)=d_r`$. The native rank-four matrices obey a stronger bound below.

### The native rank-four determinant

Suppose $`r=4`$, so $`D_J=D`$. For a subset $`S`$ of spatial indices, let $`V_S`$ be the joint row span of these spatial blocks of $`B`$. Since the filter is invertible off constants, this is also the span of $`e_a^{\mathsf T}(W_j-I)`$ for $`a\in S`$ and all $`j`$. If $`\dim V_S<|S|`$, choose a nonzero vector $`x`$ supported on $`S`$ and perpendicular to $`V_S`$. The $`S`$-coordinates of $`W_jx`$ then equal those of $`x`$. Orthogonality leaves no norm for the complementary coordinates, so $`W_jx=x`$ for every $`j`$. This contradicts rank four after projection off constants. Hence $`\dim V_S\ge |S|`$.

It follows that one can select a basis with one row from each block. Here is the induction for this selection rule. If a nonempty proper subset of blocks has span dimension equal to its size, first choose independent rows from those blocks, then quotient by their span. The dimension inequality for the remaining blocks follows by adding the chosen subset to each remaining subset before quotienting. If there is no such equality, choose any nonzero row from one block and quotient by its line. Every remaining subset had at least one dimension to spare and loses at most one. In both cases apply induction in the quotient and lift the selected rows. One block gives the base case.

Every spatial block is thus nonzero. We show that it has at least eight nonzero rows. Let $`v(t)`$ be the corresponding row of $`2W_t`$. It satisfies $`\|v(t)\|^2=4`$ at every time. Suppose that $`Fv`$ has at most seven active times. Pad its support to seven times, then translate a chosen time to zero. Write $`a_1,\ldots,a_6`$ for the other six times. The output sums to zero, so it is a vector combination of the dipoles $`\delta_0-\delta_{a_i}`$, where $`\delta_j`$ denotes the time-$`j`$ impulse. Integer representatives $`z_i`$ for their preimages modulo constants are obtained by applying $`U^{-1}(1+P+\cdots+P^{a_i-1})`$ to the time-zero impulse, with $`F=(I-P)U`$ and inverses implemented by interchanging the geometric sum factors. Consequently $`v(t)=u+\sum_i z_i(t)v_i`$ for real four-vectors $`u,v_i`$. The polynomial $`\|u+\sum_i Z_i v_i\|^2-4`$ vanishes at all 41 points $`(z_i(t))_i`$.

The Rust verifier checks that the 28 evaluation columns for monomials of degree at most two have full column rank modulo 11. A nonzero maximal minor modulo 11 is also nonzero for the integer evaluations. Thus the polynomial vanishes identically over the reals. Its coefficient of $`Z_i^2`$ is $`\|v_i\|^2`$, forcing $`v_i=0`$ for every $`i`$. This contradicts the assumed nonzero filtered block.

The rank test uses 548,340 supports, one per orbit under cyclic time translation. Changing the chosen time origin rotates the tuple of positive cyclic gaps. Choose the least rotation. The gap tuple has no nontrivial period because its sum is 41 and it has seven entries. Translation identifies the two spaces spanned by a constant and the six inverse dipoles, as each is the inverse image under $`F`$ of the zero-sum signals with the stated support. The span of quadratic and lower-degree evaluation columns is the span of pairwise products of the constant and linear columns. It is preserved under this change of basis and time permutation.

Fix a basis with one row from each block and let $`k`$ be the number of blocks of row rank at least two. For each rank-one block, any of its at least eight nonzero rows can replace the selected row. In each of the other blocks, choose whether to omit the selected row. For each omission set, the blockwise sum of replacement determinants is nonzero by zero row sums. Different omission sets retain different subsets of the original rows in those blocks. This gives at least $`8^{4-k}2^k`$ nonzero minors with one row per block.

In one higher-rank block, let $`H`$ be the hyperplane spanned by the other three original basis rows. The chosen block has $`x\ge2`$ rows outside $`H`$, since it has a row outside and its sum is zero. Let $`y`$ count its nonzero rows in $`H`$, so $`x+y\ge8`$. There are at least twelve independent pairs from the block that contain an outside row. For $`x,y\ge2`$, the $`xy`$ outside-inside pairs suffice. If $`y=1`$, then $`x\ge7`$, and the outside rows cannot all be collinear, as their sum must cancel the nonzero inside row. Partitioning the outside rows by their one-dimensional spans gives at least $`x-1`$ independent outside pairs, in addition to $`x`$ outside-inside pairs. If $`y=0`$, no parallel class can contain $`x-1`$ rows. The lone nonparallel row could then not be canceled. The block has rank at least two, so the largest class has size at most $`x-2`$. The number of cross-class pairs is at least $`2(x-2)`$, since concentrating the class sizes at $`x-2`$ and two maximizes the number of within-class pairs.

For each independent pair the image of $`H`$ modulo the span of that pair has dimension two. Two of the three original rows spanning $`H`$ therefore complete the pair to a basis. Allowing replacement in those two blocks gives four nonzero minors for the fixed pair by blockwise zero sums. The chosen pair distinguishes these families within one block. The doubled block distinguishes them across blocks, and their row distribution differs from every transversal minor. The total number of nonzero maximal minors is at least $`8^{4-k}2^k+48k\ge208`$. Divisibility by $`2^3`$ and Cauchy–Binet give $`\det(B^{\mathsf T}B)\ge13312`$ on the actual rank-four matrices.

Use $`\widetilde d=(8,48,256,13312)`$ as determinant lower bounds for the native ranks. Put $`A=\sqrt{164}`$. Orthogonality gives $`D^{\mathsf T}D=A^2 I`$, so $`\|B\|\le\rho A`$ and $`\|v\|\le A\|y\|`$ for $`v=P_\perp D_Jy`$. Bounding the other $`r-1`$ eigenvalues of the Gram matrix gives
```math
 \|Fv\|^2=\|By\|^2
 \ \ge\ \frac{\widetilde d_r}{A^{2r}\rho^{2r-2}}\|v\|^2
 \ \ge\ \frac{13312}{A^8\rho^6}\|v\|^2 .
```
The replay checks the minimum over the four ranks, and rank zero has only $`v=0`$. The spectral bounds on the filter give $`\|Fv\|^2\le m^2\|v\|^2+\rho^2\|P_{\rm out}v\|^2`$. The rational inequality $`(13312/(164^4\rho^6)-m^2)/\rho^2>1.6\cdot10^{-16}`$ completes the bound for every real seed in the projected image. Parseval transfers it to Fourier weights.

## A separator for the original native class

For a native stationary law let $`s`$ be the total Fourier weight on the two order-41 nodes of $`S`$ and $`e`$ the weight outside $`S\cup\{0\}`$, after common-period phase averaging. On tagged period 41 the previous bound gives $`e\ge\eta s`$. A smaller period has $`s=0`$. Averaging gives $`e\ge\eta s`$ for the full law.

Let $`L`$ be the sum of the two order-41 rows of $`A^{-1}`$ on the first 21 lags, with coefficient zero at lag 22. It is one on the two selected columns and zero on the other 19. The replay uses the midpoint inverse perturbation bound to verify $`\|L\|_1<30`$ and $`L(b(T))>31`$ throughout the crossing bracket. Since each Fourier column has entries in $`[0,2]`$, a native deficit vector $`U`$ satisfies $`L(U)\le s+60e`$. With $`60\eta<1`$ we get $`e\ge\eta L(U)/2`$. The replay verifies $`F_c(x_q)>1/250`$ at every nonzero node outside the facet. Thus $`\mathbf c\cdot U\ge e/250`$, and every native deficit vector and every point of its closure satisfies
```math
 g\cdot U\ge0,\qquad g=\mathbf c-\frac{\eta}{500}L .
```

Across the crossing bracket the derivative estimate gives $`H'(T)<2000`$. Its strict positive value at the upper endpoint exceeds $`63\cdot10^{-6}`$. The same derivative bound shows that the distance from $`\tau`$ to that endpoint exceeds $`63\cdot10^{-6}/2000>\delta`$. On $`[\tau,\tau+\delta]`$ we therefore have
```math
 g\cdot b(T)<2000\delta-\frac{31\eta}{500}
             <-\frac{\eta}{25}.
```
The replay verifies $`\|\mathbf c\|_1<2`$, and $`\|L\|_1<30`$ gives $`\|g\|_1<3`$. For $`u(T)=(T/(41M))b(T)`$, comparing $`g\cdot U\ge0`$ to $`g\cdot u(T)<0`$ yields
```math
 \max_{1\le j\le22}|U_j-u_j(T)|
       >\frac{T\eta}{41M\cdot75}>\frac{\eta}{10^6}.
```
The left side is the maximum absolute error among pairs on the 23-station window. The lower-interval integer table realizes 22 stations here and throughout $`[9.9\cdot10^{-9},\tau]`$. Below $`\tau`$ the original Fourier facet excludes 23 stations. This establishes the claimed native cutoff. For the order-41 coefficient $`\eta=1.6\cdot10^{-16}`$, this gives a width $`\delta=1.6\cdot10^{-21}`$. The next argument increases the certified width by using the order-23 pair.

## A stronger separator from the order-23 pair

The Fourier face has exactly one pair of reduced denominator 23, represented by $`q=11/23`$. A native period at most 41 can carry this frequency only at tagged period 23. In that period every other nonconstant frequency lies outside the face. We use an inequality on four consecutive native letters to bound the mass outside this pair.

Write $`Y_j`$ for the signed unit observations and $`X_j=Y_{j+1}-Y_j`$ for their increments. Give each four-letter window its own seed $`x=Y_0`$ and prefix products $`W_0=I,W_1,\ldots,W_4`$. The positive row scales cancel in the signed unit normalization, so $`X_j=D_jx/2`$ for $`D_j=2(W_{j+1}-W_j)`$. At the rational center $`\beta_0=-2029/1024`$ define
```math
 A_j=1024(D_j+D_{j+2})+2029D_{j+1}\quad(j=0,1).
```
The Rust verifier checks all 15 principal minors of the symmetric integer matrix
```math
 A_0^{\mathsf T}A_0+A_1^{\mathsf T}A_1-4\sum_{j=0}^3D_j^{\mathsf T}D_j
```
for 1,373,125 representative words. The first letter ranges over the five conjugacy classes of the 65 native letters under the 288-element bilateral quaternion group. Every ordered choice of the remaining three letters is included. The verifier checks that conjugation preserves the alphabet. Conjugation is orthogonal and sends the displayed matrix to an orthogonal conjugate, so the principal-minor tests prove positive semidefiniteness for every word. At $`\beta_0`$ the norm of the stacked residuals $`X_j-\beta_0 X_{j+1}+X_{j+2}`$, $`j=0,1`$, is therefore at least $`2/1024`$ times the norm of the four stacked increments.

Set $`\beta=2\cos(22\pi/23)`$. The arithmetic verifier gives $`|\beta-\beta_0|<1/2048`$. Changing the middle coefficient perturbs the stacked residual norm by at most this factor times the four-increment norm. Thus the sum of squared residuals at $`\beta`$ is at least $`1/500000`$ times the sum of squared increments, since $`(2/1024-1/2048)^2>1/500000`$. Averaging over the phases of a native period gives
```math
 \mathbb E_{\rm phase}\|X_0-\beta X_1+X_2\|^2
 \ \ge\ \frac{1}{250000}\mathbb E_{\rm phase}\|X_0\|^2.
```
Before division there are two copies of the mean residual energy on the left and four copies of the mean increment energy on the right. For period 23 the selected pair has zero residual energy and its increment multiplier $`2-\beta`$ exceeds 3. At any other pair the residual-to-increment multiplier is $`(2\cos\theta-\beta)^2\le16`$ and the increment multiplier is at most 4. The constant mode has no increment. Parseval thus gives $`64e\ge 3s_{23}/250000`$, where $`s_{23}`$ is the mass at the selected pair and $`e`$ is the mass outside $`S\cup\{0\}`$. At other native periods $`s_{23}=0`$. Averaging yields $`e\ge\eta_{23}s_{23}`$ for the full native class, with $`\eta_{23}=3/16000000`$.

Let $`L_{23}`$ be the row of $`A^{-1}`$ on the first 21 lags corresponding to $`q`$, with zero coefficient at lag 22. It is one at that face column and zero at the other face columns and the constant column. The arithmetic verifier gives $`\|L_{23}\|_1<10`$ and $`L_{23}(b(T))>1/10`$ in the crossing bracket. Consequently $`L_{23}(U)\le s_{23}+20e`$ for native deficits $`U`$. Since $`20\eta_{23}<1`$, we have $`e\ge\eta_{23}L_{23}(U)/2`$ and the functional
```math
 g_{23}=\mathbf c-\frac{\eta_{23}}{500}L_{23}
```
is nonnegative on the native stationary closure by the off-face bound $`\mathbf c\cdot U\ge e/250`$.

The derivative and bracket bounds above give $`\mathbf c\cdot b(T)\le2000\cdot10^{-14}`$ on $`[\tau,\tau+10^{-14}]`$, which lies in the crossing bracket. Therefore $`g_{23}(b(T))<2000\cdot10^{-14}-\eta_{23}/5000=-1.75\cdot10^{-11}`$. The replay checks $`\|g_{23}\|_1<3`$ and $`T/(41M)>10^{-4}`$. Scaling to normalized deficits gives maximum pairwise error greater than $`5\cdot10^{-16}`$ throughout the stated closed interval. The 22-station native matching interval covers it, so the first excluded station count there is 23.

## A two-step increment separator

The same four-letter representatives give more separation when the residual is compared to two-step increments. Keep $`X_j=Y_{j+1}-Y_j`$, $`R_j=X_j-\beta_0X_{j+1}+X_{j+2}`$, and the rational $`\beta_0=-2029/1024`$. For each window, the verifier also checks the 15 principal minors of
```math
 A_0^{\mathsf T}A_0+A_1^{\mathsf T}A_1
 -61440\sum_{j=0}^{2}(D_j+D_{j+1})^{\mathsf T}(D_j+D_{j+1}).
```
Thus $`\|R_0\|^2+\|R_1\|^2\ge (15/256)\sum_{j=0}^{2}\|Y_{j+2}-Y_j\|^2`$, since $`61440/1024^2=15/256`$. The orthogonal conjugation argument covers every real seed and all 65 letters at each position. Phase averaging over the tagged period gives
```math
 \mathbb E_{\rm phase}\|R_0\|^2
 \ \ge\ \frac{45}{512}\,\mathbb E_{\rm phase}\|Y_2-Y_0\|^2.
```

Write $`\alpha(q)=2\cos(2\pi q)`$, and let $`v(q)=a(q)`$ be the 22-lag Fourier deficit column above. The last inequality means $`\sum_q w(q)\mu(q)\ge0`$, where $`\mu(q)`$ is the paired phase-averaged spectral mass and
```math
 w(q)=(2-\alpha(q))
       \left((\alpha(q)-\beta_0)^2-\frac{45}{512}(2+\alpha(q))\right).
```
The residual term is the Fourier multiplier of $`(S-1)(S^2-\beta_0 S+1)`$ squared in modulus, with $`S`$ the time shift. The two-step multiplier is $`|e^{4\pi iq}-1|^2=(2-\alpha(q))(2+\alpha(q))`$. The constant mode contributes zero to both.

Put $`C(q)=\mathbf c\cdot v(q)`$ and let $`L_{23}`$ be the interpolation row above. The exact rational intervals check

- $`L_{23}(v(q))<6500 C(q)`$ at every off-face nonconstant pair.
- $`L_{23}(v(q))+154 w(q)<6500 C(q)`$ at the ten pairs $`q=h/23`$, $`1\le h\le10`$.
- $`1+154 w(11/23)<0`$ at the selected pair.

On a tagged period-23 history the last two lines cover all nonconstant pairs, with $`C(11/23)=0`$ and $`L_{23}(v(11/23))=1`$. They imply $`L_{23}(U)+154\sum_q w(q)\mu(q)\le6500\,\mathbf c\cdot U`$. Dropping the nonnegative spectral sum gives $`L_{23}(U)\le6500\,\mathbf c\cdot U`$. Other periods at most 41 cannot carry $`11/23`$. On those periods the first line and the vanishing of $`L_{23}`$ on every other face column give the same inequality. The constant column vanishes under both functionals. This proves that $`g_2=\mathbf c-L_{23}/6500`$ is nonnegative on the full native stationary closure.

The replay checks $`L_{23}(b(T))>37/250`$ throughout the crossing bracket and $`\|g_2\|_1<3`$. Because $`2000\cdot10^{-8}<63\cdot10^{-6}`$, the derivative and upper-endpoint bounds put the entire interval $`[\tau,\tau+10^{-8}]`$ inside that bracket. Throughout it,
```math
 g_2\cdot b(T)<2000\cdot10^{-8}-\frac{37}{250\cdot6500}.
```
Multiplying the positive separation margin by $`T/(41M)>10^{-4}`$ and dividing by the bound on $`\|g_2\|_1`$ gives maximum pairwise error strictly greater than $`9\cdot10^{-11}`$. The 22-station exact native matching interval covers this whole closed interval.

## Exact replay

Download the pinned [kernel and interval verifier](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py) next to the supplied word list. Run the support, four-letter and arithmetic checks together.

```sh
curl -fL https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py -o stationary-cap41-native.py
checks=$(mktemp -d)
trap 'rm -f "$checks/support" "$checks/order23"; rmdir "$checks"' EXIT
rustc --edition=2021 -C overflow-checks=yes -O verify_support.rs -o "$checks/support" &&
"$checks/support" &&
rustc --edition=2021 -C overflow-checks=yes -O verify_order23.rs -o "$checks/order23" &&
"$checks/order23" && python3 -I -B verify.py stationary-cap41-native.py
```

The first Rust command checks 548,340 finite-field ranks for the order-41 filter. The second checks both four-letter residual inequalities for the order-23 pair. The Python command verifies the SHA-256 of the kernel dependency and runs the original certificate before the new checks. It uses integer guard arithmetic, exact rational matrices, and outward rational intervals. The derivative and support arguments are written proofs using the pinned kernel declarations.
