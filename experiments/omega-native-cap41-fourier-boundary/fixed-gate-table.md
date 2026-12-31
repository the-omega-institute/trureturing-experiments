# The first matching span for the fixed cap-41 gate table

Fix the original cap-41 calculation's ordered integer table. It consists of 70 consecutive blocks of guarded rows followed by the unit-scale identity. In block $`i`$, the row at position $`j`$ is the signed quaternion letter $`g_{i,j}`$ with scale $`q_{i,j+1}/q_{i,j}`$, with $`j`$ cyclic, and all odd primes $`q_{i,j}`$ distinct. A guard tests the integrality of the full scaled output. The phase averages of the table, with *all* integral launches and exact tagged periods at most 41, have a compact convex closure described by the original words and their repeated laps. The table cannot match all 23 stations for any positive $`T\le0.000788`$, even after closure. The same 1,584 rows give an exact match at $`T=0.000790`$, using 22 integer launches and the constant orbit. The lower endpoint applies only to this fixed table. The upper endpoint is a legal match in the full native class.

## Parity classes

Every group matrix $`W`$ is orthogonal and $`2W`$ is integral. A row of $`W`$ therefore contains either one entry of magnitude one or four entries of magnitude one half. If any row has an entry of magnitude one, orthogonality rules out a full half-entry row and $`W`$ is a signed permutation. Otherwise every entry has magnitude one half. In the second case $`Wx`$ is integral exactly when $`\sum_\nu x_\nu`$ is even. This follows by reducing each numerator row modulo two.

Let $`L=\{x\in\mathbb Z^4:\sum_\nu x_\nu\ \text{is even}\}`$. It is equivalently the set of integral $`x`$ on which every group matrix has integral output. The reverse implication here uses the existence of a half-entry element in the native group. This formulation shows that $`L`$ is group invariant. If a scaled row maps $`x\in L`$ to an integer state, the state's parity sum is even: the scale has odd numerator and denominator, and at the prime two they are units with residue one. If $`x\notin L`$, half-entry letters cannot yield integral output even after an odd rational rescaling. Signed permutations preserve odd parity sum, which the subsequent odd rescaling preserves on its integer domain. Thus parity class is invariant, and the subset of letters passing the dyadic part of the guard is independent of time. For an even parity sum it is the full alphabet. For an odd sum it is precisely the signed permutations.

## Odd valuations and the ordered rows

At any odd prime $`q`$, a group matrix and its inverse are integral over the $`q`$-adic integers, so the minimum $`q`$-valuation of the four coordinates is invariant under the matrix. For an integer state write $`n_{i,j}=v_{q_{i,j}}(\gcd(x_1,x_2,x_3,x_4))`$. A row of block $`i`$ at position $`j`$ passes exactly when its letter passes the parity test and $`n_{i,j}>0`$. Firing it subtracts one at that position and adds one at $`j+1`$, preserving the total on each block. Neither valuations at other primes nor integer magnitudes affect which row is selected.

A history with exact tagged period greater than one cannot fire the trailing identity, since that row leaves the entire state fixed. During a full return, each $`n_{i,j}`$ returns to its starting value. Thus the numbers of uses of consecutive rows in each block are equal. Every used block is therefore fully enabled in that parity class. Choose the earliest used block. It has a positive valuation total throughout the return, and, being fully enabled, at least one of its rows always passes. No later block can fire. No earlier block fires by the choice of the earliest used block. The return uses precisely one block.

Just before the last row of this block fires, all lower positions of this block have zero valuation, because the first passing row is selected. Its positive total $`N`$ is therefore all at the last position. Firing the last row moves one unit to the first position. That unit moves through successive rows under their listed priority, while the other $`N-1`$ units stay at the last position. The same valuation profile recurs just before the last row fires again. A full periodic row history is consequently a repetition of the original ordered block, up to a cyclic change of initial phase. After each complete lap the rational row scales cancel. If the block has length $`\ell`$ and orthogonal product $`W`$, the integer state returns after $`m\ell`$ ticks exactly when $`W^m x=x`$, taking phase zero at the first row of the block. Minimality chooses the first such positive $`m`$. Phase averaging is unaffected by repeating a shorter orbit.

## Exact compact closure

For each original block and integer $`m\ge1`$ with $`m\ell\le41`$, take the rational fixed space $`\ker(W^m-I)`$ and replay $`m`$ copies of the word on its real unit sphere. These, plus the constant orbit, contain every phase-averaged integer orbit of the table. Conversely the real directions in each such space are limits of directions from integer launches of the same table, including when the first return occurs before the displayed $`m`$ laps. To construct them, the word's originally supplied primitive seed $`x_0`$ is fixed by $`W`$, hence belongs to that fixed space and is nonzero modulo every odd private prime. Write $`D`$ for the product of all private primes and choose $`y`$ in the fixed-space integer lattice with $`y\equiv x_0\bmod D`$. Such $`y`$ are dense in directions by lattice approximation. The launch $`2q_{i,0}y`$ has even parity sum and exactly one positive private-prime valuation. Its one occupied address follows the block under the unchanged table. Every $`m`$-lap return is within the cap, even if the actual period divides $`m\ell`$.

Thus the convex hull of the phase-averaged real unit-sphere images is exactly the fixed table's native stationary closure. For a rational basis $`C`$ of each fixed space, use the lag matrices
```math
A_j=\frac1{2m\ell}\sum_{t=0}^{m\ell-1} C^{\mathsf T}(W_{(t+j)\bmod m\ell}-W_t)^{\mathsf T} (W_{(t+j)\bmod m\ell}-W_t)C,\qquad G=C^{\mathsf T}C,
```
where $`W_t`$ denotes the orthogonal prefix of the repeated word. A block variable $`X\succeq0`$ contributes $`\operatorname{tr}(A_jX)`$ to lag $`j`$, and $`\operatorname{tr}(GX)`$ to the probability total. The total is one, including the constant block. This gives a finite rational semidefinite representation without enumerating interleavings or arbitrary word sequences. It characterizes this one ordered table and every integer start allowed by it. Other gate tables are outside this closure.

A matching arithmetic target in the relative interior of this closure is attained by a finite mixture of exact integer launches. Indeed approximate the vertices of a small enclosing simplex by attainable points; enclosure persists. Boundary attainment still depends on the faces and rational launch directions.

## Exact separation and an integer matching law

The replay enumerates the 180 block-and-lap pairs within the cap. There are 86 distinct nonzero fixed spaces counted per original block, with 29 spaces of dimension two and 57 of dimension four. Repetitions with the same fixed space have identical phase averages on that space. For a seed fixed by both lap powers, the averages over the two repeats equal the average over its least observed orbit.

Let $`y`$ be the 22-entry rational normal in [the certificate data](fixed-table-data.json), with its integer numerators divided by $`10^9`$. For each of the 86 blocks, the replay checks every principal minor of $`\sum_j y_j A_j`$. The integer matrices used there are the displayed lag matrices multiplied by the common positive scalar $`8m\ell`$. The resulting 942 tests prove $`y\cdot U\ge0`$ on the fixed-table closure. The constant column contributes zero.

At $`T=0.000788`$, the pinned arithmetic intervals give $`y\cdot b(T)<-0.00056`$, where $`b`$ is the scaled arithmetic deficit. Put $`A_y=-\sum_j j y_j`$. The [cusp and remainder estimates](README.md#arithmetic-enclosure) give
```math
\frac{d}{dT}(y\cdot b(T)) \ \ge\ \frac{A_y}{2T}-\frac{2}{41}\sum_j j^2|y_j|.
```
Here $`A_y>0`$, and the derivative lower bound is positive at the endpoint $`0.000788`$, hence also below it. The negative pairing therefore excludes every $`0<T\le0.000788`$.

At $`T=0.000790`$, take the 22 primitive integer directions in the certificate data. For block $`i`$, the full launch is $`2q_{i,0}`$ times the listed primitive vector. The replay checks all 512 phase states, exact tagged returns and the entire passing-row list against the original 1,584 rows, including the fallback identity. It checks the inverse of the resulting 22-column rational lag matrix $`D`$ and verifies that all entries of $`D^{-1} b(T)`$ are positive. Scale those entries by $`T/(41M)`$ to obtain the phase-mixture probabilities. Their sum is below $`0.017`$, so the remaining probability goes to the constant launch. This gives exact matching at the upper endpoint.

The infimum of matching spans for the full fixed table lies in $`(0.000788,0.000790]`$. Its exact value and exact attainment at the lower boundary of the matching set remain open. The full native class may match earlier by using another table.

## Replay

Place the [pinned arithmetic kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py) next to these sources and run the replay.

    python3 -I -B verify_fixed_table.py stationary-cap41-native.py

The program uses the existing guard, deficit and arithmetic checks and adds the fixed-table matrix inequalities and the new integer matching law. It needs only the Python standard library. The classical arithmetic cusp and derivative bounds remain the stated frozen premises.
## A smaller span in a different table

The upper bound for the full native class is smaller than the fixed-table bracket. The [alternate launch data](alternate-table-data.json) give a single table with 22 trajectories and a constant orbit that matches 23 stations at $`T=0.000720`$. Every listed word uses the original 65-letter alphabet. The replay starts each direction at twice its primitive integer seed, assigns a fresh odd prime to each tagged phase and supplies the original signed letter on each edge. Closing the last edge to the first tag gives an ordered table with 503 guarded rows and one final identity row.

The verifier checks all 503 tagged phases against all 504 rows, including the constant orbit and first-return condition. It checks the inverse lag matrix and shows that each scaled weight exceeds $`1/200`$ and the total nonconstant probability is below $`3/200`$. Uniformly mixing the phases with those exact weights gives the required arithmetic Gram under the same frozen kernel.

This table matches strictly below the span $`0.000788`$ excluded for every launch of the original table. Thus the fixed-table first-match infimum is strictly larger than the first-match infimum over all native tables. The full-class exact onset remains open.

Replay the alternate table and its weights with the same pinned arithmetic kernel.

    python3 -I -B verify_alternate_table.py stationary-cap41-native.py
