# Earlier stationary matches on the same ordered table

At exact tagged-period cap 41, the same 1,929-row signed quaternion Ω-FRACTRAN table matches the frozen 22-station Gram on $`[6.26\cdot10^{-9},0.000266096]`$ and the 23-station Gram on $`[0.00065751,0.00620]`$. The full native stationary closure excludes the next station count on each interval. Neither the rows nor their order change. The additional matching laws use different primitive integer launch directions. In particular, the first 23-station matching infimum over all native tables lies in $`(0.000266096,0.00065751)`$. [Previous common table and exclusions](explicit-native-gaps.md)

## Launch phases on the same rows

Take the common table constructed from 85 distinct cyclic gate-word blocks, each with its existing ordered rows and fixed phase primes, followed by the identity. The [new data](orientation-data.json) give pairs of chronological words and primitive seeds. For each pair, take its canonical cyclic word and the phase at which that word reads the supplied chronological sequence. Start with twice the seed multiplied by the existing prime for that phase.

The replay calls the inherited table construction, then checks the full four-coordinate integrality guard against all 1,929 rows at every phase of the 51 distinct word-and-seed pairs in the new bases. Exactly the designated row and final identity pass. The designated row precedes the identity and sends the full integer state to the required successor. Distinct full states within each orbit and an exact closing step certify the first tagged return. The normalized observations retain their signs and their chronological phase order. Uniform phase on each orbit gives a stationary lag-deficit column. [Common table construction](station-thresholds.md#a-common-table-for-22-and-23-stations)

## Covering both new intervals

The new intervals are $`[6.26\cdot10^{-9},9.9\cdot10^{-9}]`$ for 22 stations and $`[0.00065751,0.000660]`$ for 23 stations. They meet the previous closed matching windows at their right endpoints.

For an actual span $`T`$ let $`b(T)`$ be the scaled arithmetic lag-deficit target. Write $`b(T)=L(T)+e(T)`$, with $`L(T)`$ affine in the logarithmic and linear parameters of the pinned enclosure. At each corner $`c`$ of the parameter rectangle, take the rational matrix $`D_c`$ whose columns are the deficits of that corner's selected cycles. The verifier encloses every component of $`D_c^{-1}(L_c+e(T))`$ uniformly over the whole interval, with the same actual remainder $`e(T)`$ at each corner. Each scaled weight is greater than $`1/1000`$. After multiplication by $`T/(41K(0))`$ the total nonconstant probability is below $`1/50`$. Place the remaining mass on the constant orbit. The convex combination of these corner laws at the parameter point has the target deficits, since the corner weights sum to one and reproduce $`L(T)`$. This covers both endpoints.

The inherited 23-station full-class separator excludes a match throughout the earlier added 22-station window. On the added 23-station window, the verifier checks the 24-station Fourier separator's strict negative target pairing at the four corners with the uniform remainder. Its nonnegative pairing on every cap-41 Fourier atom remains the previously checked premise. These exclusions extend to the native stationary closure by continuity. The 22- and 23-station interval conclusions follow by including the inherited adjacent closed pieces. Strict 23-station exclusion at $`T=0.000266096`$ persists in a right neighborhood, giving the strict lower bound on the infimum. At 0.00065751, the matrix at the lower corner is invertible and all of its normalized nonconstant weights and the remaining probability at the constant orbit are strictly positive. Solving with this fixed matrix gives continuous weights in the span. Thus the same basis still matches just to the left, making the upper bound strict. The infimum's exact value and attainment remain open. [Frozen arithmetic and interval method](README.md#arithmetic-enclosure) · [Full-class exclusions](explicit-native-gaps.md)

## Replay

Use the [pinned kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py). The new replay checks the original table, added guard trajectories and corner inverses, and the extra negative sign for the 24-station obstruction. The sharper full-class 23-station obstruction is reproducible separately with verify_order23.rs and verify_native_gaps.py.

```sh
python3 -I -B verify_orientation_joins.py stationary-cap41-native.py
```
