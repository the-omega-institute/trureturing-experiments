# First-match brackets for the fixed common table

For the same 1,929 ordered rows with tagged periods at most 41, the first-match infimum is in $`(5.43,5.46)\cdot10^{-9}`$ at 22 stations and in $`(0.0006570,0.00065715)`$ at 23 stations. The two lower bounds exclude the entire stationary closure of this table, including all legal integer launches. The new matching laws also extend the fixed-table 22-station window down to $`5.46\cdot10^{-9}`$ and the 23-station window down to $`0.00065715`$, joining the previous windows. The explicit 23-station match gives the smaller upper bound for the full native class as well. [Model and previously checked windows](earlier-native-windows.md)

| Frozen Gram | First-match infimum on these rows | Certified interval of exact matches |
| --- | --- | --- |
| 22 stations | $`(5.43,5.46)\cdot10^{-9}`$ | $`[5.46\cdot10^{-9},0.000266096]`$ |
| 23 stations | $`(0.0006570,0.00065715)`$ | $`[0.00065715,0.00620]`$ |

## All periodic launches of this table

The table has 85 consecutive cyclic gate-word blocks with distinct private odd primes and a final identity row. Its rows are those of the common table, including their order. The [ordered-row and parity argument](fixed-gate-table.md#odd-valuations-and-the-ordered-rows) applies to this form of table. The minimum coordinate valuation at an odd prime is preserved by each native letter and its inverse. Thus the odd part of an addressed row's integrality guard tests whether its own source prime divides the coordinate content. The dyadic test is time-independent within the invariant parity class.

In a full integer return, the number of uses of each row equals that of its successor in the same block, by balance of every phase-prime valuation. Each used block is therefore enabled in its entirety in that parity class. The earliest used block has positive total phase valuation at every step. Some row of that block always passes, so no later block can fire. When the last row fires, all earlier phase valuations in that block are zero. The step sends one unit to the first phase and it advances through the rows in order before the last row can fire again. A nonconstant periodic itinerary repeats one cyclic block, up to a change of starting phase.

For a block of length $`\ell`$ and a lap count $`m`$ with $`m\ell\le41`$, take the rational fixed space of the $`m`$-th power of the block's orthogonal product. Transport the seed back to the first phase by the corresponding prefix map. The lag-$`j`$ deficit in the stationary phase average is the sum of squared differences between the lagged and original payloads, divided by $`2m\ell`$ times the squared seed norm. The numerator in fixed-space coordinates is a quadratic form. The replay uses its integer matrix after scaling the lag form by $`8m\ell`$, because it uses the doubled prefix matrices. Repetitions with the same return space give identical phase averages on that space.

Every rational direction in a fixed space gives a legal start on the original rows. Take a primitive integer representative, double it to ensure even dyadic parity and multiply by the existing starting phase prime. Primitive content ensures no foreign private prime is occupied. The orbit follows the block and returns in at most $`m\ell`$ steps. Rational directions are dense in the real fixed space. Conversely every admissible periodic itinerary was included above. For stationary correlations, uniform phase averaging preserves every lag expectation, so the stationary closure is the convex hull of the finitely many compact real fixed-space images and the zero deficit of the constant orbit. [Stationary phase averaging](attainment.md#stationary-lag-vectors-and-exact-attainment)

## Lower bounds for all starts

The replay enumerates 106 fixed spaces counted per block, with 34 of dimension two and 72 of dimension four. For each [rational separating normal](common-table-bound.json), it checks the 1,182 principal minors of the resulting symmetric lag form over those spaces. Their nonnegativity gives a nonnegative pairing on the fixed-table closure. The frozen cusp derivative bound is positive up to the corresponding lower endpoint, and the target pairing there is strictly negative. Thus the two normals exclude all positive spans through their respective lower endpoints. By continuity they also exclude a neighborhood immediately to the right. [Cusp and derivative bounds](README.md#the-fourier-facet-and-its-crossing)

## Exact matches and the two interval joins

The [integer launch bases](common-table-launches.json) match at the two left endpoints in the last column of the table above. The replay checks 491 and 471 full integer states, respectively, against the ordered integrality guard and verifies their first tagged returns. In each case an exact inverse gives positive probabilities for the nonconstant words and leaves positive mass for the constant orbit. For the same basis the weights vary continuously, giving a match just to the left and a strict upper infimum bound.

To join these points to the previously checked windows, use endpoint bases on $`[5.46\cdot10^{-9},6.26\cdot10^{-9}]`$ and $`[0.00065715,0.00065751]`$. Put $`h=\log T`$, $`\Delta=T/41`$ and $`t=j\Delta`$. The scaled lag deficit $`b_j`$ is affine in $`h`$ apart from $`-R(t)/\Delta`$. This last term has second derivative in $`h`$ equal to
```math
-\frac{t^2R''(t)-tR'(t)+R(t)}{\Delta}.
```
The cusp bounds $`|R''(t)|\le4`$ and $`|tR'(t)-R(t)|\le2t^2`$ give $`|b_j''(h)|\le6j^2\Delta`$. On $`[L,H]`$, the usual linear interpolation remainder in $`h`$ is bounded componentwise by $`6j^2H(\log(H/L))^2/(8\cdot41)`$.

For a fixed span let $`E`$ be the actual vector interpolation remainder. At each of the two endpoints, solve in the corresponding basis for its arithmetic target plus the same $`E`$. Convert both scaled solutions to probabilities with the same factor $`T/(41K(0))`$ at the actual span. The exact bounds keep every scaled weight above $`1/1000`$ and each total nonconstant probability below $`1/50`$. Convex interpolation in $`h`$ of those two probability laws yields the exact target. The inherited full-class exclusion of 23 stations holds on the added 22-station interval. The replay also bounds the 24-station separator strictly below zero on the added 23-station interval. The previously proved full-class bounds give the same next-station exclusion on the remaining pieces. [Full-class 23-station obstruction](explicit-native-gaps.md) · [Fourier separator](station-thresholds.md#a-common-table-for-22-and-23-stations)

The first 23-station matching infimum over all native tables consequently belongs to $`(0.000266096,0.00065715)`$. The two fixed-table brackets in the table refer to the narrower one-table class. Exact infima and attainment at the infima remain open.

## Reproduction

Save the [pinned kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py) beside these files. The first replay checks the fixed-table lower certificates. The second checks the new integer launches and the exact interval joins, using the inherited table and common arithmetic enclosure.

```sh
python3 -I -B verify_common_table_bound.py stationary-cap41-native.py
python3 -I -B verify_logarithmic_joins.py stationary-cap41-native.py
```
