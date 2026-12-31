# Stationary matching thresholds at three cap-41 scales

At tagged-period cap 41 in the original signed quaternion model, the first excluded station counts for the frozen arithmetic Gram are 22, 23, and 24 on the following intervals, with $`T=41\Delta`$.

| Span $`T`$ | Exact match | First excluded count |
| --- | ---: | ---: |
| $`0<T\le5.5\cdot10^{-11}`$ | 21 stations | 22 |
| $`[9.9\cdot10^{-9},0.000266087888]`$ | 22 stations | 23 |
| $`[0.000660,0.00620]`$ | 23 stations | 24 |

One table with 1,929 rows supplies the matches in the latter two intervals. The first 23-station matching infimum lies in $`(0.000266087888,0.000660]`$. The zero of the current all-period separator is strictly below that infimum, as shown by a positive spectral slack at the zero. [Model and arithmetic enclosure](README.md) · [Earlier station windows](station-windows.md)

## A common table for 22 and 23 stations

The [extension data](extension-data.json) add two families of chronological gate words and integer seeds to the earlier 1,760-row table. Group the combined words up to cyclic rotation, select each corresponding start address at its retained phase, and start with twice its primitive seed times the prime of that address. The table has 85 blocks, 1,928 addressed rows, and the final unscaled identity. The replay checks that the full four-coordinate guard at each of 2,125 distinct integer states passes exactly its designated row and the final hold, or just the hold for the constant launch. The designated row appears first and sends the state to its specified successor. Distinct state addresses along each cycle verify exact first tagged returns. This retains the old normalized cycles and hence all their stationary Gram certificates. [Tagged compilation](station-windows.md#one-table-for-the-matching-laws)

On each added 23-station interval $`[0.000660,0.000675]`$ and $`[0.006,0.00620]`$, the data supply a 22-column rational lag-deficit matrix at each of the four corners of the logarithmic-linear parameter rectangle. At an actual $`T`$, use the same arithmetic remainder $`e(T)`$ in every corner law. If $`L_c`$ is the affine part at corner $`c`$, the verifier proves that each component of $`D_c^{-1}(L_c+e(T))`$ exceeds $`1/1000`$, and that the nonconstant mass after scaling by $`\Delta/K(0)`$ is below $`1/10`$. Use the remaining mass on the constant launch and uniform phases on each selected cycle. The convex weights representing the actual rectangle point then mix these laws to give the actual target $`b(T)`$, including all endpoints. The inherited 23-lag Fourier functional has target pairing below $`-1900`$ on both added intervals. Its nonnegativity on every cap-41 Fourier deficit column was checked in the earlier replay. This excludes 24 stations throughout both extensions, which meet the old 23-station window. [Corner interpolation and inherited exclusion](station-windows.md#the-23-station-matching-window)

The old final 21-column basis gives scaled weights above $`1/40`$ and nonconstant mass below $`3/500`$ from $`0.00026608`$ through $`0.000266087888`$, extending 22-station matching on the same table.

## Why the separator zero lies strictly below the matching infimum

Use the [all-period stride separator](onset.md#all-period-dual-certificate) $`y`$ on the 22 lag deficits. The existing residual and stride multipliers have nonnegative phase averages. At each of its 420 nonzero period-frequency pairs $`q=h/p`$, the residual after subtracting those multipliers from $`y\cdot v(q)`$ is at least $`10^{-15}v(q)_1`$. The replay checks this directly by rational cosine enclosures, retaining each tagged period even when a reduced frequency repeats. The constant frequency contributes zero. Averaging over phases, then mixing and taking limits, gives
```math
y\cdot U\ge 10^{-15}U_1
```
for every native stationary deficit $`U`$ and for its closure.

The target pairing $`f(T)=y\cdot b(T)`$ has opposite strict signs at $`0.000266087888`$ and $`0.000266088144`$. The cusp derivative bound is strictly positive for all spans up to the right endpoint. This proves that there is no 23-station match through the left endpoint and that $`f`$ has a unique zero $`\rho`$ in that bracket. Since $`b_1(\rho)>0`$ by the cusp, the inequality above fails there. In fact $`f(T)<0`$ for all $`T<\rho`$. Continuity preserves the strict failure of the strengthened inequality on a neighborhood to the right of $`\rho`$. Thus the full-class first-match infimum is strictly larger than $`\rho`$.

## Exact 21-station matching close to zero

In the near-zero interval use the [binary circular-block construction](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md#exact-short-window-matching-for-every-fixed-cap). Put $`M=K(0)`$ and $`u_j=1-K(j\Delta)/M`$. The pinned formula $`K(t)=M+t\log(t)/2+ct+R(t)`$, with $`R'(0^+)=0`$ and $`|R''|\le4`$, bounds each of the first 20 increments of $`u_j`$, in units of $`\Delta/M`$, below by
```math
\tfrac12\log(1/\Delta)-c-\tfrac12(\log 20+1)-80\Delta>0 .
```
Successive increments decrease by at least $`1/40-4\Delta>0`$ in the same units. The bound $`1/40`$ comes from the triangular integral of $`(x\log x)''=1/x\ge1/20`$ between $`j-1`$ and $`j+1`$ for $`1\le j<20`$. At $`j=1`$ the triangular weight cancels the singularity at zero. The $`4\Delta`$ term bounds the corresponding second difference of $`R`$. All inequalities hold down to $`T\to0^+`$ by their monotone bounds and are checked at the upper endpoint. The first 20 deficits therefore have a nonnegative expansion in $`\min(j,k)`$, $`1\le k\le20`$. For fixed $`k`$ the uniform-phase 41-cycle with one binary block of length $`k`$ has lag deficits $`2\min(j,k)/41`$ for $`j\le20`$. The total probability assigned to these cycles is $`41u_1/2<1`$, using the cusp and the monotonicity of $`\Delta\log(1/\Delta)`$. The constant orbit gets the rest.

To exclude 22 stations, the replay takes the degree-21 polynomial $`F(x)=(x-1)\prod_{q\in S}(x-\cos(2\pi q))`$ with the 20 frequencies $`S`$ listed in the verifier. Its exact factors give zero on $`S`$ and at $`x=1`$. Rational cosine enclosures verify its positivity on every other nonzero cap-41 frequency. Since $`F(1)=0`$, the negatives of the nonconstant Chebyshev coefficients express the polynomial as a linear functional of the first 21 Fourier lag deficits. The verifier normalizes by the strictly positive negative first moment of these coefficients. The target pairing has positive derivative for all $`0<T\le5.5\cdot10^{-11}`$, and is negative at the right endpoint. This excludes 22 stations everywhere in that interval, even in the stationary closure.

## Exact replay

Save the [pinned arithmetic kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py) beside the replay files. The extended replay reuses the original two station-window checks, then checks the new table, endpoints and positive spectral slack. The nonnegative phase-averaged residual and stride inequalities are the separately reproducible [inherited checks](onset.md#reproduction).

```sh
python3 -I -B verify_extended_windows.py stationary-cap41-native.py
python3 -I -B verify_small_window.py stationary-cap41-native.py
```
