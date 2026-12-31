# Explicit gaps between Fourier and native stationary matching

Let $`T=41\Delta`$ in the original signed quaternion $`\Omega`$-FRACTRAN model with exact tagged period at most 41. For the frozen 22-station Gram, the Fourier relaxation first matches at a span $`\sigma\in(5.574,5.576)\cdot10^{-11}`$. On the entire closed interval $`[5.576,5.578]\cdot10^{-11}`$, the relaxed match is exact and every Gram in the native stationary closure has maximum absolute pair error greater than $`10^{-16}`$. The native model matches 21 stations through the right endpoint. At 23 stations a sharper two-increment inequality excludes every native match through $`T=0.000266096`$, where the prior common table still matches 22 stations. The first 23-station matching infimum therefore lies in $`(0.000266096,0.000660]`$. [Model and previous windows](station-thresholds.md)

## The first relaxed match at 22 stations

Write $`b_j(T)=(K(0)-K(j\Delta))/\Delta`$. The 20 frequencies in the small-window verifier form the zero set $`S`$ of the degree-21 Fourier separator, apart from the constant mode. Its derivative bound remains positive through $`5.58\cdot10^{-11}`$, and the exact endpoint evaluations at $`5.574\cdot10^{-11}`$ and $`5.576\cdot10^{-11}`$ have opposite strict signs. It therefore has the unique zero $`\sigma`$ in the bracket, and excludes every smaller positive span.

The deficit columns at $`S`$ restricted to lags 1 through 20 give a square invertible matrix. The polynomials $`1-T_j(x)`$ for $`1\le j\le20`$, with $`T_j`$ the Chebyshev polynomial, span the polynomials of degree at most 20 that vanish at 1. A polynomial in this space vanishing at all 20 distinct cosine nodes also has the root 1, so it vanishes identically. The rational inverse enclosure gives each scaled weight greater than $`7/100`$ on $`[5.57,5.58]\cdot10^{-11}`$ and normalized mass less than $`10^{-8}`$. At $`\sigma`$ the last lag matches because the separating functional vanishes on the selected columns and the target and has a nonzero coefficient at lag 21. Adding the remaining mass at the constant frequency gives a relaxed match.

Adjoin the off-face node $`1/22`$ and use the first 21 lags. The same root count gives an invertible system. The new weight equals the target pairing divided by the positive separator value at $`1/22`$, so it is nonnegative from $`\sigma`$ through $`5.58\cdot10^{-11}`$. The other weights stay strictly positive and the replay bounds the total normalized mass below one, including at the endpoints. The binary circular-block proof for native matching of 21 stations remains valid through that upper endpoint by the same cusp bounds. [Fourier and binary-block prerequisites](station-thresholds.md#exact-21-station-matching-close-to-zero)

## A uniform native error on the overlap

Use the 21-lag rational normal from the [certificate data](native-gap-data.json). For each tagged period $`p`$, subtract the given nonnegative multiples of the two-step residual multiplier and of the stride multipliers $`d_s(q)(d_s(q)-1/9)`$, with $`d_s(q)=2-2\cos(2\pi s q)`$. At each of the 420 nonzero period-frequency pairs $`q=h/p`$ the remainder has a strictly positive rational lower bound. The constant frequency contributes zero. The subtracted multipliers have nonnegative phase averages by the published native group and four-letter inequalities. Thus $`y\cdot U\ge0`$ holds for every phase-averaged native deficit vector $`U`$, its stationary mixtures and their closure. [Inherited averaging inequalities](onset.md#all-period-dual-certificate)

The cusp derivative bound makes $`y\cdot b(T)`$ strictly increasing up to $`5.578\cdot10^{-11}`$. At that endpoint it is still below $`-10^{-5}`$. For the normalized target $`u(T)=T b(T)/(41K(0))`$ this gives
```math
\max_{1\le j\le21}|U_j-u_j(T)|
\;>\;\frac{T}{41K(0)\,\|y\|_1\,10^5}.
```
The replay checks $`\|y\|_1<2`$ and $`K(0)<1/20`$. The right side is greater than $`10^{-16}`$ throughout $`[5.576,5.578]\cdot10^{-11}`$. This is an absolute error bound on the Gram entries, since lag deficits and correlations differ by the same additive constant.

## The sharper native stride coefficient at 23 stations

For two successive stride increments write $`A=g-I`$ and $`B=hg-g`$, where $`g,h`$ belong to the native 288-element orthogonal group. Let $`U=(B-A)^{\mathsf T}(B-A)`$ and $`V=A^{\mathsf T}A+B^{\mathsf T}B`$. The integer computation uses the matrices $`4U,4V`$, obtained by doubling both increments. Checking all 15 principal minors of $`3(U-V)+2\sqrt{2}\,V`$ over each of 25 first-element conjugacy representatives and all 288 second elements proves
```math
U \succeq \left(1-\frac{2\sqrt 2}{3}\right)V.
```
The verifier uses integer square comparisons to decide signs in $`\mathbb Q(\sqrt 2)`$. Conjugation preserves the matrices' semidefinite order and doubles cancel from the inequality. The coefficient is sharp for the local inequality. The native letter pair with indices $`2,41`$ has positive definite $`V`$ and $`\det(U-tV)=9(t-1)^2((t-1)^2-8/9)`$. In the doubled computation, the replay obtains $`\det(4V)=2304=4^4\cdot9`$ and verifies four rational values, which determine the polynomial once its leading coefficient is fixed. The least generalized eigenvalue is $`1-2\sqrt 2/3`$.

Phase averaging doubles the local coefficient relative to the mean energy of one increment. The rational number $`5719/50000`$ is strictly smaller than $`2-4\sqrt{2}/3`$, as seen by squaring the positive difference from 2. Use this rational coefficient in $`d_s(q)(d_s(q)-5719/50000)`$. The second normal in the data gives strictly positive residuals at all 420 nonzero period-frequency pairs. Its target pairing at $`0.000266096`$ is below $`-8\cdot10^{-7}`$ and strictly increasing through that endpoint. The same phase averaging gives 23-station exclusion on the full positive span through $`0.000266096`$. The old last 21-column basis on the 1,929-row table retains scaled weights above $`1/40`$ and total nonconstant probability below $`3/500`$ from $`0.000266087888`$ through the new endpoint. Both claims include that endpoint. Strict separation there and continuity extend exclusion to its right, so the lower endpoint of the new infimum bracket is strict.

## Exact replay

Save the [pinned kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py) beside the verifiers. The two-step residual calculation is shared by both new native separators.

```sh
checks=$(mktemp -d)
trap 'rm "$checks/order23"; rmdir "$checks"' EXIT
rustc --edition=2021 -C overflow-checks=yes -O verify_order23.rs -o "$checks/order23"
"$checks/order23"
python3 -I -B verify_fourier22_boundary.py stationary-cap41-native.py
python3 -I -B verify_native_gaps.py stationary-cap41-native.py
```
