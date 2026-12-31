# Exact 23-station cutoff for the stationary cap-41 model

At tagged-period cap $`P=41`$, the earliest consecutive stationary window that excludes the normalized arithmetic Gram has **23 stations**, throughout the closed interval
```math
 \left|T-10^{-8}\right|\le 10^{-10},\qquad T=P\Delta.
```
One original guarded integer table exactly realizes the target on the preceding 22 stations. A Fourier inequality proves strictly positive error on 23 for every stationary competitor with the cap. The two arguments leave a strict margin throughout the interval. This settles the original realization question at the span where a prior interpolation supplied a relaxed match. [Original stationary and integer-guard contracts](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md)

Let $`M=K(0)`$, $`u_\ell=1-K(\ell\Delta)/M`$, and $`b_\ell=(M-K(\ell\Delta))/\Delta`$, with $`K`$ the complete arithmetic kernel. Index the stations from zero. The lower bound matches all lags through 21 and the upper bound separates at the window ending at lag 22. The verified construction and both sets of finite inequalities are in the accompanying standard-library rational replay. [Exact verifier](native-lag22-replay.py)

## Construction under the original guard

The verifier lists 21 words in the actual alphabet, with signed primitive integer seeds and tagged lengths at most 41. An index of zero denotes the identity hold. The other indices enumerate the left and right factors $`(1+s_1 i+s_2 j+s_3 k)/2`$ in the order specified in the verifier, with action $`x\mapsto a x\overline b`$. The script reconstructs the doubled matrices $`2g`$ by quaternion multiplication. For each word it starts with $`2x`$, proves that every successive payload $`v_j`$ is integral, and checks that the last letter returns to $`2x`$. The payloads all have the same squared norm $`s`$. [Pinned native alphabet and exact tagged return](https://github.com/the-omega-institute/trureturing-experiments/blob/4253fd95cc467baf5aab04678f373e035f3bf17b/experiments/omega-native-exact-tagged-return/README.md#1-model-finite-group-and-exact-target-data)

Give each of the 522 phases in the 21 words a distinct odd prime $`q_j`$, and give its row the scale $`q_{j+1}/q_j`$, cyclically. At the integer state $`q_jv_j`$, the intended row yields the next integer state, and the exact scaled-output replay verifies that no foreign addressed row passes. A final unscaled identity serves the untagged constant. The verifier checks distinct addressed states and all candidate output rows, including the constant. Thus each word has its prescribed first tagged return, even when normalized observations revisit a payload sooner. The whole table is fixed across the stated interval.

For a word of length $`p`$ the uniform-phase expectation gives the lag deficit
```math
 d_\ell=\frac{1}{2ps}\sum_{j=0}^{p-1}\left\|v_j-v_{[j+\ell]_p}\right\|^2 .
```
Let $`D`$ be the matrix of these 21 columns for $`\ell=1,\ldots,21`$. Exact rational elimination proves $`D`$ invertible. With $`z=D^{-1}b`$, the interval checks give $`z_j>1/25`$ for every word and $`(\Delta/M)\sum_j z_j<10^{-6}`$ throughout the interval. Give word $`j`$ probability $`z_j\Delta/M`$, with uniform phase conditional on that word. Give the remaining mass to the constant. This is a stationary law whose exact lag deficits satisfy $`(\Delta/M)Dz=u`$. Numerical search selected the words; none of its floating-point coefficients enter the proof.

## Rigorous arithmetic intervals

At the pinned revision, $`M=2+\gamma_E-\log(4\pi)`$. The local cusp is
```math
 K(t)=M+\tfrac12 t\log t+c t+R(t),\qquad
 c=\tfrac12\left(\gamma_E-1+\log(2\pi)\right),\qquad |R(t)|\le 2t^2
 \quad (0<t\le 1/2).
```
All positive $`t=\ell\Delta`$ used here lie in that range. In particular
```math
 b_\ell=\ell\left(\tfrac12\log(1/\Delta)-c-\tfrac12\log\ell\right)+e_\ell,
 \qquad |e_\ell|\le 2\ell^2\Delta .
```
The verifier collects the common logarithmic and linear term first, then encloses each row of $`D^{-1}b`$ with exact rational arithmetic. This preserves cancellation between lag entries and gives positivity of the exact real probabilities for every allowed span. [Pinned cusp and explicit remainder](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelCusp.lean#L336) · [Pinned mass](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean#L83)

The code uses Machin's formula and alternating arctangent bounds for $`\pi`$, and the atanh series with its geometric tail bound for logarithms after scaling to $`[1,2]`$. For $`\gamma_E`$, it uses $`H_n-\log n-1/(2n)`$ with $`n=1024`$. The difference from $`\gamma_E`$ is the sum of trapezoidal errors for $`x\mapsto1/x`$ on $`[j,j+1]`$, $`j\ge n`$. Each error is between zero and $`1/(6j^3)`$, so the sum is below $`1/n^2`$. Outward rational rounding and these inequalities enclose the full span interval. The proof only needs $`M>1/25`$.

## Exclusion on 23 stations

Take the 22 integer coefficients $`(c_\ell)`$ listed as the separator in the verifier. For a uniformly phased period-$`p`$ cycle, discrete Fourier expansion expresses its deficits as a nonnegative mixture of $`1-\cos(\ell\theta)`$ on roots of order at most $`p`$. For a stationary mixture, averaging expected pair inner products over a common multiple of the exact tagged periods gives those uniform phase averages. Thus the same class of mixtures applies to all stationary competitors, with every frequency of order at most 41.

The verifier proves $`\sum_{\ell=1}^{22}c_\ell(1-\cos(\ell\theta))>1/2`$ on all 265 nonzero frequencies up to conjugation and gives zero at the constant frequency. The cosine enclosures use the Taylor polynomial through degree 48, its degree-50 remainder, and the Lipschitz bound one for perturbing the argument by the uncertainty in $`\pi`$. On the arithmetic target, the same cusp intervals give $`\sum_{\ell=1}^{22}c_\ell b_\ell<-14{,}000{,}000`$. Since $`u_\ell=\Delta b_\ell/M`$, the target has strictly negative pairing. Dividing the deficit gap by $`\sum_\ell|c_\ell|`$ bounds the maximum pairwise error from below for every stationary history on the 23-station window.

Existence on 22 and strict exclusion on 23 give the exact cutoff. A different certified span at cap 41 has cutoff 24, so the first excluded station count depends on total span even at this one finite cap. [Independent cutoff at the larger span](https://github.com/the-omega-institute/trureturing-experiments/pull/4570)
