# Exact arbitrary-phase thresholds at every fixed period cap

For every fixed positive integer cap $`P`$, the normalized arithmetic RH Gram data can be matched exactly on $`P`$ consecutive stations by one original native ordered table. At sufficiently small positive common spacing the first excluding window has $`P+1`$ stations. A harmonic sum of quadratic forms on adjacent increments gives the obstruction and a positive lower bound on the first excluded window's maximum pair error.

Use the original signed unit quaternion observation $`Y_i=X_i/\|X_i\|`$ of the full tagged integer state and the original first-integral-output guard. Each history has an exact tagged period $`p\le P`$. A law may mix periods and initial phases on one finite table. Let $`K`$ be the pinned complete arithmetic kernel, $`M=K(0)>0`$, and $`G_{ij}=K((j-i)\Delta)/M`$, where $`\Delta>0`$ is the common spacing. The [base result and source contracts](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md#frozen-inputs-for-the-target) give the normalized loss expansion with $`b=\Delta\log(1/\Delta)/(2M)`$.

```math
1-G_{ij}=|i-j|b+O_P(\Delta).
```

## A quadratic form on periodic increments

Let $`E_p\subset\mathbb R^P`$ consist of the $`p`$-periodic vectors whose first $`p`$ coordinates sum to zero. Set $`h=(1,\ldots,1)^T`$, $`n=\lceil P/2\rceil`$, and let $`\chi_j`$ indicate the first and last $`j`$ coordinates for $`1\le j<n`$. Define

```math
a_j=\chi_j-\frac{2j}{P}h,\qquad
W_P=\sum_{j=1}^{n-1}\frac{a_ja_j^T}{j}-\frac12hh^T.
```

The form of $`W_P`$ is nonnegative on every $`E_p`$, with equality exactly on reversal-antisymmetric vectors in $`E_p`$. To prove this, use $`E_p\subseteq E_q`$ whenever $`p`$ divides $`q\le P`$. The largest such multiple $`q`$ satisfies $`q>P/2`$, since otherwise $`q+p\le2q\le P`$. It therefore suffices to check the periods $`q>P/2`$. Coordinate reversal preserves $`E_q`$: it permutes the residue classes of a full period. The vectors $`a_j`$ and $`h`$ are symmetric under reversal, so $`W_P`$ annihilates the antisymmetric part. We can work with a symmetric $`v\in E_q`$.

Write $`r=P-q`$, $`s=h^Tv`$, and $`A_j=\sum_{i=0}^{j-1}v_i`$, with $`A_0=0`$. For $`0\le i<r`$, periodicity and reversal give $`v_i=v_{q+i}=v_{r-1-i}`$. The last $`r`$ coordinates sum to $`s`$ because the first $`q`$ sum to zero. By reversal this gives $`A_r=s`$. The first $`r`$ coordinates form a palindrome, so $`A_j+A_{r-j}=s`$ for $`0\le j\le r`$. Define $`y_j=A_j-js/P`$. By symmetry, $`a_j^Tv=2y_j`$.

If $`r=0`$ then $`s=0`$ and $`v^TW_Pv=4\sum_{j=1}^{n-1} y_j^2/j\ge0`$. If $`r\ge1`$, set $`c=1-r/P>1/2`$. Then $`y_j+y_{r-j}=cs`$ and $`y_r=cs`$. For $`1\le j<r`$, Cauchy–Schwarz gives

```math
\frac{y_j^2}{j}+\frac{y_{r-j}^2}{r-j}
\ge\frac{(y_j+y_{r-j})^2}{r}
=\frac{c^2s^2}{r}.
```

Summing counts every interior term twice. Adding the endpoint term $`y_r^2/r`$ gives $`\sum_{j=1}^r y_j^2/j\ge(r+1)c^2s^2/(2r)`$. For $`r=1`$ this follows directly from $`y_r=cs`$. Since $`r\le n-1`$,

```math
v^TW_Pv
=4\sum_{j=1}^{n-1}\frac{y_j^2}{j}-\frac{s^2}{2}
\ge\left(\frac{2(r+1)c^2}{r}-\frac12\right)s^2
\ge\frac{s^2}{2r}.
```

If the form vanishes, then in either case $`s=0`$ and all $`A_j`$ for $`1\le j<n`$ vanish. Thus the first $`n-1`$ coordinates of the symmetric vector are zero. Its remaining reflected coordinate is zero by the full sum. This also holds for $`n=1`$, when the full sum alone determines the symmetric part. The equality statement follows by adding back the antisymmetric part.

For the trace, $`\|a_j\|^2=2j-4j^2/P`$ because the two indicated coordinate sets are disjoint. Therefore

```math
\operatorname{tr}W_P
=2(n-1)-\frac{2n(n-1)}{P}-\frac P2.
```

## Exclusion and exact matching

Let $`R`$ have rows $`e_{i+1}^T-e_i^T`$ for $`0\le i<P`$. The exact tagged return implies that each real coordinate of the increments $`Y_{i+1}-Y_i`$ is a vector in $`E_p`$. Summing the four quadratic forms and taking expectations gives $`\operatorname{tr}(W_PRHR^T)\ge0`$ for every competing observation Gram matrix $`H`$. For the target, $`R\mathbf1=0`$ and the mixed differences of $`A_{ij}=|i-j|`$ give $`RAR^T=-2I_P`$. The cusp expansion therefore gives

```math
RGR^T=2bI_P+O_P(\Delta),\qquad
\operatorname{tr}(W_PRGR^T)=2b\operatorname{tr}W_P+O_P(\Delta).
```

The target evaluation is negative for all sufficiently small positive $`\Delta`$ because $`\Delta=o(b)`$ and the trace is strictly negative. The spacing range depends on $`P`$ and the target, and applies to every competing table and phase law.

Set $`\tau_P=-\operatorname{tr}W_P`$ and $`D_P=\sum_{i\ne j}|(R^TW_PR)_{ij}|`$. If $`D_P=0`$, then $`R^TW_PR`$ is diagonal and annihilates the all-ones vector, so it vanishes. Since $`R`$ is surjective, this would force $`W_P=0`$. Thus $`D_P>0`$. Both station Grams have unit diagonal, so bounding the absolute pairing of $`R^TW_PR`$ with $`H-G`$ gives

```math
\max_{i<j}|H_{ij}-G_{ij}|
\ \ge\ \frac{-\operatorname{tr}(W_PRGR^T)}{D_P}.
```

The identities $`R^Th=e_P-e_0`$ and $`R^Ta_j=e_j-e_{P-j}+(1-2j/P)(e_P-e_0)`$ bound $`D_P\le 1+12\sum_{j=1}^{n-1}1/j`$. Indeed, the off-diagonal absolute sum of the outer product of a vector with at most four coordinates of magnitude at most one is at most 12. The $`hh^T/2`$ term contributes one. If $`E^{\mathrm{arb}}_{P,P+1}(\Delta)`$ is the infimum of the maximum pair error over competing laws, then

```math
\liminf_{\Delta\downarrow0}\frac{E^{\mathrm{arb}}_{P,P+1}(\Delta)}{b}
\ge\frac{2\tau_P}{D_P}>0.
```

On the preceding $`P`$ stations, the [exact interval construction](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md#exact-short-window-matching-for-every-fixed-cap) applies with the same normalized losses and the original first-integral-output guard. The full cusp expresses each loss at lag $`\ell`$ as $`\sum_k \beta_k\min(\ell,k)`$ with $`\beta_k\ge0`$ for sufficiently small spacing at fixed $`P`$. Each coefficient is realized by a finite mixture of two orthogonal labels on integer intervals. The distinct prime addresses put all histories in one table with the required exact tagged return. A constant path gives the one-station match when $`P=1`$. Restricting the matched window handles every shorter window, which proves the sharp cutoff.

The arithmetic input for this small-spacing proof is the normalized local cusp. The [separate universal rank and full-spacing certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md#universal-rank-obstruction-and-its-positive-error-certificate) uses the frozen classical RH declaration in the strict Gram theorem. The result here is a written proof with a spacing range at each fixed cap.
