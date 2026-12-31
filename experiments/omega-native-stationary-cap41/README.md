# Exact stationary arithmetic matching beyond the half-window

At period cap $`P=41`$, finite original quaternion tables match the stationary arithmetic Gram beyond the known sufficiently-small-spacing threshold of 22 stations. The first excluded stationary window has exactly 24 stations throughout each of the two closed span intervals of radius $`10^{-10}`$ around $`1/400`$ and $`3/500`$. One fixed table for each interval matches the preceding 23 stations. The table for the interval centered at $`3/500`$ uses four out-and-back cycles in addition to binary and triangular words. The constructions combine a short list of native cycles with a constant launch. The upper bounds use two integer trigonometric inequalities valid on all allowed frequencies. [Fixed-cap model and threshold](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md)

Let $`\Delta=T/41`$, $`M=K(0)`$, $`u_\ell=1-K(\ell\Delta)/M`$, and $`b_\ell=(M-K(\ell\Delta))/\Delta`$. We number consecutive stations from zero, so exact loss matching through lag $`m`$ is equivalent to matching on $`m+1`$ stations. The arithmetic and guard certificates can be replayed with `python3 -I -B stationary-cap41-native.py` using standard-library rational arithmetic. [Fixed verifier](stationary-cap41-native.py)

## Native words and exact probability weights

For binary words, a triple $`(p,h,w)`$ gives label $`i`$ at residues $`j`$ with $`hj\bmod p<w`$, and $`j_{\mathbb H}`$ elsewhere, where $`i,j_{\mathbb H},k`$ are the imaginary quaternion basis. The two labels have norm one. Conjugation by $`a=(1+i+j_{\mathbb H}+k)/2`$ and its inverse give the two switches. The identity gives holds. For triangular words, a triple $`(a_0,a_1,a_2)`$ gives contiguous blocks of those lengths in cyclic order, with labels $`i+j_{\mathbb H}`$, $`j_{\mathbb H}+k`$, $`-i+k`$, all of squared norm two. The three successive switches are conjugations by
```math
 (1+i+j_{\mathbb H}+k)/2,\qquad
 (1+i-j_{\mathbb H}-k)/2,\qquad
 (1-i+j_{\mathbb H}-k)/2.
```
These are actual bilateral letters with equal left and right factors. Quaternion multiplication gives the stated transitions and return. The construction at $`T=3/500`$ also uses four out-and-back words. For each of them, take the indicated segment of the nine-step payload path in the verifier. Read its labels forward, then its interior labels backward. The repeated durations insert identity holds. The verifier gives the payloads, segment endpoints and block durations, and exhibits a letter of the pinned alphabet for every cyclic transition by exact quaternion multiplication. · [Pinned gate and return law](https://github.com/the-omega-institute/trureturing-experiments/blob/4253fd95cc467baf5aab04678f373e035f3bf17b/experiments/omega-native-exact-tagged-return/README.md#1-model-finite-group-and-exact-target-data)

At the interval centered at $`1/400`$, the 22 seed–word pairs in the verifier give a realization on 23 stations. Gate zero is the identity hold. The 64 remaining indices enumerate the bilateral letters by the left and right sign triples, each in lexicographic order with $`+1`$ before $`-1`$. Each word starts at twice its primitive integer seed. Exact quaternion multiplication verifies integrality at every step and equality to the initial payload after the last step. The table constructed below uses 471 private phase addresses and one constant launch. The original 21-word construction for this interval is also retained in the replay.

For a word $`v_0,\ldots,v_{p-1}`$ of constant squared norm $`n`$, define the $`\ell`$-th entry of its column as
```math
 d_\ell(v)=\frac{1}{2pn}\sum_{j=0}^{p-1}\|v_j-v_{[j+\ell]_p}\|^2 .
```
This is the expected lag deficit under a uniform launch phase. Let $`D`$ have the selected word columns and rows $`\ell=1,\ldots,m`$, where $`m=22`$ for the two 23-station realizations. Exact rational elimination inverts each square matrix. Enclosing $`z=D^{-1}b`$ gives a lower bound on every scaled weight of $`9/2000`$ on the interval centered at $`1/400`$ and $`1/100`$ on the interval centered at $`3/500`$. The total probability assigned to nonconstant words, $`(\Delta/M)\sum_jz_j`$, is below $`21/500`$ and $`1/3`$, respectively. Give word $`j`$ probability $`(\Delta/M)z_j`$ and the untagged constant the remaining mass. The weights are defined by the exact arithmetic kernel. Each $`u_\ell`$ then equals the corresponding row of the mixture because $`Dz=b`$.

To execute these words together, assign every addressed phase its own odd prime $`q_j`$. At the state $`q_jv_j`$, the designated row multiplies the letter output by $`q_{[j+1]_p}/q_j`$. It gives the next integer state. For any letter $`g`$, $`2g`$ is an integer matrix and $`(2g)^{\mathsf T}(2g)=4I`$. Hence $`2g`$ is invertible modulo every odd prime. The labels in the two- and three-block families have a unit coordinate. The nine-step payloads have coordinate gcd one or two. The doubled primitive seed has no odd common divisor, and the invertibility of the doubled letter modulo every odd prime preserves this fact along a gate word. A foreign source prime therefore cannot divide all coordinates of the attempted output numerator: the actual launch tag and the row’s destination tag also differ from that prime. It follows that the intended row is selected even with all other addressed rows present. The last row is the identity with scale one and serves the untagged constant. Distinct primes and the absence of odd content give exact first tagged return at the stated period. The verifier recomputes the scaled outputs at all 471 and 531 addressed states for the two 23-station constructions and at their untagged constant launches. It checks the designated successor and the passing rows at each state. Uniform phase conditional on the chosen word makes the complete law stationary.

## Rigorous kernel intervals

All times used below satisfy $`0<t<\log 2`$. On this interval the Mangoldt ramps vanish in the exact local formula, which gives
```math
 K(t)=e^{-t/2}\bigl[e^t(1+\gamma_E-t)-\log(2\pi)+V(t)\bigr],
 \qquad V(t)=\sum_{j\ge1}\frac{e^{-2jt}}{2j(2j+1)} .
```
With $`q=e^{-t}`$, split $`1/[2j(2j+1)]=1/(2j)-1/(2j+1)`$ and sum the logarithm and inverse hyperbolic tangent series. This gives
```math
 V(t)=1-\frac{1+q^{-1}}2\log(1+q)+\frac{q^{-1}-1}2\log(1-q).
```
At zero, $`M=2+\gamma_E-\log(4\pi)`$. In $`M-K(t)`$, the coefficient of $`\gamma_E`$ is $`1-e^{t/2}`$. The verifier groups this term before interval evaluation. [Local kernel and zero mass](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean#L74) · [Trivial-zero coefficients](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/TrivialZeroLaplace.lean#L22)

The intervals are outward-rounded to a rational grid of denominator $`10^{26}`$. Machin's formula encloses $`\pi`$ using alternating arctangent series. For logarithms, the atanh series with its geometric tail bound is used after reduction by powers of two. The exponential uses a Taylor remainder bounded by $`2|x|^{20}/20!`$ for $`|x|\le1/2`$. To enclose $`\gamma_E`$ take $`N=1024`$ and $`A=H_N-\log N-1/(2N)`$. Indeed,
```math
 \gamma_E-A=\sum_{n=N}^{\infty}
   \left(\frac{1/n+1/(n+1)}2-\log(1+1/n)\right).
```
The summand is the trapezoidal error for $`1/x`$ on $`[n,n+1]`$, between zero and $`1/(6n^3)`$. Thus $`0\le\gamma_E-A<1/N^2`$. These bounds enclose the entire stated interval of $`T`$, including both endpoints. No search precision enters the probability-weight inequalities.

## The next exclusion bounds

On each interval use its vector $`c`$ of 23 integer coefficients recorded in the verifier. For a phase-averaged $`p`$-periodic unit history the normalized lag deficit is a nonnegative mixture of $`1-\cos(2\pi h\ell/p)`$. This follows by taking the discrete Fourier transform of the vector cycle and averaging its pair inner product over the launch phase. The spectral weights are squared norms of Fourier coefficients. Arbitrary stationary mixtures of periods $`p\le41`$ satisfy the same linear inequalities, since stationary expectations equal their averages over a common multiple of the periods.

The verifier checks
```math
 \sum_{\ell=1}^{23}c_\ell(1-\cos(\ell\theta))>1/2
```
at the 265 distinct nontrivial frequencies up to conjugation, including the Nyquist frequency. At the zero frequency this sum vanishes exactly. The cosine bounds use the even Taylor terms through degree 48, the degree-50 remainder on $`[0,\pi]`$, and the Lipschitz bound one for the error in the argument. On the two arithmetic targets, the coefficient pairings with $`b`$ are below $`-2{,}000{,}000`$ and $`-60{,}000`$, respectively. Since $`u_\ell=(\Delta/M)b_\ell`$ and $`M>1/25`$, both deficit pairings are strictly negative. A separator of length $`m`$ excludes matching on $`m+1`$ stations. Dividing its strict deficit gap by $`\sum_\ell |c_\ell|`$ gives a positive lower bound for the maximum pairwise error.

Exact matching on 23 and strict exclusion on 24 give the threshold on each interval. A shorter span interval has threshold 23 at this same cap. [Exact cutoff near the shorter span](https://github.com/the-omega-institute/trureturing-experiments/blob/ac35efc0150a2dd1ec0147e16f697832721d75d4/experiments/omega-native-stationary-lag22/README.md)
