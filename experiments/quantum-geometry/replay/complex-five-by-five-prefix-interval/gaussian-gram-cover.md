# First-order Gram credit at the original marked crossing

At trial $`3583/250`$ and original mark $`s=5427/20000`$, the first-order
fourth minors and the two orthogonal Chern witnesses exclude these closed
regions. Both cover the entire physical $`q\in[0,1-f]`$ and the slack
interval $`L\in[0,47/4000]`$.

| Closed spread interval | Closed interval for the smallest undeleted square |
| --- | --- |
| $`[3/10,4107/10000]`$ | $`[1/100,173/1250]`$ |
| $`[4107/10000,4181/10000]`$ | $`[0,173/1250]`$ |

The six grids meet on closed faces. Their exact replay has 1,670
positive leaves and one strictly infeasible spectral-ordering leaf.
Each positive leaf has excess strictly above $`1/2000`$.

## Retaining the degree-one fourth minors

Choose singular bases at the marked crossing with squares
$`(r_1,r_2,s,r_3,f)`$. Write $`d_i`$ for their nonnegative square roots
with the first four positive, and $`p=r_1r_2sr_3`$. For a perpendicular
direction, write $`C`$ for its matrix and $`X_i`$ for the degree-one
coefficient of the principal minor omitting axis $`i`$. The diagonal
expansion gives

$$
\sum_{i=1}^4 d_i X_i-3d_5X_5=4\sqrt p C_{55}.
$$

Cauchy–Schwarz on the five coefficients gives a mean square
contribution at least $`\alpha p q/4`$, with
$`\alpha=16/(2+s+R+8f)`$ and $`R=r_1+r_2+r_3+f-2`$.
This identity extends to $`f=0`$ directly. The eight separate
off-diagonal positions couple the bottom row and column to the
other axes. The contraction entry caps bound how much of their
mass can occupy the cheapest weighted positions. Together the
diagonal and off-diagonal contributions give a piecewise affine
bound in $`q`$. Its two slopes have opposite signs, so the
minimum is certified without subdividing $`q`$.

In the Haar phase average the constant, degree-one and two selected
pure degree-four monomials have distinct characters. They contribute
to the same marked-center latitude budget. Using
$`z=R-(1-a_0-s-y)`$ in the marked packing, the coefficient Gram and
the perpendicular pair-trace estimate preserves their common slack.
The verifier uses the [two-harmonic deficit comparison](two-coupled-directions.md),
then compares a piecewise affine lower bound with the remaining
trace radical by an exact quadratic minimum.

The replay includes a scalar control that meets the previous
marked and perpendicular comparisons and fails the augmented
Gram comparison. The global trial remains open.

~~~sh
set -o pipefail
python3 -IBS verify_gaussian_gram_cover.py | cmp - gaussian-gram-cover.exact.json
~~~

[Exact replay](gaussian-gram-cover.exact.json)
