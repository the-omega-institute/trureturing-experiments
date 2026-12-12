# Tribonacci edge cycles at exponent minus one

For the edge map of [books #9504](https://github.com/the-omega-institute/trureturing-books/issues/9504),
no mixed cyclic word of any length $n$ satisfies the trace equation with
$k=-1$. This leaves $k\le-2$, escape of height and the rational starting
point question open. This is a computer-assisted proof.

Run from the experiments root with Python 3.11 and its standard library.

~~~sh
python3 -B experiments/quantum-geometry/octant-tribonacci-periods/replay.py
~~~

There are no external inputs. A finite hit, a failed arithmetic check, or a
partition mismatch exits nonzero. The printed counts are for labeled runs.

## Reduction

Write $\theta^3=\theta^2+\theta+1$ with $1<\theta<2$,
$\lambda=1/\theta$ and $c=1/(\theta-1)>1$. The original letters have rows
$(1,-1),(0,\theta)$ and $(\theta,0),(-1,1)$ respectively. The target is
$\operatorname{tr}M=\theta^{-1}+\theta^{n+1}$. Conjugate by
$\operatorname{diag}(1,-1)$ and divide each letter by $\theta$.
In a cyclic word with both letters, rotate to the start of an A run.
There are $2q$ alternating nonempty runs. Their matrices are

$$
A_\ell=\begin{pmatrix}u&c(1-u)\\0&1\end{pmatrix},
\quad B_\ell=J A_\ell J,\quad
u=\lambda^\ell,\quad J=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$

The normalized product has determinant $\lambda^n$, positive entries
and two positive eigenvalues. Its larger eigenvalue must equal $\theta$.
Rotation preserves trace and determinant, and reversing word order
permutes the set of mixed words.

The interval $[1/c,c]$ of slopes $x/y$ is invariant. An A run takes a
convex combination of the slope and $c$, and a B run does the same for
the reciprocal slope. For finite lengths the full mixed product maps
the closed interval into the interior. Its fixed slope is the Perron
direction. Increasing one finite length strictly increases one coordinate
of the corresponding intermediate vector and leaves the other unchanged.
The other factors preserve order and are invertible. Pair the resulting
strict vector inequality with the positive left Perron vector of the new
product. Its Perron root strictly increases. Continuity supplies weak
bounds at infinite lengths. A finite tuple is strictly below its upper
limit whenever any coordinate can still increase.

The lower and upper bounds for $2q$ runs are the $q$th powers of the
Perron roots of $A_1B_1$ and $A_\infty B_\infty$ respectively.
The former exceeds one since both row sums of $A_1B_1$ exceed one.
The latter equals $c^2$. The program checks $c^2<\theta$ and
$\rho((A_1B_1)^6)>\theta$, leaving $q=2,3,4,5$.

## Exact partition

Each coordinate is fixed or ranges over integers at least $L$, initially 1.
Use the lower endpoint and the limit at infinity. A lower equality is an
actual hit. An upper equality with a free coordinate excludes all finite
choices. When the bounds straddle the target, split the first free coordinate
of smallest lower bound into $L$ and the range starting at $L+1$.

On any infinite branch only finitely many coordinates become fixed.
After the last fixation the upper bound stays strictly above the target,
and every free lower bound grows without bound by the minimum rule.
The lower bound would converge to that same upper bound, a contradiction.
The finite branching tree therefore terminates.

The product can be written using $A_\ell J$ for each run.
Its top left entry is $\sum_{i=1}^\ell\lambda^i$.
At infinity use $2c=(1+\lambda)^2$, storing twice the limiting matrix.
All operations reduce modulo $x^3+x^2+x-1$. Each sign is the sign of
the determinant of multiplication in the power basis, because the other
two embeddings are complex conjugates. Compare trace to
$\theta+\lambda^{n+1}$ for finite lengths and to $\theta$ at infinity,
scaling by two for every limit. This compares the larger eigenvalue
because the smaller eigenvalue is below one.

| Runs | Below | Above | Equality only at infinity |
|---|---:|---:|---:|
| 4 | 47 | 40 | 8 |
| 6 | 1243 | 883 | 48 |
| 8 | 671 | 622 | 16 |
| 10 | 11 | 55 | 0 |

The direct matrix check uses every length 2 through 12 word beginning
with A and ending with B. It compares both the scaled trace and the
target sign for 2047 words. The partition covers arbitrary lengths.
