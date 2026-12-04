# Four-copy success for an Octarcon address and retained frame

Four identical input copies encode an unknown real matrix $B$ of Frobenius norm one. Write $x_i$ for its eight rows. Keep the diagonal of $BB^T$ and multiply its off-diagonal entries by $c$ to obtain $P$. Conditional on success the device returns a classical ordered slot $(i,j)$ with probability $P_{ij}^2/s$ and a separate pure output with amplitude matrix $P/\sqrt{s}$, where $s=\sum_{ij}P_{ij}^2$.

The optimal success probability is $\gamma s^2$. With $u=c^2$, the coefficient for the entire real input family is

| Range of $u$ | $\gamma$ |
| --- | --- |
| $[0,6/41]$ | $19/40$ |
| $[6/41,6/35]$ | $(6+35u)/(160u)$ |
| $[6/35,1/2]$ | $3/(40u)$ |
| $[1/2,1]$ | $3/(80u^2)$ |

Run the exact replay from the repository root using Python 3.9 or later and its standard library.

```shell
python3 -B experiments/octarcon-four-copy-success/check_optimum.py
```

## From quartics to a norm

Purity, polynomial divisibility and averaging over column rotations and row permutations reduce the problem to real quadratic factors for each address. Each off-diagonal address has the single factor $c\,x_i\cdot x_j$. In each diagonal address the factor Gram operator on quadratic forms has eigenvalue $a$ in the trace direction and $b=(8-a)/7$ in the 35 traceless directions, with $0\le a\le8$. Multiplying each factor by each component of $P$ gives a quartic Kraus coordinate. The sum of the outer products of their coefficient tensors is the unit-scale success effect. Its inverse operator norm is the largest admissible success coefficient at the chosen $a$. The polynomial reduction, pure output and instrument construction are established in the [written proof](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7421012018).

The replay enumerates all ordered address and output slots for one representative of every row-multiplicity pattern $4,31,22,211,1111$. Distinct patterns and distinct multisets of row labels are orthogonal; row permutations identify cases of the same pattern. The traceless factors use seven mutually orthogonal diagonal contrasts and 28 off-diagonal monomials, with rational weights equal to the inverse squared norms of these forms. For a degree-four monomial of multiplicities $\alpha$, the squared Bombieri norm is $\prod_i\alpha_i!/4!$. This already includes the normalization across rows.

The checker joins equal quartics, then finds the connected components of their exact Gram matrix. It verifies the isolated eigenvalues and the complete Gram matrix and weights of each coupled component. The latter dimensions are two for patterns $22$ and $211$, and three for $1111$. Polarization makes the action zero on the perpendicular complement of the generated quartics. A rational trace and determinant bound on both two-dimensional components reduces the maximum norm to

$$
\max\left(\frac{10a}{3},\frac{16-2a}{7},\frac{5u(a+8)}3,\frac{80u^2}{3}\right).
$$

## Exact certification on the continuum

On each of the four intervals the second stage proposes an admissible $a(u)$ and a bound on this maximum. Clearing the common positive denominator gives polynomial gaps of degree at most three. Four exact values determine each entire polynomial in the cubic Bernstein basis on the interval. Nonnegative coefficients prove the upper inequalities throughout. Zero coefficients for the active gaps identify the matching lower bound, by balancing affine branches of opposite slope, minimizing the increasing branch at $a=0$, or attaining the branch independent of $a$. The checker also verifies feasibility of $a$ and equality at the three common endpoints.
