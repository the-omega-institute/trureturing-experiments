# Minimum collision probability of Octarcon compatible states

Two independent inputs have real, positive semidefinite, trace-one matrices $A,B$ indexed by $V=\mathbb F_2^3$. Compatibility means that $A_{ac}$ depends only on the unordered triple $(a,c,a+c)$, and likewise for $B$. Comparing computational-basis labels succeeds with probability $q=\sum_a A_{aa}B_{aa}$. Its global minimum is $2/17$. A state uniform on a two-dimensional subspace and a rank-five rational mixed state attain it. [Equality example and plane bound](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7412687941)

## Replay

From the repository root, run the following with Python 3.10 or later. It reads the committed integers and checks all branches with the standard library.

~~~sh
python3 experiments/octarcon-compatible-state-collision/verify.py
~~~

The smallest certified lower bound on the 2,401 ordered branches is $52955119/450000000>2/17$. Each of the 17 files in [data](data/) contains one representative. The analytical cases outside those branches include the equality example.

## Reduction to 17 certificates

Write $d_i=A_{ii}$ and $p_i=B_{ii}$. For each input choose a plane of minimum diagonal mass. For the first input let its plane be $H$ and $g=\sum_{i\in H}d_i/4$. A principal minor gives $p_0\ge p_i$ since $B_{0i}=p_i$. Hence the identity

$$
q-g=\sum_{0\ne i\in H}(g-d_i)(p_0-p_i)+\sum_{j\notin H}(d_j-g)p_j
$$

gives $q\ge g\ge2/17$ whenever the three inner coefficients and four outer coefficients on the right are nonnegative. The last inequality is the plane bound. This argument also applies after interchanging the inputs. Otherwise each side has a point witnessing a violated sign condition. Seven planes and seven candidate points per input give $49^2$ ordered branches. Closing the strict violation to a weak inequality includes every such input pair. Simultaneous linear permutations of $V$ and interchange of the inputs preserve $q$. The verifier enumerates those actions and checks that each case is covered exactly once. [Analytical cases and equality conditions](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7413072517)

## Exact checks

The branch labels in the JSON files are zero-based plane indices and nonzero points. Plane index $h$ means the kernel of the binary dot product with $h+1$. Each side supplies six inequalities comparing its chosen plane's mass with the other planes, and one for its selected point. For each row $w$ on the first side, $w\cdot d\ge0$ implies $(w\cdot d)B\succeq0$. The second side gives the corresponding seven constraints with $A$ and $B$ interchanged.

The verifier averages the tensor $A\otimes B$ over the simultaneous linear permutations fixing both selected planes and points. This preserves the constraints, trace, and objective. A certificate stores a common positive integer denominator, an integer objective baseline, and lower triangles of fifteen symmetric integer matrices. The first has size 64 and pairs with the averaged tensor. Seven matrices of size eight pair with its weighted diagonal blocks from each side. Fraction-free elimination checks every leading principal minor of every matrix.

Subtracting these nonnegative pairings from the collision objective minus the baseline leaves a symmetric residual. The verifier takes its exact mean on each orbit of equal entries in the averaged tensor, preserving the pairing. In each row the diagonal residual minus the sum of absolute off-diagonal residuals gives a Gershgorin lower bound. Since the tensor is positive semidefinite of trace one, adding the least row bound to the baseline bounds $q$ from below. The program rejects any branch whose bound fails to exceed $2/17$.

## Optional discovery

To search for new integer witnesses, use NumPy, CVXPY and Clarabel. The following commands write candidates into a separate directory and replay them. Solver arithmetic and candidate entries may vary by version. The integer checks decide whether each candidate proves the bound.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 experiments/octarcon-compatible-state-collision/discover.py /tmp/octarcon-candidates
python3 experiments/octarcon-compatible-state-collision/verify.py /tmp/octarcon-candidates
~~~
