# Exact station thresholds for arbitrary phases at period caps 9–16

For a fixed tagged period cap $`P=9,\ldots,16`$, the complete normalized arithmetic RH Gram data can be matched on $`P`$ consecutive microticks by one native ordered integer table. The first excluding window has $`P+1`$ stations when the common tick spacing is sufficiently small. For caps 9–11, a handful of observed pairs cover the possible endpoint residues. For caps 12–16, exact integer quadratic forms separate the Gram matrices of adjacent increments.

The [uniform separating matrix](all-caps.md) proves the same cutoff for every fixed positive cap. This page gives separate finite error certificates for caps 9–16.

## Target and native histories

Use the [fixed native model and matching proof](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md#exact-short-window-matching-for-every-fixed-cap). Each path comes from a finite ordered table of the original bilateral quaternion letters and the identity hold with positive rational scales. The first integral full output is selected at each tick. A full tagged integer state $`X_n\ne0`$ has exact first return period $`p\le P`$. Its readout $`Y_n=X_n/\|X_n\|`$ is the signed unit quaternion. Full-state return and determinism ensure $`Y_{n+p}=Y_n`$, including all initial phases. A probability law can mix periods and initial phases on one table. No shift invariance is assumed.

At real spacing $`\Delta>0`$, write $`M=K(0)>0`$ for the mass of the complete arithmetic kernel and use

```math
u_j=1-K(j\Delta)/M,\qquad b=\frac{\Delta}{2M}\log(1/\Delta),\qquad
G_{ij}=1-u_{|i-j|},\qquad H_{ij}=\mathbb E\langle Y_i,Y_j\rangle.
```

The [pinned arithmetic cusp](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelCusp.lean#L337) gives $`u_0=0`$ and, on any fixed finite range of indices,

```math
u_j=jb-\frac{\Delta}{2M}j\log j-\frac{c_0\Delta}{M}j+O_P(\Delta^2)
=jb+O_P(\Delta)
```

for $`j\ge1`$, with the convention $`0\log0=0`$. Here $`\Delta=o(b)`$ as $`\Delta\downarrow0`$. We use the same target and frozen inputs as the [base theorem](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md#frozen-inputs-for-the-target). The small-spacing separation below is obtained from the cusp itself. The independent all-spacing rank result in the base theorem uses the frozen classical RH declaration as the explicit argument to the strict Gram theorem.

The exact matching on $`P`$ stations comes from the base proof's interval construction. For $`m=P-1`$ the loss decomposition is $`u_j=\sum_{k=1}^m b_k\min(j,k)`$, with $`b_k\ge0`$ and $`\sum b_k=u_1`$. The strictly convex discrete differences of $`j\log j`$ in the full cusp give the signs, and the first differences of the expansion are positive for small spacing. Mark the sites in each integer interval of length $`k`$ within the observation window with one of two orthogonal unit labels. Across all starts, a pair at distance $`j`$ is separated by exactly $`2\min(j,k)`$ intervals of length $`k`$. The weight $`b_k/2`$ per interval then gives expected loss $`u_j`$. Its total weight is at most $`m u_1`$, leaving nonnegative mass for a constant observation. Assign each cycle site a distinct private prime as in the original integer compiler, and choose the phase of each word to place its interval on the desired sites. The complete integer state then has the exact tagged return prescribed by the cycle. This constructs exact matching on the preceding window in the actual native class.

## Pairwise exclusion for caps 9–11

For any pair $`a,b`$, its pathwise loss $`1-\langle Y_a,Y_b\rangle=\|Y_a-Y_b\|^2/2`$ is nonnegative. Write $`D_{ab}=1-H_{ab}`$ for the expected loss. At cap $`P`$, an edge $`(a,b)`$ represents the endpoint $`(0,P)`$ on a path of period $`p`$ if the multiset of its indices modulo $`p`$ equals the multiset of $`0,P`$ modulo $`p`$. Its loss then equals the endpoint loss by periodicity and symmetry. Every period dividing $`P`$ has zero endpoint loss. Thus if a list $`\mathcal E`$ covers every other period at least once, the nonnegative pair losses give

```math
D_{0P}\le\sum_{(a,b)\in\mathcal E} D_{ab},\qquad
\varepsilon\ge
\frac{u_P-\sum_{(a,b)\in\mathcal E}u_{b-a}}{1+|\mathcal E|},
\quad
\varepsilon=\max_{i<j}|H_{ij}-G_{ij}|.
```

The second inequality uses $`u_P\le D_{0P}+\varepsilon`$ and $`D_{ab}\le u_{b-a}+\varepsilon`$. This test uses actual unit readouts throughout and remains valid when the observed period is smaller than the tagged period. The following edges cover the required periods. The subsets in the third column list sufficient memberships in edge order.

| Cap | Edges | Covered period subsets | Total edge length |
| ---: | --- | --- | ---: |
| 9 | (0,3), (0,1), (4,5), (0,2) | {2,6}, {2,4,8}, {4,5}, {7} | 7 |
| 10 | (0,2), (0,1), (4,6), (0,3) | {4,8}, {3,9}, {4,6}, {7} | 8 |
| 11 | (0,1), (5,6), (4,7), (0,3), (0,2) | {2,5,10}, {2,3,5,6}, {4,7}, {2,4,8}, {3,9} | 10 |

Writing $`\ell_e`$ for the length of edge $`e`$, the numerator is $`(P-\sum_e \ell_e)b+O_P(\Delta)`$. The coefficients of $`b`$ are 2, 2, and 1.

For comparison, at cap 12 the edges $`(0,4),(0,3),(0,2),(0,1),(5,7)`$ also cover the nondividing periods, but their lengths sum to 12. The leading and linear cusp terms cancel, leaving

```math
\frac{\Delta}{2M}\left(\sum_e\ell_e\log\ell_e-12\log12\right)+O(\Delta^2).
```
Every $`0<\ell_e<12`$, so the coefficient is negative. The witness below uses the increment Gram instead.

## Increment Gram exclusion for caps 12–16

Let $`R`$ have rows $`e_{i+1}^{T}-e_i^{T}`$ for $`0\le i<P`$. The $`P`$ increments of one path are $`Z_i=Y_{i+1}-Y_i`$. If the path has period $`p`$, then every real coordinate of the increment vector is $`p`$-periodic on the window with sum zero over its first $`p`$ entries. For $`p\ge2`$ its coordinate columns lie in the span of the $`P`$-by-$`(p-1)`$ matrix

```math
(B_p)_{ia}=\mathbf1_{i\equiv a\bmod p}
          -\mathbf1_{i\equiv p-1\bmod p},
\qquad 0\le a<p-1.
```
Indeed the first $`p-1`$ residues determine the last as their negative sum. At period one the increments are zero.

A symmetric matrix $`W`$ with $`B_p^{T}WB_p\succeq0`$ for every $`2\le p\le P`$ is nonnegative on each coordinate column of each admissible path. On summing over coordinates and taking expectation, this gives $`\operatorname{tr}(WRHR^{T})\ge0`$. Denote by $`A`$ the matrix on the $`P+1`$ stations with entries $`|i-j|`$. The equal-index mixed second difference of $`A`$ is $`-2`$, and every unequal-index mixed second difference is zero. Consequently $`RAR^{T}=-2I_P`$. The target's expansion and $`R\mathbf1=0`$ give

```math
RGR^{T}=2bI_P+O_P(\Delta),\qquad
\operatorname{tr}(WRGR^{T})=2b\operatorname{tr}W+O_P(\Delta).
```
For a fixed $`W`$ with negative trace this is negative at sufficiently small $`\Delta`$. In both Gram matrices the diagonal is one. Expanding the difference in the trace therefore gives

```math
\varepsilon\ge
\frac{-\operatorname{tr}(WRGR^{T})}{C_W},\qquad
C_W=\sum_{i\ne j}\bigl|(R^{T}WR)_{ij}\bigr|,
```
whenever $`C_W>0`$. The coefficient of $`b`$ in this bound is $`-2\operatorname{tr}W/C_W>0`$.

The supplied [integer matrices](increment-witnesses.txt) are symmetric. At the start of each matrix, the three integers identify its dimension, trace, and $`C_W`$. For each period the replay forms the entire restricted matrix and uses exact fraction-free elimination to check all its leading principal minors. Sylvester's criterion gives positive definiteness on each nonzero period subspace in the following finite range.

| Cap | Trace | $`C_W`$ | Positive leading minors | Leading error bound in units of $`b`$ |
| ---: | ---: | ---: | ---: | ---: |
| 12 | -522 | 498 | 66 | 174/83 |
| 13 | -555 | 544 | 78 | 555/272 |
| 14 | -599 | 550 | 91 | 599/275 |
| 15 | -634 | 598 | 105 | 634/299 |
| 16 | -679 | 602 | 120 | 97/43 |

The separating inequalities, together with native exact matching on the first $`P`$ stations, prove the asserted cutoffs. The coefficients are lower bounds for the leading minimax error. The spacing is chosen after fixing $`P`$. This result covers exactly the eight new caps.

## Exact replay

Run from this directory with a standalone Rust compiler.

```sh
replay_dir=$(mktemp -d)
rustc --edition 2021 -O -C overflow-checks=yes -D warnings replay.rs -o "$replay_dir/replay"
"$replay_dir/replay"
```

The replay checks every allowed period in the four residue cases, the sign of the cap-12 comparison after the leading cusp term cancels by integer arithmetic, and all 460 positive leading principal minors and five trace/normalization pairs. The matrices were found by numerical search. The replay and proof use their exact integer entries, without using any numeric optimization result. The interval construction is established by the written proof and the pinned native compiler. The replay in this directory checks the exclusion certificates.
