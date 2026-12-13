# Chapter 39 upper panels at trial 1429/100

This verifier replays the closed latitude interval
`[14340243/40000000, 14444983/40000000]`. R417 adds a closed panel of
width `1/40000` to the PR3694 chain. R411 gives another
certificate on a subinterval of R410 using the R409 mark.

| Panel | Closed latitude interval, with denominator 40000000 | Squared mark $u$ | Marked top-pair deficit cap | Terminals $R\le u$ | Terminals $R\ge u$ |
| --- | --- | --- | --- | ---: | ---: |
| R404 | [14420983, 14444983] | 26137/100000 | 53/1000 | 198 | 97 |
| R405 | [14416983, 14420983] | 26137/100000 | 53/1000 | 149 | 97 |
| R406 | [14408983, 14416983] | 26137/100000 | 53/1000 | 134 | 91 |
| R407 | [14406183, 14408983] | 26137/100000 | 53/1000 | 129 | 104 |
| R408 | [14406043, 14406183] | 26137/100000 | 53/1000 | 125 | 112 |
| R409 | [14401243, 14406043] | 1309/5000 | 53/1000 | 155 | 89 |
| R410 | [14391243, 14401243] | 1311/5000 | 27/500 | 132 | 89 |
| R411 | [14400943, 14401243] | 1309/5000 | 53/1000 | 143 | 89 |
| R413 | [14361243, 14391243] | 5249/20000 | 109/2000 | 206 | 89 |
| R415 | [14341243, 14361243] | 2627/10000 | 267/5000 | 219 | 94 |
| R417 | [14340243, 14341243] | 2627/10000 | 267/5000 | 119 | 113 |

## Hypotheses and mathematical reduction

Let $H$ be Hermitian positive semidefinite on
$\mathbb C^5\otimes\mathbb C^5$. Its expectation on every unit complex
product vector is at most one. Its five leading eigenvalues, counted
with multiplicity, sum to $\tau\ge1429/100$. Truncate to the leading
five PSD eigencomponents and factor the result into a complex trilinear
contraction, padding by zero when needed. With $m=\tau/5$, choose one
coefficient slot minimizing the squared centered Frobenius norm
$h_i=\lVert H_i-mI\rVert_F^2$ of its marginal. Resolve ties once and
use this pencil throughout the panel.

Set $A=71/500$, $y=\sqrt{4h_i/5}$, and
$B(y)=25((4A)^2-y^2)/24$. For squared singular values $x_j\in[0,1]$
with $T=\sum_jx_j$, the inherited marginal and Haar estimates give
$T\ge3-A-y$ and
$25\mathbb E[(T-2)^2+2-\sum_jx_j^2]\le B(y)$.
The Chern-crossing argument in the inherited reduction supplies a
direction at each panel's mark $u$. At this direction put
$T=3-A-y+z$, $z\ge0$, and $R=T-2-u=1-A-y-u+z$.
Remove one occurrence of $u$, including at a tie, and let $f$ be
the least of the other four squares.

The paired rank-drop argument uses two orthogonal directions in the
perpendicular pencil. Each compression uses a positive diagonal
$G=\operatorname{diag}(\beta_1,\beta_2)$ and an erased block $E$
with $\lVert E\rVert_{\rm op}^2\ge\min(u,R-f)$. For every pair of complex coefficients $a,b$, the corresponding
compressed pencil satisfies
$\lVert aG+bE\rVert_{\rm op}^2\le |a|^2+|b|^2$. The adjoint
pencil obeys the same cap. In each
witness all ratio comparisons use the same pair $G,E$. The compressed
deficit $X=2-\beta_1^2-\beta_2^2$ is at most that witness's
top-three deficit. The signed determinant comparison uses
$0\le\beta_1^2-\beta_2^2\le X$ after ordering.

## What the verifier checks

- The published upper-panel solver reconstructs the two projected
  closed roots and the inherited subdivision at depth eight for each
  panel. The code compares inherited leaves and positive reserves
  exactly, and recomputes the Chern count, top-pair deficit, and
  high-$f$ guards. Every panel has $f_{\rm cut}=37/250$. The
  packing floor $2Pf+Jf^2$ is increasing for $f\ge f_{\rm cut}$
  and already exceeds the Haar ceiling plus the debit
  $1/10^6$ at $f_{\rm cut}$.
- Each added leaf lies inside one inherited unresolved rectangle of
  the same sign. Two arithmetic implementations recompute the added
  marked and exchange reserves. The checker sweeps every closed slab
  and every boundary step on each signed root, including the full
  $f=0$ edge, the $f=f_{\rm cut}$ endpoint in each section, and
  the moving $R=u$ seam in both signs. The joins use the $z$-seam
  $y+2u+A-1$ of each incident mark.
- Every exchange checks its proof input against
  $0<r\le\rho\le\min(u,1-A-y_{\rm hi}-u+z_{\rm lo}-f_{\rm hi})$.
  It uses the exact mark only at $r=\rho=u$ with sufficient erased
  norm. The receipt counts eligible uses for both signs. For R410,
  the 31 exact phase certificates serve 131 queried floors. The
  exact mark appears in 29 high-sign exchanges and zero low-sign
  exchanges. The R410 minimum added reserve lies within
  `[9867427,9867428]/10^12` after the debit.
- At the R409–R410 join, the respective seam numerators are 1025243
  and 1057243 on denominator 40000000. At their midpoint,
  $R-u=1/2500$ for R409 and $R-u=-1/2500$ for R410. The old
  marked top-pair cap guard also fails at the R410 west edge.
  R411 shares the R409 seam at their join. Its old-floor control
  recomputes all 29 exact-mark exchanges with R409's deficit floor
  and finds positive reserves.
- R413 checks 244 added exchange leaves and four added marked leaves.
  Its 170 floor queries use 27 anchors from R410 and 38 reciprocal
  certificates replayed with the existing kernel. Its minimum added
  reserve lies in `[1202478,1202479]/10^12` after the debit. The
  exact-mark floor is `70596339/500000000`, used 29 times on the
  high side with sufficient erasure. At its equality seam,
  the compressed example in the receipt has positive $f$ and
  erased norm squared $u-f$. It tests why equality of $R$ and $u$
  alone cannot supply that floor.
- At the R410–R413 join, the marks have seam numerators 1047243 and
  1067243 on denominator 40000000. The verifier checks both signs
  at each panel's seam. It also checks the midpoint
  `1057243/40000000`, where $R-u=1/4000$ for R410 and
  $R-u=-1/4000$ for R413.
- R415 checks 261 added exchange leaves and four added marked
  leaves. Its 172 floor queries use 53 anchors from R410 and R413
  and 23 new reciprocal certificates on 1,099 phase tiles. Its
  minimum added reserve lies in `[483400,483401]/10^12` after the
  debit. The exact-mark floor `141338241/1000000000` applies to
  34 high-sign exchanges. Eleven low-sign and eighteen high-sign
  exchange leaves touching $f=0$ use zero witness cubic credit.
- At $y=14361243/40000000$, the R413 and R415 seams lie at
  `1037243/40000000` and `1057243/40000000` respectively. Each
  panel covers the full closed fifth-square interval in both signs
  at its own seam. At the midpoint `1047243/40000000`, $R-u$ is
  $1/4000$ for R413 and $-1/4000$ for R415. Each panel uses its
  own marked crossing. Positive $f$ at $R=u$ reduces the guaranteed
  erasure floor to $u-f$. The exact R415 example with $f=1/1000$
  has $\rho=2617/10000$, $X=141238241/1000000000$, and a strict
  negative defect-determinant discriminant for
  $G=\sqrt{1-X/2}\,I$ and $E=\sqrt{\rho}\,e_{12}$.
  This example satisfies the compression cap and lies below the
  exact-mark deficit floor.

- R417 checks 181 added exchange leaves and four added marked leaves,
  including two first-order checks. Its 123 floor queries use 40
  predecessor anchors and seven fresh reciprocal certificates. The
  inherited and added comparisons use the native grid, with the exact
  mark retained when erasure permits. The exact-mark floor applies to
  53 high-sign exchanges. The minimum added reserve lies within
  `[158297,158298]/10^12` after the debit.
- At `y=14341243/40000000`, R415 and R417 share mark
  `2627/10000` and seam `z=1037243/40000000`. Each panel covers
  the closed `f` interval through `37/250` in both signs there. The
  full replay also checks the two mark-specific R413–R415 seams and
  their midpoint described above.

## Reproduction and scope

The bundle uses the Python 3.11 standard library, exact fractions,
and directed integer square roots. Run these commands from this directory.

```sh
python3 -IBS verify.py
python3 -IBS verify.py 410
python3 -IBS verify.py 413
python3 -IBS verify.py 415
python3 -IBS verify.py 417
```

The first command emits the canonical full receipt through R417.
[verified.json](verified.json) records the predecessor replay through
R415. A panel number from 404 through 411,
413, 415, or 417 selects a single panel. The R417 replay uses the
archived R410, R413 and R415 phase inputs in this bundle. A relocated copy can run from any
current directory. [provenance.json](provenance.json) records the
original R412 and R413 status and result references, panel hashes,
and phase source digests. The compact R413 input retains
the closed leaves and floor assignments and pins the reconstructed
reciprocal proof reports by digest. The compact R415 input uses the
same format. The R417 input stores the added cell locations relative
to their inherited parents, the floor assignments and seven new
proof digests. The verifier reconstructs the inherited and added
rows and matches the full native panel digest.
The absolute historical references in the provenance document
identify the sources and are metadata. The verifier loads
its replay inputs by relative path.
The canonical kernel retains the checked bytes from commit
`91c69416a147ecd8753a8178d72cd1d2baeb669d`, including
`upper-panels-1429` and its 14.30, 14.31 and 14.32 dependencies.
The geometric inputs are the fixed-pencil, Chern and paired
rank-drop reductions of the underlying experiment. The code checks
the finite arithmetic under those reductions and uses the archived
terminal subdivision as certificate data.

The full receipt reports the joined upper interval
`[14340243/40000000, 71/125]`, using the inherited upper result east
of the replay endpoint `14444983/40000000`. PR3692 independently
replays the connected lower exclusion through `31/125`. The latitude gap between
the tails, endpoint maximality, a sharp marked top-pair cap, and
full-trial exclusion remain open. Any middle exclusions retain
their joint-coordinate hypotheses.

The verifier loads the canonical solver from the parent replay directory.
[Upper-panel solver](../upper-panels-1429/replay.py)
