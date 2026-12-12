# Central zero-q and southern extension

At trial $`3583/250`$ and marked square $`s=5427/20000`$, a crossing requires the latitude excess $`\mathcal E\le0`$. The two grids give positive directed lower bounds throughout their closed boxes.

| $`y`$ | $`f`$ | $`q`$ | $`L`$ | Panels | Positive ordered leaves | Lower bound on $`10^{12}\mathcal E`$ |
| --- | --- | --- | --- | ---: | ---: | ---: |
| $`[.335,.356]`$ | $`[0,.0055]`$ | $`[0,.05]`$ | $`[.0028,.01175]`$ | 2,860 | 24,210 | 31,801 |
| $`[.335,.34125]`$ | $`[0,.0054]`$ | $`[.40,.48]`$ | $`[.0034,.01175]`$ | 1,728 | 3,730 | 100,347,493 |

The normalized deficit square is covered by complete alternating binary trees clipped to one closed order. Transposition gives the opposite order, with equality and saturation included. The 572 panels incident to $`q=0`$ have 4,811 positive leaves and floor $`263657/10^{12}`$. The landed low-slack row from #3629 supplies $`L\le.0028`$ throughout the first footprint, giving a full-slack floor of $`31801/10^{12}`$ there. The southern row meets #3639 at $`q=.40`$ and the first row meets its northern west join at $`q=.05`$ on their recorded faces. The global trial remains open. [Signed floor](../14332-mixed-core/signed-floor.md) · [Central bridge](central-lower-q-bridge.md) · [Low-slack receipt](../two-coupled-directions.exact.json)

## Crossing hypotheses and the exact zero endpoint

The witness is a raw Hermitian PSD Gram on $`\mathbb C^5\otimes\mathbb C^5`$ with unit complex product cap. The cap-preserving top-five truncation gives a contraction pencil of rank at most five. Use the same fixed least-spread pencil, reference crossings and marked square, and nonnegative $`\delta,z,\Delta`$ with $`L=\delta+z/2+4\Delta/5`$. Geometry gives $`q\ge0`$ and $`f+q\le1`$. The positive signed trace and the strict retained spectral and capacity bounds used in the regional argument are recomputed on the closed hulls. The narrow $`q`$ bounds and strict $`b_l>0`$ in the historical evaluator delimit its numerical domain. The full Haar-moment inequality remains a condition of the numerical substitution on every evaluated interval. [Crossing reduction](../residual-gram-crossing-14334.md) · [Signed floor](../14332-mixed-core/signed-floor.md)

Write $`P(w_0)=D\oplus\sqrt f`$. At $`q=0`$ the perpendicular bottom functional is zero. Take any unit $`e\in w_0^\perp`$ and $`K=e^\perp`$ within that four-plane. The Schur complement of $`1-f`$ in the row and column cap gives $`0\preceq G_i\preceq I-b ee^*`$, where $`b=q/(1-f)`$. Thus $`G_i`$ is a contraction at $`q=0`$, the shifted capacity $`1-b`$ is one, and normalization by $`(I-b ee^*)^{-1/2}`$ reduces to the identity. Its eigenvalue in direction $`e`$ is at most $`\sqrt{1989/1889}`$ throughout the row and tends uniformly to one as $`q\downarrow0`$. The normalized top-output Gram still has rank at most two. Its extra first-minor term has a factor $`b`$ and vanishes at zero. The axial disk uses $`1-q\ge19/20`$. At zero its uncancelled signal is $`\sqrt{g_Ug_V}`$ with $`g_i=1-\alpha_i`$ and vanishes if either axial mass vanishes. The same shared allocation includes the zero-capacity case.

Only $`D`$ is inverted. Its smallest squared singular value is at least $`4671/20000`$, and the largest of its two low squared singular values is at most $`5671/20000`$. The cofactor identity and the extraction bound $`(1+4f)/9\le1`$ use the retained inverse and hold at $`f=0`$. The joint retained term uses the centered contrast $`(0,0,\eta,\eta,-1)`$ on each marginal, with $`\eta=1/\max(s,r_{3u})-1`$. Its squared two-copy contrast norm is $`(8+8\eta+12\eta^2)/5`$. Its only explicit $`q`$ term in the signed contrast is additive and its coefficient has a factor $`f`$, giving zero at $`f=0`$. These entries are disjoint from the signed contribution.

The degree-two cofactor splits into orthogonal Haar components on $`K`$, the pure $`e`$ axis, and the mixed axis–kernel monomials. The mixed component contributes a nonnegative squared norm. The eastern projection formula contains $`g/(q+g)`$, which is zero along $`g=0`$, $`q>0`$, and $`1/2`$ along $`g=q>0`$. The **weighted lower credit** has a uniform limit. For the positive-$`q`$ interval formula the maximum projected signal $`C`$ is at most 5. The first three candidates are bounded above by $`m+y_u/4`$ with $`m=3583/1250`$, since the trace and sine debits are nonnegative. The eastern candidate is at most $`(m+2+2f_u+2s)/3`$ since $`g/(q+g)\le1`$ and the spectral gap is at most $`s`$. The directed lower square root, nonnegative RMS debit, and $`0\le\rho p\le1`$ give
$`0\le \mathrm{credit}_{\rm mixed} \le \tfrac34 q_l\max(C,0)\le \tfrac{15}{4}q_l\le\tfrac{15}{4}q .`$
The zero grid uses zero mixed credit on every panel and uses the signed floor plus the joint retained credit. This proves the endpoint directly for every permissible pencil, including $`f=q=0`$.

For the correlated Haar bound, write $`d=1-(u_0+v_0)/3`$ and $`C_0=H_0+d`$. On $`H\ge H_0`$ the derivative of $`\sqrt H-\Theta\sqrt{H+d}`$ is nonnegative when $`\Theta\le1`$ and $`H+d\ge\Theta^2H`$. The latter follows from $`C_0\ge\Theta^2 H_0`$ and the nonnegative slope $`1-\Theta^2`$. The replay checks the original inequality with the full $`\Theta`$ on every floor call. The minimum directed margin is $`65461141150/10^{12}`$ and the maximum directed $`\Theta`$ is $`200015943930/10^{12}`$ over 45,560 calls, including 9,050 on panels incident to zero. At $`y=.335`$, $`f=.0055`$, $`L=.0035`$ and saturated normalized deficits, the singleton guard rejects both $`q=0`$ and $`q=.001`$. The interval certificate accounts for these deficit values with the bounds on its closed panels.

## Replay

The source layout is relative to this directory. The verifier checks the #3639 receipt and the original source pins before loading the evaluators. The southern branch uses the ordinary #3639 domain for both `tile` and `floor`. The zero branch compiles the checked core bytes into an isolated namespace, replacing the single assertion on $`b_l`$ by $`0\le b_l\le b_u<1`$. It binds both evaluation functions to the closed zero domain so the call inside `floor` reaches the same local `tile`. The root and floor bracket assertions are active in both branches.

~~~sh
set -o pipefail
python3 -IBS verify_central_zero_and_south.py | cmp - central-zero-and-south.exact.json
~~~
