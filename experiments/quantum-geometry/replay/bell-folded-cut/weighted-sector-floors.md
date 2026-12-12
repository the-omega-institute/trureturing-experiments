# Sharp sector floors for a weighted Bell model

Use the folded clock chart of the [parity model](parity-selection.md)
and the fixed matcher that joins the $`\Psi^+`$ and positive AB records
on each upstream-accepted trial. This model adds a weighted choice of
source filters and an independent preparation channel on $`S,R`$.
It gives positive sharp floors for two full-rank selected states that
both fail to commute with the ideal pair projection.

## Preparation and selection

At the common source, choose the Lüders instrument on $`C`$ with bright
projection $`A_C=|0\rangle\langle0|`$ with probability $`7/10`$ or
$`B_C=|u\rangle\langle u|`$ with probability $`3/10`$, where
$`u=(3|0\rangle+4|1\rangle)/5`$. Each instrument also has its
complementary dark branch. Only the bright or dark bit is sent to Bob's
reset. The fixed $`\Psi^+`$ and positive AB prefix has mass $`2w`$ after
a bright reset and zero after a dark reset, where $`w=361/2600`$.
The incoming filter projectors have a nonzero commutator.

Independently apply to $`S,R`$ the channel that keeps its input with
probability $`19/20`$ and replaces it with
$`\tau=\operatorname{diag}(3/8,1/4,1/4,1/8)`$ with probability $`1/20`$.
The replacement branch preserves the $`T,C`$ marginal. The selected
map sums the two bright histories, including their $`7/10`$ and
$`3/10`$ weights. Its success effect is $`w I_{SRT}\otimes G_C`$, where
$`G_C=(7/5)A_C+(3/5)B_C`$ has eigenvalues $`8/25`$ and $`42/25`$.
Thus every normalized input has positive selection weight. The selected
states are kept on the absolute scale of all upstream-accepted trials.

## Exact floors in the common cut

Let $`P=P_{\Phi^+}^{SR}\otimes I_{TC}`$ and $`Q=I-P`$. For inputs
$`P/4`$ and $`Q/12`$, the selected matrices are
$`X_\sigma=(w/4)H_\sigma\otimes I_T\otimes G_C`$, where

$$
H_+=\tfrac{19}{20}P_{\Phi^+}^{SR}+\tfrac{\tau}{20},\qquad
H_-=\tfrac{19}{60}(I_{SR}-P_{\Phi^+}^{SR})+\tfrac{\tau}{20} .
$$

The two $`H`$ matrices have off-diagonal entries $`1/160`$ in the
$`\Phi^+,\Phi^-`$ block, so each $`X_\sigma`$ fails to commute with the
corresponding sector. Complete the square in this block to get the
sharp $`S,R`$ floors $`307/320`$ and $`313/960`$. In each case a vector
with the complementary Bell component equal to half the desired one
with opposite sign attains the floor. Tensor that vector with any
$`T`$ ray and a smallest-eigenvalue vector of $`G_C`$. This verifies the
sharp ambient floors on the full 16-dimensional cut.

| Ensemble | Sharp sector floor | Absolute wrong weight for fixed $`E=P`$ | Ratio |
| --- | ---: | ---: | ---: |
| Positive | $`110827/10400000`$ | $`1083/208000`$ | $`150/307`$ |
| Negative | $`112993/31200000`$ | $`361/208000`$ | $`150/313`$ |

The squared calibration cap from the
[frozen two-sector bound](https://github.com/the-omega-institute/trureturing/pull/43718)
is $`150/307`$. The chosen model effect is $`P`$. This upper certificate
uses the positive floors and the wrong weights produced by the noisy
preparation. The replay checks that both Loewner inequalities hold at
the displayed floors and fail when their scalars are increased.

## Absolute signed moments and timing

In witness trials, local product Pauli measurements on the four factors
at the pair slot give the signed moments of each selected state. Attach
settings by the matched trial identifier and count every upstream-accepted
assigned trial in the denominator. A missing selected prefix contributes
zero to a signed moment. The measured identity moment is the selected
trace. The replay reconstructs the full matrix from the Pauli products
on all four factors and checks the nominal uniform lower matrix
$`(w/2000)I`$. If simultaneous moment uncertainty gives an operator
radius at most $`w/4000`$, subtract that scalar multiple of the identity
from the nominal matrix. Each resulting lower matrix retains half of
its displayed nominal sector floor. A bound on the operator radius
follows by summing the absolute errors of the Pauli coefficients,
including their common factor $`1/16`$.

The source-to-reset leg has 48 ticks of causal margin. The site-28 pair
or witness slot runs on $`[50,51]$ and both the witness record and the
independent AB record have a tick of margin to the site-16 matcher at
ticks 64 through 65. The contracted model uses the same incoming cut and prefix
on witness and production trials. For an actual apparatus these require
common frame, preparation and selected history evidence, including
independence from earlier or in-slot control signals.
[Accepted timing](completed-selection-timing.md)

~~~sh
set -o pipefail
python3 -IBS verify_weighted_sector_floors.py | cmp - weighted-sector-floors.replay.json
~~~

[Exact replay](weighted-sector-floors.replay.json)
