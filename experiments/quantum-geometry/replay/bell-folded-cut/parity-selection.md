# Parity-dependent selection on the folded Bell cut

In the sixteen-dimensional finite cut, every Bell-by-computational-control
probe can agree with the ideal detector on its absolute selected click and
miss weights while both full-sector calibration floors are zero. The model
uses the fixed compensated Bell analyzer, the fixed AB effect and the fixed
trial-ID matcher. It adds a joint source operation, a wire to Bob's existing
reset and a coherent control rail for $`C`$. [Fixed slots](completed-selection-timing.md) ·
[Two-sector calibration](joint-effect-coverage.md)

## Source operation and selected map

Order the pair cut as $`S,R,T,C`$. Write $`P=P_{\Phi^+}^{SR}\otimes I_{TC}`$,
$`Q=I-P`$ and $`J=I_{SR}\otimes\Pi_+`$, where
$`\Pi_+=(I_{TC}+X_T\otimes X_C)/2`$. The source measures the two parity
projections $`J,I-J`$ by their Lüders operations and forwards the parity bit
to Bob. Alice resets $`A`$ to $`|0\rangle`$. Bob prepares $`B`$ in
$`|1\rangle`$ after even parity and $`|0\rangle`$ after odd parity, in the
compensated frames. The upstream flags are independent of this operation.
The matcher keeps the same-trial upstream-accepted $`\Psi^+`$ and positive
AB records. The AB effect projects onto
$`(18|01\rangle+|10\rangle)/\sqrt{325}`$. Sum over pair outcomes when
counting the selected prefix.

For input $`|01\rangle`$, the $`\Psi^+`$ probability is $`1/2`$ and the
conditional positive AB probability is $`361/650`$. Input $`|00\rangle`$
has zero $`\Psi^+`$ probability. The independent product preparation
$`|0+\rangle`$ has prefix weight $`w=361/2600`$. The parity-dependent
prefix therefore has map $`Y\mapsto 2wJYJ`$, while the independent
preparation gives $`Y\mapsto wY`$. All weights are absolute per
upstream-accepted trial.

The parity measurement is at site 16 on $`[-60,-59]`$. The parity wire to
site 32 reaches the reset $`[5,6]`$ with 48 ticks of causal margin. The
reset ends a tick before the cut. The added $`C`$ rail releases at site 16
on $`[28,29]`$ with 9 ticks of margin to the pair opening at site 28 on
$`[50,51]`$. The AB and pair outcomes reach the site-16 matcher on
$`[64,65]`$ separately, with one tick of padding each.
[Accepted placement](detector-placement.md) · [Separate readouts](completed-selection-timing.md)

## Same calibration rows, different full-cut effect

The balanced inputs $`P/4`$ and $`Q/12`$ become
$`X_+=(w/2)PJ`$ and $`X_-=(w/6)QJ`$. Both traces equal $`w`$ and each
single-control marginal after normalization is $`I/2`$. The ranks fall
from $`(4,12)`$ to $`(2,6)`$. Every computational-basis control ray has
probability $`1/2`$ in $`\Pi_+`$, so each of the sixteen Bell-by-control
probes has absolute prefix mass $`w`$.

The fixed test effect $`E=PJ+Q(I-J)`$ is a projection with $`EJ=PJ`$.
Thus all sixteen rows of the absolute click and miss table agree with
those of $`P`$ in the independent preparation, and both wrong weights
$`\operatorname{Tr}((I-E)X_+)`$ and $`\operatorname{Tr}(EX_-)`$ vanish.
Yet $`(E-P)^2=I-J`$, so $`\|E-P\|=1`$. The odd parity subspaces of $`P`$
and $`Q`$ have dimensions two and six and force both full-sector floors
to zero. The frozen bound requires positive floors on both sectors.
[Lean calibration theorem](https://github.com/the-omega-institute/trureturing/pull/43718)

Prepare $`S,R`$ in $`\Phi^+`$ and prepare the controls in $`|++\rangle`$
or $`|+-\rangle`$ before applying the parity measurement. Attach the
preparation setting by trial ID after committing the readouts. Count the
absolute selected prefix for each setting among all upstream-accepted
trials assigned to it. The rates are $`(361/1300,0)`$ in this model and
$`(361/2600,361/2600)`$ in the independent preparation. This diagnoses
parity dependence. A full-cut reconstruction also requires positive
selected support in the dark sector.

~~~sh
set -o pipefail
python3 -IBS verify_parity_selection.py | cmp - parity-selection.replay.json
~~~

[Exact replay](parity-selection.replay.json)
