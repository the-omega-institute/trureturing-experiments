# A stopped 279-shot policy through 49.25369800 ppm

Fix one of the 16 sign fixtures and use fresh unfiltered copies with
the 25 product midpoint settings and 25 fine port pairs. At each paid
shot, condition on the fixture, full accessible history and chosen
setting. The fine-report row may vary within joint half-(L^1)
distance (r) of the Born row. The adversary may keep private memory
subject to this conditional constraint.

At (r=24626849/500000000000), or 49.25369800 ppm, the ordered
two-shot certificate gives the frozen R159 policy a worst-fixture risk
upper bound in
([499999999999822256646,499999999999822256647]/10^{22}).
The upper is strictly below (1/20). The nominal full-history
278-shot lower bound and TV-ball nesting give minimum hard cap 279
through this radius. The fixed dual certificate at 49.25369805 ppm is
above (1/20), so feasibility at that probe remains unresolved by
this replay. The original [R159 replay](flat-product-phase-r159-all-layer.md)
documents the selector, terminal vote, anchor and separate converse.

For the extension, freeze one target-maximizing transfer per
time-and-score row. Use the common ternary decoder from the anchor
argument with alphabet (+,0,-), where (+) selects the
maximum-error successor, (-) the minimum, and (0) mixes legal
successors. At each latent prefix the target conditional expected
error is ordered in those three choices after integrating remaining
letters. The next latent letter is independent of the current score
given the prefix, so averaging the pointwise successor inequalities
preserves the order. For the last two shots the resulting constraints order the
three errors in each branch, then order the three branch means.
For each branch the four step vectors of an ordered triple have
target means on the same four-point grid. At a fixed mean the
highest payoff comes from a vertex or chord of the projected
convex hull. On each product of adjoining grid intervals the
ordered-mean optimization has an affine objective. Any vertex has
every tied block at a grid endpoint, since an unpinned block can move
in both directions. The replay maximizes the resulting integer
payoffs over the ordered grid triples and sums over 38,781 prefix
count cells, with 266 cells improved by the earlier order constraint.
The archived R159 anchor and nominal bounds supply the dual intercept.

The half-(L^1) normalization uses the finite identity
`D5.S3.TotalVariation.Pinsker.total_variation_eq_sum_positive`.
The ordered-support argument and the stopping equivalence are
mathematical arguments with an exact rational replay.

With one or two shots left, the controller explores abstract
capped-score successors that stay or move one live coordinate by one.
This set covers every continuation of the frozen selector. When all
reachable terminal votes agree, the controller stops and uses that
vote. Restricting a full-horizon adversary to the paid prefix, or
extending a stopped adversary with nominal rows, preserves the
conditional output law at the stop. The worst risks are therefore
equal fixture by fixture.

A sequence of 277 reports ((0,0)) leaves the score zero for every
action sequence. All 85 scores reachable in the final two abstract
steps have zero terminal vote. At that prefix the controller stops
with a fair vote and saves two paid shots. Each neutral report has
Born mass (1/25), so the prefix has probability at least
((1/25-r)^{277}) under every admissible adversary.

## Replay

Place the new checker beside the R163 slot 1 R159 all-layer replay and
its pinned supports. Use Python 3.9 or newer with assertions enabled.
The paths to support data and the archived anchor capture are relative
to the scripts.

```sh
replay=experiments/quantum-geometry/replay
python3 -IBS "$replay/flat-product-phase-r159-all-layer.py" --cross-check
python3 -IBS "$replay/flat-product-phase-r163-stopped-cap.py" certificate
python3 -IBS "$replay/flat-product-phase-r163-stopped-cap.py" stopping-witness
```

The certificate route evaluates the four fixed R163 slot 9 probes
against the authenticated all-layer anchor. The stopping route
checks the witness and runs the stopped adapter with neutral reports.
The adapter accepts the archived selector's physical action index
after the pair swap, a paid observation callback and independent
terminal bits. The anchor computation is available through the native
command in the R159 replay note.
