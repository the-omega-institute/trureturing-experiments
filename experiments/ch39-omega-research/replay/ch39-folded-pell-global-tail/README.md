# Closed cover for the accepted Pell depth-tail threshold

The calculation uses the definite-sheet seed `(2,1,1,-2)`, the 64 J.5
addresses, normalized squaring, common retention `c = 1 - eta` and the
fixed sheet-blind Bell readout. The squared threshold is `196/25`.

Run from the repository root with Python 3.10 or later and assertions
enabled.

```sh
python3 -EB experiments/ch39-omega-research/replay/ch39-folded-pell-global-tail/replay.py
```

The R520 calculation gives the open strength bracket
`(0.18710109666216353614423393549948123662834,
0.187101096662163536144233935499481236628394184)`. It has exact width
`5.4184e-41`. The witness lower excess is `164679545 × 10^-50` and
the transported upper excess is `-356776 × 10^-50`. At the crossing,
every maximizing profile lies in one of 62 length-38 cylinders at tag 10
or one of their 62 mirrors at tag 4. The backward itineraries attaining
the maximum and equality with the finite-word strict-excess supremum remain
open.

## Inputs and traversal

- [inputs.json](inputs.json) records the exact checkpoints, witness inlets
  and rooted cycles, mirror permutation, and overlap masks. It includes
  hashes of the original five row sequences after sorting by word and
  serializing each sequence as compact JSON with sorted object keys.
- [inlets.txt](inlets.txt) records the exact 5,096 trial inlets as integer
  numerators over `10^60`. The replay reads these in the original checker’s
  depth-first order, visiting roots in reverse lexical order and adding
  rows 3, 2, 1 on the left. An inadmissible cylinder consumes no inlet.
- [interval_guide.py](interval_guide.py) extracts the outward arithmetic
  and pure-guide recurrence from the R517 kernel used by R520. The replay
  uses the tracked 16-state DFA, checks every mirror transition and checks
  rooted reachability. [Native DFA](../ch39-folded-pell-native-language.py)

The replay starts at suffixes `132` and `231`, treating their mirror
orbits together. For a cylinder it encloses the three componentwise
differences from the pure guide at a matched terminal ratio. It uses the
guide's score and slope at the saved rational inlet, with the curvature
bound to control maximization over the optimizer window. Each split
checks all three children. An outward upper excess strictly below zero
excludes a cylinder. At later checkpoints the integrated strength bound
transports previous upper bounds, with equality retaining a root.
The witness computation uses the archived weighted transfer bound and
checks both rooted period loops. The program checks each regenerated row
sequence and the final report hash before emitting the report.

## Proof dependencies

The arithmetic replay consumes the archived mathematical bounds for the
signed state rectangle, all-tag closure and strict terminal separation,
guide slopes and curvature, matched-strength decay, and weighted transfer.
The tracked fixed-retention and closure references supply part of that
chain. Curvature, matched-strength decay, and weighted transfer are
separate archived proof dependencies at the staging base.
[Fixed retention](../ch39-folded-pell-fixed-retention.md) ·
[All-tag closure](../ch39-folded-pell-all-tags-closure.md) ·
[Terminal separation](../ch39-folded-pell-periodic-attainment.md)
