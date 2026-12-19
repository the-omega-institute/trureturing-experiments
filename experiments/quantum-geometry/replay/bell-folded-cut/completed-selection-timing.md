# Timing of the completed AB record

The [finite folded chart](exclusive-reference-slots.md) uses unit signal
speed and reserves one tick of padding for each causal leg. Its fixed AB
reader runs at site 32 on ticks 46–47. The pair detector opens at site 28
on tick 50 and reports on tick 51. An AB bit available at tick 47 arrives
at site 28 no earlier than tick 51. With the required padding, the earliest
opening that can use the bit is tick 52.

For a stationary one-tick detector at site $`x`$, let $`t`$ be its opening
and $`m`$ the opening of the matcher at site 16. The two padded legs require

$$
t\ge47+|x-32|+1,\qquad m\ge t+1+|x-16|+1.
$$

The triangle inequality gives $`m\ge50+|x-32|+|x-16|\ge66`$.
Equality on these two legs is possible at every $`x\in[16,32]`$ with
$`t=80-x`$. At site 28 the pair slot becomes ticks 52–53 and the matcher
opens on tick 66. The analyzer, reference switch and $`T`$ release each
reach this retimed pair detector with three ticks to spare.

In the accepted chart the matcher opens on tick 64. Both the original
AB output and pair output arrive there with one tick of padding, so the
matcher can select their completed records by trial ID. The calculation
uses the completed bit at the pair detector's opening. A signal emitted
at the AB reader's opening can reach site 28 on tick 50 before padding.
A model with in-slot control needs its own timing and instrument checks.
A regional implementation still needs evidence for the shared input
frame, fixed effect and joint preparation coverage.
[Two-sector coverage](joint-effect-coverage.md)

## Replay

~~~sh
set -o pipefail
python3 -IBS verify_completed_selection_timing.py | cmp - completed-selection-timing.replay.json
~~~

[Exact transcript](completed-selection-timing.replay.json)
