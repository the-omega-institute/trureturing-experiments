# Exclusive reference and pair readouts in the finite folded chart

Use the accepted cut at tick 7. Keep the analyzer at \(x=32\) on
\([44,45]\) and the matcher at \(x=16\) on \([64,65]\). The accepted
detector placements satisfy \(v=t+x=78\) and \(x\in[16,32]\).
Choose the point \(x=28\) for the pair detector. Keep a separate fixed
\(AB\) reader at \(x=32\). [Detector placement](detector-placement.md)

| Operation | Site | Ticks |
| --- | ---: | ---: |
| Fixed \(AB\) reader | 32 | \([46,47]\) |
| Local routing choice for \(R\) | 26 | \([46,47]\) |
| Reference-only \(X/Z\) readout | 24 | \([50,51]\) |
| Pair readout | 28 | \([50,51]\) |

Send each physical \(R\) carrier along one of the two outgoing routes.
On a calibration trial, the switch sends it to the reference reader. On
a pair trial, the switch sends it to the pair detector. Each route has
one tick of padding. The two readout supports are spacelike, with a
three-tick gap. The switch is spacelike to both the analyzer and the
fixed \(AB\) reader, with gaps of three and five ticks. The reference
reader is spacelike to the same two supports, with gaps of one and
three ticks. Calibration and production use the same selected
operation up to the switch. The fresh routing choice is private and the
choice of probe and spectator mixture component is isolated from the
operation. [Full-support calibration](reference-full-support.md)

Send the classical readouts to the matcher and join them by accepted
trial ID. Record the fixed \(E_{AB}\) outcome in both modes. Since the
\(AB\) and reference effects act on distinct factors, joining their
positive records gives the same Born weight as the corresponding
product effect. A missing carrier needs its own record. Selection by
the original flags and Bell label is a later operation at the matcher. For the folded schedule, hold preparation tags in private local memory until the readouts commit. The fixed AB and pair effects need separate controls. Their positions allow a causal signal from AB to the pair site, so spacetime placement alone cannot enforce a pair effect that ignores the AB result.

The \(T\) release at \(x=48\) on \([28,29]\) reaches the pair
detector with one tick of padding. The latest direct release is still
tick 29. With the pair detector at the earlier \(x=32\) placement,
arrival with padding one would require a switch future tip
\(t_f+|x-32|\le45\). Preventing every signal from the switch from
reaching the analyzer would require its past tip
\(t_p+|x-32|>45\). Those inequalities contradict \(t_p\le t_f\).

This schedule takes the fixed transport and private memories as model
inputs. For example, a single co-located post-cut gate that consumes
\(R\) at any meeting site and returns \(T\) to the fixed release at
\(x=48\) must traverse at least the original distance from \(R\)'s
cut site \(x=24\) to \(x=48\). Even with zero padding and zero gate
duration it cannot return before tick 31. The controlled-phase
alternative of the calibration experiment therefore needs a different
route or interaction model to run on those slots. The native folded
geometry still needs to realize the private preparations, fixed
transport, and regional readout controls.

## Replay

~~~sh
set -o pipefail
python3 -IBS verify_exclusive_reference_slots.py | cmp - exclusive-reference-slots.replay.json
~~~
