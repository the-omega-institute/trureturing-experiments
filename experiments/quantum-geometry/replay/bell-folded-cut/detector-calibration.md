# Reference settings that distinguish the folded Bell detectors

The finite folded chart fixes the compensated Bell instrument, record order and the detector calibration. On its promised preparation, an \(AB\)-only detector reproduces both charts' complete classical record laws. Here one added preparation distinguishes the two pair detectors and the \(AB\)-only detector with a single recorded event. A local phase setting gives a second test of dependence on the retained reference. [Fixed chart and detector effects](detector-placement.md)

Use \(\lvert0+\rangle_{AB}\), and let \(E_{AB}\) project on \((18\lvert01\rangle+\lvert10\rangle)/\sqrt{325}\). The left and right click effects act as \(E_{AB}\) times \(P_{SR}\) and \(P_{TR}\), respectively, with the unused spectator idle. Each \(P\) projects its named pair onto \(\Phi^+\). The third detector uses the fixed \(AB\)-only effect \(3E_{AB}/4\). Each fail effect is the complement of its click effect.

Keep the same input \(AB\) register, four Bell labels and selected output branch maps in every trial. The \(\Psi^+\) branch has unnormalized \(AB\) output \(\lvert\Psi^+\rangle\langle\Psi^+\rvert/4\) in both charts. Since \(E_{AB}\) overlaps this normalized vector by \(361/650\), the joint \(\Psi^+\)-and-\(E_{AB}\) probability is \(361/2600\). The analyzer acts as identity on \(STR\). For product input between \(AB\) and \(STR\), multiply the joint \(AB\) probability by the corresponding reference expectation.

| Preparation on \(STR\) | \(\Psi^+\) and left pair click | \(\Psi^+\) and right pair click | \(\Psi^+\) and fixed \(AB\)-only click |
| --- | ---: | ---: | ---: |
| \(\chi=(2\lvert000\rangle+\lvert011\rangle+\lvert101\rangle)/\sqrt6\) | \(1083/10400\) | \(1083/10400\) | \(1083/10400\) |
| \(\lvert011\rangle\) | \(0\) | \(361/5200\) | \(1083/10400\) |
| \(Z_R\chi\) | \(361/31200\) | \(361/31200\) | \(1083/10400\) |

These are joint probabilities within each assigned setting per upstream-accepted trial and include the new \(\Psi^+\) label weight \(1/4\). On \(\chi\) the fidelities of both pairs are \(3/4\), and within each chart the pair detector and its fixed AB-only replacement give the same complete Bell-label and click law. On \(\lvert011\rangle\) the pair fidelities are zero and \(1/2\). With the original preparation retained, one additional setting is sufficient and necessary for three-way discrimination using the displayed joint rate.

For the phase test, compare the identity and \(Z_R\) on the same preparation. Each pair fidelity decreases from \(3/4\) to \(1/12\), giving a decrease \(361/3900\) in the selected joint probability in each chart. Every fixed \(AB\)-only effect sees the same unnormalized \(AB\) output in the two settings. The phase setting can occupy \(x=24\) on ticks \([5,6]\) in the finite clock chart. Its margins from delivery and to the tick-7 cut are 46 and one tick. The setting tag can go separately to the matcher with margin 50.

Keep the upstream acceptance rule and the compensated \(AB\) branch fixed across settings. Assign the settings independently of upstream acceptance and keep one setting, Bell label and click or fail record for every accepted trial ID. The matcher uses the setting tag to group outcomes after they have been committed. Keep the preparation, analyzer and detector controls on \(AB\) isolated from classical setting information. If classical setting information is available to those controls, the \(AB\)-only effect \(f(s)E_{AB}\) with \(f(s)\) equal to the listed pair fidelity in that chart reproduces the complete Bell-label and click law. The clock margins establish a route for the tag. A native experiment still needs regional embeddings, coherent delivery and storage, preparation, the phase gate, calibrated readout and aligned records. [Shared observer model](shared-observers.md)

## Replay

Use Bash and Python 3.10 or later with assertions enabled.

~~~sh
set -o pipefail
python3 -IBS verify_detector_calibration.py | cmp - detector-calibration.replay.json
~~~

The verifier replays the accepted placement and observer sources, constructs the branches and three reference preparations, and computes the joint click weights in all four labels. [Verifier](verify_detector_calibration.py) · [Exact transcript](detector-calibration.replay.json)
