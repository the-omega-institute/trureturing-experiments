# A sharp release deadline in the finite folded Bell chart

Put the receiver analyzer at \(x=32\) on ticks \([44,45]\) and the classical matcher at \(x=16\) on \([64,65]\), as in the folded Bell model. Assign the right chart's spectator \(T\) to \(x=48\). A single stationary one-tick detector that receives the analyzer output and the coherent \(T\) carrier before reporting to the matcher can use one tick of causal padding on every leg exactly when the \(T\) release ends by tick 29. The witness has the detector at \(x=32\) on \([46,47]\). The latest release is a property of this finite \(1+1\) clock chart with \(c=1\) and the stated detector and deadline. [Folded chart](README.md#coherent-readout-in-the-folded-clock-chart) · [Original event placements](https://github.com/the-omega-institute/trureturing-experiments/blob/344f94a33c7eef44224e174c30585993ce575b07/experiments/quantum-geometry/folded-singlet-herald-transport.md#L144-L192)

## Continuous placement calculation

Each support diamond is specified by its past and future tips at one site. For an arrow from a future tip \((t_f,x_f)\) to a past tip \((t_p,x_p)\), the causal padding is \(t_p-t_f-|x_p-x_f|\). It is at least one precisely when both null coordinates \(u=t-x\) and \(v=t+x\) increase by at least one.

The analyzer's future tip has \((u,v)=(13,77)\) and the matcher past tip has \((48,80)\). The detector's duration adds one to both coordinates. Thus every allowed detector past tip lies in
\[
 14\le u\le46,\qquad v=78.
\]
Equivalently \(16\le x\le32\) and \(t=78-x\), including every real-valued center in that interval. The future tip of the \(T\) release has \((u,v)=(t_f-48,t_f+48)\). Padded arrival imposes \(u\ge t_f-47\) and \(v\ge t_f+49\). The second bound gives \(t_f\le29\), and the first holds throughout the detector locus at \(t_f=29\). Sending \(T\) directly from \(x=48\) to the matcher without padding already requires \(t_f\le32\). This also excludes a detector path from \(T\) held at \(x=48\) through the analyzer's end at tick 45.

The following support assignments attain the bound. Assume separate coherent rails carry the marked systems and retain their chosen bases.

| Support | Site \(x\) | Ticks |
| --- | ---: | ---: |
| Joint source | 16 | \([-60,-59]\) |
| Delivery of \(T\) | 48 | \([-26,-25]\) |
| Delivery of \(R\) | 24 | \([-42,-41]\) |
| Coherent release of \(S,T,R\) | 16, 48, 24 respectively | \([28,29]\) |
| Receiver analyzer | 32 | \([44,45]\) |
| Single detector | 32 | \([46,47]\) |
| Matcher | 16 | \([64,65]\) |

The replay checks the routed support margins from source through delivery, storage at the accepted cut, release, detector and matcher. The \(S,T,R\) ingress margins to the detector are respectively one, one and nine ticks. The original two wing releases still have opposite null gaps 57 and one tick.

## Fixed preparation and readout

Prepare the normalized accepted-cut input \(\lvert0+\rangle_{AB}\otimes(2|000\rangle+|011\rangle+|101\rangle)_{STR}/\sqrt6\). The joint source and storage supply the \(STR\) factor. If the upstream singlet herald is retained, the stipulated local preparation supplies \(\lvert0+\rangle_{AB}\) in the calibrated frames by tick 7. The upstream acceptance mass \(16/25\) precedes this preparation's normalized trial.

Use the four accepted Bell records with inverse release-frame compensation and apply the specified coherent rotation only on the singlet branch. In separate trials from the same input ensemble, take the detector effects \(E_{AB}\otimes P_{SR}\) and \(E_{AB}\otimes P_{TR}\) with the unused spectator left idle. Here \(E_{AB}\) projects on \((18|01\rangle+|10\rangle)/\sqrt{325}\), and each \(P\) projects its named pair on \(\Phi^+\). The two reference fidelities are \(3/4\), and the joint singlet-and-detector probabilities are \(1587/10400\) and \(363/10400\). The simpler shared \(Z_A=+1\) event uses identity on all reference factors. [Shared site effect and reference bound](shared-observers.md)

The timing proof concerns the specified direct coherent ingress into one detector. The physical Chapter 39 path still needs regional embeddings, coherent delivery and storage, preparation, and suitable gates and effects inside these supports. A distributed readout would require its own support and record analysis.

## Replay

From this directory run the following with Bash and Python 3.10 or later and assertions enabled.

~~~sh
set -o pipefail
python3 -IBS verify_detector_placement.py | cmp - detector-placement.replay.json
~~~

The verifier replays the accepted observer result, computes the null-coordinate placement interval, checks the attaining and failing release times and every listed route margin, and recomputes the two detector probabilities. [Verifier](verify_detector_placement.py) · [Exact results](detector-placement.replay.json)
