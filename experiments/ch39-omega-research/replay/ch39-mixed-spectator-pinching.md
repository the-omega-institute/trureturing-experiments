# Two retained cells with a mixed spectator

Fix the three cells \(S_1,S_2,A\). Prepare the last cell \(A\) in \(I_2/2\), independently of the two-qubit input \(X\). The readout retains \(S_1,S_2\). A computational-basis-controlled interaction realizes two distinct exact pinching strengths with this same preparation and readout.

Write \(V(q)=aI+i(bX_{\mathrm P}+cY_{\mathrm P}+dZ_{\mathrm P})\) for \(q=(a,b,c,d)\). For unit \(q\) this matrix is in \(SU(2)\) and \(\operatorname{Tr}(V(q_i)V(q_j)^\dagger)/2=q_i\cdot q_j\). Use the four rows of \(Q=uI_4+(v-u)J_4/4\) for the four control labels. Here \(J_4\) is the all-ones matrix and \(3u^2+v^2=4\). The row Gram is
\[
QQ^\mathsf T=\eta I_4+(1-\eta)J_4,\qquad \eta=u^2.
\]
A matrix unit \(E_{ij}\) picks up the factor \(\operatorname{Tr}(V(q_i)V(q_j)^\dagger)/2\) after the spectator trace. This gives the stated channel on the full retained matrix algebra. By linearity the same matrix-unit identity applies with an independent reference.

| \(u,v\) | \(\eta\) | Off-diagonal multiplier | Balanced projection probability |
| --- | --- | --- | --- |
| \(3/7,13/7\) | \(9/49\) | \(40/49\) | \(89/98\) |
| \(5/7,11/7\) | \(25/49\) | \(24/49\) | \(73/98\) |

The balanced preparation and probe each use \((|00\rangle+|01\rangle)/\sqrt2\). The only change is the specified control interaction. The mixed spectator remains \(I_2/2\) in its marginal. Applying the inverse interaction on the full output recovers the input.

On the four retained levels, the channel has Choi rank four for 0 < η ≤ 1. At η = 0 the channel is the identity and has Choi rank one. The balanced output state has rank two in both displayed cases. A product spectator of dimension \(m\) and rank \(r\) supplies at most \(mr\) Kraus operators, one for each supported input label and output label of the spectator. A qubit spectator therefore needs rank two for this channel. Pinching on the full eight-level input has Choi rank eight and requires an additional resource. [Choi rank formalization](https://github.com/the-omega-institute/trureturing/issues/43964)

Run `python3 -IBS experiments/ch39-omega-research/replay/ch39-mixed-spectator-pinching.py` from the repository root. The replay verifies the conditional blocks and the whole circuit, all sixteen matrix units for each strength, the spectator marginal and the balanced readout. See the [chapter's selection-law witnesses](ch39-selection-law-witnesses.md).

The replay follows the mixed-spectator Gram construction and the independently contributed matrix-unit calculation for [Q1 of the chapter's model-selection issue](https://github.com/the-omega-institute/trureturing-books/issues/10341#issuecomment-7674748388).
