# Joint coverage for the pair click effect

Fix one Bell record and one pair-detector setting. Pull the actual click effect
back to the calibrated detector input space, where it is a positive contraction
$E$. The model prescribes a click projection $P$, with $Q=I-P$. For each
reachable control that should leave the pair readout unchanged, the target
projection includes the identity on that control.

The selected calibration inputs are unnormalized positive matrices $X_+$
and $X_-$. Suppose

$$
X_+ \succeq \lambda_+ P,\qquad X_- \succeq \lambda_- Q,\qquad
\lambda_\pm>0.
$$

One way to certify these floors is to prepare ensembles supported in the
respective eigenspaces and known to cover them. Use the absolute wrong
weights $e_+=\operatorname{Tr}[(I-E)X_+]$ and
$e_-=\operatorname{Tr}(EX_-)$. Any independent upstream selection
factor included in $X_\pm$ also rescales its floor.

The compressed positive operators $P(I-E)P$ and $QEQ$ are bounded by
their traces times the respective subspace identity. The trace pairing
with the calibration input gives

$$
P(I-E)P\preceq (e_+/\lambda_+)P,\qquad
QEQ\preceq (e_-/\lambda_-)Q.
$$

Since $E^2\preceq E$,

$$
(E-P)^2\preceq E-EP-PE+P=P(I-E)P+QEQ.
$$

Consequently,

$$
\lVert E-P\rVert_\infty \le \min(1,\sqrt{\max(e_+/\lambda_+,e_-/\lambda_-)}).
$$

Zero wrong weight on both calibrated inputs certifies $E=P$ on this
space. For any production input $Y\succeq0$ on the same space, multiply
the bound by $\operatorname{Tr}Y$ to bound the absolute click-weight
error. The transport calibration constrains the selected channel.
[Selected-channel calibration](joint-reference-rate.md)

## Finite folded chart example

Use detector input order $S,T,R,C$, with binary $T$ and a binary
reachable control $C$. Take $P$ to be the projection onto the
$\Phi^+$ line in $SR$ with both binary controls free. It has rank four
in dimension sixteen. The balanced tests $P/4$ and $Q/12$ have floors
$1/4$ and $1/12$.

Use the rays

$$
p_{tc}=\Phi^+_{SR}\otimes\lvert t,c\rangle_{TC}.
$$

The equal mixture of $p_{00}$ and $p_{11}$ has uniform separate $T$ and $C$
marginals and leaves $p_{01}$ uncovered. The projection
$E=P-\lvert p_{01}\rangle\langle p_{01}\rvert$ gives zero wrong weight
on that mixture and on $Q/12$. It gives a miss of $1/4$ on $P/4$.
For production $p_{01}$ the prescribed click has probability one and
this effect gives zero. In the finite product model, the $\Psi^+$ Bell
record and the positive $AB$ outcome have joint absolute mass
$361/2600$. The joint weight including the pair click changes from
$361/2600$ to zero on the omitted ray.
[Accepted AB model](approximate-corner.md)

Rotate just $p_{01}$ toward its orthogonal $\Phi^-$ partner by replacing
it with the normalized real combination of amplitudes $3/5,4/5$.
The balanced wrong weights are $4/25$ and $4/75$. The two-dimensional
difference squared is $16/25$ times the plane projection. The resulting
operator distance $4/5$ attains the bound.

The native apparatus needs the same fixed pair-detector effect on
calibration and production trials, a model-to-region identification for
the full admitted input space, and demonstrated joint preparation support
on both eigenspaces after selection. The two separate control marginals
alone admit the exact counterexample above.
[Finite routing and control schedule](exclusive-reference-slots.md)

## Replay

~~~sh
set -o pipefail
python3 -IBS verify_joint_effect_coverage.py | cmp - joint-effect-coverage.replay.json
~~~
