# Absolute calibration of the selected joint channel

Let \(A=ST\) have dimension four and let \(R\) be a qubit. Work in an
aligned output frame with one fixed completely positive trace-nonincreasing
selected operation \(\Phi\). In the reference test, prepare one full-rank
spectator density with least eigenvalue \(p_{\min}\) and measure the three
absolute wrong-sign weights on \(R\). Write \(\varepsilon_R\) for their
sum. Use all upstream-accepted trials in each assigned probe row
as the denominator. [Reference test](reference-full-support.md)

## Calibrating the spectator operation

For the spectator test, insert the mixed state \(I_R/2\) and ignore the
outgoing reference, giving the operation
\(\Theta(X)=\operatorname{Tr}_R\Phi(X\otimes I_R/2)\). Write
\(K_j=A_j\otimes I_R+D_j\), with each qubit block of \(D_j\) traceless.
The projected spectator map \(\Psi\) has Kraus operators \(A_j\).
The cross terms in \(\Theta\) vanish when taking the reference trace.
Thus
\[
\Theta(X)=\Psi(X)+\Delta(X),\qquad
\Delta(X)=\operatorname{Tr}_R\sum_jD_j(X\otimes I_R/2)D_j^*.
\]
The map \(\Delta\) is completely positive. Its diamond norm is the
operator norm of its success effect, bounded above by the trace of that
effect. This trace is \(\sum_j\|D_j\|_F^2/2\). The qubit-block
Frobenius estimate therefore gives
\[
\|\Delta\|_\diamond
\le \frac{(2+\sqrt2)\varepsilon_R}{2p_{\min}}.
\]
This compares the observed spectator map with the specific spectator
factor used in the reference test. [Qubit-block estimate](reference-transport.md)

Prepare each of the four computational spectator rays and the flat
spectator ray \(\lvert++\rangle\). Pair the selected output of \(\Theta\)
with the complement of the corresponding input ray. Write
\(\varepsilon_A\) for the sum of the five absolute wrong-sign weights.

In dimension four, sparse-probe coercivity with weight \(1/4\) bounds
the sum of squared Kraus residuals from scalar matrices by
\(9\varepsilon_A\). Orthogonal projection gives scalar Kraus operators
of a map \(\gamma\operatorname{id}_A\), with \(\gamma\le1\).
The norm of the difference of the two Kraus stacks is bounded by the
square root of the squared residual sum. Expanding their output
difference and tracing the Kraus register gives
\(\|\Theta-\gamma\operatorname{id}_A\|_\diamond\le6\sqrt{\varepsilon_A}\).
[Frozen sparse-probe estimate](https://github.com/the-omega-institute/trureturing/blob/dd4a3fcb55b9e5ceecff046e3e05198f78d6da36/Golden/Frozen/state/D5/S3/Quantum/QuantumChannels/SparseProbeCoercivity.lean.json)

The observed mean selection rate \(p_{\mathrm{obs}}\) on the four
computational inputs is the total squared Frobenius norm of the
spectator Kraus operators divided by four. Orthogonality of the scalar
projection gives \(0\le p_{\mathrm{obs}}-\gamma\le9\varepsilon_A/4\).
Combining these estimates with the reference test yields the
unhalved diamond bound
\[
\left\|\Phi-p_{\mathrm{obs}}\operatorname{id}_{A R}\right\|_\diamond
\le \min\left\{2,\;
 2\sqrt{3\varepsilon_R/p_{\min}}
 +\frac{(2+\sqrt2)\varepsilon_R}{2p_{\min}}
 +6\sqrt{\varepsilon_A}+\frac94\varepsilon_A\right\}.
\]
At zero error the entire selected branch is the identity multiplied
by the measured absolute rate, including on correlated inputs and with
an arbitrary passive reference.

## Exact finite controls

The reference filter with operator
\(I_{ST}\otimes(I_R/2+Z_R/4)\) gives \(\varepsilon_R=1/16\).
Its observed spectator operation has rate \(5/16\), and the projected
spectator factor has rate \(1/4\). The difference is a completely
positive scalar map of rate \(1/16\). Every spectator test gives zero
wrong-sign weight.

The spectator phase with operator \((3/5)Z_S\otimes I_{TR}\)
has rate \(9/25\) and passes all reference probes and all spectator
computational probes. The flat spectator probe gives wrong-sign
weight \(9/25\). With scalar operator \((3/5)I_{STR}\), all eight
probes pass at absolute rate \(9/25\).

The finite schedule supplies separate reference and pair trials. A
native experiment also needs the five spectator preparations and their
matching effects on the same fixed selected operation. [Finite readout schedule](exclusive-reference-slots.md)

## Replay

~~~sh
set -o pipefail
python3 -IBS verify_joint_reference_rate.py | cmp - joint-reference-rate.replay.json
~~~
