# Reference transport and joint memory in the folded Bell model

The isolated tests use one fixed qubit branch and record its absolute weight. The joint test compares the same reference qubit \(R\) while it is correlated with distinct spectators \(S,T\). Both use the calibrated finite model. [Detector calibration](detector-calibration.md)

## Isolated transport

Undo the prescribed unitary in the output frame and write a Kraus operator \(K\) with rows \((a,b)\) and \((c,d)\). On inputs \(\lvert0\rangle,\lvert1\rangle,\lvert+\rangle\), read the matching \(Z,Z,X\) signs. The joint weights of the selected record and the opposite sign are
\[
e_0=|c|^2,\qquad e_1=|b|^2,\qquad e_+=|a+b-c-d|^2/4.
\]
Use all upstream-accepted trials of each preparation as its denominator and sum weights over the Kraus indices. Keep the complementary records.

For \(z=(a-d)/\sqrt2,\ s=(b-c)/\sqrt2,\ t=(b+c)/\sqrt2\), the squared Frobenius distance to the best scalar operator is \(|z|^2+|s|^2+|t|^2\). The sum of the three weights is \(|s|^2+|t|^2+|z+s|^2/2\). The \((z,s)\) block of this quadratic form has diagonal entries \(1/2,3/2\) and off-diagonal entries \(1/2\), giving smallest eigenvalue \(1-1/\sqrt2\). Therefore the squared distance is at most \((2+\sqrt2)(e_0+e_1+e_+)\). The same inequality holds after summing over Kraus indices. The frozen bound for arbitrary dimension gives a factor of \(5\) under these qubit inputs. [Frozen sparse-probe result](https://github.com/the-omega-institute/trureturing/blob/dd4a3fcb55b9e5ceecff046e3e05198f78d6da36/Golden/Frozen/state/D5/S3/Quantum/QuantumChannels/SparseProbeCoercivity.lean.json)

The selected operator \(K_q=\frac12\begin{pmatrix}1&-q\\q&-1\end{pmatrix}\) has effect eigenvalues \((1-q)^2/4,(1+q)^2/4\). For \(0<q<1\), the complementary operator \((I-K_q^\dagger K_q)^{1/2}\) completes the instrument. At \(q=\sqrt2-1\) the selected branch attains equality in the bound. The rational setting \(q=29/70\) gives the exact ratio \(11482/3363\), less than \(10^{-7}\) below the sharp value.

When all three opposite-sign weights vanish, every Kraus operator is scalar in the aligned frame. The branch is the prescribed unitary channel multiplied by one rate. The examples with rates \(9/25\) and \(16/25\) have the same perfect conditional signs and distinct absolute selected weights.

## Joint transport

On \(\lvert00\rangle_{ST}\), identity transport and \(CZ_{TR}\) both give every ideal \(R\)-only \(X,Z\) calibration sign and the same four Bell label rates. On \((\lvert010\rangle+\lvert111\rangle)/\sqrt2\) in \(STR\) order, the controlled phase flips the relative sign. The \(R\) marginal is \(I/2\) in both cases. The \(SR\) pair is \(\Phi^+\) with identity transport and \(\Phi^-\) after the controlled phase. The joint \(\Psi^+\)-and-\(SR\)-click weights are \(361/2600\) and zero.

A folded-geometry implementation needs to supply the single-qubit branch used in the calibration, the joint operation on the spectators and reference, and the actual regional readout controls. [Joint reference entanglement test](reference-entanglement.md)

## Replay

Run with Bash and Python 3.10 or later.

~~~sh
set -o pipefail
python3 -IBS verify_reference_transport.py | cmp - reference-transport.replay.json
~~~

The verifier reconstructs the signed probe records, the absolute scalar branch rates, and the joint controlled-phase calculation with exact rational arithmetic. [Verifier](verify_reference_transport.py) · [Exact transcript](reference-transport.replay.json)
