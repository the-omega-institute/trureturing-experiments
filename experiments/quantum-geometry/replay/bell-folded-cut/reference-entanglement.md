# A three-register entanglement test from the folded detector contrast

Use the compensated Bell analyzer and the two reference-pair detectors of the calibrated finite model. Fix \(AB=\lvert0+\rangle\). Both charts use the same density matrix \(\rho\) on \(STR\) and the same upstream acceptance rule. Compare the joint event consisting of the \(\Psi^+\) label and a click. The probability difference per accepted trial is
\[
g(\rho)=\frac{361}{2600}\operatorname{Tr}(D\rho),\qquad
D=P_{SR}\otimes I_T-I_S\otimes P_{TR}.
\]
Here \(P\) is the projector onto \(\Phi^+\) in the named pair. The coefficient includes the \(\Psi^+\) label probability \(1/4\) as well as the overlap of its output with the calibrated \(AB\) effect. [Detector calibration](detector-calibration.md)

A biseparable three-register state is a convex mixture of pure states product across \(S\mid TR\), \(T\mid SR\), or \(R\mid ST\). The following bounds are sharp.

| Allowed state on \(STR\) | Maximum of \(\left|\operatorname{Tr}(D\rho)\right|\) |
| --- | ---: |
| Fully separable | \(1/2\) |
| Biseparable | \((1+\sqrt5)/4\) |
| Arbitrary density matrix | \(\sqrt3/2\) |

For a fully product state the expectation of either pair projector is in \([0,1/2]\), by the equal Schmidt coefficients of \(\Phi^+\). Convexity extends the bound to mixtures. The preparation \(\lvert011\rangle\) attains it in absolute value.

For a fixed singleton, \(D\) is invariant under \(U_S\otimes U_T\otimes\overline U_R\). Use this symmetry to take the singleton to \(\lvert0\rangle\) while allowing the other pair arbitrary states. For \(T=0\), the compression of \(D\) to the remaining \(SR\) pair has block
\[
\begin{pmatrix}0&1/2\\1/2&1/2\end{pmatrix}
\]
on \(\lvert00\rangle,\lvert11\rangle\). The remaining diagonal entries are \(0,-1/2\). The larger eigenvalue of the block is \((1+\sqrt5)/4\), attained by a state proportional to \(\lvert00\rangle+((1+\sqrt5)/2)\lvert11\rangle\) on \(SR\). Exchanging \(S,T\) reverses \(D\), giving the other spectator cut. For \(R=0\) the compression to \(ST\) is diagonal with entries \(0,1/2,-1/2,0\). The greatest of the three cut bounds applies to the convex mixture. [Multipartite witness terminology](https://arxiv.org/abs/quant-ph/0309043)

On the full space, the exact identities \(D^3=3D/4\), \(\operatorname{Tr}D=0\) and \(\operatorname{Tr}D^2=3\) give eigenvalues \(\pm\sqrt3/2\) with multiplicity two each, and zero with multiplicity four. Either nonzero eigenspace attains the last bound in the table.

Two rational-amplitude preparations give exact positive contrasts above the biseparable limit.

| Preparation on \(STR\) | \(SR\) fidelity | \(TR\) fidelity | Joint probability difference |
| --- | ---: | ---: | ---: |
| \((2\lvert000\rangle-\lvert011\rangle+2\lvert101\rangle)/3\) | \(8/9\) | \(1/18\) | \(361/3120\) |
| \((6\lvert000\rangle-2\lvert011\rangle+9\lvert101\rangle)/11\) | \(225/242\) | \(8/121\) | \(6859/57200\) |

Thus an absolute joint difference above \(361(1+\sqrt5)/10400\) certifies genuine \(STR\) entanglement in this calibrated model. The inference uses a common preparation, the prescribed two effects, aligned trial identifiers and setting-independent acceptance. Detector controls must stay fixed across preparations within each chart. If a preparation or chart tag controls the \(AB\) effect, a separate classical choice of scale can reproduce the joint law. A physical application still needs the regional realization of \(S,T,R\), their coherent delivery and the promised detector controls. [Finite placement](detector-placement.md)

## Replay

Run in this directory with Bash and Python 3.10 or later.

~~~sh
set -o pipefail
python3 -IBS verify_reference_entanglement.py | cmp - reference-entanglement.replay.json
~~~

The verifier replays the calibration, constructs the two lifted projectors, checks the full matrix identities and the three compressed matrices, and evaluates the two rational preparations. [Verifier](verify_reference_entanglement.py) · [Exact transcript](reference-entanglement.replay.json)
