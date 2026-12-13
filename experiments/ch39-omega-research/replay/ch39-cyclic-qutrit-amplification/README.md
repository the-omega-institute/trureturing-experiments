# Cyclic Pauli amplification on a signed line

The four-dimensional system consists of two qubits. For \(A_a=\sigma_a\otimes I\), \(B_b=I\otimes\sigma_b\), and the cyclic matrix \(P\) with nonzero entries \(P_{XY}=P_{YZ}=P_{ZX}=1\), the model is
\[
 \Lambda_t(M)=\frac{\operatorname{tr}M}{4}I_4
   -\frac{t}{4}\sum_{a,b}P_{ab}[A_a,[B_b,M]],\qquad t\in\mathbb R.
\]
Dimension \(k\) asks whether \(\mathrm{id}_k\otimes\Lambda_t\) preserves the positive semidefinite cone. The Choi matrix uses a normalized maximally entangled vector. The uncompressed Choi condition is complete positivity, since the system dimension is four.

| Reference dimension | Closed positivity interval | Source |
| --- | --- | --- |
| 2 | \([(3-\sqrt{13})/4,(5-\sqrt{17})/4]\) | [Frozen nonnegative ray](https://github.com/the-omega-institute/trureturing/pull/43902) and [signed formalization](https://github.com/the-omega-institute/trureturing/issues/43911) |
| 3 | \([(\sqrt2-2)/4,(7-\sqrt{33})/8]\) | [Positive-ray mathematical proof](positive-ray.md) and [negative-ray mathematical proof](negative-ray.md) |
| 4 | \([-1/(4\sqrt3),1/(4\sqrt3)]\) | [Exact uncompressed Choi calculation](replay.py) |

The qutrit proofs are written mathematics. They use the frozen Choi-to-amplification criterion and obtain the lower bounds on every rank-at-most-three complex test. The replay checks the uncompressed characteristic polynomial, exact algebraic comparisons and the fixtures below. Lean verification of the two qutrit bounds is tracked upstream. [Formalization #43916](https://github.com/the-omega-institute/trureturing/issues/43916)

## Minimum reference dimension witnesses

Let \(s=(|01\rangle-|10\rangle)/\sqrt2\), \(e_j=(\sigma_j\otimes I)s\), and \(G=Q\otimes I\) with \(Q=(I+\mathrm i(X+Y+Z))/2\). Each row uses the same unit vector for the positive pure input and for testing the amplified output. The columns listed are its \(4\times3\) reshaping in the standard reference basis.

| Scale | Three columns | Normalized Choi pairing on the corresponding rank-three unit test | Amplified output expectation |
| --- | --- | --- | --- |
| \(1/5\) | \((Ge_X,Ge_Y,Ge_Z)/\sqrt3\) | \(-1/80\) | \(-1/60\) |
| \(-3/20\) | \((2Gs,G|00\rangle,Ge_Z)/\sqrt6\) | \(-1/960\) | \(-1/480\) |

The replay verifies the rank, normalization, and exact equality between the Choi and amplified-output evaluations after the factor of four and the test's Frobenius norm are included. Both scales are strictly inside the signed qubit interval, so the qubit theorem supplies minimality once its signed form is available. These are witnesses for the specified linear map under the calibrated model.

Run from this directory with Python 3 and SymPy 1.14.0.

    python3 -IBS replay.py

The [positive-ray stability estimate](positive-stability.md) gives a squared Frobenius distance bound to the rank-three minimizing orbit and checks exact tests with varying complex right support.

The [sharp-rate supplement](positive-stability-sharp.md) gives the uniform
constant \(1792\) and proves that the square-root rate in the normalized
excess is sharp at each fixed positive scale. The same page gives the exact
replay command for the two complex rank-three witness families.
