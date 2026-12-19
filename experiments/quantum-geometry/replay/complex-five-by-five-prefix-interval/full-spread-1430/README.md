# Strict 14.30 bound for the complex five-mode Gram

Let G be a positive semidefinite Hermitian operator on the complex five-by-five tensor product. Assume its expectation on every unit complex product vector is at most one. The maximum sum of its five largest eigenvalues lies in [12, 14.30). The exact maximum remains open. This is a statement about the raw Gram model with variable trace.

Run the exact replay from this directory with standard-library Python.

~~~sh
python3 -IBS replay_1430.py
~~~

The command evaluates 198 closed rational panels covering the full physical spread interval [0, 14/25]. It checks that consecutive endpoints agree, recomputes both marked branch roots, checks the phase floors used by the terminal estimates, and emits a deterministic JSON receipt. The common strict latitude-budget excess is greater than 1/2,000,000. [Panel schedule](panels.exact.json) · [Proof](proof.md)

| Part | Closed spread interval | Panels |
| --- | --- | ---: |
| Lower | [0, 7/25] | 118 |
| East comparison | [7/25, 31/100] | 11 |
| Middle trace exchange | [31/100, 339/1000] | 24 |
| Upper | [339/1000, 14/25] | 45 |

The replay loads the adjacent 14.31 and 14.32 solvers at the byte hashes recorded in the comparison modules. The new comparisons use the same Chern crossing, latitude budget, and finite witness moment law. [14.31 proof](../full-spread-1431/proof.md) · [Original full-spread reduction](../full-spread.md)
