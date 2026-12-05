# Zero-error readout of 64 ordered addresses

For the sixteen-qubit spin-sector bound, run `python3 experiments/klein64-tagged-address-readout/singlet_bound.py` with SymPy. Two independent eight-qubit readers reach 25/39204 on each address. The program certifies a strict upper bound of 1120/1770093 when all reports come from total spin zero. It constructs both the reciprocal frame and its Casimir projectors in rational coordinates and verifies the dual witness by exact trace inequalities. [Proof of the spin-one requirement](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436608559)

Each of two cube vertices supplies seven identical signal qubits. All signals and a fourteen-qubit reference undergo one common unknown rotation. The reader sees the preparation label and can abstain. This experiment calculates the sharp probability guaranteed to every ordered address with zero wrong reports. [Model and proof](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436430289)

From the repository root run

```sh
python3 experiments/klein64-tagged-address-readout/verify.py
```

The standard-library program drops one linear factor from the cube octic for each component of the ordered pair. On their product it applies the eight Lagrange projectors in the total-spin Casimir. It checks each eigenvector equation, each squared projection norm and the sum of the rational probabilities. Exchange of the signal registers has opposite signs on odd and even spins. Their two measurement budgets give a branch rate for each distance class.

The cube has 8 identical, 12 adjacent, 12 face-diagonal and 4 opposite unordered pairs. The program combines the reciprocals of the four branch rates with these multiplicities. Rational intervals for every square root certify the reported 40 decimal places of the overall probability. Its decimal expansion begins with 0.0002886053736436839282762103478326344739.

## Fifteen reference qubits with eight preparation labels

Each preparation label names one cube vertex. Its reader serves the fifteen ordered addresses incident to that vertex, counting its diagonal address once. Choosing the eight labels uniformly makes the success probability at least $19600/34448733$ for every address, with zero wrong reports. This certifies an achievable rate. The optimum at fifteen qubits remains open. [Construction and reference matrices](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436753196)

With Python 3, python-flint 0.8.0 and SymPy 1.14.0 installed, run

```sh
python3 experiments/klein64-tagged-address-readout/fifteen_core.py
```

The program builds the Clebsch–Gordan coefficients from exact SymPy values and encloses the resulting matrices in 192-bit complex Arb balls. It checks that all fifteen Schur pivots of $253I-H$ exceed $149/100$, where $H$ is the Gram matrix of the measurement-row preimages. Run with ordinary Python assertions enabled. The displayed decimal pivot is a rounded diagnostic. The interval comparisons inside the program certify positivity.

## Sixteen reference qubits and a specified omitted vertex

Run `python3 experiments/klein64-tagged-address-readout/omit_vertex.py` with the same SymPy and python-flint dependencies and ordinary Python assertions. For each cube vertex, at least one of the 49 ordered addresses avoiding it has spin-zero correct probability below $(280/369)^2/912$. The reader must still make zero wrong reports on all 64 inputs. The program constructs the reciprocal frame with one vertex omitted per endpoint and uses 384-bit real balls to enclose the scores of a feasible dual matrix. Together with the highest-spin factorization this forces any fixed reference attaining the independent readers’ product rate on every cell to have its spin-eight component on the line of the squared cube octic. [Proof and scope](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436990615)
