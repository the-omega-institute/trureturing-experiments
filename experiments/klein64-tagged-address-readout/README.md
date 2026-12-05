# Zero-error readout of 64 ordered addresses

For the sixteen-qubit spin-sector bound, run `python3 experiments/klein64-tagged-address-readout/singlet_bound.py` with SymPy. Two independent eight-qubit readers reach 25/39204 on each address. The program certifies a strict upper bound of 1120/1770093 when all reports come from total spin zero. It constructs both the reciprocal frame and its Casimir projectors in rational coordinates and verifies the dual witness by exact trace inequalities. [Proof of the spin-one requirement](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436608559)

Each of two cube vertices supplies seven identical signal qubits. All signals and a fourteen-qubit reference undergo one common unknown rotation. The reader sees the preparation label and can abstain. This experiment calculates the sharp probability guaranteed to every ordered address with zero wrong reports. [Model and proof](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436430289)

From the repository root run

```sh
python3 experiments/klein64-tagged-address-readout/verify.py
```

The standard-library program drops one linear factor from the cube octic for each component of the ordered pair. On their product it applies the eight Lagrange projectors in the total-spin Casimir. It checks each eigenvector equation, each squared projection norm and the sum of the rational probabilities. Exchange of the signal registers has opposite signs on odd and even spins. Their two measurement budgets give a branch rate for each distance class.

The cube has 8 identical, 12 adjacent, 12 face-diagonal and 4 opposite unordered pairs. The program combines the reciprocals of the four branch rates with these multiplicities. Rational intervals for every square root certify the reported 40 decimal places of the overall probability. Its decimal expansion begins with 0.0002886053736436839282762103478326344739.
