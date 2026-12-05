# Zero-error readout of 64 ordered addresses

Each of two cube vertices supplies seven identical signal qubits. All signals and a fourteen-qubit reference undergo one common unknown rotation. The reader sees the preparation label and can abstain. This experiment calculates the sharp probability guaranteed to every ordered address with zero wrong reports. [Model and proof](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436430289)

From the repository root run

```sh
python3 experiments/klein64-tagged-address-readout/verify.py
```

The standard-library program drops one linear factor from the cube octic for each component of the ordered pair. On their product it applies the eight Lagrange projectors in the total-spin Casimir. It checks each eigenvector equation, each squared projection norm and the sum of the rational probabilities. Exchange of the signal registers has opposite signs on odd and even spins. Their two measurement budgets give a branch rate for each distance class.

The cube has 8 identical, 12 adjacent, 12 face-diagonal and 4 opposite unordered pairs. The program combines the reciprocals of the four branch rates with these multiplicities. Rational intervals for every square root certify the reported 40 decimal places of the overall probability. Its decimal expansion begins with 0.0002886053736436839282762103478326344739.
