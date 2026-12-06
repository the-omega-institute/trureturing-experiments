# Zero-error readout of 64 ordered addresses

For the sixteen-qubit spin-sector bound, run `python3 experiments/klein64-tagged-address-readout/singlet_bound.py` with SymPy. Two independent eight-qubit readers reach 25/39204 on each address. The program certifies a strict upper bound of 1120/1770093 when all reports come from total spin zero. It constructs both the reciprocal frame and its Casimir projectors in rational coordinates and verifies the dual witness by exact trace inequalities. [Proof of the spin-one requirement](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436608559)

Each of two cube vertices supplies seven identical signal qubits. All signals and a fourteen-qubit reference undergo one common unknown rotation. The reader sees the preparation label and can abstain. This experiment calculates the sharp probability guaranteed to every ordered address with zero wrong reports. [Model and proof](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436430289)

From the repository root run

```sh
python3 experiments/klein64-tagged-address-readout/verify.py
```

The standard-library program drops one linear factor from the cube octic for each component of the ordered pair. On their product it applies the eight Lagrange projectors in the total-spin Casimir. It checks each eigenvector equation, each squared projection norm and the sum of the rational probabilities. Exchange of the signal registers has opposite signs on odd and even spins. Their two measurement budgets give a branch rate for each distance class.

The cube has 8 identical, 12 adjacent, 12 face-diagonal and 4 opposite unordered pairs. The program combines the reciprocals of the four branch rates with these multiplicities. Rational intervals for every square root certify the reported 40 decimal places of the overall probability. Its decimal expansion begins with 0.0002886053736436839282762103478326344739.

## The worst-cell rate with a fixed sixteen-qubit reference

With the same SymPy and python-flint dependencies, run `python3 experiments/klein64-tagged-address-readout/fixed_sixteen.py` with standard Python assertions. The optimal probability for an unambiguous correct report on the worst of the 64 ordered cells lies strictly between 0.002088671816 and 0.002088672059. The measurement receives a single fixed reference and seven cube signals at each endpoint under a common unknown rotation. [Physical reduction and proof](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7437084596)

The verifier rebuilds the normalized spinors and Clebsch–Gordan projections with 384-bit interval arithmetic. The adjacent JSON contains rational primal and dual witnesses. Each matrix lists the lower triangle in row order with the common denominator given by `scale`. The four splits are indexed by three times the squared single-qubit overlap, from zero to three. Strict Schur pivots verify twelve primal inequalities, dual positivity and the budget of each repeated reference block. The check requires no optimization software.

## Fifteen reference qubits with eight preparation labels

Each preparation label names one cube vertex. Its reader serves the fifteen ordered addresses incident to that vertex, counting its diagonal address once. Choosing the eight labels uniformly makes the success probability at least $19600/34448733$ for every address, with zero wrong reports. This construction gives an initial achievable rate. The eight-label and unrestricted-label certificates below give sharper bounds on the two optima. [Construction and reference matrices](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436753196)

With Python 3, python-flint 0.8.0 and SymPy 1.14.0 installed, run

```sh
python3 experiments/klein64-tagged-address-readout/fifteen_core.py
```

The program builds the Clebsch–Gordan coefficients from exact SymPy values and encloses the resulting matrices in 192-bit complex Arb balls. It checks that all fifteen Schur pivots of $253I-H$ exceed $149/100$, where $H$ is the Gram matrix of the measurement-row preimages. Run with ordinary Python assertions enabled. The displayed decimal pivot is a rounded diagnostic. The interval comparisons inside the program certify positivity.

## Sixteen reference qubits and a specified omitted vertex

Run `python3 experiments/klein64-tagged-address-readout/omit_vertex.py` with the same SymPy and python-flint dependencies and ordinary Python assertions. For each cube vertex, at least one of the 49 ordered addresses avoiding it has spin-zero correct probability below $(280/369)^2/912$. The reader must still make zero wrong reports on all 64 inputs. The program constructs the reciprocal frame with one vertex omitted per endpoint and uses 384-bit real balls to enclose the scores of a feasible dual matrix. Together with the highest-spin factorization this forces any fixed reference attaining the independent readers’ product rate on every cell to have its spin-eight component on the line of the squared cube octic. [Proof and scope](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7436990615)

With exactly the minimum eight visible labels, the optimal worst-cell probability lies strictly between 0.000720338408 and 0.000720338484. Run `python3 experiments/klein64-tagged-address-readout/eight_labels.py` with standard assertions and the same dependencies as above. The verifier checks a uniform eight-core measurement and its matching semidefinite upper bound. It also rules out an isolated label by giving its diagonal report for free and bounding the seven remaining cores. The integer data in `eight_label_witness.json` store lower triangles in row order, with separate real and imaginary lists for the isolated-core dual matrices. The two scales in the file specify the denominators. [Proof for exactly eight labels](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7437586647)

With any finite visible label set, the strict bounds are 0.000722602177 and 0.000722602254. Run `python3 experiments/klein64-tagged-address-readout/all_labels.py`. The lower bound uses eight labels for incident cells and eight for repeated endpoints. The upper bound covers every pure or mixed branch. In particular, a branch dedicated to one off-diagonal unordered pair has a free output spinor. The verifier bounds its cost uniformly by a positive two-by-two matrix comparison in each distance class. The rational primal and dual data in `all_label_witness.json` and the exact diagonal spin moments suffice to replay both bounds. [Proof for arbitrary label counts](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7437715264)

The unrestricted-label verifier also checks three one-percent increases in single distance-class demand. Their feasible costs bound every supporting price of the exact star-and-diagonal optimization below the cost of a branch dedicated to an off-diagonal pair. Thus at most sixteen visible labels attain the true unrestricted optimum, and nine labels already suffice to improve strictly on the best eight-label rate. [Finite reduction and ninth-label construction](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7437838873)

The two omitted-role certificates at the end of the same verifier also prove necessity. Dropping one incident-edge core or one dedicated repeated-endpoint label raises the minimum cost above the sixteen-label construction, even after relaxing the remaining label counts. The sharp counts are eight labels for positive worst-cell success, nine for a strict gain over eight and exactly sixteen for the unrestricted optimum. [Necessity and mixed-state argument](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7437920484)

With at most fifteen labels the optimum lies strictly between 0.000722318428 and 0.000722475552. The last check in `all_labels.py` measures the cost of losing the sixteenth label. With a dedicated diagonal missing, it allows single-pair preparations on every edge. With any star missing, a mixture of the omission certificate and the unrestricted charges permits dedicated pairs on every edge. Its total cost exceeds 803.35, whereas eight stars achieve cost below 799.34. Thus every reader matching the eight-label rate needs a multi-cell preparation centred at each of the eight vertices, even with arbitrarily many visible labels. The attainable construction upgrades seven of the eight stars with one dedicated diagonal each.
