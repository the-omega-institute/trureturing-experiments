# Deterministic normalized-square conversion on a fixed finite promise

Take distinct fixed positive slopes \(c_i\), a known \(r\in(0,1)\), and one unknown slope \(t_i=c_i x\). The \(k\) input qubits are independent copies of the same state
\[
 \rho_i=\frac1{1+t_i^2}\begin{pmatrix}1&rt_i\\rt_i&t_i^2\end{pmatrix}.
\]
The device is trace preserving and gives \(\rho_i^2/\operatorname{tr}(\rho_i^2)\) exactly for every promise label. Both the promise and the copy supply are external inputs to the model. [Earlier postselected finite-promise problem](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7726432264)

- For measure-and-prepare devices, even with collective measurements, the minimum copy count has order \(x^{-2}\log(1/x)\). The output purity lets one extract a decision with \(O(x^2)\) error from any such device. An inverse confusion matrix applied to a sufficiently accurate decision gives a positive exact preparation. [General proof](PROOF.md)
- For two slopes \(c_1<c_2\), the leading coefficient is \(2/(b+I)\), where \(b=r^2(c_2-c_1)^2\) and \(I\) is the common Poisson divergence at the logarithmic mean of \((1-r^2)c_i^2\). The proof uses one common Schur block for the lower bound at varying \(x\) and the finite-sample Chernoff inequality for the upper bound. [Binary proof](BINARY.md)
- A coherent deterministic channel uses \(O(x^{-2})\) copies for any fixed finite promise. It purifies one block by a Schur decomposition and uses a measurement on a disjoint block to calibrate a small depolarization. The calibration keeps every outcome and exactly matches the target purity while preserving the eigenbasis. The unrestricted coherent optimal rate remains open. [Coherent channel and proof](coherent/PROOF.md)

## Replay

Run each command with Python 3 and assertions enabled.

~~~sh
python3 -EBS measure-prepare/replay.py
python3 -EBS binary/replay.py binary/inputs/replay-cases.json
python3 -EBS coherent/replay.py coherent/inputs.json
~~~

The first script checks exact preparation matrices for two and three slopes, including two rejected choices of copy count for the stated measurement and inversion. The second checks small Schur block identities, exact binary preparation and finite discrimination bounds. The third uses rationals to verify two- and three-slope exact coherent calibration. Each directory includes its recorded stdout, stderr and exit. The asymptotic quantifiers follow from the linked proofs.

The [three-label replay](three-label/README.md) gives an exact 37-copy channel for a fixed rational promise and an independent audit of its Gram and mixture certificates.

The [four-label certificate](four-label/README.md) gives the exact 76-copy threshold after adding slope 1/2 to the fixed three-label promise. Its strict certificates also give local stability of the threshold.
