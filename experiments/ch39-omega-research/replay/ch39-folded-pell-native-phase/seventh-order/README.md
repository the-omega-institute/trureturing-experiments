# Exact replay of the seventh-order Pell deficit

Run both commands in this directory with Python 3.11 or newer.

~~~sh
python3 -IBS check_radial.py
python3 -IBS check_native.py
~~~

The standard-library checkers use rational arithmetic. They run from the Chapter 39 download archive with the sibling phase-envelope model and require no checkout, package installation or network access.

- The series checker prints all twelve five-row and twelve six-row cases. The sextic minimum is \(15985/65536\), the first positive sextic gap is \(48/65536\), and the seventh-order minimum is \(8147/32768\).
- The native checker prints the exact address-block products and pulled-back row checks, including the positive-reader tail ending in \(001021\). It checks reserve correlations and the limiting reserve span \(35/256\) against the coarse step \(1/8\).
- The proof gives the depth-uniform transfer from pure reference suffixes and the phase-uniform finite construction, including the hypotheses inherited from earlier work. [Proof](PROOF.md)

The radial checker is the original R586 uniform lower checker. The native checker adapts the exact part of the R586 finite-witness review. The bundled gate and frame table comes unchanged from the experiment owner's Pell phase-envelope replay and matches the pinned trureturing model. [Experiment model input](https://github.com/the-omega-institute/trureturing-experiments/blob/072ed503d23e62a19b6630453829b5fcb900f7c5/experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/phase-envelope/model.json)

The exact replay checks local coefficients and the finite catalogue of native block identities. The written proof supplies the uniform remainders and the construction for arbitrary sufficiently small real \(\eta>0\).
