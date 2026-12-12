# Coherent output leakage on the matched Bell root

The four recorded Bell outcomes each have probability (1/4) in both instruments. On their common output, a specified binary effect has joint probabilities (529/2600) and (121/2600), a gap of (51/325). The calculation retains the reference qubit and all four records. The exact full trace norm is (102/325).

## Input and record alignment

Use the accepted composed-root Kraus operators. Set the two marked input qubits to (lvert 0+angle) and maximally entangle the chart spectator with an idle qubit (R). Permute the right chart from (BA) to (AB) and identify the two spectator bases. The common output has coordinates (AB,L,R), where (L) is the spectator in the specified basis. The kept subspace for each record is its Bell line times (L). At every record the input and output codes each have rank two before adjoining (R). The replay aligns all four named effects in these coordinates. [Accepted full-corner experiment](full-corner.md)

For the singlet record, replace the Kraus operator (K) by ((aI+bZ_A)K). Use ((a,b)=(12/13,5/13)) on the left and ((24/25,-7/25)) on the right. On the singlet and (Psi^+) plane these are coherent rotations after recording the label. The sum of all Kraus Gram operators is still the identity. The replay checks each full record effect against the accepted source.

## Exact output comparison

Both charts project the singlet record onto the same kept line. Their unconditional probabilities of leaving the kept subspace are (25/676) and (49/2500). The sum of the unnormalized compressed Choi differences in trace norm is (3672/105625). The active input is a rank-two maximally entangled probe, so its projected density difference has half that norm.

All full differences occur in the singlet record. Its difference has trace zero and is supported on the two-dimensional plane formed by the recorded Bell lines paired with the same spectator–reference Bell vector. The square of this difference on the plane is ((51/325)^2 I). Its positive spectral projector is the common event used above. Thus the comparison includes the off-diagonal output coherence across the kept and discarded subspaces.

The example assumes those specified coordinate identifications and a receiver with coherent access to the marked ports, spectator and reference. Realization of the Chapter 39 path instruments and regional embeddings remains open. [Exact output](approximate-corner.replay.json)

## Replay

Run from this directory using Python 3.11 with assertions enabled.

~~~sh
set -o pipefail
python3 -IBS verify_approximate_corner.py . | cmp - approximate-corner.replay.json
~~~

The replay checks three pinned sibling files, record alignment, normalization, exact input and output traces, and the two-dimensional squared difference. [Replay source](verify_approximate_corner.py)
