# Exact selected-parent SOS hierarchy: n=6,7,8,12

This directory contains exact rational-field certificates for the level-four lower bound of the literal triple hierarchy, matching the analytic upper for all t>=4. Physical universal minima at n=8 and n=12 follow by combining the new lower bound with the credited Designolle–Farkas Theorem 7 real-Hadamard–Clifford witnesses. No physical equality is claimed for n=6,7. Exact contact spans yield the reducing-block rigidity theorem (at n=5,6,7 conditional on attaining the hierarchy value), not another independent conjecture.

The four compressed payloads are deterministic gzip of the exact raw JSON files. Their raw SHA256 fingerprints are in RAW-SHA256SUMS. The current ordered C++17 verifier counts actual signed coefficient products via exact integer aggregation, with Python Fraction field operations and rigorous outward interval Schur pivots. No SDP optimizer or external Python package is required. For each certificate:
```sh
sha256sum -c SHA256SUMS
python verify-prior-3um-witness.py
for n in 6 7 8 12; do
    gzip -dc certificate-n$n.json.gz > certificate-n$n.json
done
sha256sum -c RAW-SHA256SUMS
for n in 6 7 8 12; do
    python verify-general-fast.py certificate-n$n.json
    python verify-general-contact.py certificate-n$n.json
done
```

Verified ordered product counts are 18,563,570; 83,520,524; 197,181,696; and 3,000,250,624 respectively. Each has 321 parent words and 2,798 retained-word orbit identities; all five interval Gram lower pivots are positive. The n=6 standard-library verifier also passed. The credited n=8,12 witnesses independently pass exact integer Hadamard/Clifford replay; dimensions 64 and 384. See the companion source-theories proof and separate equality-rigidity proof for all scope boundaries.
