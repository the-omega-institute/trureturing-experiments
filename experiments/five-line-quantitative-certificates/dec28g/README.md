# Five-line exact mathematical certificates (28 Dec, evening cycle)

Independent and author exact replays accompany the five written contributions:
- CFMP source PR #1422: normalized inverse determinant and local/global rank profiles.
- RT source PR #1420: physical dual obstructions, exact PPT separation.
- WSS source PR #1421: benign finite signed harmonic moments, Bernoulli and p-adic corrections; no prime search or cryptanalysis.
- MUB source PR #1424: strict exact interval and diagonal polynomial obstruction, not unrestricted MUB6.
- DAG source PR #1423: arbitrary face-menu anchored transforms, signed negativity, multitheta parity intervals, bipartite lifted decision, and actual cycle observation distance.

Run `sh run-all.sh` in this directory with Python 3, SymPy (only the diagonal exact polynomial replay), and Node.js. All comparisons of scientific certificates use exact Fraction/BigInt or symbolic rational polynomial arithmetic. The programs supplement the written proofs and do not by themselves establish unrestricted conjectures or native Lean coverage. The printed decimal for the MUB interval is for display only; the assertion uses rational endpoints.
