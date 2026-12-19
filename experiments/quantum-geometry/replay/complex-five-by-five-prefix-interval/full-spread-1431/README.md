# Strict 14.31 bound for the complex five-mode Gram

For a Hermitian positive semidefinite Gram on the complex five-by-five product space with unit complex product cap, the maximum sum of the five largest eigenvalues is strictly below `1431/100`. The six closed intervals cover `[0, 69/125]` in one fixed least-spread pencil. The minimum verified budget excess is at least `359921503897/1463256000000000000`. [Joined proof](proof.md) · [Exact receipt](bridge.exact.json)

Run from the bundle directory with standard-library Python.

~~~sh
python3 -IBS replay_1431.py
~~~

The command checks SHA-256 source and receipt pins, reruns all six intervals, checks the computed root of each central branch and the exact phase calculation for every eastern terminal floor, compares five receipts byte for byte, and emits the joined receipt on success. In a repository checkout the replay uses the adjacent 14.32 solver and its parent guards, with their byte hashes checked before use.

The landed #3652 full-spread guard and #3653 secant verifier are unmodified. The bundle uses the landed #3654 14.32 solver as the base for the 14.31 comparisons. The lower, extension and east adapters use that solver's completed subdivisions and terminal witness-floor checks. The archived R354 14.32 receipt is read only to preserve and verify the historical citation in the lower 14.31 receipt. [Source identities and digests](provenance.json)

| Rounds | Closed interval | Proof | Exact receipt |
| --- | --- | --- | --- |
| R355 low | `[0, 6183/25000]` | [Low](low/proof.md) | [Low](low/trial-1431-low.exact.json) |
| R356 extension | `[6183/25000, 13/50]` | [Low extension](low-extension/proof.md) | [Low extension](low-extension/extension.exact.json) |
| R357 combined | `[13/50, 1003/2500]` | [Joined](proof.md) · [Cubic witnesses](west-proof.md) | [Joined](bridge.exact.json) |
| R356 east | `[1003/2500, 462057/1000000]` | [East](east/proof.md) | [East](east/closure.exact.json) |
| R355 upper | `[462057/1000000, 243529/500000]` and `[243529/500000, 69/125]` | [Upper](upper/proof.md) | [Upper](upper/upper-1431.exact.json) |
