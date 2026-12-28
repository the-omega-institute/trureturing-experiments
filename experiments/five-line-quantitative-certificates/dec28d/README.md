# December 28, fourth research cycle: exact controls

Run `bash experiments/five-line-quantitative-certificates/dec28d/run-all.sh`. Uses only Node and Python standard libraries. The full paper derivations live in source-theories, not in the scripts; these finite checks do not replace the mathematical proofs.

| Line | Source PR | Replay and scope |
|---|---|---|
| DAG | [#1406](https://github.com/the-omega-institute/trureturing-source-theories/pull/1406) | 6176 exhaustive mask-family comparisons, 4760 random, 238 all-arity optima, 15 perfect cross-pair families and 129 missing-pair obstructions |
| WSS | [#1405](https://github.com/the-omega-institute/trureturing-source-theories/pull/1405) | 24 Bareiss determinant controls, 98 primary profiles, 28821 subgroup elements; exact local ramification arithmetic, not field-level formal proof |
| RT | [#1407](https://github.com/the-omega-institute/trureturing-source-theories/pull/1407) | 23 exact witness interval tests and 3741 stationary positive rational panels; printed decimals are orientation only, assertions use exact arithmetic |
| MUB | [#1408](https://github.com/the-omega-institute/trureturing-source-theories/pull/1408) | 4096 rational criticalization panels and 15 strict envelope bounds |
| CFMP | [#1409](https://github.com/the-omega-institute/trureturing-source-theories/pull/1409) | 16302 valid finite panels and exact three-tetrahedron edge/link calculation |

All five programs replayed successfully before archival. No unrestricted four-line conjecture settlement or world-first claim; the DAG result is a new complete observation family for independent edge increments, not arbitrary chord systems.
