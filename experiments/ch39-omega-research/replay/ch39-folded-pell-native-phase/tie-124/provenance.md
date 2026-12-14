# Certificate sources

The phase replay target is the #3807 squash commit `b9397cfe95b7e98fa2e634862763bf58c4253e15`. The port checks its replay and inputs by SHA-256. The landed loader verifies the recurrence and DFA. The port also checks the landed fixed-retention chart and exact-tag closure documents. The prior ledger is reconstructed from the original byte-for-byte R536 receipt and checked against the byte-for-byte R546 phase audit. R547 supplies the inclusive weak-hit reduction and outward dyadic window. The endpoint input preserves that outward window and the exact R529 tight-gap window rows, with hashes for both source receipts.

| Audited source | SHA-256 |
|---|---|
| R536 `native-root-phase-matching/phase-word-receipt.json` | `17ab08de9ebce4ba1d001b6dd07b61429789d72be02d27fc9cf58aa0b7f5751e` |
| R546 `phase-124-next-classes/audit-data.json` | `0402cec2fdbc9eccd009ac22435db5f6c39d60c6d9405b32faf76d7502f9967a` |
| R547 `depth119-to-122-endpoint/endpoint-data.json` | `7c8937dc2f3df2acef8ea6678dc950e057eed5ab77b8e56a883899f738d35d27` |
| R529 `tight-gap.json` in the R546 independent audit | `839827be782fb9acca00b8fcda316b52470c9fee778b5cf10eccbbb721eba23c` |
| R548 `depth124-equality-next/replay_depth124.py` | `7aacb60c542ae23935ea540db21742f65f29d776b4d7e5dee525bf5d57772286` |
| R548 `depth124-equality-next/depth124-receipt.json` | `02e210ddc7193083316ff305e567f2644f8d8086208e71cca49e3317e88ca338` |
| R549 `depth124-tie-new-cells/verify_depth124.py` | `3da357862d6c56501a944e7255ce84041bff0735f63219883b458409a6562a5a` |
| R549 `depth124-tie-new-cells/depth124-audit.json` | `5b7061a44b7d455b5dde995bc84b7179e11c6d3b7d29b8456ea643ae012e55be` |

The port recomputes all 16 full-suffix probes and the restricted (2322) probe using the audited R542 integer-grid and secant routines, the R543 enclosures, and the R544 matched score pullback. It requires the literal R529 inlet cut in each orientation pair. The R548 replay reproduces the source signs and includes an older coarse-screen hull for the witness. This port computes the direct rooted witness and leaves the older coarse-screen diagnostic in the R548 archive. The R549 replay independently checks the root-0 census and the signs from R548. The port reproduces that census and all signed entries, including both endpoints of each matched-difference interval.

[Matched arithmetic](matched.py) · [Endpoint window input](endpoint-window.json)
