# The original application on the shared proof search

Given the ordered assumptions A → A and (A → A) → A, prove A, with A the atom numbered zero. The term is variable 1 applied to variable 0. The [fixed encodings](proofs/Application.lean) link three exact natural numbers, starting with 247804206491168184547999538510119737929423836.

| Object | Bit length |
| --- | ---: |
| Encoded goal with ordered assumptions | 148 |
| Input term frame for each source machine | 50 |
| Positive witness and term | 545 |
| Packed request to the six-state verifier | 790 |

[ActualPaths](proofs/ActualPaths.lean) joins the continuous segments of the original checker and normalizer on the actual tape from each loader. [SourceReceipt](proofs/SourceReceipt.lean) proves the terminal instructions and uses the complete tapes to recover the accepted type and normal form. Every earlier budget is exhausted. Thus no caller has to supply the previous acceptance result.

[FixedCost](proofs/FixedCost.lean) proves that the shared program delivers the same witness on its complete terminal tape. The original reader produces the same packed request and unpacks it before verification. The verifier accepts on its own terminal tape. The first stopping budgets and peak sizes obey the [shared cost bounds](../p4-shared-cost-47873/verification.md) for inputs below 2^148.

[SourceCost](proofs/SourceCost.lean) uses the two actual paths, the public tape accounting theorem and the first halt profile. Each continuing step scans and writes. The final read scans only. The attained peak includes all explicit cells on both sides, including blanks.

| Source machine | First stop and scans | Writes | Initial cells | Peak cells |
| --- | ---: | ---: | ---: | ---: |
| Checker | 133,425 | 133,424 | 50 | 111 |
| Normalizer | 103,493 | 103,492 | 57 | 62 |
| Sequential use of one tape | 236,918 | 236,916 | | 111 |

The inner budgets belong to the witness. The outer search and verifier have their own first budgets S and b. They take S+b scans and S+b−2 writes, with the maximum of their terminal sizes as the reused tape peak. The inner counts cannot be added again. The two outer budgets and terminal sizes here are symbolic. This experiment does not measure a full physical run of either outer machine, external transfers, independent reception or a negative branch.

## Rebuild

Verify the archive using `sha256sum -c SHA256SUMS`. Use the [shared search](../p4-shared-request-47868/verification.md) at e4d1b6fdfaa0f55b252efb8cd3b0c0786a8b066f and its [seven cost modules](../p4-shared-cost-47873/verification.md) at 6286efc89ed0d69570263c3878cb228ed7ee6093. Rebuild the 88 modules first and then the seven. Select one D5 root with the private-field goal codec and the matching Lean package roots. Check the [21 D5 fingerprints](original/object-pins.tsv).

The [ordered selection](original/selection.tsv) contains 170 sources from the [earlier application archive](../p4-elimination-positive-47868/verification.md) and 15 local sources. Verify each source digest before compilation. Copy the selected bytes from the indicated archive's `proofs/` folder, using this archive's folder for local entries. The [import list](original/imports.tsv) shows each direct source dependency. Use a fresh output directory first on the import path, followed by the seven and 88 previously built modules, then the pinned D5 and package objects. No object from the historical mixed-codec replay is needed. The source still uses private names from pinned modules.

The [toolchain](original/toolchain) ran with `--trust=0 -j1 -M4096` and a 75-second limit per module. The [185 compiler receipts](original/results.tsv) show zero exits and empty stderr, with 647.975 seconds summed and 24.280 seconds maximum. The first 184 checks produced the fixed application and the last check consumed those objects to prove the source counts. Those times are compiler measurements. The earlier source count attempt failed to reduce the successor branch of the read proof. The final proof reduces that branch before applying the induction hypothesis. The original failed diagnostic is retained with the task.

[P4](https://github.com/the-omega-institute/trureturing/issues/47868) · [R4](https://github.com/the-omega-institute/trureturing/issues/47873) · [R5](https://github.com/the-omega-institute/omega64mm0/issues/47)
