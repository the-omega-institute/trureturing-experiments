# Scans and tape space for a single proof request

The [shared search](../p4-shared-request-47868/verification.md) prepares its formula table once. This proof measures that program and the verifier on the request read from its complete terminal tape. It serves [P4](https://github.com/the-omega-institute/trureturing/issues/47868), [R4](https://github.com/the-omega-institute/trureturing/issues/47873) and [R5](https://github.com/the-omega-institute/omega64mm0/issues/47).

```text
original goal and ordered assumptions → shared search → terminal tape s
  no positive witness → value 0 → no second stage
  positive witness → decode against this goal → pack and unpack r
       → original verifier on initial r → terminal tape v → acceptance
```

[SharedCosts](proofs/SharedCosts.lean) proves that each legal request has a unique count of scans, writes and peak cells. Let S be the search's first stopping budget and b the verifier's first stopping budget on the same request. Each machine reads its terminal instruction once and does no write on that read.

| Case | Scans | Writes | Peak on a reused tape |
| --- | ---: | ---: | --- |
| Missing positive witness | S | S−1 | s.size |
| Accepted positive witness | S+b | S+b−2 | max(s.size,v.size) |

The actual tally counts the moves and the explicit cells added at left edges or by implicit writes. Each terminal tape attains the peak of its own stage. The search result includes the ordered input in the proof code. The verifier's zero value denotes success only in conjunction with its own observation. A missing positive witness carries no countermodel.

[ResourceEnvelopeV2](proofs/ResourceEnvelopeV2.lean) compares all budgets on the table, circuit and aligned lane for the same verifier initial configuration. The search uses the corresponding three paths. The theorem `least_scans` gives the least common scan limit over all legal goal codes below 2^width. The theorem `least_peak` gives the least common bound on visible cells when the two stages use the tape sequentially. The maximizers may differ. Width zero has no legal inputs. The peak counts explicit cells, including explicit blanks. The bounds exclude the cost of the external transfer, reloading, and independent proof reception.

## Rebuild

Use the existing 88-module [selection](../p4-shared-request-47868/original/selection.tsv) from commit `e4d1b6fdfaa0f55b252efb8cd3b0c0786a8b066f`. Verify each archive with `sha256sum -c SHA256SUMS`. Follow the earlier [rebuild](../p4-shared-request-47868/verification.md), with the same private-field D5 donor and package pins. The [17 pinned D5 input objects](original/object-pins.tsv) include the original 16 and the tape accounting module. The 95 sources directly import 11 distinct D5 modules. [Selection](original/selection.tsv) gives the seven additional modules in order. Five share their sources with the [previous replay](../p4-original-request-replay-47868/verification.md). Use this archive’s ResourceEnvelopeV2 in place of the earlier version. SharedCosts is the new endpoint. Do not import the earlier cost objects.

Use a fresh object output directory first on the path, followed by the 88 rebuilt objects and the original external roots. The [toolchain](original/toolchain) used `--trust=0 -j1 -M4096` with 75 seconds per module. The [seven originals](original/results.tsv) all returned zero with empty stderr. Rebuilding these seven modules took 31.263 seconds in this run. These times measure proof checking. The results specify budgets and peaks by finite enumeration, without a numerical claim about all physical stops.
