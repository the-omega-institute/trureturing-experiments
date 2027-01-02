# A single table read for proof search

This replay serves [P4](https://github.com/the-omega-institute/trureturing/issues/47868) and [R4](https://github.com/the-omega-institute/trureturing/issues/47873). The fixed program takes only the original encoded goal and its ordered context. A previous implementation built the same table repeatedly, including separate walks for the formula count. The revised request preparation computes the table once and passes it to the trace and context calculations.

```text
original goal → ordered fields → formula table → count and context mask
                    ↓                 ↓               ↓
               ordered Γ        discovery trace   projected Γ
                    ↓                 ↓               ↓
              original input ← proof reconstruction → certificate
                                        ↓
               missing positive witness → zero
                   positive certificate → N3 request → full result
```

[RequestRootV2](proofs/RequestRootV2.lean) proves the exact integer passed to the proof endpoint, including the original order of assumptions, the root key and the discovery queue. [TraceDriverV3](proofs/TraceDriverV3.lean) consumes the shared table and count. It uses the marks from the previous round to discover new entries. Search still scans states for both the bitmap and the queue. The proof endpoint also performs two root lookups. These costs remain in the program.

[PublicProduction](proofs/PublicProduction.lean) connects a valid encoded goal to the unique result of the public extractor. A missing witness yields zero. On success the result decodes against the original context and packs into the original verifier request. [PositiveMachineV3](proofs/PositiveMachineV3.lean) supplies the complete first-stop tape, the same acceptance result from the table, circuit and aligned runner, and the original acceptance observation. [SearchTotal](proofs/SearchTotal.lean) gives totality on valid inputs and the exhaustion and peak bounds. The public request configuration supplies the aligned verifier's tape. Proofs still use private implementation details in the pinned D5 inputs.

## Scope and measured change

The [syntax counter](proofs/ProgramSize.lean) counts constructor occurrences, including repeated subtrees. The first revision unified the two parsers. Its table reader grew from 4,883 to 17,747 occurrences. Three uses of the changed reader raised the complete program count by 38,592. Sharing the preparatory packet then removed 193,876 occurrences.

| Fixed search | Constructor occurrences | Edge depth | Binary edge depth |
| --- | ---: | ---: | ---: |
| Prior request replay | 46,440,321 | 164 | 164 |
| Unified reader | 46,478,913 | 164 | 164 |
| Shared packet | 46,285,037 | 164 | 164 |

These are syntax counts. The first-stop fuel, complete search tape, peak cells and deployment cost are specific to each program. The [old fixed request](https://github.com/the-omega-institute/trureturing-experiments/blob/0ccdeb873441c2c37027f3d6bd7dd038dd126a4e/experiments/quantum-geometry/archives/p4-elimination-positive-47868/verification.md) and [previous joint resource bounds](https://github.com/the-omega-institute/trureturing-experiments/blob/863eea73cee8524e4b9d19556269cab12427e17f/experiments/quantum-geometry/archives/p4-original-request-replay-47868/verification.md) retain their own program identities. This experiment covers valid requests and the absence of a positive witness. A separate negative certificate, a complete physical execution record and independent receipt are still required.

## Rebuild

Verify this directory with `sha256sum -c SHA256SUMS`. Use the two previous archives at commit `863eea73cee8524e4b9d19556269cab12427e17f`. [Source selection](original/selection.tsv) gives each module, its archive and source SHA-256. The 25 local modules are in `proofs/`. Read the other 45 and 18 modules from the indicated sibling archive's `proofs/` directory. Copy the selected bytes to a fresh source directory and check each hash in order.

Use the private-field D5 object root and Lean package directories. [Input fingerprints](original/object-pins.tsv) identify the 15 objects from the earlier fixed application archive and the directly imported six-state acceptance module. All 16 fingerprints match the pinned objects. Use a fresh object output directory first on the import path. No historical object directory or second field codec is needed. Compile each of the 88 sources in the order given by the selection table. Write each module to the fresh output directory before compiling the next. The first 86 sources are the full local import closure of SearchTotal. The remaining two give an independent consumer of the public interface and the syntax measurement.

The [actual compiler](original/toolchain) used `--trust=0 -j1 -M4096` and a 75-second cap per source. [Result hashes and times](original/results.tsv) and the individual output, error and exit records correspond to this build. The first setup attempt stopped before compilation due to a relative path error. The corrected attempt used the same source bytes and the same D5 inputs. All 88 compiler exits were zero and all stderr streams were empty. Compilation took 224.792 seconds in total, with a maximum of 11.855 seconds for one source. The build wrapper then exited 2 while looking for the saved TraceDriverV3 output in the wrong directory. The trace driver had already been checked in the second proof directory and its object copied to the fifth. The recovery compared the actual source, object, output and exit in their original locations and rechecked all 88 hashes without recompiling. The archive includes the wrapper diagnostic with its machine-specific path shortened, the recovery receipt and the individual compiler receipts. The unshortened stderr SHA-256 is 1e060fe037e4c3b2e2c5b0f8f9fd6cbdcc79cd306adc83938a5861a577c697bc. Independent source audits remain with the task.
