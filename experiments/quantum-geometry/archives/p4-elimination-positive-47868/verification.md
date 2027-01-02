# A fixed application request from proof search to machine checking

This archive reproduces one positive instance in [P4](https://github.com/the-omega-institute/trureturing/issues/47868). The context is `[A → A, (A → A) → A]` with `A = atom 0`. The original request is [148 bits of input](original/request.nat). Search produces the term `app (var 1) (var 0)`, the normal term and the two least direct-machine budgets. The resulting [545-bit proof wire](original/proof-wire.nat) decodes against the original request. The original executable acceptance checker returns `.ok ()`.

| Direct machine | First successful scan | Continuing writes | Peak explicit tape cells |
| --- | ---: | ---: | ---: |
| K2 checking | 133,425 | 133,424 | 111 |
| L2 normalization | 103,493 | 103,492 | 62 |

Decreasing either direct-machine budget by one gives its corresponding exhausted-fuel error. Changing the claimed type gives a type-result mismatch. Changing the submitted normal term gives a normal-form mismatch. [Proof and rejection controls](proofs/VerifiedFixedRequestV2.lean)

The [outer search theorem](proofs/OuterProofSearch.lean) uses the exact bounded numerical calculation and the original six-state loader. It proves a true terminal result with the same complete tape for the table, circuit and axis-zero runner. The [absolute budget theorem](proofs/OriginalBudget.lean) identifies the first successful budget symbolically. Every smaller budget exhausts. Every budget at or above it gives the same complete output. The numerical evaluation bound `2^4096` belongs to the code interpreter. The outer physical first-stop count has no numeric value in this archive.

## Verification

The [ordered replay](original/replay.tsv) has 450 rows. The original sources were independently checked against their input hashes. Every successful proof ran under [Lean 4.35.0](original/toolchain.txt) with `--trust=0 -j1 -M4096` and a per-module limit of 75 seconds. The 450 successful checks took 1,696.17 seconds in total, excluding setup and failed attempts. The longest individual check took 33.934 seconds. The three final sources print seven principal axiom lists. Each list contains only `propext`, `Classical.choice` and `Quot.sound`. Original [terminal](original/VerifiedFixedRequestV2.stdout), [search](original/OuterProofSearch.stdout) and [budget](original/OriginalBudget.stdout) output and exit files are included.

`sha256sum -c SHA256SUMS` verifies the archive bytes. To rebuild the proofs, compile the files from `proofs/` in the [original order](original/order.txt). Put the newly compiled local objects first on Lean's import path. Select the effective D5 input root for each row according to the `goalcodec` column in `original/replay.tsv`. Append the Lean package objects. The [direct imports](original/external-imports.txt), [source fingerprints](original/source-pins.tsv), [D5 object fingerprints](original/object-pins.tsv) and [dependency revisions](original/manifest-pins.tsv) identify these inputs. D5 source ownership and its formal verification remain in TrureTuring. The external dependency objects are prerequisites to this replay.

- 371 rows use the private-field `TypedSKGoalCodec` source blob `1d99d242a308e0a2af0234cb6ef6d6b8aa74aaef`, object SHA-256 `85361bb8c7f71bc0160353d34fb082a77063b871c40d1052269abc2d151dd338`.
- Rows 59, 61 and 63–139 use the historical development object built from source blob `27bbe59581992d0e3f380af9905fb3087ffe7587`, object SHA-256 `1be5f69f37c521051329067ae83d5032558d61e6cbf025e815e396bf938e2689`. Its declaration visibility differs. The two D5 input trees used for the replay differ by this single object.
- The file built as `Wire.lean` at row 12 has the original `Wire02.lean` source bytes. 233 replayed local objects match the earlier object bytes. The other 217 have their replay digests recorded for identification.
- Earlier uniform-root runs expose the dependency mismatch at [NegativeWireFields](original/NegativeWireFields.stdout), [StreamWindow](original/StreamWindow.stdout) and [GoalFieldCodeFast](original/GoalFieldCodeFast.stdout). Their original failures are retained.

The result supports the fixed positive instance and its direct resource figures. P4's common search program for arbitrary requests, the independent negative result, the full physical receipt chain, and exact outer wall-clock and memory measurements remain separate acceptance items.

[Original P4 requirements](https://github.com/the-omega-institute/trureturing/issues/47868) · [R4 width accounting](https://github.com/the-omega-institute/trureturing/issues/47873) · [R5 joint resource accounting](https://github.com/the-omega-institute/omega64mm0/issues/47)
