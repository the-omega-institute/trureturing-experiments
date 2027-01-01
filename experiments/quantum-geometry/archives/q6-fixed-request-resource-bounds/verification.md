# Time and tape lower bounds for the fixed six-state identity request

The input is the [original 953-bit request](../n3-identity-finite-windows/original/identity.nat), with SHA-256 `77c4d2eaa1964af7b5121780e8d7e319cc28f195706c237feb7c70fd93619ab5`. It is the same closed identity example at atom 0, with source checker budget 222529 and evaluator budget 155971. This record supports the original physical machine entries in the joint resource account of §38.59.1.1 of *Geometric Intuition for Quantum Computing*.

| Quantity | Kernel-checked bound | Scope |
| --- | ---: | --- |
| Continuing ticks | ≥ 34,305,711,676,939,212,176 | From the actual terminal tag through indexing and entry into the rightward output sweep |
| First true halt budget | > 34,305,711,676,939,212,176 | The original initial tape and original six-state table, with the same terminal observation as the original first-halt proof |
| Segment occurrences | ≥ 623,740,212,307,985,676 | Conditional on covering that whole indexing interval with segments of at most 55 ticks each |
| Explicit tape cells | ≥ 23,314,802,754,665 | The original loaded tape, including explicit blanks on either side |

The terminal interval alone exceeds `2^64` continuing ticks. The first true halt has a symbolic witness. Its exact numeric budget remains unknown. The segment bound counts occurrences, including repeats of one graph. A complete received chain, exact peak cell count, proof bytes, elapsed host time and host RSS remain separate acceptance items.

## Connection to the machine

[CountedRightEntry](proofs/CountedRightEntry.lean) exposes the ordered divider blocks from the real terminal load. It binds the divider count to the original state and alphabet sizes and proves the actual `afterMoves` path into right print. [IndexArithmetic](proofs/IndexArithmetic.lean) evaluates the original indexing recurrence. [CountedTerminalLower](proofs/CountedTerminalLower.lean) applies the arithmetic to the actual blocks. [CountedOriginalRequest](proofs/CountedOriginalRequest.lean) uses the original absolute prefix, successful physical probe, native continuation and terminal tag for the original input. [CountedFirstHaltFloor](proofs/CountedFirstHaltFloor.lean) combines that interval with the original first-halt proof. Earlier budgets exhaust and the first successful budget and all larger ones give the same complete tape and observation.

[FixedLoadFloor](proofs/FixedLoadFloor.lean) uses the same original initial tape. The original loading-table bound gives at least 23,314,802,717,628 cells on the left at the verified lower bound of 110 native labels. The right-hand load formula contains an unconditional 37,037-cell header contribution. Both addends count cells of the machine model.

The machine-bound checks used Lean 4.35.0, kernel trust 0, one thread and a 4096 MiB bound. Their original named [exit](original/original04.exit) and [stdout](original/original04.stdout), [first-halt exit](original/first02.exit) and [stdout](original/first02.stdout), and [load-space exit](original/space01.exit) and [stdout](original/space01.stdout) are preserved. The three checked statements use the standard three axioms. The [directed input fingerprints](original/native-input-objects.sha256) identify the original local proof objects. The archive contains the final proof sources and original receipts. The machine-bound checks depend on their original Lean build context. Earlier [bounded indexing](original/counted04.exit), [joint memory](original/joint08.stdout), [joint time](original/joint09.exit) and [terminal-space](original/space02.exit) runs did not pass.

## Reproduce the numeric implications

The package manifest checks the archived bytes. [ArithmeticFloor](proofs/ArithmeticFloor.lean) and [LoadSpaceArithmetic](proofs/LoadSpaceArithmetic.lean) can each be checked with the Lean 4.35.0 standard library. The former checks the minimum divider count, the continuing-tick floor and its conditional segment consequence given the divider formula. The latter checks numerical addition under the original left-table and right-header premises.

```sh
sha256sum -c SHA256SUMS
lean --trust=0 -j1 -M 4096 proofs/ArithmeticFloor.lean
lean --trust=0 -j1 -M 4096 proofs/LoadSpaceArithmetic.lean
```

The installed Lean can read these standalone sources without generating build files in this archive. The direct machine proofs and reports fix [the Q6 execution evidence](https://github.com/the-omega-institute/omega64mmX/issues/128#issuecomment-8289183954) and [the R5 load-space evidence](https://github.com/the-omega-institute/omega64mm0/issues/47#issuecomment-8289470113). The fixed input and prior finite windows are shared with the [original experiment](../n3-identity-finite-windows/verification.md).
