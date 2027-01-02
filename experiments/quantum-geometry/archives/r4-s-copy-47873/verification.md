# Copying an argument in the original SK machines

This is the fixed [R4](https://github.com/the-omega-institute/trureturing/issues/47873) and [R5](https://github.com/the-omega-institute/omega64mm0/issues/47) example with three ordered assumptions. The [source term](proofs/SCopy.lean) applies S to variables 1 and 2 and the argument `identity A` applied to variable 0, where A is atom 0. The first reduction copies the argument. In five reductions the term becomes `(v₁ v₀) (v₂ v₀)`. The initial, copied and final frames are 144, 193 and 73 bits. All three terms have type A in the original context.

[SCopyK2Exact](proofs/SCopyK2Exact.lean) and [LedgerJoin](proofs/LedgerJoin.lean) connect the original complete paths to the checker and normalizer profiles. The [checker](proofs/SCopyK2Capture.lean) reports the type frame 10000. The [normalizer](proofs/SCopyCaptured.lean) returns the original context and the 73-bit frame. The [combined proof](proofs/SCopyPairChecked.lean) accepts the original submission. Reducing either inner budget by one on its own gives a fuel error for that stage.

[SCopyPackedAcceptance](proofs/SCopyPackedAcceptance.lean) binds the exact 1160-bit integer to the same original request and proves the fixed program returns 0 on it. The outer six-state table and circuit halt with the same complete tape and report acceptance. Their first budget is symbolic.

## Source machine costs

[SCopyCost](proofs/SCopyCost.lean) derives the actual number of continuing transitions and the exact peak for each source machine. Each continuing transition scans and writes once. The final read scans without writing. The last continuing boundary attains the peak, including explicit blanks.

| Stage | Scans | Writes | Initial cells | Peak cells | Final left and right |
| --- | ---: | ---: | ---: | ---: | --- |
| Checker | 1,059,362 | 1,059,361 | 144 | 299 | 2 and 297 |
| Normalizer | 5,931,550 | 5,931,549 | 151 | 226 | 2 and 224 |
| Reusing one tape | 6,990,912 | 6,990,910 | | 299 | |

The counts cover the two source machines. They do not include outer execution, recording a proof of the complete external trace, independent reception or transfer. The [Q6 window and its limits](https://github.com/the-omega-institute/omega64mmX/issues/128#issuecomment-8274227761) are separate evidence.

## Rebuild and original records

Verify the archived files with `sha256sum -c SHA256SUMS`. Use the [toolchain and package pins](original/pins.tsv) and match the [123 boundary objects](original/boundary.tsv) and [165 companion files](original/sidecars.tsv). The D5 objects include 85 from the N3 revision, ResourceBounds from R4 and two indexed tape modules from the loader revision. The two direct Batteries objects require the same package build with OpenPrivate. Keep that package in a complete import root, separate from the complete D5 root. Do not mix in a second partial D5 tree.

Place a fresh directory first on the Lean object path. Compile the [767 selected sources](original/selection.tsv) from `proofs/` in [order](original/order.txt). The original positions in the selection include the earlier boundary modules. Each row lists the direct inputs, source digest, original object digest and exit. Use Lean 4.35.0 with `--trust=0 -j1 -M 4096`. The original proofs used 45 seconds per module except DecisionConsumer and the new SCopyCost, which used 75 seconds.

The [receipt table](original/receipts.tsv) gives digests of the original argument record, exit, stdout, stderr and timing file for each module. The original timing files are included as recorded. The final additional proof has a nanosecond count. Empty output is represented by the empty file digest. All 767 successful proof checks returned zero with empty stderr. Earlier failed attempts are preserved in the task records.

The [targeted rebuild](original/rebuilt.tsv) used the first 20 archived sources and the two final verification modules from the original proof, with the other 744 checked objects supplied by their original records. All 22 object hashes matched. The new cost proof then consumed this same chain. This targeted rebuild is distinct from the original successful checks of the 766 inputs. Its first attempt located a partial D5 directory before the complete one. The corrected path uses only the original Batteries package objects from that directory.
