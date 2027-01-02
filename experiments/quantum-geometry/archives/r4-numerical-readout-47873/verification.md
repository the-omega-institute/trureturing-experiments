# Cost of recovering a number from a stopped tape

This experiment extends the [terminal letter readout](https://github.com/the-omega-institute/trureturing-experiments/blob/db1201a0e2cf29835a709d31d1d4ec273ca8fba6/experiments/quantum-geometry/archives/r4-terminal-readout-47873/verification.md) for [R4](https://github.com/the-omega-institute/trureturing/issues/47873). It follows the original successful `BiTagSixStateUniversal.readValue` to a natural number. The original reader, machine, verifier and receiving conditions are used as given.

## Meaning and units

The successful letter list has length at most the original tape’s right length R. In the original recovered ring, let B be the number of letters and H the number of explicit cells from the numerical tape’s current cell through the right side. The output marker and two edge markers give the exact identity `left.length + right.length + 3 = B`. The original digit parser processes no longer than H digits, and a successfully decoded value uses at most H bits.

The list-position model charges at most 4B for the ring map, reversal and split. It charges at most 7H for the native right-list reversal, alphabet and main-track maps, prefix scan, digit reversal and digit inspections. The terminal letter allowance is at most S+3R+1 for total explicit tape size S. The resulting combined allowance is at most S+14R+1, therefore at most 15S+1. This models visits and checks of list positions on a successful complete read. It does not measure big-integer work, allocation, the operating system or program runtime.

## Original consumers and checks

- [ReadoutNumerical](proofs/ReadoutNumerical.lean) proves the ring-length identity and digit bounds against the original ring and number readers.
- [ReadoutLetterLength](proofs/ReadoutLetterLength.lean) proves the successful letter-length bound against the original word decoder.
- [CompleteReadoutCost](proofs/CompleteReadoutCost.lean) recovers the original intermediate values from one successful call to `readValue` and derives the total visit allowance.
- [ReadoutAllPayload](proofs/ReadoutAllPayload.lean) applies that same result to the existing search and verifier receipts. At the same peak P the bounds are 15P+1 for the search without a positive witness and 30P+2 for the pair that yields a successful verifier. The fixed-width theorem retains the original scan, peak and output bit bounds, using `cellLimit(width)` for P.
- [FixedNumericalReadout](proofs/FixedNumericalReadout.lean) uses the same terminal tapes, packed request and accepting decision for the original 148-bit application. Both successful numerical reads have combined allowance at most `30*max(s.size,v.size)+2` and at most `30*cellLimit(148)+2`.
- [ReadoutNumberExamples](proofs/ReadoutNumberExamples.lean) constructs two small terminal layouts. The complete original word/ring/number reader returns 3 for the original terminator and none when that terminator is changed. These are constructed decoder tests, with no claim that the layouts were reached by the larger program.

## Replay

Use the same original Lean 4.35.0 and full prerequisite object roots as the terminal-letter archive. First rebuild its described prerequisites and ReadoutWork/ReadoutParser. Then build ReadoutLetterLength and ReadoutNumerical independently, followed by CompleteReadoutCost, ReadoutAllPayload and the two consumer modules. Each runs `--trust=0 -j1 -M4096` under a 45-second limit. [Runs](runs.tsv) identify the source, actual tool inputs and outputs by digest. Both streams and the original exit records are included. Imported private names refer only to frozen definitions used in checking the original behavior. The original failing elaborations and later corrections remain identifiable by their original records.

The two complete synthetic layouts are verified by the kernel against the original readValue definition. A separate attempt to evaluate the generated layouts hit the 45-second limit before producing a value. That original timeout and its source are retained. The smaller native number inputs independently give 3 and none.
The model ends at the numerical reader. Unpacking and classifying a proof request, producing a new loader tape, external proof transport, independent reception, wall-clock time and peak memory retain their original measurements and open conditions.

Some archived inputs omit one final blank line. Append one newline to the listed files to restore the original source bytes. The [identity table](source-eof-recovery.tsv) records both digests.

The reader-budget witness includes the original `decodeHalt` and `decodeClockwise` equalities. These connect the specific letters and native tape used for the charge to the original word tape. The count remains a conservative allowance.
