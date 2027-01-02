# Binary-addition column allowance for the terminal digit reader

This experiment serves [R4](https://github.com/the-omega-institute/trureturing/issues/47873) and the resource ledger in [R5](https://github.com/the-omega-institute/omega64mm0/issues/47). It extends the [original numerical readout evidence](https://github.com/the-omega-institute/trureturing-experiments/blob/95bf79e9403cc2b5befa79b1ff5d197bee3727ef/experiments/quantum-geometry/archives/r4-numerical-readout-47873/verification.md) with one explicit model for the digit additions. The original readers and the receiving contract are unchanged.

## Boundary

The original decoder returns zero at its terminal constructor. Each zero bit computes a doubling. Each one bit computes a doubling followed by addition of one. The model allows one binary addition column per operand position and a final carry column. It charges both additions on the one branch, including the changed width of the doubled operand.

[DigitBitBudget](proofs/DigitBitBudget.lean) computes the same Option result as the frozen original `decodeDigits`. A successful list of n symbols uses at most (n+1)² columns. Its proof uses the width of the numeral produced by the recursive call. It ties the original terminal tag, recovered ring, recovered numbered tape and actual numerical observation to the same original word tape. When that tape has R explicit right cells, the digit additions use at most R² columns in this model.

[DigitReceiptBudget](proofs/DigitReceiptBudget.lean) uses the original search and verifier receipts. At a peak of P explicit cells on the reused tape, the search without a positive certificate has one numerical read with allowance P². With a positive certificate and successful verification, the combined allowance for the two original terminal reads is 2P². The corresponding finite-width result uses the original `cellLimit` and retains the original scan and output-width bounds.

| Input to the digit reader | Value and allowance |
| --- | --- |
| 1, 1, terminator | 3, 8 columns |
| 0, 1, terminator | 2, 5 columns |
| 1, 1, no terminator | none |

The model covers the digit additions. The earlier archive accounts for word, ring and tape collection visits. The binary column allowance does not measure the Lean runtime or limb allocation. Repacking a proof, reloading another machine, physical ticks, full receipt and transport retain their own evidence.

## Replay

Use the same fixed Lean build, complete D5 roots and packages described in the numerical-readout archive. Rebuild its word decoder, numeric decoder and receipt objects using the documented import order. Compile DigitBitBudget first, then add its object root and compile DigitReceiptBudget. The original commands ran with one CPU, `--trust=0 -j1 -M4096` and a 45-second limit per module. Both final commands exited 0 with empty stderr. [The run table](runs.tsv) names the original inputs and output identities. The earlier three elaboration failures are preserved by exit and output.
