# One closed SK combination, from source frames to the N2 request

For [N3](https://github.com/the-omega-institute/trureturing/issues/47861) and [R5](https://github.com/the-omega-institute/omega64mm0/issues/47), this archive identifies the exact input to the six-state verifier for one previously observed closed term. The [source experiment](https://github.com/the-omega-institute/trureturing-experiments/tree/9003a81214f00dc7d4c58ec97e6223496d4d81f3/experiments/quantum-geometry/archives/sk-source-controls-45/combination) supplies the term and both budgets. Its separate negative control changes the final atom and supplies no positive evidence.

## Input and measurements

Take A and B to be atoms 0 and 1. The context is empty and the declared type is `(A→A→B)→A→B`. The original [163-bit frame](captured.bits) encodes the closed subject and its entire normal form. The earlier source run found the first true stops of K2 and L2 at 1,533,260 and 1,034,507 ticks respectively, with exhaustion one tick earlier on each machine. These measurements belong to the source experiment.

[ClosedCombinationN2](proofs/ClosedCombinationN2.lean#L54) calls the original N2 `pack`, then `unpack`. It checks the empty context, both full frames, the declaration, both fuels and exact repacking. The original L3 `accept` on the unpacked fields returned `ok`. The separate input zero gave `none` at unpacking. The [original output](original/attempt-04/run.stdout) gives the full decimal integer and its **2,601-bit** width. The command took 5,945,046,830 ns including Lean startup, elaboration, proof checking and evaluation. This duration gives no separate timing for L3.

## Independent arithmetic check

The [reconstruction](reconstruction.tsv) uses the original subject, 35-bit accepted type and normal frames. Let `B(s) = pair(s.length, Σ s[i]·2^i)`, with the first bit least significant. For `x < y` the original pairing gives `y²+x`, otherwise `x²+x+y`. Form the checking input from the subject and checking fuel. Pair the type with the normal form, then pair evaluation fuel with that result. The final pair combines the checking input with these remaining fields. Independent integer arithmetic matched all 783 decimal digits in the original stdout. The [source identities](sources.tsv) and [input hashes](source-inputs.sha256) bind that comparison.

## Proof scope

The kernel checks the exact frame, inferred type, absence of a reduction step and `unpack (pack request) = some request`. The [outer witness](proofs/ClosedCombinationN2.lean#L42) assumes the L3 acceptance equality for this request. It uses [N2 run_witness](https://github.com/the-omega-institute/trureturing/blob/706a113a60d0c5777a6796a0cc3c463c69c6c5d7/D5/S3/Quantum/Algebra/AffineWalsh/TypedSKSixStateAcceptance.lean#L620) to obtain a finite budget and a single complete true-halt tape shared by the table and circuit, with observation `some (.ok ())`. The L3 result comes from evaluation. The file leaves the acceptance equality as an explicit premise of the outer theorem. The outer first-halt count, physical execution and independent reception remain open for this input.

## Reproduction

Use Lean 4.35.0 and the full N2 donor and package roots at the pinned source revision. The [N2 Git identity](donor.git) records commit, tree and D5 blob in order. [donor.sha256](donor.sha256) records the imported object with a module-relative path. [runs.tsv](runs.tsv) gives digests of the original inputs, tool arguments, search path and where available the resulting object. The full original local invocation and path are identified by digest. The replay parameters are `lean --trust=0 -j1 -M4096 -o ClosedCombinationN2.olean ClosedCombinationN2.lean` from the proofs directory, one CPU, 45 seconds. Compilation includes the L3 evaluation.

The first attempt stopped before Lean because the timing executable was absent. Attempts 02 and 03 hit elaboration recursion depth limits. Their streams and inputs remain available. Attempt 04 uses a local recursion depth of 2048 for the finite frame theorem. The compiler and wrapper both exited zero with empty stderr. All three printed theorem closures contain only `propext`, `Classical.choice` and `Quot.sound`. Verify the archive with `sha256sum -c SHA256SUMS`.
