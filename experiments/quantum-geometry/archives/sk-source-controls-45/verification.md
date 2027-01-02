# Source-machine controls for typed SK

These controls serve [Books M](https://github.com/the-omega-institute/trureturing-books/issues/11840) and [Books P](https://github.com/the-omega-institute/trureturing-books/issues/11843). Each starts from the original ordered context and a fixed source input. The programs are the existing checker, normalizer and proof-search implementation.

## Three checker inputs

The [source probe](checker/proofs/SourceControls.lean) scans the fixed 4,008-state checker until the first halt. From the same verified path, `adjacent_budgets` connects one less fuel to exhaustion and adequate fuel to the whole stopped tape. The complete initial and terminal tapes retain explicit blanks.

| Input | Initial cells | First halt | Complete observation | Terminal cells |
| --- | ---: | ---: | --- | ---: |
| One extra zero after the unbound variable frame | 8 | 3,778 | `false+00` | 27 |
| The same SKK structure instantiated at B=A→A | 123 | 867,336 | `true+10000000000100000000001001` | 257 |
| Only the last K annotation changed in the identity at A | 67 | 262,219 | `false+01` | 145 |

The [source pins](checker/dependencies.tsv) identify the original M2 diagnostic objects, their role in the import path and the fixed compiler. The [selection](checker/selection.tsv) binds the archive to the original input, complete tape and process records. Run `lean --trust=0 -j1 -M4096 --run SourceControls.lean` with those inputs and a 45-second limit. The first attempt records an error during proof checking. The corrected attempt exited 0 with empty stderr. The per-case time in that output measures the single scan and excludes Lean setup.

## One closed combinator control

The [original probe](combination/proofs/first.input.lean) uses distinct atoms A, B and C. From an empty context it checks the goals `(A→A→B)→A→B` and `(A→A→B)→A→C`. The first has a closed proof using S and K. Changing only the final atom gives a false search result and no extracted term or evidence. The [fixed closure and original tapes](combination/original/first.stdout) include the 163-bit encoded subject and the complete source observations.

The checker and normalizer first halt at 1,533,260 and 1,034,507 ticks. The original acceptance interface accepts the complete evidence. Reducing either of those budgets by one independently gives the corresponding stage's fuel error. The extracted closed term is already normal. [Separate kernel verification](combination/proofs/CopyReadbackExact.lean) binds its 163-bit frame and shows that applying it to a function and argument reduces in five SK steps to the function applied to that argument twice. This finite reduction uses a separate context from the closed source run.

The [source versions](combination/source-blobs.tsv) and [object fingerprints](combination/dependencies.tsv) identify the original P2 donor and package builds. Run `lean --trust=0 -j1 -M4096 --run first.input.lean 2000000` and compile `CopyReadbackExact.lean` with the same Lean 4.35.0 and import roots. The original limit was 75 seconds per command. The first complete source run and final proof compile exited 0. The earlier proof-only attempt and its recursion-limit diagnostic remain in the archive.

Verify `SHA256SUMS` with the archived files. Supply complete matching roots and any module companion objects those roots require. Each experiment uses its own pinned import roots. These results cover the original source machines and the original logic checks. Full six-state physical replay and independent receipt require separate evidence.

In the three initial-tape TSV files the empty left-hand list is written as `[]`. Each original row instead ended with an empty tab-delimited field. To recover the original bytes, remove only the two brackets on the `left` row whose length column is zero, retaining the trailing tab and newline. Both byte identities are listed in [the recovery table](checker/empty-side-recovery.tsv).
