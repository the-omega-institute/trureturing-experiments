# Cost of reading letters from a stopped tape

This experiment serves [R4](https://github.com/the-omega-institute/trureturing/issues/47873) and [the fixed-request comparison](https://github.com/the-omega-institute/omega64mm0/issues/47). It counts visits through the existing terminal letter decoder, from the complete stopped word tape to the terminal tag and list of source letters.

The production decoder first validates all explicit words on the left and then on the right. An invalid word stops validation at that position. The terminal parser reverses the right list, skips outer blanks, matches the four-symbol header, and reads the payload until the two-separator delimiter. The counting model charges each validation, one visit per reversed position, the inspected blanks and header, and up to two inspections at a separator. The first nonblank can be counted both by the blank scan and by the header. A failed header is charged at most the four positions available. The counted visits exclude arithmetic on length counters, allocation and elapsed time.

[ReadoutWork](proofs/ReadoutWork.lean) proves the first validation pass against the original `decodeTape`. [ReadoutParser](proofs/ReadoutParser.lean) proves that the counting model returns the same Option result as the original `decodeWords`. The latter uses the frozen private block and blank predicates to prove this equality. Its counting definitions do not call those private predicates. The original reader is unmodified.

For S explicit cells and R explicit right cells the bound through the letter payload is S+3R+1. [ReadoutPayloadCost](proofs/ReadoutPayloadCost.lean) applies it to the same search and verifier terminal tapes used in the existing cost receipt. At peak P the bound is 4P+1 for the search alone and 8P+2 for the sum of the search and successful verifier reads. The width-based theorem substitutes the original `cellLimit(width)` and retains the existing scan and output-width bounds. The [fixed 148-bit application](proofs/FixedReadoutCost.lean) uses both actual terminal tapes from the existing proof of exact search and verifier runs, with the original alphabet capacities and acceptance result. The proof supplies a structural upper bound on those tapes. It does not execute the complete outer traces.

| Test | Payload | Visits through the letter layer |
| --- | --- | ---: |
| Complete 25-cell terminal tape | `some (1, [1])` | 72 |
| No header, two blanks | none | 6 |
| Valid header, invalid initial block symbol | none | 16 |
| Invalid left word at the second position | none | 2 |
| Two legal left words, invalid right word at the third position | none | 5 |

All four main proofs and the preceding two front-end diagnostics compiled on the fixed Lean 4.35.0 build, with `--trust=0 -j1 -M4096` and a 45-second limit per command. The [run table](runs.tsv) identifies the original process exits, proof and build fingerprints. The raw streams and predecessor failures remain in the indicated directories. For replay, first rebuild the prerequisites and keep their declared import order. Then compile ReadoutWork, ReadoutParser, ReadoutPayloadCost and FixedReadoutCost, adding each prior object. The two older ReadoutCases sources each import ReadoutWork and use distinct output directories.

The [public search proofs](https://github.com/the-omega-institute/trureturing-experiments/blob/51f92d2a68718004d181b488e7230d12840fa9cd/experiments/quantum-geometry/archives/p4-public-eval-47868/verification.md), [seven cost modules](https://github.com/the-omega-institute/trureturing-experiments/blob/6286efc89ed0d69570263c3878cb228ed7ee6093/experiments/quantum-geometry/archives/p4-shared-cost-47873/verification.md) and [fixed application chain](https://github.com/the-omega-institute/trureturing-experiments/blob/05c304751cc1adafe09c99eceb8cc6cad443c922/experiments/quantum-geometry/archives/p4-shared-application-47868/verification.md) provide the prerequisite sources and their dependencies. The local replay used the already rebuilt application and cost root first, search root second and full D5 donor third, then the original package roots. [Direct boundary fingerprints](dependencies.tsv) verify the recorded first matches and their companion objects where present. Use the complete roots pinned in the existing archives. The four proofs' original build objects are identified by digest in the run table.

The counted boundary ends at the terminal tag and source letters. Ring reconstruction, numerical output parsing, reloading, receiver checks, transport and wall time have their own costs.
