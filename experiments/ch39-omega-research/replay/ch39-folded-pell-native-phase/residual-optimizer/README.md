# Matched Pell optimizer and depth-113 exclusion at the fixed-strength crossing

For Book #8453, fix the definite-sheet Pell seed \((2,1,1,-2)\) with chart \((R,s^2,t,h)=(3/4,0,0,0)\), the native root tag 0, one retention over the whole word, and the sheet-blind Bell readout \(ZZ+ZX+XZ-XX\). At the full accepted depth-tail crossing \(\tau\), a weak hit requires squared score \(H_w(\tau)\ge196/25\), including equality. The replay uses the exact closed strength bracket and the inherited inclusive localization and tail admission. [Optimizer proof](archive/sshx-r562-structural-and-delivery.AOheYuGZ/residual-tail-optimizer-derivative/proof.md) · [Prerequisite proof](archive/sshx-r561-freeze-and-structure.9wk3sANQ/two-residual-suffix-pairs/proof.md)

The `2322…` suffix pair is excluded at every depth \(d\ge74\). The `1322…` pair is excluded at depths 74–87. At \(d\ge88\), any remaining weak hit needs one of two contexts immediately before its literal length-74 suffix.

| Physical depth | Terminal tag | Suffix starts with | Necessary preceding contexts |
| --- | ---: | --- | --- |
| Even | 4 | `1322` | `1132231132231`, `2132231132231` |
| Odd | 10 | `2311` | `2231132231132`, `1231132231132` |

A remaining hit must satisfy \(|\log R_w-\log R_*|<2.1\times10^{-50}\) about either admitted optimizer. The receipt gives both literal suffixes and the exact outward closed ratio window for the phase test. The optimized bounds include the gain from varying the terminal ratio. The rooted score is evaluated at the word's actual terminal ratio. [Optimizer receipt](archive/sshx-r562-structural-and-delivery.AOheYuGZ/residual-tail-optimizer-derivative/optimizer-receipt.json) · [Independent optimizer audit](archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/optimizer-two-context-audit/audit-receipt.json) · [Optimizer approval](archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/native-run-root/6b1fdee5c66b32fe7f5b2302/attempt-1/result.json)

## All-depth prepend reduction

At the same crossing, every nonempty prepend of the even-normalized context `2132231132231` is excluded. Any remaining finite weak hit has depth at least 91, or at least 92 in the even orientation. Its chronological ending must be `231132231132231` followed by the pinned 74-row suffix beginning `1322`, with the inherited terminal-ratio conditions. At odd depth exchange rows 1 and 2 throughout the ending. Finite attainment in this class remains open. [Prepend proof](archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/alternating-period-dominance/proof.md) · [Independent review](archive/sshx-r566-final-context-and-proof.QdsaAD8b/prepend-visit-induction-audit/audit.md)

The automaton tracks the native cut tags by reverse preimages and has 88 reachable states and 264 labelled transitions across the two contexts and orientations. After entry into any of the 18 signed suffix cylinders, further prepends leave that suffix fixed and supply an inlet in the same invariant box. This extends the signed comparisons to every visit. The six new short rooted stops are outside the inherited closed terminal-ratio window. Over that window the admitted period-`31` profile with three `132231` blocks before the 74-row suffix improves the profile with two blocks by more than \(4\times10^{-103}\) in squared score. The direct guide comparison gives outward endpoints `[50266, 50267]` in units of \(10^{-107}\). Fixed-strength native steering yields arbitrarily deep rooted histories in each orientation exceeding the original profile's maximum. [Prepend receipt](archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/alternating-period-dominance/prepend-receipt.json) · [Independent audit receipt](archive/sshx-r566-final-context-and-proof.QdsaAD8b/prepend-visit-induction-audit/audit-receipt.json) · [Native proposal](archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/native-run-root/6b1fdee5e3228be4e95d1cd8/attempt-1/result.json) · [Native approval](archive/sshx-r566-final-context-and-proof.QdsaAD8b/native-run-root/6b1fe2d78c0e645412a01e67/attempt-1/result.json)

## Period-four comparison and the depth-114 residual

Write \(S\) for the pinned length-74 suffix in the even orientation and \(U=\texttt{132231}\). Among the admitted left-infinite profiles \((31)^\infty U^k S\) for \(k\ge0\) and \(U^\infty S\), the profile with \(k=9\) is the strict pointwise maximum at equal strength and terminal ratio. The receipt gives the exact rational bounds under `range.eta` and `range.terminal_ratio`, both inclusive. The admitted period-four profile \(W\), with period `3231` and the ending specified in the receipt, exceeds that maximum. The even period fixes tag 0 and its ending reaches tag 4. For the odd orientation, connector `2` reaches tag 2, the exchanged period `3132` fixes tag 2, and the exchanged ending reaches tag 10. Native steering also supplies arbitrarily deep rooted witnesses in both orientations exceeding the period-`31` family. [Original proof](archive/sshx-r566-final-context-and-proof.QdsaAD8b/remaining-depth91-endpoint/proof.md) · [Comparison receipt](archive/sshx-r566-final-context-and-proof.QdsaAD8b/remaining-depth91-endpoint/comparison-receipt.json)

At the crossing, admission bounds the score of \(W\) by \(196/25\). The full-bracket matched comparison, including outward transfer error, bounds the score of every word ending in \(U^5S\) below that of \(W\) by more than \(1.85\times10^{-114}\). The same fixed-cut argument discards contexts with a strictly negative upper score difference at a prepend visit. Extra prepends preserve the invariant inlet box at the cut. The replay expands all three rows at each live visit and checks the rooted terminal ratio whenever the score bound leaves the branch live. Depth 90 initializes the induction. Across depths 91–112 the 129 comparisons give 86 permanent score discards and 43 rooted ratio exclusions. [Native proposal](archive/sshx-r566-final-context-and-proof.QdsaAD8b/native-run-root/6b1fe2d7d1b8a48c7de173f3/attempt-1/result.json)

The independent audit reruns the matched comparisons with exchanged rows and computes rooted ratios in both orientations using the projective coordinates of the Pell seed. It also checks all six depth-113 rooted stops obtained by prepending one row to the two surviving length-112 endings. Every checked stop lies strictly outside the inherited closed ratio window. The residual therefore excludes weak hits, including equality, through depth 113. From depth 114, any remaining finite weak hit must satisfy the inherited terminal-ratio condition and have one of the following contexts immediately before the literal suffix. Finite endpoint attainment in those contexts remains open. [Independent audit receipt](archive/sshx-r567-prepare-and-endpoint.SmtgFsMZ/remaining-depth91-audit/audit-receipt.json) · [Native approval](archive/sshx-r567-prepare-and-endpoint.SmtgFsMZ/native-run-root/6b1fe6aba86a394810ad4b4d/attempt-1/result.json)

| Physical depth | Terminal tag | Suffix starts with | Necessary preceding context |
| --- | ---: | --- | --- |
| Even | 4 | `1322` | `13223113223113132231132231132231132231` |
| Even | 4 | `1322` | `23223113223113132231132231132231132231` |
| Odd | 10 | `2311` | `23113223113223231132231132231132231132` |
| Odd | 10 | `2311` | `13113223113223231132231132231132231132` |

## Replay

Use Python 3.10 or later with assertions enabled and Git with the blobs at the pinned commit `ee58c7288d659e0cab908bf3742f634d098b9837` available locally. Run the commands in Bash from the experiments repository root.

```bash
set -o pipefail
package=experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/residual-optimizer
prepend=archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/alternating-period-dominance
audit=archive/sshx-r566-final-context-and-proof.QdsaAD8b/prepend-visit-induction-audit
comparison=archive/sshx-r566-final-context-and-proof.QdsaAD8b/remaining-depth91-endpoint
endpoint_audit=archive/sshx-r567-prepare-and-endpoint.SmtgFsMZ/remaining-depth91-audit
python3 -IBS "$package/replay.py" --receipt prepend | cmp - "$package/$prepend/prepend-receipt.json"
python3 -IBS "$package/replay.py" --receipt audit | cmp - "$package/$audit/audit-receipt.json"
python3 -IBS "$package/replay.py" --receipt depth-91 | cmp - "$package/$comparison/comparison-receipt.json"
python3 -IBS "$package/replay.py" --receipt depth-91-audit | cmp - "$package/$endpoint_audit/audit-receipt.json"
```

Either visit-induction command checks the input hashes and native approval, recomputes the frontier, residual, optimizer, prepend and independent audit receipts byte for byte, then checks that the two visit graphs agree and that the 18 cylinder intervals overlap. The replay emits the selected original receipt. Running the same entry point without `--receipt` emits the archived optimizer receipt after checking the frontier, residual and optimizer receipts.

Either depth-91 command also checks the original proposal and approval against their archived native status records and artifact hashes. It reproduces both depth-91 receipts byte for byte and checks the six depth-113 exclusions against the approved record.

For an extracted package, pass `--experiments-root` with the path to a local checkout or bare Git repository containing the pinned objects. The archived worker paths record provenance. [Input pins](inputs.json) · [Replay](replay.py)
