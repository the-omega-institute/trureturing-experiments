# Joint affine point residues modulo 25

R605 proves a finite threshold exclusion for the fixed Pell seed $ww^{\mathsf T}/10$, $w=(2,1,1,-2)^{\mathsf T}$, with block coordinates $(4,1,2,0,0)$. The model uses the frame-zero laboratory pinch, the laboratory Bell reader $B=E_{02}+E_{21}+E_{20}-E_{12}$, the fixed 64 addressed gates in chronological order from the native model pinned at `33b070763fe518b562f133e8d4abe9b2ea54f734`, and one shared real retention $c\in[0,1]$. For every nonempty finite addressed word, the squared score differs from $196/25$ if a primitive integral polynomial $Q$ with irreducible rational image vanishes at $X=(1-c)/2$ and has a root at one of the eight certified points modulo 25. At point 12 the typed hypothesis is definitionally the same as in the earlier one-point theorem. [R605 proof](original/R605/joint-affine-lean/PROOF.md) · [R606 independent review](original/R606/joint-affine-native-review/REVIEW.md)

| Base modulo 5 | Certified points modulo 25 | Joint states | Labelled edges | Remaining lift |
| --- | --- | ---: | ---: | ---: |
| 2 | 2, 7, 12, 17 | 285 | 855 | 22 |
| 4 | 9, 14, 19, 24 | 313 | 939 | 4 |

First-unit normalization and affine dependence on the lift digit give a shared successor for all five lifts of each base. The independent audit checks 8,970 transitions across individual lift digits, with 179,400 unit rescalings. The remaining lifts 22 and 4 both have shortest modular comparison-zero word `31`, with block states `(14,9,5,11,16)` and `(16,11,10,9,14)` respectively. Both witnesses have zero-based addresses `[8,8]` and reader sign $+1$. [Independent table receipt](original/R606/joint-affine-native-review/runs/table-audit/stdout) · [Addressed receipt](original/R606/joint-affine-native-review/runs/addressed-audit-retry/stdout)

Real equality at those lifts and other uncovered algebraic cases remain open under this certificate. A root modulo 5 in either base class may have no root modulo 25. The modulo-5 root-3 theorem and the R603/R604 quadratic quotient obstructions have separate hypotheses. The global crossing, its arithmetic type, finite attainment there, and strict finite overshoot remain unresolved. The theorem concerns exact equality over nonempty finite words and makes no asymptotic deficit claim. [R597 transfer](original/R597-transfer/PROOF.md)

## Replay

From the extracted directory, run the following with Python 3.11 and assertions enabled. It needs only the standard library and uses a new output directory for stdout, stderr, exit codes and command invocations.

```sh
python3 -IBS replay.py replay-output
```

The command checks the original bytes against the provenance manifest, validates R605 and R606 worker results against their batch and carrier statuses, regenerates the exact submitted Lean source, and reruns the R605 addressed sweep, the R606 independent integer audit, and both landed predecessors. The original analysis receipts include the failed commands and their successful retries. The adapter relocates three input paths in a scratch copy of the R606 checker. It uses the R606-pinned copy of the historical registered one-point source because the current worktree copy has a later comment edit. The archive retains both byte sequences. [Source provenance](source-provenance.json) · [R605 runner status](original/R605/runner/joint-affine-lean/status.json) · [R606 runner status](original/R606/runner/joint-affine-native-review/status.json)

For native proof replay, supply the pinned Lean executable and the prebuilt `.lake` dependency tree from the R605/R606 environment. Lean is 4.35.0, commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`. The prebuilt project is `trureturing-ch39-dyadic-threshold-43990`, at `00b1fb9fffeed9ae23fd041e03922c47c70418fa` in the verification workspace. The runner checks tool and object hashes, builds the bridge, the registered one-point comparison, the joint side proof, the full native consumer and the typed review in scratch, and compares the objects to R606. The typed review prints two resolved object paths, so replay substitutes their scratch locations in the expected stream for that comparison. Book validation uses hosted CI. [Dependency pins](native-imports.json) · [R606 typed comparison](original/R606/joint-affine-native-review/runs/typed-comparison-retry/stdout)

```sh
python3 -IBS replay.py native-output --lean /path/to/lean --lake /path/to/.lake
```

## Archive placement and predecessor

The fixed-laboratory exact threshold replay lives at `experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/projective-threshold` in `trureturing-experiments`. PR #3836 established the owner at merge `85d52bd966b2fbd3d5c3f29a7a8c898290ca0f8d`. PR #3848 added the doubled-cap replay at merge `76a0a146cd3084db24137be86db5e93526f67f8b`. The packet checks the saved landed trees against the corresponding local Git blobs and independently reruns both saved entry points. Root can add this packet as `projective-threshold/joint-affine-mod25/` and link it from that owner's guide. Root owns tracked integration, repacking the full download and publication. [Predecessor inventory](predecessor.json) · [PR #3836](https://github.com/the-omega-institute/trureturing-experiments/pull/3836) · [PR #3848](https://github.com/the-omega-institute/trureturing-experiments/pull/3848)
