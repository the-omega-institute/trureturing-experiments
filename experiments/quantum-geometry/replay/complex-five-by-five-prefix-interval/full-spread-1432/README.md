# Five-mode complex Gram experiment at 14.32

Run `python3 -IBS replay_1432.py` with standard-library Python 3.9 or newer and assertions enabled. Supply the script’s path from any working directory. The driver checks the inputs by SHA-256, recomputes all four closed intervals, compares each inherited receipt and then the complete receipt byte for byte, and emits the checked JSON on success. The relocation test used Python 3.11.2. [Derivation](proof.md) · [Exact receipt](trial-1432.exact.json)

For a Hermitian positive semidefinite Gram on ℂ⁵ ⊗ ℂ⁵ with unit complex product cap, the maximum sum of the top five eigenvalues is strictly below 358/25. Use one fixed least-spread pencil after cap-preserving top-five truncation. The closed spread intervals are [0, 263/1000], [263/1000, 397/1000], [397/1000, 1621/4000], and [1621/4000, 68/125]. The replay includes the seams, repeated squares, and the zero bottom-square face.

## Runtime dependencies

| Input | Role |
| --- | --- |
| `verify_full_spread.py` | Byte-identical guarded #3652 source at `85533f3dcda327d6e50ea7f42e6eb79cbed45ce8`. The parent-directory source supplies the two-harmonic checker with completed coverage on both axes, directed roots, quadratic extrema, and closed partitions. |
| `verify_reference_secant.py` | Byte-identical #3653 source at `0dd7d41d1b907420f88927242e93647ac20deb18`. The parent-directory source loads the guarded #3652 source and supplies the signed affine and radical comparison used by the R351 upper-tail replay. |
| `r350_low.py`, `r351_upper.py`, `r353_seam.py` | The three inherited verifiers, with finite schedules embedded. Each has a matching `.exact.json` from the original certificate. |
| `schedule.txt` | The 134 closed central panels and their marks from R354, with both rational endpoints explicit. The driver validates the partition before any panel computation. |
| `trial-1432.exact.json` | R354’s full receipt with local filenames and updated SHA-256 values for the three portable inherited drivers. The arithmetic and coverage fields match R354 exactly. |

R350 uses a private parameter namespace over the guarded #3652 source. The adapter restores the inherited `fine` and `perpendicular_cut` options, keeps the R350 gains and margin rules, and preserves the guarded harmonic checker. The small `marked_defect_only` helper comes from the 14.33 driver. R351 retains the erased-floor range guards from R354. R353 constructs its frontier metadata using the freshly checked R350 and R351 receipts. The driver runs from this directory tree using Python’s standard library. The 14.33 and 14.329 wrappers and the standalone #3652 high-band receipt are outside its call graph.

## Analytic dependencies

The arithmetic verifies the finite inequalities and closed joins in the proof. Applying the inequalities to Gram matrices uses the cap-preserving truncation, fixed-pencil Haar budget, the rank-three Chern crossing and witness selection, and the two-harmonic erased-norm bound. It also uses the R350 first-order moderate-band bound, R351 upper-tail principal-minor bound, R353 seam and secant estimates, R353 quadratic cofactor floor, and the R353 four-slice witness charge.  [Full-spread proof](../full-spread.md) · [Secant comparisons](../trial-14329.md) · [Proof of the 14.32 bound](proof.md)
