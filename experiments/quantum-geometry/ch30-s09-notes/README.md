# Notes behind Section 30.9

Section 30.9 of *Geometric Intuition for Quantum Computing* works out many examples with aperiodic strips, chairs of seven cubes and clocks driven by the zeros of the zeta function. This directory gives the definitions and full proofs for the results that the section only states, and one check program per note. The proofs are written proofs. They are not checked by a proof assistant. Where a limit over actual zeros is stated, the note names the theorems it uses.

| Note | Program | Section | Result in one sentence | Checks |
| --- | --- | --- | --- | ---: |
| [Direction of a strip](strip-direction-xor.md) | [program](strip-direction-xor.py) | §30.9.2 | Five comparisons of route bits tell the direction of an intact Spectre strip and ten tell it with one faulty channel, also from averages over the zeros up to height $2^{36}$. | 33 |
| [Short periods in a strip window](strip-short-period-window.md) | [program](strip-short-period-window.py) | §30.9.2 | Some window of 1360 rows can be completed with period 433, and no window of 1361 rows has a completion of period at most 495. | 14 |
| [Total count of two-turn rows](strip-total-count-fit.md) | [program](strip-total-count-fit.py) | §30.9.2 | The exact distance between the aperiodic count law and the best periodic imitation is given for windows of 488 and 3842 rows and in general. | 25 |
| [Whole-row faults](strip-row-fault-window.md) | [program](strip-row-fault-window.py) | §30.9.2 | With up to 30743 faulty rows the shortest window that excludes the vertical shifts 1 to 495 has 242048 rows. | 7 |
| [Mystic mark and the records modulo 7](spectre-local-mark.md) | [program](spectre-local-mark.py) | §30.9.2 | The two-tile mark can be read from tile poses, and five coherences on the clock of the prime 7 separate all 24 records. | 23 |
| [Undecided histories by central count](chair44-central-count-transfer.md) | [program](chair44-central-count-transfer.py) | §30.9.3 | The weights of undecided Chair44 histories by lattice index follow from two triples of poles, and the number of frames at a fixed index is asymptotically normal. | 17 |
| [Yaw of the central chair](chair-yaw-moments.md) | [program](chair-yaw-moments.py) | §30.9.3 | A turn by 60 degrees is invisible in the projected mass, and the first moments that see the yaw have degree 4, or 6 after projection. | 14 |
| [Five clearance exposures](chair-clearance-exposures.md) | [program](chair-clearance-exposures.py) | §30.9.3 | The two waist routes have joint laws at distance at least 0.0062626 for offsets up to 0.02, and the laws first coincide at the offset 0.0392771. | 13 |
| [Safe starting yaws](chair-swept-yaw-window.md) | [program](chair-swept-yaw-window.py) | §30.9.3 | The two-turn sweep between withdrawn outer chairs is safe exactly for a window of starting yaws of length 0.0166957, and the one-turn sweep always collides. | 15 |
| [Overlap after seven laps](chair-seven-lap-overlap.md) | [program](chair-seven-lap-overlap.py) | §30.9.3 | After seven laps the overlap volume is 0.268002 and the volume in the notch 0.950604, and every wrong quarter turn has 18 shared panels instead of 21. | 11 |
| [Sixty-three equal letters](throat-register-window.md) | [program](throat-register-window.py) | §30.9.3 | The phases for which two routes agree on 63 letters and differ on the next one form one interval, whose length is the limiting frequency over the zeros. | 13 |
| [Alternating readings at the joins](waist-flip-code.md) | [program](waist-flip-code.py) | §30.9.3 | Exactly one code, up to complement, alternates 495 times in a row with positive probability $55-433\lambda$, and no code alternates 496 times. | 13 |
| [Words of the prime clocks](prime-clock-words.md) | [program](prime-clock-words.py) | §30.9.4 | Two of the 32 parity words of five exposures are missing, and the note gives the sharp change of the exposure heights, or of the common step, that brings them back. | 14 |
| [Contact windows and strict neighbours](chair-contact-window-neighbours.md) | [program](chair-contact-window-neighbours.py) | §30.9.4 | At the critical error the lower neighbour of a target height is compatible with a limiting share $\delta/\pi$ of the zeros, about 10.41 percent, and the upper one is not compatible for large zeros. | 14 |

The programs use the Python standard library and the shared file [exact_tools.py](exact_tools.py), which holds rational enclosures of logarithms, $\pi$, arctangents and square roots. Run them from the root of the repository:

```sh
for f in experiments/quantum-geometry/ch30-s09-notes/*.py; do
  case $f in *exact_tools.py) ;; *) python3 "$f" || exit 1 ;; esac
done
```

Each program prints its checks, ends with `PASS <n> checks`, and exits with a non-zero status if a check fails. All together take less than a minute.

Some programs also compare the exact results with a floating-point search. Their output and the notes say where. External theorems are cited with author, title and year. The notes say so when the original was not consulted.
