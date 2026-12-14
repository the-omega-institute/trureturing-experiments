# Independent review of the fixed Pell point residues

The independent sweep reproduces all 30 returns in the root snapshots. It also reproduces both joint affine closures and all their projected reachable sets. The draft needs to state that the score exclusion is for nonempty finite addressed words, define the point as $t=(1-c)/2$, and specify that its shortest row witnesses end in side row 1 or 2. At points 0 and 1, the lexicographically first shortest side word is `1`. The shortest word with a signed matching native terminal is `2`, attained at zero-based address `[2]`. The empty word ties at every retention. At $c=0$, the primitive relation $2X-1$ vanishes both at $t=1/2$ and at $3\bmod 5$, so including the empty word would make the stated exclusion false. The draft's line 11 can cite the completed independent replay. [Reviewed draft](inputs/root/residue-followup.md) · [Independent results](runs/final/stdout)

## Fixed point sweep

The checker starts from the block state $(4,1,2,0,0)$ and evaluates each chronological row at the same point. It computes the whole raw closure and the whole quotient by scalar units for every point, then runs a separate breadth-first search that replicates the root's stop at the first zero. A row step sends a unit multiple $uA$ to $u^2$ times the successor of $A$, and the comparison is linear. Unit orbits therefore preserve every subsequent zero test. Enumerating each orbit also covers states with no unit coordinate, which do occur outside the two joint affine families. Every full graph contains the seed and all successors. The raw and unit-orbit searches agree on the first zero in breadth-first order with rows $1,2,3$ ascending. [Checker](check.py)

In the tables, “Seen” is the number of projective states discovered at the root's stopping point. “Projective” and “Raw” give the complete closure sizes even after a first zero. A dash means every side comparison is nonzero.

| Modulo 5 point | Seen | Projective | Raw | First zero side word | First matching zero word |
| ---: | ---: | ---: | ---: | :---: | :---: |
| 0 | 1 | 2 | 2 | `1` | `2` |
| 1 | 1 | 4 | 4 | `1` | `2` |
| 2 | 4 | 5 | 9 | `31` | `31` |
| 3 | 3 | 3 | 5 | — | — |
| 4 | 3 | 5 | 9 | `11` | `11` |

| Modulo 25 point | Seen | Projective | Raw | First zero side word | First matching zero word |
| ---: | ---: | ---: | ---: | :---: | :---: |
| 0 | 1 | 3 | 3 | `1` | `2` |
| 1 | 1 | 13 | 21 | `1` | `2` |
| 2 | 285 | 285 | 760 | — | — |
| 3 | 20 | 20 | 41 | — | — |
| 4 | 10 | 193 | 557 | `31` | `31` |
| 5 | 3 | 4 | 4 | `11` | `11` |
| 6 | 8 | 21 | 37 | `31` | `31` |
| 7 | 285 | 285 | 764 | — | — |
| 8 | 20 | 20 | 41 | — | — |
| 9 | 313 | 313 | 955 | — | — |
| 10 | 3 | 4 | 4 | `11` | `11` |
| 11 | 8 | 21 | 37 | `31` | `31` |
| 12 | 221 | 221 | 792 | — | — |
| 13 | 14 | 14 | 25 | — | — |
| 14 | 313 | 313 | 1061 | — | — |
| 15 | 3 | 4 | 4 | `11` | `11` |
| 16 | 8 | 21 | 37 | `31` | `31` |
| 17 | 285 | 285 | 792 | — | — |
| 18 | 20 | 20 | 41 | — | — |
| 19 | 313 | 313 | 1093 | — | — |
| 20 | 3 | 4 | 4 | `11` | `11` |
| 21 | 8 | 21 | 37 | `31` | `31` |
| 22 | 7 | 189 | 376 | `31` | `31` |
| 23 | 20 | 20 | 41 | — | — |
| 24 | 313 | 313 | 965 | — | — |

## Addressed collision witnesses

The checker rebuilds all 576 frames and 36,864 addressed edges from the fixed 64 gate matrices. It verifies the pulled-back diagonal projection on the five block basis elements at every frame and identifies the signed matching Bell terminals by conjugation. It also constructs the 24 reachable frame subsets. Combining these subsets with the raw state search checks the shortest signed matching word independently of the unrestricted side-word search. The checker replays each such witness by full $4\times4$ matrix conjugation, pinch and square in the fixed laboratory basis. [Pinned model](inputs/r603/mod25-suffix-independent/frame-model.json) · [Witness ledger](runs/final/stdout)

| Modulus | Point or points | Rows | Zero-based addresses | Terminal sign |
| ---: | :--- | :---: | :--- | ---: |
| 5 | 0, 1 | `2` | `[2]` | +1 |
| 5 | 2 | `31` | `[8,8]` | +1 |
| 5 | 4 | `11` | `[0,10]` | +1 |
| 25 | 0, 1 | `2` | `[2]` | +1 |
| 25 | 5, 10, 15, 20 | `11` | `[0,10]` | +1 |
| 25 | 4, 6, 11, 16, 21, 22 | `31` | `[8,8]` | +1 |

For both joint affine exceptions the word `31` ends at a signed matching terminal. At 4 it gives raw state $(16,11,10,9,14)$, and at 22 it gives $(14,9,5,11,16)$. Both have zero cleared comparison. The previously recorded word at addresses `[11,16]` returns raw comparison 10 at 12 modulo 25 and 0 at 2 modulo 5. The modular laboratory trace is zero in every listed collision. The witnesses certify a cleared residue comparison. A real score claim requires the real recurrence, a signed matching terminal and a shared physical retention. [Prior point proof](inputs/r603/mod25-suffix-independent/r597-primitive.md) · [Independent controls](runs/final/stdout)

## Joint affine closure and Lean scope

For a base point $b$ and digits $d=0,\ldots,4$, the checker evaluates all five lanes at $b+5d$ and recovers their coefficient pairs. Products of two increments divisible by 5 vanish modulo 25. For a unit $a$, the inverse of $a+5d\beta$ is $a^{-1}-5d\beta a^{-2}$ modulo 25. Since the lanes reduce to the same state modulo 5, the first unit index agrees and this inverse proves preservation of the normalized affine form. The checker verifies this on both complete joint closures and tests both side reads on every pair and every lane. Each projected set equals the independently computed single-point closure. [Joint replay](runs/final/stdout)

| Base modulo 5 | States | Edges | Lifts in lane order | Projected sizes | Zero lift |
| ---: | ---: | ---: | :--- | :--- | ---: |
| 2 | 285 | 855 | 2, 7, 12, 17, 22 | 285, 285, 221, 285, 189 | 22 |
| 4 | 313 | 939 | 4, 9, 14, 19, 24 | 193, 313, 313, 313, 313 | 4 |

The modulo-5 certificate at 3 contains exactly five raw states, three unit orbits, 15 transitions and 10 nonzero side comparisons. The audited source applies the shared threshold theorem to a primitive integer relation $Q$ whose rational image is irreducible, whose real root is $t=(1-c)/2$, and whose reduction vanishes at 3. Its conclusion excludes a squared score of $196/25$ for nonempty finite addressed words with a common $c\in[0,1]$. The reduction from the five lifts $3,8,13,18,23$ uses the ring map from modulo 25 to modulo 5. The independently checked modulo-25 Lean table at 12 has 221 entries, 663 transitions and 442 nonzero side comparisons. The prototype and consolidated table data agree exactly. The Lean source was audited and its existing receipts preserved. The independent run checked the tables with integer arithmetic. The global crossing's arithmetic type, finite attainment there and strict finite overshoot remain open. [Modulo-5 declaration](inputs/root/Mod5RootThree.lean) · [Modulo-25 declaration](inputs/root/PellLaboratoryMod25Threshold.lean)

## Replay and receipts

Run `python3 -IBS check.py` from this directory. The final and repeat runs exit 0 with empty stderr and byte-identical stdout. The first run failed because it assumed a unit coordinate at every point. The second failed because it treated every shortest side word as having a signed matching address, which the frame search disproved at 0 and 1. The input manifest records original paths, byte counts and SHA-256 hashes. It preserves the selected R603 and R604 receipts, the root's original sweep outputs, Lean inputs and original failed and successful exit receipts. Book verification uses hosted CI. [Manifest](inputs/manifest.json) · [Run receipts](runs)
