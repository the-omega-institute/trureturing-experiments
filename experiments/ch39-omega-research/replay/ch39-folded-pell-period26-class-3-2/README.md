# Pell period-26 exclusion for class (3,2)

This experiment excludes a positive nonseed returning payload with
`L = 2(u+v)/(1+t) >= 14/5` at any eligible marked phase of class (3,2).
It covers the fixed-strength accepted closure `K_eta` and the fiber
`J_eta` of the joint accepted word-graph closure. The model uses the
definite-sheet Pell seed `(2,1,1,-2)`, native J.5 pinching and normalized
squaring, and the fixed Bell readout. Every beat uses the same retention
`c = 1 - eta` in the **closed** interval
`[0.8128804, 0.812899059431737]`. In R508 this interval came from the
uniform ceiling `eta_* <= 0.1871196` and a strict finite native excess
at `eta = 0.187100940568263`.

## Reproduce

Run with standard-library Python 3.10 or newer. The first command
recomputes the census. The second regenerates the entire exclusion and
checks the SHA-256 of each full ledger against the accepted artifacts.
It prints the verified scope and counts as JSON. Omit `--ledger-dir`
to keep the ledgers in memory. Omit `--jobs` to run in one process.

```sh
python3 -B replay.py --census-only
python3 -B replay.py --jobs 8 --ledger-dir ledgers
```

## Count and acceptance premises

The landed periodic-attainment and threshold comparisons supply the
return and terminal restrictions used here. A positive return of length
26 has 17 side-row steps (rows 1 and 2) and nine row-3 steps. At the
inclusive threshold, the marked accepted phase ends in `132` or
`231` in either closure. Class `(r,b) = (3,2)` has three cyclic
row-3 gaps and two direct changes between side rows.

In the `132` orientation, start at the row 2 after the marked
changing singleton gap and list the 16 internal edges between side
letters. Choose two of those edges for the internal gaps and two of
the remaining 14 for direct switches. The side-letter cycle changes
side an even number of times. The marked gap and the two direct
switches contribute three changes, so exactly one of the two internal
gaps changes side. The eight unmarked row-3 steps have seven positive
splits between the internal gaps. The count per orientation is
`binom(16,2) * binom(14,2) * 2 * 7 = 152880`. The ordered edge
choices and gap lengths can be recovered from the marked word.

The replay uses the landed 16-state native acceptance quotient
(64 addresses acting on 576 frames). An internal gap contains two
consecutive row-3 steps and prevents an outer accepting return.
The replay verifies the unique accepting return tag, 10 for `132`
and 4 for `231`, for each word. It also checks primitivity and
enumerates the distinct rotation orbits.

| Suffix-132 phases | Suffix-231 phases | Rotation orbits |
| ---: | ---: | ---: |
| 0 | 1 | 131,040 |
| 0 | 2 | 3,640 |
| 1 | 0 | 131,040 |
| 1 | 1 | 14,560 |
| 2 | 0 | 3,640 |

There are 305,760 marked phases, 283,920 rotation orbits and 141,960
rotation orbits modulo row exchange. The exchange pairs distinct
orbits and interchanges the recurrent DFA state pairs `(4,10)`
and `(9,14)`.

## Interval cover

The canonical `132` calculation works with
`(R,W,t,h) = (v/u, u^2+v^2, t, d/v)`, with the sign of `h`
oriented toward row 2. A side-row input uses `sigma = -1` for row 1
and `sigma = +1` for row 2. With `e = (1-c)/(1+c)`, the ratio
factor is `(1 + e*sigma*h)/(1-e)` and the outgoing signed coordinate
is `sigma*g_e(t)*g_e(sigma*h)`, where `g_e(x) = (e+x)/(1+e*x)`.
Row 3 multiplies `R` by `c` and sends `h` to `t*h`.
Swapping the two side rows and reflecting `h` fixes the seed and
preserves `R,W,t,c,L`. An interval `[a,b]` for `h` reflects to
`[-b,-a]`. This transfers the cover to `231` with the corresponding
terminal bounds and accepting tag.

The initial box uses the landed bounds at the terminal side-row
output. The disk and the score bound give `3/4 <= R <= 4/3` and
`W >= (49/50)*(1+t)^2`. The side-row caps and floors give
`T <= t <= M` and `Lambda <= h <= H` as defined in the kernel.
The threshold-suffix premise gives
`t >= 51667097/10^12` and `h <= -47620758/10^12` before the
last side row in the canonical orientation. The closed inequalities
are outward enclosures of the inherited strict bounds.

The replay rounds outward on the integer grid of denominator
`10^16`. It requires a unit multiplier for a return, intersects
the station boxes with the row relations in both directions, and
enforces the inclusive squared-score inequality `L^2 >= 196/25`.
With `F(c) = (1+c)^17/(2^17*c^8)`, the product of the side-row
numerators has an interval in `(0,21/20)`. For a fixed coefficient
`a` in that interval the replay verifies `|(a F)'| < 1/2` over
the parent retention bracket. This justifies the retention
contraction from each endpoint. Both children of every midpoint
split are closed and meet at the midpoint. A leaf is rejected only
when a necessary condition fails strictly.

| Canonical pass | Cumulative excluded phases | Open phases | Open boxes | Work |
| --- | ---: | ---: | ---: | --- |
| R508 first pass | 140,235 | 12,645 | 22,421 | 587,716 block maps |
| R508 refinement | 148,508 | 4,372 | 6,916 | 6,064 splits and 102,915 sweeps |
| R509 continuation | 152,880 | 0 | 0 | 77,373 splits and 427,386 sweeps |

The last pass has 84,289 strict rejection leaves. Its deepest leaf
has depth 12. Row exchange gives 297,016 cumulative exclusions after
R508 and 8,744 additional exclusions in R509, for 305,760 in all.

The arithmetic kernel follows the landed Book #8453 period-26 map
and the R507 cyclic contractor. The three SHA-256 checks bind the
regenerated ledgers to the R508 first-pass and refined critical-band
covers and the R509 exhaustive continuation reviewed in R510.
The model and comparison premises come from the landed
`ch39-folded-pell-periodic-attainment.md`,
`ch39-folded-pell-threshold.md` and
`ch39-folded-pell-native-language.py`.
