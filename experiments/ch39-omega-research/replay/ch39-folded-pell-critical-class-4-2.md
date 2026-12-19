# Book #8453 period-26 exclusion for class (4,2)

The interval certificate excludes every eligible marked phase of class
`(r,b)=(4,2)` at `L >= 14/5` for all `c` in the closed retention band
`[0.812880400, 0.812899099]`. The domain is positive nonseed returns in
the fixed-strength accepted closure and the joint accepted word-graph
closure fiber. Here `c = 1 - eta`. The deposited depth-75 finite witness
exceeds the threshold at `eta = 0.187100901` and the uniform ceiling
gives `eta_* <= 0.1871196`. Continuity of the fixed finite history places
`c_*` inside the tested band. The replay takes these independently
verified bounds as inputs. It includes both endpoints of the interval
and the score equality `L^2 = 196/25`. [75-beat certificate](ch39-folded-pell-period26.md) · [Return constraints](ch39-folded-pell-periodic-attainment.md)

## Reproduce

Run from the repository root with Python 3.10 or newer and a C++17
compiler with signed 128-bit integers and the undefined-behavior
sanitizer. The entry point uses `g++` by default and honors `CXX`.

```sh
time python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-critical-class-4-2.py
```

The Python entry point and adjacent C++ source are sufficient in a
writable scratch directory. The program compiles the radial census into
a temporary directory under the working directory. It recomputes the
interval covers in memory one phase at a time and prints a compact JSON
summary. The per-phase digests authenticate the complete R501, R502 and
R503 trees. The R505 digest authenticates the complete clipped ledger
including each original R501 branch, R502 continuation branch, R503
branch and final split and rejection path. All reference digests are
embedded in the entry point.

A clean-directory run with only the two source files took 54.298
seconds wall time including compilation. Peak child RSS was 119,524
KiB, and the JSON summary was 2,802 bytes. The measurement used Python
3.11.2 and GCC 12.2.0 on an Intel Core i9-13900KF.

## Exact coverage

The inherited period-26 reduction gives 17 side rows, nine row-3 steps
in four cyclic gaps, two direct side switches and at most three
nonsingleton side streaks. The singleton gap at the mark changes side
and the total number of sign-changing gaps is two or four. Each
orientation has four admissible sign assignments per relaxed profile.
The radial census enumerates 1,260, 31,500 and 189,000 relaxed profiles
with one, two and three nonsingleton streaks. This accounts for 887,040
marked phases per orientation before exclusion.

| Stage | Residual phases per orientation | Residual boxes per orientation |
| --- | ---: | ---: |
| Radial prefilter | 1,694 | |
| R501 return-map cover | 606 | 2,912 |
| R502 per-parent continuation | 509 | 34,343 |
| R503 overlay | 474 | 54,150 |
| Closed critical-band intersection | 5 | 242 |
| Final cyclic contraction | 0 | 0 |

The R503 overlay consists of 31,968 distinct R502 lineages. Its 53,908
boxes strictly above the critical band account for 469 complete phases
per orientation. The in-band roots belong to 69 R502 lineages in each
orientation. The pair of columns below identifies the exact ten
in-band marked paths. Box, split and strict-leaf counts apply to each
member of a pair.

| Suffix 132, DFA tag 10 | Suffix 231, DFA tag 4 | Boxes | Splits | Strict leaves |
| --- | --- | ---: | ---: | ---: |
| `13222222222222333333132132` | `23111111111111333333231231` | 46 | 5 | 51 |
| `31111111111113333332312132` | `32222222222223333331321231` | 45 | 0 | 45 |
| `32131111111111113333332132` | `31232222222222223333331231` | 82 | 70 | 152 |
| `32222222222223333331232132` | `31111111111113333332131231` | 10 | 0 | 10 |
| `32322222222222233333312132` | `31311111111111133333321231` | 59 | 12 | 71 |

The cyclic replay shares one retention interval across all 26
stations. It propagates the ratio and physical pinch radius in both
directions, propagates the trace and signed relative minus forward, and
uses the return multiplier and score as necessary conditions. The
outward integer grid has denominator `10^16`. The closed children
share the split midpoint. The replay checks tree topology, containment
and strict rejection margins. There were 752 canonical sweeps and 87
splits, ending in 329 strict leaves. The row exchange conjugates the
accepting DFA core and negates `h = d/v` while preserving `R, W, t, c, L`.
This transfers the closed cover to the second orientation, giving
1,774,080 total exclusions.

## Provenance

- R497 native result `6b1ef729e09352044a426048` supplies the marked
  class reduction and streak bounds.
- R500 `period26-next-class-pruning/period26_radial_bound.cpp` supplies
  the directed-rounding radial census. Its computed JSON SHA-256 is
  `9558ddd37748be868d2e4748ac0b3d134ad34475bac51ea3b543c8e76c7c1eb2`.
- R501 `period26-next-class-1694/period26_cover.py`, R502
  `period26-remaining606/continue_cover.py` and R503
  `remaining-period26-score-region/{refine,audit}.py` supply the
  return-map cover, the sharper inlet and parent continuation, and the
  cyclic contractor and overlay, respectively.
- The experiment's `ch39-folded-pell-period26-interval.py` supplies the
  physical interval map. The DFA table comes from
  `ch39-folded-pell-native-language.py`.
- R505 `period26-next-class-delta/critical-cover.json` supplies the
  verified critical ledger. The reconstructed bytes have SHA-256
  `4908f780f16fc87efa4684cb88428cba002705824e9baf1eac46de1851ca15ae`.
