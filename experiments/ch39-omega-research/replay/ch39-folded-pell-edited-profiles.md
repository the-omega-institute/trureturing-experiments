# Six edited Pell tails falsify one optimized candidate

Fix the native definite-sheet Pell preparation, common retention
and terminal Bell readout. Set the strength to
(0.18710109666216353614422) exactly. The reference tail repeats (123)
to the left of the terminal suffix `12132132`. Six changes of the
earlier rows of this tail yield admissible profiles whose scores
strictly exceed (14/5) at this strength. The reference profile's
maximum over terminal ratios is strictly below (14/5).

| Terminal suffix after the left-infinite repetition | Enclosure of the optimized squared-score excess in units of (10^{-36}) |
| --- | ---: |
| `12132132` | ([-130431514828702,-42450001600897]) |
| `11322312312312132132` | ([27170592784495,27178903834315]) |
| `12322312312312132132` | ([18733024009105,18741334920545]) |
| `21322312312312132132` | ([27060156299834,27068467210565]) |
| `22322312312312132132` | ([15780476347064,15788787363054]) |
| `31322312312312132132` | ([21608484640847,21616795626390]) |
| `32322312312312132132` | ([13399812034995,13408123015370]) |

The replay takes the final 194 rows of each tail and propagates the
common outward rational row map starting on the zero transverse
graph. A fixed rational compensated inlet determines the terminal
ratio. We propagate a first derivative in this inlet and recover
the derivative of log squared score with respect to log terminal
ratio using the chain rule. The inlet-to-terminal ratio derivative
has a strict positive lower endpoint for each trial.

Write (f) for the log squared guide score. The maximizing ratio
for either eligible last-three-row suffix lies inside ([3/4,4/3])
and (f''le-3/10) on that interval in log ratio coordinates. At a
certified interior trial (x), it follows that (f(x_*)le
f(x)+f'(x)^2/(2(3/10))). If this last rational correction is
(uin[0,1)), then (exp ule1/(1-u)) gives an exact rational
upper bound for the best guide score. The same guide trial gives a
lower bound. [Ratio curvature and optimizer bounds](ch39-folded-pell-profile-curvature.md)

At a matched ratio the guide's squared score differs from the
corresponding profile by at most (5(7/10)^{194}), uniformly over
the ratio interval of both maximizers. Add this error once to each
upper bound and subtract it once from each lower bound. The row map
and score are those used for finite witnesses. The final table uses
outward rounding of these differences, with squared threshold
(196/25). [Native row and score replay](ch39-folded-pell-finite-excess.md) ·
[Uniform terminal matching](ch39-folded-pell-all-tags-closure.md)

The replay enumerates the rooted routes from the native DFA, finds
the loop cuts for two consecutive repetitions of (123) and verifies
the accepting tag after each suffix. The side exchange checks the
mirror suffix and all matching tags. Exact-tag steering places these
admissible profiles in the fixed-strength and joint positive depth
tails. Strict score excess there gives finite histories at the same
strength by approximation. Continuity of one such finite history
gives a strictly larger admissible strength. The calculation
falsifies the reference as a global maximizer and leaves the full
critical itinerary and finite attainment open.
[Native address language](ch39-folded-pell-native-language.md) ·
[Fixed and joint positive depth tails](ch39-folded-pell-all-tags-closure.md)

```bash
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-edited-profiles.py
```
