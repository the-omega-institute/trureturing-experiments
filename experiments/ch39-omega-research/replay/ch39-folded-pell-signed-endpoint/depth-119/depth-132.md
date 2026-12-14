# Strict native Bell bound at depth 132

At the full accepted fixed-strength Pell tail crossing, every accepted native
root-0 word of exactly 132 chronological rows has squared Bell score strictly
below 196/25. The model uses the definite-sheet seed `qqᵀ/10` with
`q = (2, 1, 1, -2)`, all 64 J.5 addresses, chronological pinching followed by
trace-normalized squaring, one retention per word, and the sheet-blind
`ZZ + ZX + XZ − XX` readout.

The [inclusive localization and inherited premises](README.md#inherited-premises-and-scope)
transfer a weak hit at the crossing to strict excess at the earlier strength
pin. The signed comparisons make 39, 169, and 107 strict cuts. The localization
keeps all 58 length-74 suffix pairs and requires a terminal ratio in the closed
window with numerators
`[340812054696626934419691248504601621552, 340812054696626934419691248567679116636]`
on the `2^128` grid.

The 58-row prefix reaches the eight even tags. From each of them every
canonical suffix ending in `132` reaches tag 14. Exchanging rows 1 and 2 gives
the physical suffixes ending in `231` at accepted tag 4. At full depth the
rooted DFA census has accepted words at tags 0 and 4. The localized cover has
273187464440282200425453013962 joins, all at tag 4.

The initial ratio is `3/4`. Throughout the closed strength bracket a center
multiplies the ratio by `c = 1 − η`, and a side multiplies it by
`(1 + σeh)/(1 − e)` with `e = η/(2 − η)` and `|h| ≤ M = 137/10000`. The side gain
lies between `(1 − e₋M)/(1 − e₋)` and `(1 + e₊M)/(1 − e₊)`, where the subscripts
are the closed bracket endpoints. Replacing a side with a center decreases
both bounds. For at most 44 centers, the lower bound on the ratio is strictly
above the closed window. For at least 45, the upper bound is strictly below it.
The two gaps on the `2^128` grid are
`20143643034312125994658976883772289649` above and
`3801420946603783482194514005843950395` below. The split covers all `3^132`
rooted row words, so the inclusive localization excludes equality as well.

The shared interval solver also screens the physical suffixes against prefixes
grouped by center count and the last three rows. Of the 87,696 classes, 29,754
are above the closed window and 57,942 are below it. With the shared solver's
outward rounding the smallest class gap is
`20550645463259843288854615287142550990 / 2^128`.

Generate or obtain the three pinned inputs using the [shared replay instructions](README.md#replay).
From the repository root, with those inputs in the working directory, run

~~~sh
signed=experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint
python3 -IBS "$signed/depth-119/replay.py" --depth 132 three-pair.json tight-gap.json adaptive.json > depth-132.json
printf '%s\n' 'd9713b8d3edac31d5059d2861b4a365e2e01435957a0f8af2336e6679b17d352  depth-132.json' | sha256sum -c
~~~
