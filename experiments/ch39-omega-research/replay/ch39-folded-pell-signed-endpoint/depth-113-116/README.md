# Rooted Pell strict-excess exclusions at depths 113 and 116

At the full accepted fixed-strength tail crossing `τ`, every rooted native word of depth 113 or 116 has squared Bell score at most `196/25`, under the premises of the signed endpoint proof. This is a strict-excess exclusion at the crossing. The conclusion permits equality and is restricted to these two depths. [Signed endpoint proof](../tight-gap.md)

## Model and inherited data

Use the definite-sheet Pell seed `(2,1,1,-2)`, all 64 native J.5 addresses, chronological rows, constant retention `c = 1 − τ`, pinching followed by trace-normalized squaring, and the fixed sheet-blind arm `ZZ+ZX+XZ−XX`. The physical root is tag 0, with `(R,k,t,h) = (3/4,0,0,0)` and `k = s²`. Use the invariant transverse box, uniquely matched charts and differentiability, same-strength admissible tail realization, and full accepted tail maximum specified in the signed endpoint proof. The crossing lies in the pinned closed strength bracket and every strict hit lies in the inherited closed terminal ratio window `J`.

The pinned #3794 report supplies the 58 canonical length-74 suffixes and their exchanges. The pinned #3795 report supplies the R529 direct signed endpoints. The checker reconstructs each combined upper by taking the minimum of that direct upper and the rebased #3794 upper against tail E. Twenty-nine suffixes survive. [#3794 signed gap](../tight-gap.md) · [#3795 finite replay](../finite-100/README.md)

The input fixture contains the comparator loops, endings, repetition counts, and integration cell counts transcribed from the pinned R533 and R535 science data. Its source digests identify those data, the R537 screen and the independent R539 audit. The checker reconstructs the R533 suffix tree, evaluates the 50 negative bounds, and evaluates the five R535 comparisons. Three of the latter exclude strict excess, leaving two length-80 suffixes. It checks root access, loop repeatability, and accepted endings in both orientations. The signed comparisons start from the full invariant box at the first cut of the candidate and comparator. At matched terminal ratio in `J`, the shared-row adjoint and integration enclose the log-score difference for any older prefix, using the inherited realization of the comparator tail. [Input fixture](inputs.json)

## Exact count and first ratio cut

Each DFA row flips parity. A canonical suffix in any of the four stages sends odd inlet tags to 10 and even tags to 14. Its exchanged suffix sends odd tags to 9 and even tags to 4. Thus each prefix and canonical suffix contribute one physical orientation. Row exchange preserves `R,k,t` and the score, reverses `h`, and sends physical root 0 to canonical tag 2 in the reflected calculation.

The exact rational product bounds from retention and the uniform side multiplier decrease with the number of center rows. Testing the neighboring counts brackets the unique possible count, both at the terminal window and at each of the 58 inherited suffixes. For a prefix with `n` rows and `j` centers, the multiplicity is `binom(n,j) * 2**(n-j)`.

For each of the two length-80 survivors, the checker repeatedly divides the downstream ratio interval by the positive row multiplier and intersects the next transverse state with its forward image. With terminal ratio in `J` and transverse states initialized to the invariant box, these updates retain every compatible trajectory. The prefix calculation groups words by center count, the number of equal adjacent side pairs minus unequal adjacent side pairs, and the last three rows. Each class encloses all its prefix states by outward row propagation and coordinatewise hulls. Both recurrences use the same outward `2**448` grid. The lowest prefix ratio exceeds the highest admissible suffix inlet ratio for each survivor.

| Cut | Depth 113 | Depth 116 |
|---|---:|---:|
| Physical terminal tag | 10 | 4 |
| Required total centers | 38 | 39 |
| #3794 frontier | 235,048,198,875,100,623,486 | 6,346,301,369,627,716,834,122 |
| Required center count | 30,559,466,372,594,663,424 | 797,355,395,958,913,892,352 |
| After #3795 signed cut | 15,279,733,186,297,331,712 | 398,677,697,979,456,946,176 |
| After R533 | 4,023,465,636,003,840 | 104,158,348,991,004,672 |
| After R535 | 1,623,503,677,685,760 | 41,999,334,270,566,400 |
| Strict lower bound on first ratio gap | 69/100000 | 775/100000 |
| After the first ratio cut | **0** | **0** |

## Replay

Run from the Experiments repository root with Python 3.10 or later. The first two commands generate the immutable inputs for the last command. The final report includes the exact integer endpoints, sign bounds and counts.

```bash
set -e
supplier=experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint
python3 -EBS "$supplier/tight_gap.py" > tight-gap.json
python3 -EBS "$supplier/finite-100/replay.py" tight-gap.json > finite-100.json
python3 -EBS "$supplier/depth-113-116/replay.py" tight-gap.json finite-100.json > depth-113-116.json
```
