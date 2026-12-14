# Book #8453 · Depth-104 residual branches 16 and 17

At the full accepted fixed-strength tail crossing τ, the replay excludes strict squared-score excess over `196/25` for **4,014,984,870** inherited residual words at depth 104. The words start at physical root 0, end at physical tag 4 and belong to zero-based branches 16 and 17 of the inherited pending ledger. Branch 18 has a separate review scope.

The fixed model uses the definite sheet `wwᵀ/10` for `w=(2,1,1,−2)`, all 64 native J.5 addresses, chronological rows 1, 2 and 3, fixed per-word retention `1−τ`, pinching followed by trace-normalized squaring, and the sheet-blind `ZZ+ZX+XZ−XX` readout. The replay conditions on the signed comparison with the admitted comparator E, the unique positive matched paths, the admitted fixed-strength all-tag tails and finite approximation, and localization of strict excess to the closed terminal ratio interval J. The landed reports supply exact τ and J. The chart starts at `(R,k,t,h)=(3/4,0,0,0)` and uses `0≤k≤1/16`, `0≤t≤137/10000` and `|h|≤137/10000`.

## Replay

Use Python 3.11 and a GNU C++20 compiler with signed 128-bit integers and UBSan. From a writable scratch directory, invoke the replay with the exact reports from [#3794](https://github.com/the-omega-institute/trureturing-experiments/pull/3794) and [#3795](https://github.com/the-omega-institute/trureturing-experiments/pull/3795).

```sh
python3 -B /path/to/depth-104-branches-16-17/replay.py gap.json finite.json \
  --suppliers /path/to/ch39-folded-pell-signed-endpoint \
  --trace partition.out > replay.json
```

The default supplier directory is the replay script’s parent directory in the repository layout. The report verifies both landed report hashes and hashes the reused Python suppliers. The two bundled files preserve the inherited branch ledger’s dyadic rows and the 243 completed midpoint prefixes. The replay regenerates the contextual gains, the 29 suffix inlets and the seven-sweep matched cuts from the landed interval and native language code. It checks their byte identities against the approved inputs.

## Disjoint accounting

Through row 18, a prefix must pass the inherited backward ratio union over all pending branches before it can count as residual. The scan removes the one already completed midpoint in each five-row part. For the residual prefixes, a second backward union uses the matched cuts for branches 16 and 17. Remaining words advance through their fixed suffix with four-coordinate interval intersections. Every exclusion uses strict separation. Both the optimized and UBSan scans reproduce the independent audit’s 243-part trace.

| Zero-based branch | Original words | Prior ratio exclusions | New residual exclusions | Unresolved |
| --- | ---: | ---: | ---: | ---: |
| 16 | 1,444,724,736 | 15,389,908 | 1,429,334,828 | 0 |
| 17 | 2,648,662,016 | 63,011,974 | 2,585,650,042 | 0 |
| Total | 4,093,386,752 | 78,401,882 | 4,014,984,870 | 0 |

The selected branches own zero words in the prior completed cells. The new counts comprise 3,180,976,728 exclusions through row 18, 833,467,666 from the backward union after row 18, and 540,476 from the fixed suffix intersections. The ledger after this bounded exclusion has 705,425,991,290,414 residual words across 299,553,358 midpoint cells.
