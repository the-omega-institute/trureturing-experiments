# Depth-124 weak-hit replay

This replay reduces the conditional ceiling to zero for accepted, rooted
depth-124 words at the archived fixed-strength crossing. It uses the inclusive
weak-hit reduction for \(H_w(\tau)\ge196/25\), the pinned R528/R529 suffix and
inlet cover, the exact-tag admission of the matched guide, and the weighted
transfer bound. The endpoint input carries the exact rational and dyadic
window data. These premises set the domain for the census and comparisons.
[Endpoint input](../tie-124/endpoint-window.json) · [Tie replay](../tie-124/README.md)

| Stage | Newly excluded | Conditional ceiling |
|---|---:|---:|
| Landed #3807 phase screen | | 317,140,712 |
| Landed one-run and four-run cuts | 278,762,776 | 38,377,936 |
| Physical `1111` phase `(29,29)` | 3,604,680 | 34,773,256 |
| Three more physical `1111` phases | 658,502 | 34,114,754 |
| Tie-safe whole suffixes and the physical `2322` final-`33` prefix restriction | 29,835,970 | 4,278,784 |
| Residual physical `2322` | 1,020,160 | 3,258,624 |
| Physical `1322` in the three remaining cells | 3,258,624 | 0 |

The replay compares the entire landed, tie, and `2322` JSON receipts byte for
byte. It also retests all landed one-run cuts against the larger tie-safe
window and matches the landed receipt's per-suffix counts. For the four
`1111` cells it compares exact rooted tag counts with the R544 and R546
receipts, reproduces the R546 uniform Bell interval on its original window,
and reruns the comparison on the tie-safe window using the same endpoint
arithmetic as the tie stage. This implementation independently certifies
positive guide bracketing margins, which are slightly smaller than the
archived R546 margins. The four cells have the same physical suffix and
inlet cut, so the enlarged-window strict bound covers all four. The tie
replay reconstructs the ledger by full keys and checks the disjoint
final-`33` prefix restriction before the `2322` interval census.
[Archived R544 receipt](original/r544-phase29-receipt.json) · [Archived R546 audit](../tie-124/r546-phase-audit.json)

For `1322`, the replay generates native stdin from the earlier ledger, the
landed DFA and strength bracket, and the exact endpoints. It reuses the
signed integer chart and prefix enumerator from `2322` and checks the extracted
fragments against R553's recorded source hashes. It independently counts the
three cells by root-derived tag and trailing-center run capped at two, and
replays every extremal word under the landed signed recurrence and its side
exchange. The native stdout, stderr and exit are compared byte for byte.
Every numerical field and witness in the R553 certificate is compared
exactly. The certificate's historical seed path and historical file hash
table are provenance metadata. The exact historical certificate is included
with those fields intact.
[Native checker](tail.cpp) · [Archived certificate](original/certificate.json)

## Original input and reproduced output

The generated native stdin matches the archived bytes, including the exact
outward window `[72169759787369431, 72169759787369432] / 2^56`.
[Archived stdin](original/tail.stdin) · [Archived stdout](original/tail.stdout) · [Archived exit](original/tail.exit)

The reproduced `1322` census has 3,258,586 below, 38 above, and zero
overlapping joins. Its smallest certified gap is `590060633969 / 2^56`.

## Run

Run from the experiments repository root. Use Python 3.10 or newer and
a C++17 compiler with signed 128-bit integers and UBSan. The `2322` stage uses
a temporary compiler directory beside its source. Pass a fresh path for the
`1322` build and runtime captures.

```bash
phase=experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase
env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS "$phase/closure-124/replay.py" depth124-capture
```

The phase sources are pinned to the landed experiments #3807 squash commit
`b9397cfe95b7e98fa2e634862763bf58c4253e15`. The landed loader checks the
finite-excess recurrence and the terminal-language DFA by SHA-256. File
resolution is relative to the replay sources and the selected capture path.
