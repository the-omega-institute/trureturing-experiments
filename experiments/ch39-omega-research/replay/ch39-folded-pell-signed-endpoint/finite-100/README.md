# Book #8453 · R529 finite ratio replay

At the full accepted tail crossing \(\tau\), the inherited exclusions and this exact replay exclude strict rooted squared-score excess at every positive depth through 100 and at depth 119. The depths still open through 120 are 101, 104, 107, 110, 113 and 116.

## Evidence replay

From the experiments repository root, first produce the tight-gap ledger
and then supply it to the finite replay.

~~~sh
replay=experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint
python3 -EBS "$replay/tight_gap.py" > tight-gap-report.json
python3 -EBS "$replay/finite-100/replay.py" tight-gap-report.json
~~~

The finite replay checks the ledger SHA-256 and consumes its tagged
suffixes and comparator enclosures. It reuses the landed grid and
native language suppliers. It checks the supplier file hashes saved in
[provenance.json](provenance.json). The generated JSON contains the
exact intervals, per-tag counts and intermediate certificate checks.
[Tight-gap derivation](../tight-gap.md) · [Three-pair reduction](../three-pair-gap.md)

## Assumptions

- Take the definite-sheet seed \(ww^T/10\) with \(w=(2,1,1,-2)\), all 64 J.5 addresses, and chronological rows \(1,2,3\). Use one fixed \(\eta\) per word, with retention \(c=1-\eta\), pinch then square and trace-normalize at each step. The sheet-blind readout is \(ZZ+ZX+XZ-XX\). The chart inlet is \((R,s,t,h)=(3/4,0,0,0)\). The DFA starts at 0 and accepts \(0,2,4,10\). Assume the eligible arm is attained and the other absolute forms are at most 2. The eligible squared score is \(H=4(1+R)^2(1-s^2)/[(1+R^2)(1+t)^2]\), with the empty word tying \(T=196/25\).
- Use \(|s|\le1/4\), \(0\le t\le137/10000\), and \(|h|\le137/10000\) for any positive ratio, with unique positive terminal-ratio matching at fixed transverse inlet and the inherited differentiable matched comparison. Use admitted all-tag fixed-strength tail realization and finite approximation with full accepted tail maximum \(T\) at \(\tau\). The closed strength bracket has the exact decimal endpoints below.
- Inherit depths 1–49 from the short-word and earlier endpoint covers and the certified excluded depths 50–120 from R527. Use R528's signed partition with 107 excluded cylinders and 58 canonical length-74 suffixes, its treatment of words terminating at internal splits, and its inherited signed upper bounds against comparator D. The replay checks the finite ratio consequences of these inputs. It uses the necessary R527 localization \(|\log(R_w/R_0)|<d\), where \(R_0=1.00155661247005355152590421080527037820301919654065\) and \(d=4.627\cdot10^{-29}+3.4\cdot10^{-42}\). Thus a strict hit must have native terminal ratio in \(J=[R_0/(1+2d),R_0(1+2d)]\), rounded out on the \(10^{105}\) grid.

```text
a = 0.1871010966621635361442339354994812366283408444686970436993084599703193
b = 0.187101096662163536144233935499481236628340844486726034276229843177192744057248
```

## Derivation and recorded evidence

Matched backwards division and transverse forward intersection enclose the ratio required immediately before each suffix. At a fixed terminal ratio, the signed refinement integrates the common suffix's matched log-score gradient along the segment between comparator and candidate transverse inlets in \((s^2,t,h)\). The two admitted profiles D and E share 69 terminal rows. Exact endpoints for \(\log(H_E/H_D)\) are \([4467232088279302358763,77756885222651477612086]/10^{105}\). Taking the minimum of the direct upper against E and the archived upper against D less the verified lower for E over D gives 29 nonpositive bounds. The admitted E profile has score at most \(T\) at \(\tau\), so its 29 exclusions apply at every continuation depth in \(J\).

Canonical root 0 to tag 10 already has physical orientation. Canonical root 2 to tag 10 decodes by swapping rows 1 and 2 over the entire word to physical root 0 and tag 4. This changes the sign of \(h\) and preserves \(R,s^2,t,H\). The paired DFA has exactly one admission per canonical prefix and frontier suffix. The Pauli recurrence on \(2^{256}\) encloses every admitted cut through depth 85. It covers 15,411,760 joins. All 380 initial cut overlaps occur at depth 78 in tag 4, and all 380 full words miss \(J\).

For the longer prefixes, the last three rows enclose the transverse state for the next multiplier. A center multiplies \(R\) by \(c\), and the two sides multiply by \((1\pm eh)/(1-e)\) with \(e=\eta/(2-\eta)\). The verified multiplier bound \(6/5\) keeps all 46-row prefixes inside the ratio hull \([0,10^4]\). At length zero the backwards cell is the union of matched cut intervals over suffixes admitted from that tag. One step back divides each child interval by its positive outward multiplier interval, rounds outward on \(10^{35}\), and merges overlapping intervals. Induction gives an outer cover of every possible root ratio. The DFA counts add independently of merging. A strictly positive distance from the seed \(3/4\) excludes the entire tagged class.

| Depth | Physical tag | Joins in the 58-suffix cover | Seed separation lower bound in units of \(10^{-35}\) |
| ---: | ---: | ---: | ---: |
| 87 | 10 | 92,470,734 | 1568268565684201687622123189160122 |
| 90 | 4 | 2,496,709,818 | 2187707609639432237954854802646855 |
| 98 | 4 | 16,380,913,115,898 | 494720070452000618336347215496253 |
| 119 | 10 | 171,350,136,979,948,354,521,294 | 486437626250097177331241306197673 |

At depth 119 the signed refinement discards 85,675,068,489,974,177,260,647 joins and the ratio filter excludes the same number of remaining joins. The replay emits the complete grids, exact intervals and per-tag counts.
